// dRICH event display

// test readout segmentation
#include <cstdlib>
#include <iostream>
#include <bitset>
#include <map>
#include <vector>
#include <algorithm>
#include <fmt/format.h>

// ROOT
#include <TSystem.h>
#include <TStyle.h>
#include <TCanvas.h>
#include <TApplication.h>
#include <TBox.h>
#include <ROOT/RDataFrame.hxx>
#include <ROOT/RDF/HistoModels.hxx>
#include <ROOT/RVec.hxx>

// DD4Hep
#include <DD4hep/Detector.h>
#include <DDRec/DetectorData.h>

// local
#include "WhichRICH.h"

using namespace ROOT;
using namespace dd4hep;
using namespace std;
int main(int argc, char** argv) {

  // arguments
  // ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
  if(argc<=3) {
    fmt::print("\nUSAGE: {} [d/p] [s/r] [input_root_file] [outfile (only in interactive mode)] [i/n] [event_num_min] [event_num_max] \n\n",argv[0]);
    fmt::print("    [d/p]: detector\n");
    fmt::print("         - d: for dRICH\n");
    fmt::print("         - p: for pfRICH\n");
    fmt::print("\n");
    fmt::print("    [s/r]: file type:\n");
    fmt::print("         - s: for simulation file (all photons)\n");
    fmt::print("         - r: for reconstructed file (digitized hits)\n");
    fmt::print("\n");
    fmt::print("    [input_root_file]: output from simulation or reconstruction\n");
    fmt::print("\n");
    fmt::print("    [out_root_file]:Output file name (only in interactive mode)\n");
    fmt::print("\n");
    fmt::print("    [i/n]: interactive mode (optional)\n");
    fmt::print("         - i: keep TCanvases open for interaction\n");
    fmt::print("         - n: do not open TCanvases and just produce images (default)\n");
    fmt::print("\n");
    fmt::print("    [event_num_min]: minimum event number (optional)\n");
    fmt::print("         - if unspecified, draw sum of all events\n");
    fmt::print("         - if specified, but without [event_num_max], draw only\n");
    fmt::print("           this event\n");
    fmt::print("         - if specified with [event_num_max], draw the range\n");
    fmt::print("           of events, ONE at a time\n");
    fmt::print("\n");
    fmt::print("    [event_num_max]: maximum event number (optional)\n");
    fmt::print("         - set to 0 if you want the maximum possible\n");
    fmt::print("\n");
    return 2;
  }
  std::string zDirectionStr  = argv[1];
  std::string fileType       = argv[2];
  TString     infileN        = TString(argv[3]);
  TString     outfileN        = TString(argv[4]);
  TString     interactiveOpt = argc>5 ? TString(argv[5]) : "n";
  int         evnumMin       = argc>6 ? std::atoi(argv[6]) : -1;
  int         evnumMax       = argc>7 ? std::atoi(argv[7]) : -1;
  WhichRICH wr(zDirectionStr);
  if(!wr.valid) return 1;
  bool interactiveOn = interactiveOpt=="i";

  // settings
  // ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

  // number of pixels along sensor side
  const Int_t numPx = 8;

  // expected range of values of `x` and `y` `cellID` bit fields
  const Int_t segXmin = 0;
  const Int_t segXmax = numPx-1;

  // dilations: for re-scaling module positions and segment positions
  // for drawing; if you change `numPx`, consider tuning these parameters
  // as well
  const Double_t dilation = 4.3;

  // drawing
  gStyle->SetPalette(55);
  gStyle->SetOptStat(0);
  Bool_t singleCanvas = true; // if true, draw all hitmaps on one canvas
  if(!interactiveOn)
    singleCanvas = true;

  // data collections
  std::string inputCollection;
  if(fileType=="s")
    inputCollection = wr.readoutName;
  else if(fileType=="r")
    inputCollection = wr.rawHitsName;
  else {
    fmt::print(stderr,"ERROR: unknown file type '{}'\n",fileType);
    return 1;
  }
  fmt::print("Reading collection '{}'\n",inputCollection);

  // setup
  // ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

  // define application environment, to keep canvases open, if interactive mode is on
  TApplication *mainApp;
  if(interactiveOn)
    mainApp = new TApplication("mainApp",&argc,argv);

  // main dataframe
  RDataFrame dfIn("events",infileN.Data());
  auto numEvents = dfIn.Count().GetValue();

  // determine event numbers to read
  std::vector<std::pair<int,int>> evnumRanges;
  if(evnumMin<0) {
    fmt::print("Reading all events\n");
    evnumRanges.push_back({ 0, 0 });
  }
  else if(evnumMax<0) {
    fmt::print("Reading only event number {}\n",evnumMin);
    evnumRanges.push_back({ evnumMin, evnumMin+1 });
  }
  else {
    if(evnumMax==0)
      evnumMax = numEvents-1;
    if(evnumMax>=numEvents) {
      fmt::print("WARNING: there are only {} events\n",numEvents);
      evnumMax = numEvents-1;
    }
    fmt::print("Reading event numbers {} to {}, one at a time\n",evnumMin,evnumMax);
    for(int e=evnumMin; e<=evnumMax; e++)
      evnumRanges.push_back({ e, e+1 });
    if(interactiveOn) {
      fmt::print(stderr,"ERROR: cannot yet run with interactive mode enabled with an event number range (FIXME)\n");
      return 1;
    }
  }


  // compact file name
  std::string DETECTOR_PATH(getenv("DETECTOR_PATH"));
  std::string DETECTOR(getenv("DETECTOR"));
  if(DETECTOR_PATH.empty() || DETECTOR.empty()) {
    fmt::print(stderr,"ERROR: source environ.sh\n");
    return 1;
  }
  std::string compactFile = DETECTOR_PATH + "/" + DETECTOR + ".xml";

  // get detector handle and some constants
  const std::string richName = wr.XRICH;
  const auto det = &(Detector::getInstance());
  det->fromXML(compactFile);
  const auto detRich  = det->detector(richName);
  const auto nSectors = wr.zDirection>0 ? det->constant<int>(wr.XRICH+"_num_sectors") : 1;

  // cellID decoder
  /* - `decodeCellID(fieldName)` returns a "decoder" for the field with name `fieldName`
   * - this decoder is a function that maps an `RVecUL` of `cellID`s to an
   *   `RVecUL` of correpsonding field element values
   */
  const auto readoutCoder = det->readout(wr.readoutName).idSpec().decoder();
  auto decodeCellID = [&readoutCoder] (std::string fieldName) {
    return [&readoutCoder,&fieldName] (RVecUL cellIDvec) {
      RVecL result;
      bool found=false;
      for(auto elem : readoutCoder->fields())
        if(fieldName == elem.name()) { found = true; break; }
      // if(!found) fmt::print("- skipping missing bit field \"{}\"\n",fieldName);
      for(const auto& cellID : cellIDvec) {
        if(found) {
          auto val = readoutCoder->get(cellID,fieldName); // get BitFieldElement value
          result.emplace_back(val);
          // fmt::print("decode {}: {:64b} -> {}\n",fieldName,cellID,val);
        } else result.emplace_back(0);
      }
      return result;
    };
  };

  // build sensor position LUT `imod2hitmapXY`
  /* - find the sector 0 sensors, and build a map of their module number `pdu`,`sipm` to
   *   X and Y coordinates to use in the hitmap
   *   - these hitmap coordinates are from the sensor position X and Y, rescaled
   *     by the factor `dilation` and rounded to the nearest integer
   *   - also builds a list of `TBox`es, for drawing the sensors on the hitmap
   */
  std::map<std::pair<Long_t,Long64_t>,std::pair<Long64_t,Long64_t>> imod2hitmapXY;
  std::vector<TBox*> boxList;
  for(auto const& [de_name, detSensor] : detRich.children()) {
    if(de_name.find(wr.sensorNamePattern)!=std::string::npos) {
      // convert global position to hitmapX and Y
      const auto detSensorPars = detSensor.extension<rec::VariantParameters>(true);
      if(detSensorPars==nullptr)
        throw std::runtime_error(fmt::format("sensor '{}' does not have VariantParameters", de_name));
      auto posSensorX = detSensorPars->get<double>("pos_x");
      auto posSensorY = detSensorPars->get<double>("pos_y");
      auto hitmapX    = Long64_t(dilation*posSensorX + 0.5);
      auto hitmapY    = Long64_t(dilation*posSensorY + 0.5);
      // convert unique cellID to module number, using the cellID decoder
      auto sensorID = ULong_t(detSensor.id());
      auto pdu      = decodeCellID("pdu")(RVecUL({sensorID})).front();
      auto sipm     = decodeCellID("sipm")(RVecUL({sensorID})).front();
      // add to `imod2hitmapXY` and create sensor `TBox`
      imod2hitmapXY.insert({{pdu,sipm}, {hitmapX,hitmapY}});
      boxList.push_back(new TBox(
            hitmapX, 
            hitmapY,
            hitmapX + numPx,
            hitmapY + numPx
            ));
      boxList.back()->SetLineColor(kGreen-10);
      boxList.back()->SetFillColor(kGreen-10);
      boxList.back()->SetFillStyle(1001);
    }
  }

  // convert vectors of `pdu`, `sipm` to vector of hitmap X or Y
  auto imod2hitmapXY_get = [&imod2hitmapXY] (RVecL pduVec, RVecL sipmVec, int c) {
    RVecL result;
    Long64_t pos;
    if(pduVec.size() != sipmVec.size())
      throw std::runtime_error("imod2hitmapXY_get input vectors differ in size");
    for(unsigned long i=0; i<pduVec.size(); i++) {
      auto pdu  = pduVec.at(i);
      auto sipm = sipmVec.at(i);
      try {
        pos = (c==0) ?
          imod2hitmapXY.at({pdu,sipm}).first :
          imod2hitmapXY.at({pdu,sipm}).second;
      }
      catch (const std::out_of_range &ex) {
        fmt::print(stderr,"ERROR: cannot find sensor module pdu={} sipm={}\n",pdu,sipm);
        pos = 0.0;
      };
      result.emplace_back(pos);
    }
    return result;
  };
  auto imod2hitmapX = [&imod2hitmapXY_get] (RVecL pduVec, RVecL sipmVec) { return imod2hitmapXY_get(pduVec,sipmVec,0); };
  auto imod2hitmapY = [&imod2hitmapXY_get] (RVecL pduVec, RVecL sipmVec) { return imod2hitmapXY_get(pduVec,sipmVec,1); };

  // convert vector of hitmap X (or Y) + vector of segmentation X (or Y) to vector of pixel X (or Y)
  auto pixelCoord = [] (RVecL hitmapXvec, RVecL segXvec) {
    RVecL result = hitmapXvec + segXvec;
    return result;
  };


  // dataframe transformations
  // ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

  // decode cellID to bit field element values
  auto dfDecoded = dfIn
      .Alias("cellID", inputCollection+".cellID")
      .Define("system", decodeCellID("system"), {"cellID"})
      .Define("sector", decodeCellID("sector"), {"cellID"})
      .Define("pdu",    decodeCellID("pdu"),    {"cellID"})
      .Define("sipm",   decodeCellID("sipm"),   {"cellID"})
      .Define("x",      decodeCellID("x"),      {"cellID"})
      .Define("y",      decodeCellID("y"),      {"cellID"})
      ;
      //dfDecoded.Display()->Print();
      // After defining dfDecoded:
     dfDecoded.Snapshot("decodedTree", "output.root", {"system", "sector", "pdu", "sipm", "x", "y"});
    
    //~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~//////////RohitJangid//////////////////////////////~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    ///////////////////////Rohit_Jangid/////////////////////////////////////////////////////////////////////////

TCanvas *c4 = new TCanvas();

    // Open ROOT file
    TFile *input = new TFile("output.root", "READ");
    

    // Get TTree
    TTree *tree = (TTree*)input->Get("decodedTree");
    

    // Define branch variables
    ROOT::VecOps::RVec<long> *s = nullptr;
    ROOT::VecOps::RVec<long> *pdu = nullptr;

    // Set branch addresses
    tree->SetBranchAddress("sector", &s);
    tree->SetBranchAddress("pdu", &pdu);

    int entries = tree->GetEntries();
   // std::cout << "Total Entries: " << entries << std::endl;

    // Define histogram
    TH1F *histrohit0 = new TH1F("hist0", "PDU Histogram;Sector-0;Probability", 220, 0, 220);
    TH1F *histrohit1 = new TH1F("hist1", "PDU Histogram;Sector-1;Probability", 220, 0, 220);
    TH1F *histrohit2 = new TH1F("hist2", "PDU Histogram;Sector-2;Probability", 220, 0, 220);
    TH1F *histrohit3 = new TH1F("hist3", "PDU Histogram;Sector-3;Probability", 220, 0, 220);
    TH1F *histrohit4 = new TH1F("hist4", "PDU Histogram;Sector-4;Probability", 220, 0, 220);
    TH1F *histrohit5 = new TH1F("hist5", "PDU Histogram;Sector-5;Probability", 220, 0, 220);

    // Loop through entries
    for (int i = 0; i < entries; i++) {
        tree->GetEntry(i);

        if (s) {  // Ensure s is not null
            for (size_t j = 0; j < pdu->size(); j++) {
            if ((*s)[j] == 0 ) {
                histrohit0->Fill((*pdu)[j]); 
                }
                if ((*s)[j] == 1 ) {
                histrohit1->Fill((*pdu)[j]); // Fill histogram with sector values
            }
                if ((*s)[j] == 2 ) {
                histrohit2->Fill((*pdu)[j]);
                }
                if ((*s)[j] == 3 ) {
                histrohit3->Fill((*pdu)[j]);
                }
                if ((*s)[j] == 4 ) {
                histrohit4->Fill((*pdu)[j]);
                }
                if ((*s)[j] == 5 ) {
                histrohit5->Fill((*pdu)[j]);
                }
                
                
            
            
        }
    }
 } 

    // Calculate the total number of hits
    double totalHits0 = histrohit0->GetEntries();
    double totalHits1 = histrohit1->GetEntries();
    double totalHits2 = histrohit2->GetEntries();
    double totalHits3 = histrohit3->GetEntries();
    double totalHits4 = histrohit4->GetEntries();
    double totalHits5 = histrohit5->GetEntries();
    
   //cout << totalHits <<endl;
    // Normalize the histogram by dividing each bin by the total number of hits
    histrohit0->Scale(1.0 / totalHits0);
    histrohit1->Scale(1.0 / totalHits1);
    histrohit2->Scale(1.0 / totalHits2);
    histrohit3->Scale(1.0 / totalHits3);
    histrohit4->Scale(1.0 / totalHits4);
    histrohit5->Scale(1.0 / totalHits5);
     
  c4->Divide(3,2); 
  
  c4->cd(1); // Go to the first pad
    histrohit0->Draw("HIST");
  c4->cd(2);
    histrohit1->Draw("HIST");
  c4->cd(3);
  histrohit2->Draw("HIST"); 
   c4->cd(4);
  histrohit3->Draw("HIST"); 
   c4->cd(5);
  histrohit4->Draw("HIST"); 
  c4->cd(6);
  histrohit5->Draw("HIST"); 
 

   //c4->SaveAs("histogram.png");
   
   c4->SaveAs("out/pdu_Probability.root"); // Save histogram as an image
   // input->Close();
    cout<<"pdu_Probability.root file has been saved in out/" << endl;


/////////////////////Rohit_Jangid///////////////////////////////////////////////////////////////////////

    ////////////////element wise not event wise ////////////
    //auto df_pdu0 = dfDecoded.Define("pdu_filtered", "pdu[sector == 4L]").Filter("pdu_filtered.size() > 0");
    auto dfCombined = dfDecoded
    .Define("pdu_sector0", "pdu[sector == 0L]")
    .Define("pdu_sector1", "pdu[sector == 1L]")
    .Define("pdu_sector2", "pdu[sector == 2L]")
    .Define("pdu_sector3", "pdu[sector == 3L]")
    .Define("pdu_sector4", "pdu[sector == 4L]")
    .Define("pdu_sector5", "pdu[sector == 5L]");
    
    
     
    dfCombined.Snapshot("combinedTree", "pdus.root",
                    {"pdu_sector0", "pdu_sector1", "pdu_sector2", "pdu_sector3", "pdu_sector4", "pdu_sector5"});
                    
                    
                    
 
 
 


                    
                    
                    
                    
       auto dfCombined2 = dfDecoded 
    // Sector 0
    .Define("x_sector0_sipm1", "x[(sector == 0L) && (pdu == 199) && (sipm == 0)]")  
    .Define("y_sector0_sipm1", "y[(sector == 0L) && (pdu == 199) && (sipm == 0)]")
    .Define("x_sector0_sipm2", "x[(sector == 0L) && (pdu == 199) && (sipm == 1)]")  
    .Define("y_sector0_sipm2", "y[(sector == 0L) && (pdu == 199) && (sipm == 1)]")
    .Define("x_sector0_sipm3", "x[(sector == 0L) && (pdu == 199) && (sipm == 2)]")  
    .Define("y_sector0_sipm3", "y[(sector == 0L) && (pdu == 199) && (sipm == 2)]")
    .Define("x_sector0_sipm4", "x[(sector == 0L) && (pdu == 199) && (sipm == 3)]")  
    .Define("y_sector0_sipm4", "y[(sector == 0L) && (pdu == 199) && (sipm == 3)]")

    // Sector 1
    .Define("x_sector1_sipm1", "x[(sector == 1L) && (pdu == 199) && (sipm == 0)]")  
    .Define("y_sector1_sipm1", "y[(sector == 1L) && (pdu == 199) && (sipm == 0)]")
    .Define("x_sector1_sipm2", "x[(sector == 1L) && (pdu == 199) && (sipm == 1)]")  
    .Define("y_sector1_sipm2", "y[(sector == 1L) && (pdu == 199) && (sipm == 1)]")
    .Define("x_sector1_sipm3", "x[(sector == 1L) && (pdu == 199) && (sipm == 2)]")  
    .Define("y_sector1_sipm3", "y[(sector == 1L) && (pdu == 199) && (sipm == 2)]")
    .Define("x_sector1_sipm4", "x[(sector == 1L) && (pdu == 199) && (sipm == 3)]")  
    .Define("y_sector1_sipm4", "y[(sector == 1L) && (pdu == 199) && (sipm == 3)]")

    // Sector 2
    .Define("x_sector2_sipm1", "x[(sector == 2L) && (pdu == 199) && (sipm == 0)]")  
    .Define("y_sector2_sipm1", "y[(sector == 2L) && (pdu == 199) && (sipm == 0)]")
    .Define("x_sector2_sipm2", "x[(sector == 2L) && (pdu == 199) && (sipm == 1)]")  
    .Define("y_sector2_sipm2", "y[(sector == 2L) && (pdu == 199) && (sipm == 1)]")
    .Define("x_sector2_sipm3", "x[(sector == 2L) && (pdu == 199) && (sipm == 2)]")  
    .Define("y_sector2_sipm3", "y[(sector == 2L) && (pdu == 199) && (sipm == 2)]")
    .Define("x_sector2_sipm4", "x[(sector == 2L) && (pdu == 199) && (sipm == 3)]")  
    .Define("y_sector2_sipm4", "y[(sector == 2L) && (pdu == 199) && (sipm == 3)]")

    // Sector 3
    .Define("x_sector3_sipm1", "x[(sector == 3L) && (pdu == 199) && (sipm == 0)]")  
    .Define("y_sector3_sipm1", "y[(sector == 3L) && (pdu == 199) && (sipm == 0)]")
    .Define("x_sector3_sipm2", "x[(sector == 3L) && (pdu == 199) && (sipm == 1)]")  
    .Define("y_sector3_sipm2", "y[(sector == 3L) && (pdu == 199) && (sipm == 1)]")
    .Define("x_sector3_sipm3", "x[(sector == 3L) && (pdu == 199) && (sipm == 2)]")  
    .Define("y_sector3_sipm3", "y[(sector == 3L) && (pdu == 199) && (sipm == 2)]")
    .Define("x_sector3_sipm4", "x[(sector == 3L) && (pdu == 199) && (sipm == 3)]")  
    .Define("y_sector3_sipm4", "y[(sector == 3L) && (pdu == 199) && (sipm == 3)]")

    // Sector 4
    .Define("x_sector4_sipm1", "x[(sector == 4L) && (pdu == 199) && (sipm == 0)]")  
    .Define("y_sector4_sipm1", "y[(sector == 4L) && (pdu == 199) && (sipm == 0)]")
    .Define("x_sector4_sipm2", "x[(sector == 4L) && (pdu == 199) && (sipm == 1)]")  
    .Define("y_sector4_sipm2", "y[(sector == 4L) && (pdu == 199) && (sipm == 1)]")
    .Define("x_sector4_sipm3", "x[(sector == 4L) && (pdu == 199) && (sipm == 2)]")  
    .Define("y_sector4_sipm3", "y[(sector == 4L) && (pdu == 199) && (sipm == 2)]")
    .Define("x_sector4_sipm4", "x[(sector == 4L) && (pdu == 199) && (sipm == 3)]")  
    .Define("y_sector4_sipm4", "y[(sector == 4L) && (pdu == 199) && (sipm == 3)]")

    // Sector 5
    .Define("x_sector5_sipm1", "x[(sector == 5L) && (pdu == 199) && (sipm == 0)]")  
    .Define("y_sector5_sipm1", "y[(sector == 5L) && (pdu == 199) && (sipm == 0)]")
    .Define("x_sector5_sipm2", "x[(sector == 5L) && (pdu == 199) && (sipm == 1)]")  
    .Define("y_sector5_sipm2", "y[(sector == 5L) && (pdu == 199) && (sipm == 1)]")
    .Define("x_sector5_sipm3", "x[(sector == 5L) && (pdu == 199) && (sipm == 2)]")  
    .Define("y_sector5_sipm3", "y[(sector == 5L) && (pdu == 199) && (sipm == 2)]")
    .Define("x_sector5_sipm4", "x[(sector == 5L) && (pdu == 199) && (sipm == 3)]")  
    .Define("y_sector5_sipm4", "y[(sector == 5L) && (pdu == 199) && (sipm == 3)]");

dfCombined2.Snapshot("combinedTree", "sipm.root", {
    "x_sector0_sipm1", "x_sector0_sipm2", "x_sector0_sipm3", "x_sector0_sipm4",
    "y_sector0_sipm1", "y_sector0_sipm2", "y_sector0_sipm3", "y_sector0_sipm4",
    "x_sector1_sipm1", "x_sector1_sipm2", "x_sector1_sipm3", "x_sector1_sipm4",
    "y_sector1_sipm1", "y_sector1_sipm2", "y_sector1_sipm3", "y_sector1_sipm4",
    "x_sector2_sipm1", "x_sector2_sipm2", "x_sector2_sipm3", "x_sector2_sipm4",
    "y_sector2_sipm1", "y_sector2_sipm2", "y_sector2_sipm3", "y_sector2_sipm4",
    "x_sector3_sipm1", "x_sector3_sipm2", "x_sector3_sipm3", "x_sector3_sipm4",
    "y_sector3_sipm1", "y_sector3_sipm2", "y_sector3_sipm3", "y_sector3_sipm4",
    "x_sector4_sipm1", "x_sector4_sipm2", "x_sector4_sipm3", "x_sector4_sipm4",
    "y_sector4_sipm1", "y_sector4_sipm2", "y_sector4_sipm3", "y_sector4_sipm4",
    "x_sector5_sipm1", "x_sector5_sipm2", "x_sector5_sipm3", "x_sector5_sipm4",
    "y_sector5_sipm1", "y_sector5_sipm2", "y_sector5_sipm3", "y_sector5_sipm4"
});               
                    
                    
                    
                    
                    
     
     
     auto dfCombined1 = dfDecoded 
    .Define("x_sector0", "x[(sector == 0L) && (pdu == 199)]") //change pdu number as prefrence 
    .Define("y_sector0", "y[(sector == 0L) && (pdu == 199)]")
    
    .Define("x_sector1", "x[(sector == 1L) && (pdu == 199)]")
    .Define("y_sector1", "y[(sector == 1L) && (pdu == 199)]")
    
    .Define("x_sector2", "x[(sector == 2L) && (pdu == 199)]")
    .Define("y_sector2", "y[(sector == 2L) && (pdu == 199)]")
    
    .Define("x_sector3", "x[(sector == 3L) && (pdu == 199)]")
    .Define("y_sector3", "y[(sector == 3L) && (pdu == 199)]")
    
    .Define("x_sector4", "x[(sector == 4L) && (pdu == 199)]")
    .Define("y_sector4", "y[(sector == 4L) && (pdu == 199)]")
    
    .Define("x_sector5", "x[(sector == 5L) && (pdu == 199)]")
    .Define("y_sector5", "y[(sector == 5L) && (pdu == 199)]");
    
     dfCombined1.Snapshot("combinedTree", "x_y.root",
                    {"x_sector0", "x_sector1", "x_sector2", "x_sector3", "x_sector4", "x_sector5",
                    "y_sector0", "y_sector1", "y_sector2", "y_sector3", "y_sector4", "y_sector5"});
                    
                 
                    
                    
                    
                    
                    





gStyle->SetOptStat(1);

// Create canvas and divide into 3x2 sub-pads
TCanvas *cxy = new TCanvas("cxy", "XY Distributions", 1200, 800);
cxy->Divide(3,2);

// Open ROOT file
TFile *R = new TFile("x_y.root", "READ");

// Get TTree
TTree *J = (TTree*)R->Get("combinedTree");

// Define branch variables
ROOT::VecOps::RVec<long> *x_0 = nullptr, *y_0 = nullptr;
ROOT::VecOps::RVec<long> *x_1 = nullptr, *y_1 = nullptr;
ROOT::VecOps::RVec<long> *x_2 = nullptr, *y_2 = nullptr;
ROOT::VecOps::RVec<long> *x_3 = nullptr, *y_3 = nullptr;
ROOT::VecOps::RVec<long> *x_4 = nullptr, *y_4 = nullptr;
ROOT::VecOps::RVec<long> *x_5 = nullptr, *y_5 = nullptr;

// Set branch addresses
J->SetBranchAddress("x_sector0", &x_0);
J->SetBranchAddress("y_sector0", &y_0);
J->SetBranchAddress("x_sector1", &x_1);
J->SetBranchAddress("y_sector1", &y_1);
J->SetBranchAddress("x_sector2", &x_2);
J->SetBranchAddress("y_sector2", &y_2);
J->SetBranchAddress("x_sector3", &x_3);
J->SetBranchAddress("y_sector3", &y_3);
J->SetBranchAddress("x_sector4", &x_4);
J->SetBranchAddress("y_sector4", &y_4);
J->SetBranchAddress("x_sector5", &x_5);
J->SetBranchAddress("y_sector5", &y_5);

int bla = J->GetEntries();

// Define 2D histograms for each sector
TH2F *histXY[6];
for (int s = 0; s < 6; s++) {
    histXY[s] = new TH2F(Form("histXY_%d", s), Form("Sector %d: X vs Y;X;Y", s), 10, -10, 10, 10, -10, 10);
}

// Loop through entries and fill histograms for each sector
for (int i = 0; i < bla; i++) {
    J->GetEntry(i);

    ROOT::VecOps::RVec<long>* x_sectors[] = {x_0, x_1, x_2, x_3, x_4, x_5};
    ROOT::VecOps::RVec<long>* y_sectors[] = {y_0, y_1, y_2, y_3, y_4, y_5};

    for (int s = 0; s < 6; s++) {
        if (x_sectors[s] && y_sectors[s]) {
            for (size_t j = 0; j < x_sectors[s]->size(); j++) {
                histXY[s]->Fill((*x_sectors[s])[j], (*y_sectors[s])[j]);
            }
        }
    }
}

// Enable statistics boxes
for (int s = 0; s < 6; s++) {
    histXY[s]->SetStats(1);
}

// Draw histograms in sub-pads
for (int s = 0; s < 6; s++) {
    cxy->cd(s + 1);  // Move to sub-pad (1-based index)
    histXY[s]->Draw("COLZ");
}

// Save the full canvas with all histograms
cxy->SaveAs("xy_distribution.root");

// Cleanup
//R->Close();
//delete R;

     
   // df_pdu0.Snapshot("sector0Tree", "rohit.root", {"pdu_filtered"};
   //auto dfDecodedFixed = dfDecoded.Define("sector_pass", "ROOT::VecOps::Any(sector == 0L)");
   // auto df_sector0 = dfDecoded.Filter("sector == 0");
   // auto dfDecodedFixed = dfDecoded.Define("sector_first", "sector[0]");
   // auto df_sector0 = dfDecodedFixed.Filter("sector_pass");
    // Filter by sector
   // auto df_sector0 = dfDecodedReloaded.Filter("sector == 0");
    //df_sector0.Snapshot("sector0Tree", "output_filtered.root", {"pdu"});
    
     //~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~//////////RohitJangid//////////////////////////////~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    

  // map `(pdu,sipm,x,y)` to pixel hitmap bins
  auto dfHitmap = dfDecoded
      .Define("hitmapX", imod2hitmapX, {"pdu","sipm"})
      .Define("hitmapY", imod2hitmapY, {"pdu","sipm"})
      .Define("pixelX", pixelCoord, {"hitmapX","x"})
      .Define("pixelY", pixelCoord, {"hitmapY","y"})
      ;

  // count how many hits are inside the expected segmentation box
  auto countInBox = [&segXmin,&segXmax] (RVecL xVec, RVecL yVec) {
    return xVec[ xVec>=segXmin && xVec<=segXmax && yVec>=segXmin && yVec<=segXmax ].size();
  };
  auto countOutBox = [&segXmin,&segXmax] (RVecL xVec, RVecL yVec) {
    return xVec[ xVec<segXmin  || xVec>segXmax  || yVec<segXmin  || yVec>segXmax  ].size();
  };
  auto numInBox  = dfDecoded.Define( "numInBox",  countInBox,  {"x","y"} ).Sum("numInBox").GetValue();
  auto numOutBox = dfDecoded.Define( "numOutBox", countOutBox, {"x","y"} ).Sum("numOutBox").GetValue();
    
  fmt::print("{:=<60}\nNUMBER OF HITS OUTSIDE EXPECTED BOX: {} / {} ({:.4f}%)\n{:=<60}\n",
      "", numOutBox, numInBox+numOutBox, 100*Double_t(numOutBox)/Double_t(numInBox+numOutBox), "");

  // loop over event number(s)
  for(auto& [evnum,evnum_stop] : evnumRanges) {
    
    // cut on specified event(s)
    auto dfFinal = dfHitmap.Range(evnum,evnum_stop);

    // histograms
    // ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

    // cellID field histograms
    auto fieldHists = std::vector({
      dfFinal.Histo1D("system"),
      dfFinal.Histo1D("sector"),
      dfFinal.Histo1D("pdu"),
      dfFinal.Histo1D("sipm"),
      dfFinal.Histo1D("x"),
      dfFinal.Histo1D("y")
    });
    auto hoccu = dfFinal.Histo1D("pdu");
    hoccu->SetName("occu");
    hoccu->SetTitle("occu");
    Double_t scale =1/ hoccu->Integral();
    hoccu->Scale(scale);
    auto hsecpdu = dfFinal.Histo2D({"hsecpdu", "Sector and PDU map; Sector; pdu", 6, 0, 6, 220, 0, 220},"sector","pdu");
    
    const int segXmaxPlot = 10;
    auto segXY = dfFinal.Histo2D(
        { "segXY", "SiPM pixels;x;y",
          2*segXmaxPlot, -segXmaxPlot, segXmaxPlot,
          2*segXmaxPlot, -segXmaxPlot, segXmaxPlot },
        "x","y"
        );


    // pixel hitmap
    Double_t pixelXmin = dilation * wr.plotXmin;
    Double_t pixelXmax = dilation * wr.plotXmax;
    Double_t pixelYmin = dilation * wr.plotYmin;
    Double_t pixelYmax = dilation * wr.plotYmax;
    auto pixelHitmapModel = RDF::TH3DModel(
        "pixelHitmap", "Pixel Hit Map;x;y;sector",
        (Int_t)(pixelXmax-pixelXmin), pixelXmin, pixelXmax,
        (Int_t)(pixelYmax-pixelYmin), pixelYmin, pixelYmax,
        nSectors,0,double(nSectors)
        );
    auto pixelHitmap = fileType=="r" ? // weight by ADC counts, if reading digitized hits
      dfFinal.Histo3D(pixelHitmapModel, "pixelX", "pixelY", "sector", inputCollection+".charge") :
      dfFinal.Histo3D(pixelHitmapModel, "pixelX", "pixelY", "sector");

    // draw
    // ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

    TCanvas *c;
    if(interactiveOn) {
      TFile *outfile = new TFile(outfileN,"RECREATE");
      // draw cellID field histograms
      c = new TCanvas();
      c->Divide(3,3);
      int pad=1;
      for(auto hist : fieldHists) {
        c->GetPad(pad)->SetLogy();
        c->cd(pad);
        // if(TString(hist->GetName())!="pdu") hist->SetBarWidth(4);
        hist->SetLineColor(kBlack);
        hist->SetFillColor(kBlack);
        hist->Draw("bar");
	hist->GetYaxis()->SetRangeUser(1,1e+6);
        pad++;
	hist->Write();
      } 
      {c->GetPad(pad)->SetLogz();}
      c->cd(pad);
      hsecpdu->Draw("colz");
      hsecpdu->Write();
      pad++;
      c->cd(pad);
      hoccu->SetLineColor(kBlack);
      hoccu->SetFillColor(kBlack);
      hoccu->Draw("bar");
      {c->GetPad(pad)->SetLogy();}
      hoccu->Write();
      pad++;
      // draw segmentation XY plot, along with expected box
      c->cd(pad);
      c->GetPad(pad)->SetGrid(1,1);
      segXY->Draw("colz");
      auto expectedBox = new TBox(segXmin, segXmin, segXmax+1, segXmax+1);
      expectedBox->SetFillStyle(0);
      expectedBox->SetLineColor(kBlack);
      expectedBox->SetLineWidth(4);
      expectedBox->Draw("same");
      segXY->Write();
      c->Write();
      outfile->Write();
      outfile->Close();
      //c->SaveAs(outfileN);
    }

    // draw pixel hitmap
    if(singleCanvas) { c = new TCanvas("canv","canv",3*700,2*600); c->Divide(3,2); };
    int secBin;
    TH2D *pixelHitmapSec[nSectors];
    
    for(int sec=0; sec<nSectors; sec++) {
      if(singleCanvas) c->cd(sec+1); else c = new TCanvas();
      secBin = pixelHitmap->GetZaxis()->FindBin(Double_t(sec));
      pixelHitmap->GetZaxis()->SetRange(secBin,secBin);

      pixelHitmapSec[sec] = (TH2D*) pixelHitmap->Project3D("yx");
      if(fileType=="r") pixelHitmapSec[sec]->SetMaximum(4096);
      pixelHitmapSec[sec]->SetName(Form("pixelHitmap_s%d",sec));

      TString pixelHitmapTitle;
      if(fileType=="s")      pixelHitmapTitle = "Photon hits";
      else if(fileType=="r") pixelHitmapTitle = "Digitized hits";
      pixelHitmapTitle += Form(", sector %d",sec);
      if(evnumMin<0) pixelHitmapTitle += ", all events";
      else           pixelHitmapTitle += Form(", event %d",evnum);

      pixelHitmapSec[sec]->SetTitle(pixelHitmapTitle);
      pixelHitmapSec[sec]->Draw("colz");
      for(auto box : boxList) {
        box->Draw("same");
      };
      pixelHitmapSec[sec]->Draw("colz same");
      //pixelHitmapSec[sec]->GetXaxis()->SetRangeUser(0, 200);  // zoom in
      //pixelHitmapSec[sec]->GetYaxis()->SetRangeUser(-150, 150);
    };

    // either hold the TCanvases open, or save them as PNG files
    if(interactiveOn) {
      fmt::print("\n\npress ^C to exit.\n\n");
      mainApp->Run();
    } else {
      gROOT->ProcessLine(".! mkdir -p out/ev");
      TString pngName = Form("out/ev/%s.root", fmt::format("{:08}",evnum).c_str()); 
      c->SaveAs(pngName);
      fmt::print("Saved image: {}", pngName);
      // cleanup and avoid memory leaks # FIXME: refactor this... and there is still a slow leak...
      delete c;
      for(int sec=0; sec<nSectors; sec++) delete pixelHitmapSec[sec];
    }

  } // end evnumRanges loop

  if(!interactiveOn)
    fmt::print("\n\nEvent display images written to out/ev/*.root\n\n");

  return 0;
};
