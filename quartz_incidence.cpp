// draw hits, and make some other related plots
// (cf. event_display.cpp for readout)
#include <cstdlib>
#include <iostream>
#include <fmt/format.h>

// ROOT
#include "TSystem.h"
#include "TStyle.h"
#include "TRegexp.h"
#include "TCanvas.h"
#include "TApplication.h"
#include "TVector3.h"
#include "TBox.h"
#include "ROOT/RDataFrame.hxx"
#include <iostream>
#include <fstream>
// edm4hep
#include "edm4hep/MCParticleCollection.h"
#include "edm4hep/SimTrackerHitCollection.h"
#include <edm4eic/MCRecoTrackerHitAssociationCollection.h>

// local
#include "WhichRICH.h"
#include "TH1.h"
#include "TLine.h"
#include "TColor.h"
#include <iomanip>

using namespace ROOT;
using namespace ROOT::VecOps;
using namespace edm4hep;
using namespace std;




#include <spdlog/spdlog.h>

#include <podio/ROOTFrameReader.h>
#include <podio/Frame.h>
#include "DDRec/CellIDPositionConverter.h"
#include <edm4eic/MCRecoTrackerHitAssociationCollection.h>
#include "edm4hep/SimTrackerHitCollection.h"
TCanvas *CreateCanvas(TString name, Bool_t logx=0, Bool_t logy=0, Bool_t logz=0, int nx=1, int ny=1);

int main(int argc, char** argv) {

  // args
//   TString infileN="out/sim.edm4hep.root";
  std::string root_file_name = argc>2 ? std::string(argv[2]) : "out/sim_211_90_i.root";
  if(argc<=1) {
    fmt::print("\nUSAGE: {} [d/p] [simulation_output_file(optional)]\n\n",argv[0]);
    fmt::print("    [d/p]: d for dRICH\n");
    fmt::print("           p for pfRICH\n");
    fmt::print("    [simulation_output_file]: output from `npsim` (`simulate.py`)\n");
    fmt::print("                              default: {}\n",root_file_name);
    return 2;
  }
  std::string zDirectionStr = argv[1];
//   if(argc>2) infileN = TString(argv[2]);
  WhichRICH wr(zDirectionStr);
  if(!wr.valid) return 1;

  /// New addition for getting cell id
  auto logger = spdlog::default_logger()->clone("richgeo");
  logger->set_level(spdlog::level::trace);

  std::string DETECTOR_PATH(getenv("DETECTOR_PATH"));
  std::string DETECTOR_CONFIG(getenv("DETECTOR_CONFIG"));
  if(DETECTOR_PATH.empty() || DETECTOR_CONFIG.empty()) {
    logger->error("cannot find default compact file, since env vars DETECTOR_PATH and DETECTOR_CONFIG are not set");
    return 1;
  }
  auto compactFile = DETECTOR_PATH + "/" + DETECTOR_CONFIG + ".xml";
  dd4hep::Detector & det = dd4hep::Detector::getInstance();
  det.fromXML(compactFile);
  
  const std::string tree_name = "events";
  auto reader = podio::ROOTFrameReader();
  reader.openFile(root_file_name);
//   ofstream myfile;
  TCanvas* canv = new TCanvas("canv","canv",800,600);
 
  TH1F* sector_hist = new TH1F("sector_hist","sector_hist", 6, 0, 6);
  TH1F* thetap_hist = new TH1F("thetap_hist","thetap_hist", 100, -180, 180);
  //angle 
  TH1F* thetai_cc_hist_0 = new TH1F
  ("thetai_cc_hist_0","MC_sec_0 ; Impinging angle on quartz surface(#theta_{m}^{#circ}); entries ", 100, 0, 100);
  
   TH1F* thetai_cc_hist_1 = new TH1F
  ("thetai_cc_hist_1","MC_sec_1 ; Impinging angle on quartz surface(#theta_{m}^{#circ}); entries ", 100, 0, 100);
  
   TH1F* thetai_cc_hist_2 = new TH1F
  ("thetai_cc_hist_2","MC_sec_2; Impinging angle on quartz surface(#theta_{m}^{#circ}); entries ", 100, 0, 100);
  
   TH1F* thetai_cc_hist_3 = new TH1F
  ("thetai_cc_hist_3","MC_sec_3 ; Impinging angle on quartz surface(#theta_{m}^{#circ}); entries ", 100, 0, 100);
  
   TH1F* thetai_cc_hist_4 = new TH1F
  ("thetai_cc_hist_4","MC_sec_4 ; Impinging angle on quartz surface(#theta_{m}^{#circ}); entries ", 100, 0, 100);
  
   TH1F* thetai_cc_hist_5 = new TH1F
  ("thetai_cc_hist_5","MC_sec_5 ; Impinging angle on quartz surface(#theta_{m}^{#circ}); entries ", 100, 0, 100);
  
  //angle
  
  TH1F* thetai_nb_hist = new TH1F("thetai_nb_hist","MC_thetai_nb_hist; angle(Deg.) ; entries", 100, -90, 180);
  
//   TH1F* thetap_hist = new TH1F("thetai_p_hist","thetai_p_hist", 100, -180, 180);
//
  TH2F* thetai_cc_nb_hist = new TH2F("thetai_ccnb_hist","thetai_cc&nb_hist ; thetaicc ; thetainb" , 100, -90, 90, 100, -90, 90);
  
  //TProfile2D *hist_position_pz = new TProfile2D("hist_position_pz", "Hit Positions with theta_z (nagative pz);X position (mm);Y position (mm);theta_z (degrees)", 
                                                         // 1000, -700, 500, 1000, 1000, 2000);
   
                                                           
                                                        
   
   TH2F* hist_position_pz_0 = new TH2F("hist_position_pz_0", "Sec_0;X position (mm);Y position (mm)", 
                                                         1100, 800, 1900, 1500, 0, 1500); //sec_0
                                                         
                                                         
   TH2F* hist_position_pz_1 = new TH2F("hist_position_pz_1", "Sec_1;X position (mm);Y position (mm)", 
                                                          1400, -700, 700, 1200, 800, 2000); //sec1
                                                                                                                
   
   
   
   
   TH2F* hist_position_pz_2 = new TH2F("hist_position_pz_2", "Sec_2;X position (mm);Y position (mm)", 
                                                          1100, -1800, -700, 1500, 0, 1500); //sec_2
                                                          
                                                          
                                                          
   TH2F* hist_position_pz_3 = new TH2F("hist_position_pz_3", "Sec_3;X position (mm);Y position (mm)", 
                                                          1100, -1800, -700, 1500, 0, -1500); //sec_3
   
   
   
   TH2F* hist_position_pz_4= new TH2F("hist_position_pz_4", "Sec_4;X position (mm);Y position (mm)", 
                                                          1400, -700, 700, 1200, -800, -2000); //sec_4
   
   
   
   TH2F* hist_position_pz_5 = new TH2F("hist_position_pz_5", "Sec_5;X position (mm);Y position (mm))", 
                                                          1100, 800, 1900, 1500, 0, -1500); //sec_5
   
                                                          
                                                          
   
   TH1F *hist_energy_pz = new TH1F("hist_energy_pz", "MC_photon(positive pz);wavelength(nm);Entries", 10000, 0, 10000); // energy spectrum
                                                           
   TH1F *hist_energy_pz1 = new TH1F("hist_energy_pz1", "MC_photon(negative pz);wavelength(nm);Entries", 10000, 0, 10000); // energy spectrum
                                                                                                                  
                                                          
                                                          
     int j_brwt_0 = 0;  
    int j_rem_0 =0;
    int j_total_0 = 0;
    
     int j_brwt_1 = 0;  
    int j_rem_1 =0;
    int j_total_1 = 0;
    
     int j_brwt_2 = 0;  
    int j_rem_2 =0;
    int j_total_2 = 0;
                       
     int j_brwt_3 = 0;  
    int j_rem_3 =0;
    int j_total_3 = 0; 
    
     int j_brwt_4 = 0;  
    int j_rem_4 =0;
    int j_total_4 = 0; 
    
       int j_brwt_5 = 0;  
    int j_rem_5 =0;
    int j_total_5 = 0;                                                   
                                                          
   double pi = 4*atan(1); 
   double brwt = (180/pi)*atan(1.472/1.0003); // brester angle deg.
   
    
std::ofstream sectorStats("brewster_stats.txt");
std::ofstream Impinging_info("Impinging_angle.txt");
   
     
   
                                                        
  for(unsigned e=0; e<reader.getEntries(tree_name); e++) {
    logger->trace("EVENT {}", e);
    auto frame = podio::Frame(reader.readNextEntry(tree_name));
    const auto readoutCoder = det.readout(wr.readoutName).idSpec().decoder();
    const auto& hits  = frame.get<edm4hep::SimTrackerHitCollection>("DRICHHits");
   // int i=0;
    for(const auto & hit : hits){
    auto m_sec = readoutCoder->get(hit.getCellID(),"sector");
    auto theta_p = hit.getMomentum();
  
    TVector3 s0norm(-0.2523,-0.2231,0.9388); //PDU_id 105
    TVector3 s1norm(0.0658,-0.3314,0.94); // or 
    //TVector3 s1norm(0.0584,-0.3537,0.9336); //pdu(105,104 and 122,123) // centre of sec_1
    TVector3 s2norm(0.3181,-0.1083,0.9416);
    TVector3 s3norm(0.2523,0.2231,0.9388);
    TVector3 s4norm(-0.0658,0.3314,0.94);
    TVector3 s5norm(-0.3181,0.1083,0.9416);
    
   TVector3 norm_quartz_s0(-247.68327,-143,748);
   //TVector3 norm_quartz_s1(0,-286,748);  //normalized vector : (0,0.3652,0.9309)
   TVector3 norm_quartz_s1(0,0.3652,0.9309);
   TVector3 norm_quartz_s2(247.68327,-143,748);
   TVector3 norm_quartz_s3(247.68327,143,748);
   TVector3 norm_quartz_s4(0,286,748);
   TVector3 norm_quartz_s5(-247.68327,143,748);
   //
    
   
    if(m_sec == 0){

    auto y = hit.getMomentum().y; 
    auto z = hit.getMomentum().z;
    auto x = hit.getMomentum().x;
      
    if (z<=0){
    TVector3 mom(hit.getMomentum().x,hit.getMomentum().y,hit.getMomentum().z);
    hist_position_pz_0->Fill(hit.getPosition().x,hit.getPosition().y);
    double theta_cc_0=180/pi*(s0norm.Angle(-mom)); //sec_0 
    if (theta_cc_0 <= 90) thetai_cc_hist_0->Fill(theta_cc_0); //sec_0

    double P = sqrt(x * x + y * y + z * z); //momentum 
    double W =  1242 / (P*1000000000); //wavelenght for c = 1, E=PC // nm
    j_total_0 ++;
    if ( theta_cc_0 <= brwt ){
    j_brwt_0 ++;  
    }
    else{
    j_rem_0 ++;
    }
    
    
    }
    }
    
    if (m_sec == 1){
   
    auto z = hit.getMomentum().z;
    auto x = hit.getMomentum().x;
    auto y = hit.getMomentum().y;
      
    if (z<=0){
    TVector3 mom(hit.getMomentum().x,hit.getMomentum().y,hit.getMomentum().z);
    hist_position_pz_1->Fill(hit.getPosition().x,hit.getPosition().y);
    double theta_cc_1=180/pi*(s1norm.Angle(-mom)); //sec_1
    if (theta_cc_1 <= 90) thetai_cc_hist_1->Fill(theta_cc_1); //sec_1
    if (Impinging_info.is_open()) {
    if (theta_cc_1 <= 90) Impinging_info << theta_cc_1 << endl;
}
    
    double P = sqrt(x * x + y * y + z * z); //momentum 
    double W =  1242 / (P*1000000000); //wavelenght for c = 1, E=PC // nm
    j_total_1 ++;
    if ( theta_cc_1 <= brwt ){
    j_brwt_1 ++;  
    }
    else{
    j_rem_1 ++;
    }
    }   
    }
    
      if (m_sec == 2){
   
    auto y = hit.getMomentum().y; 
    auto z = hit.getMomentum().z;
    auto x = hit.getMomentum().x;
      
      
    if (z<=0){
    TVector3 mom(hit.getMomentum().x,hit.getMomentum().y,hit.getMomentum().z);
    hist_position_pz_2->Fill(hit.getPosition().x,hit.getPosition().y);
    
    double theta_cc_2=180/pi*(s2norm.Angle(-mom)); //sec_2
    if (theta_cc_2 <= 90) thetai_cc_hist_2->Fill(theta_cc_2); //sec_2
    
    j_total_2 ++;
    if ( theta_cc_2 <= brwt ){
    j_brwt_2 ++;  
    }
    else{
    j_rem_2 ++;
    }
       
         }   
     }
    
      if (m_sec == 3){
   
    
    auto y = hit.getMomentum().y; 
    auto z = hit.getMomentum().z;
    auto x = hit.getMomentum().x;
      
    if (z<=0){
    TVector3 mom(hit.getMomentum().x,hit.getMomentum().y,hit.getMomentum().z);
    hist_position_pz_3->Fill(hit.getPosition().x,hit.getPosition().y);
        
    double theta_cc_3=180/pi*(s3norm.Angle(-mom)); //sec_3
    if (theta_cc_3 <= 90) thetai_cc_hist_3->Fill(theta_cc_3); //sec_3
    
      j_total_3 ++;
    if ( theta_cc_3 <= brwt ){
    j_brwt_3 ++;  
    }
    else{
    j_rem_3 ++;
    }
  
    
    }   
    }
    
      if (m_sec == 4){
  
    auto y = hit.getMomentum().y; 
    auto z = hit.getMomentum().z;
    auto x = hit.getMomentum().x;
      
    if (z<=0){
    TVector3 mom(hit.getMomentum().x,hit.getMomentum().y,hit.getMomentum().z);
    hist_position_pz_4->Fill(hit.getPosition().x,hit.getPosition().y);
    
    double theta_cc_4=180/pi*(s4norm.Angle(-mom)); //sec_4
    if (theta_cc_4 <= 90) thetai_cc_hist_4->Fill(theta_cc_4); //sec_4
    
    j_total_4 ++;
    if ( theta_cc_4 <= brwt ){
    j_brwt_4 ++;  
    }
    else{
    j_rem_4 ++;
    }
    
    }   
    }
    
      if (m_sec == 5){
    auto y = hit.getMomentum().y; 
    auto z = hit.getMomentum().z;
    auto x = hit.getMomentum().x;
    
    if (z<=0){
    TVector3 mom(hit.getMomentum().x,hit.getMomentum().y,hit.getMomentum().z);
    hist_position_pz_5->Fill(hit.getPosition().x,hit.getPosition().y);
    
    double theta_cc_5=180/pi*(s5norm.Angle(-mom)); //sec_5
    if (theta_cc_5 <= 90) thetai_cc_hist_5->Fill(theta_cc_5); //sec_5
    
    j_total_5 ++; //total MC photon count
    if ( theta_cc_5 <= brwt ){
    j_brwt_5 ++;   //MC photon count with cutt (<brewster angle)
    }
    else{
    j_rem_5 ++; // remaning MC photon count
    }
    
    }   
    }
    
    }
   
    
    }
    
    //Ploting Impinging angle
    TCanvas* Impinging = new TCanvas("Impinging","MC_Impinging_angle",800,600);
    TCanvas* HitMap = new TCanvas("HitMap" , " Hit_Map ",1000,800);

Impinging->Divide(3, 2);

// Array of histograms
TH1F* hists[6] = {
    thetai_cc_hist_0, thetai_cc_hist_1, thetai_cc_hist_2,
    thetai_cc_hist_3, thetai_cc_hist_4, thetai_cc_hist_5
};

// Loop over each pad and draw
for (int i = 0; i < 6; ++i) {
    Impinging->cd(i + 1);

    // Style settings
    gPad->SetTickx(1);
    gPad->SetTicky(1);
    gPad->SetLogy(1);
    gPad->SetGrid(1, 1);

    // Draw histogram
    hists[i]->SetStats(0);
    hists[i]->Draw();

    TLine* vline = new TLine(55.80, gPad->GetY1(), 55.80, gPad->GetY2());
    vline->SetLineColor(kRed);
    vline->SetLineStyle(2);  // dashed line
    vline->SetLineWidth(2);
    vline->Draw("same");
}

    
TFile* outFile = new TFile("Impinging_hist.root", "RECREATE");

// Write each histogram to the file
thetai_cc_hist_0->Write("thetai_cc_hist_0");
thetai_cc_hist_1->Write("thetai_cc_hist_1");
thetai_cc_hist_2->Write("thetai_cc_hist_2");
thetai_cc_hist_3->Write("thetai_cc_hist_3");
thetai_cc_hist_4->Write("thetai_cc_hist_4");
thetai_cc_hist_5->Write("thetai_cc_hist_5");

// Close the file to finalize writing
outFile->Close();
    
    
    
    
    HitMap->Divide(3,2);
    
    for (int i = 1; i <= 6; i++) {
    HitMap->cd(i);
    //gPad->SetRightMargin(0.18);  // more space for color bar
    gPad->SetLeftMargin(0.12);
    //gPad->SetBottomMargin(0.12);
    //gPad->SetTopMargin(0.08);
    gPad->SetTickx(1);
    gPad->SetTicky(1);
    gStyle->SetCanvasDefW(2400);
    gStyle->SetCanvasDefH(1800);
}
    
    HitMap->cd(3);
    hist_position_pz_0->Draw("COLZ");
    hist_position_pz_0->SetStats(0);
    
    
    HitMap->cd(2);
    hist_position_pz_1->Draw("COLZ");
    hist_position_pz_1->SetStats(0);
    
    HitMap->cd(1);
    hist_position_pz_2->Draw("COLZ");
    hist_position_pz_2->SetStats(0);
    
    HitMap->cd(4);
    hist_position_pz_3->Draw("COLZ");
    hist_position_pz_3->SetStats(0);
    
    HitMap->cd(5);
    hist_position_pz_4->Draw("COLZ");
    hist_position_pz_4->SetStats(0);
    
    HitMap->cd(6);
    hist_position_pz_5->Draw("COLZ");
    hist_position_pz_5->SetStats(0);
    
    

    Impinging->Print("Impinging_angle.root");
    Impinging->Print("Impinging_angle.png");
    HitMap->Print("Hit_Map.root");
    HitMap->Print("Hit_Map.png");
     
    cout << "Impinging_angle.root file is saved " << endl;
    cout << "Hit_Map.root file is saved " << endl;
    cout << "Impinging_angle.png file is saved " << endl;
    cout << "Hit_Map.png file is saved " << endl;
    cout << "Impinging_hist.root file is saved " << endl;
    
      
  
 

if(sectorStats.is_open()){
    sectorStats << fixed << setprecision(2); // Only upto two desimal places

    sectorStats << "Brewster angle value (degrees): " << brwt << endl;
    sectorStats << "Sector-wise MC photon count" << endl;
    sectorStats << "-----------------------------------------------------------------" << endl;
    sectorStats << setw(6) << "Sector" << "  " <<setw(16) << "Total count" << setw(16) << "below cut" << setw(16) <<          "above cut" << setw(16) << "% below" << setw(10) << "% above" << endl;
    sectorStats << "-----------------------------------------------------------------" << endl;

    sectorStats << setw(3) << 0
                << setw(16) << j_total_0
                << setw(16) << j_brwt_0
                << setw(16) << j_rem_0
                << setw(10) << (100.0 * j_brwt_0 / j_total_0 )
                << setw(10) << (100.0 * j_rem_0 / j_total_0  ) << endl;

    sectorStats << setw(3) << 1
                << setw(10) << j_total_1
                << setw(12) << j_brwt_1
                << setw(12) << j_rem_1
                << setw(10) << (100.0 * j_brwt_1 / j_total_1 )
                << setw(10) << (100.0 * j_rem_1 / j_total_1 ) << endl;

    sectorStats << setw(3) << 2
                << setw(10) << j_total_2
                << setw(12) << j_brwt_2
                << setw(12) << j_rem_2
                << setw(10) << ( 100.0 * j_brwt_2 / j_total_2)
                << setw(10) << ( 100.0 * j_rem_2 / j_total_2) << endl;

    sectorStats << setw(3) << 3
                << setw(10) << j_total_3
                << setw(12) << j_brwt_3
                << setw(12) << j_rem_3
                << setw(10) << ( 100.0 * j_brwt_3 / j_total_3 )
                << setw(10) << ( 100.0 * j_rem_3 / j_total_3 ) << endl;

    sectorStats << setw(3) << 4
                << setw(10) << j_total_4
                << setw(12) << j_brwt_4
                << setw(12) << j_rem_4
                << setw(10) << (100.0 * j_brwt_4 / j_total_4 )
                << setw(10) << (100.0 * j_rem_4 / j_total_4 ) << endl;

    sectorStats << setw(3) << 5
                << setw(10) << j_total_5
                << setw(12) << j_brwt_5
                << setw(12) << j_rem_5
                << setw(10) << (100.0 * j_brwt_5 / j_total_5 )
                << setw(10) << ( 100.0 * j_rem_5 / j_total_5 ) << endl;

    sectorStats.close();
    cout << "Sector-wise Brewster stats saved to brewster_stats.txt"<<endl;
}

    
    
    
    //PLoting impinging angle
    
    
 
    
 
    /* // Deepak sir approach of calculating impinging angle w.r.t QW normal
   //double thetai =0;
   TVector3 norm_quartz_s0(-247.68327,-143,748);
   //TVector3 norm_quartz_s1(0,-286,748);
   TVector3 norm_quartz_s1(0,-0.3652,0.9309);
   TVector3 norm_quartz_s2(247.68327,-143,748);
   TVector3 norm_quartz_s3(247.68327,143,748);
   TVector3 norm_quartz_s4(0,286,748);
   TVector3 norm_quartz_s5(-247.68327,143,748);
  
  
    double thetai = 180/pi*(norm_quartz_s1.Angle(-mom)); //degree
    thetai_nb_hist->Fill(thetai);
    thetap_hist->Fill(180/pi*(zaxis.Angle(-mom)));
       
    thetai_cc_nb_hist->Fill(180/pi*(current_norm.Angle(-mom)),thetai);
    hist_position_pz1->Fill(hit.getPosition().x,hit.getPosition().y,z);
    */
     /*
    double P = sqrt(x * x + y * y + z * z); //momentum 
    double W =  1242 / (P*1000000000); //wavelenght for c = 1, E=PC // nm
    
    
    hist_energy_pz1->Fill(W);
    
    double h = 1242; // plank constant
    double K_W = (2*pi)/(W*1e-9);  // total wave-vector // (1/m)
    double Kz = K_W*cos(theta_cc*pi/180.0); //wave-vector in z direction
    double Ky = K_W*sin(theta_cc*pi/180.0); // kx = 0, since normal is in y-z plane (approximation)
    double Kx = 0.0;
    
    //TVector3 K(Kx, Ky, Kz);
    //TVector3 P_1(x, y, z); // momentum vector
    double magE = sqrt( pow(Ky*z - Kz*y, 2) + pow(Kz*x - Kx*z, 2) + pow(Kx*y - Ky*x, 2) );
    double Ex =  (Ky*z - Kz*y)/magE;
    double Ey = (Kz*x - Kx*z)/magE;
    double Ez = (Kx*y - Ky*x)/magE; // dimensions are okay. 
    

    i++;
    //outfile << i <<" "<< Ex <<" "<< Ey <<" "<< Ez << endl;
    //outfile_1 << x <<" "<< y <<" "<< z <<" "<< P <<" "<< W <<" "<< theta_cc << endl;
    
    
    j_total++;
   
    if (theta_cc <=  brwt_deg)
    {
      j_brwt++;
      }
      else {
      j_rem++;
    }
 */ 
    
    
    
    // cout << e << "\t" << i << "\t" << hit.getPosition() << "\t" << m_sec << "\t" << hit.getMomentum() <<"\t" <<57.32*acos(-theta_p.z/sqrt(pow(theta_p.x,2)+pow(theta_p.y,2)+pow(theta_p.z,2)))<<endl;
    //i++;
    //}
    /*
    if (z>0){
     double P = sqrt(x * x + y * y + z * z);
     double W =  1242 / (P*1000000000);
     hist_position_pz_1->Fill(hit.getPosition().x,hit.getPosition().y,z);
     hist_energy_pz->Fill(W); 
     }
    
    sector_hist->Fill(m_sec);

 // }
  s*/
  
  
  
  
  
  
  
  
  
  /*
  outfile.close();
  outfile_1.close();
  
 cout << "----------------------------------"<<endl;
 cout << "brewster angle value(deg.):" << brwt_deg <<endl;
 cout << " MC photon count less than brewster angle " << j_brwt << " FIX_ME:" << " Stray photons are here "<<endl;
 cout << " MC photon count gretter than brewster angle " <<  j_rem << " FIX_ME:" << " Stray photons are here "<< endl;
 cout << " Total MC photon count" <<" "<<j_brwt+j_rem <<endl;
 cout << "MC Fraction below Brewster:" << (100.0 * j_brwt / (j_brwt+j_rem)) << " %" << endl;
 cout << "MC Fraction above Brewster:" << (100.0 * j_rem / (j_brwt+j_rem)) << " %" << endl;
 cout << "----------------------------------"<<endl;
 
   if (statsFile.is_open()) {
    statsFile << "----------------------------------" << endl;
    statsFile << " Brewster angle value(deg.):" << brwt_deg << endl;
    statsFile << " MC photon count less than Brewster angle: " << j_brwt << " FIX_ME:" << " Stray photons are here "<<endl;
    statsFile << " MC photon count greater than Brewster angle: " << j_rem << " FIX_ME:" << " Stray photons are here "<<endl;
    statsFile << " Total MC photon count: " <<" "<<j_brwt + j_rem << endl;
    statsFile << " MC Fraction below Brewster: " 
              << (100.0 * j_brwt / (j_brwt + j_rem)) << " %" << endl;
    statsFile << " MC Fraction above Brewster: " 
              << (100.0 * j_rem / (j_brwt + j_rem)) << " %" << endl;
    statsFile << "----------------------------------" << endl;
    statsFile.close();
    cout << "Brewster stats saved to brewster_stats.txt" << endl;
} else {
    cout << "Error: Could not open brewster_stats.txt for writing!" << endl;
} 
*/
    return -1;
}


