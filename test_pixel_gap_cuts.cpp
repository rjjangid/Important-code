// test if the pixel gap cuts are working

#include <spdlog/spdlog.h>

#include <TApplication.h>
#include <TH2D.h>
#include <TH3D.h>
#include <TGraph2D.h>
#include <TCanvas.h>
#include <TStyle.h>
#include <TFile.h>
#include <podio/ROOTFrameReader.h>
#include <podio/Frame.h>
#include "DDRec/CellIDPositionConverter.h"

#include <edm4eic/MCRecoTrackerHitAssociationCollection.h>

#include <ReadoutGeo.h>
#include <IrtGeoDRICH.h>
#include "WhichRICH.h"

int main(int argc, char** argv) {
  WhichRICH wr("d");
  // args
  if(argc<=1) {
    fmt::print("USAGE: {} [n/i] [file(default=out/rec.edm4hep.root)]\n", argv[0]);
    fmt::print(" [n/i]: n=non-interactive, i=interactive\n");
    return 2;
  }
  std::string interactiveOpt = std::string(argv[1]);
  std::string root_file_name = argc>2 ? std::string(argv[2]) : "out/reco_sec_1_1p7_50.root";

  // set interactive mode
  bool interactiveOn = interactiveOpt=="i";
  TApplication *app;
  if(interactiveOn)
    app = new TApplication("app", &argc, argv);

  // logger
  auto logger = spdlog::default_logger()->clone("richgeo");
  logger->set_level(spdlog::level::trace);

  // geometry from compact file
  std::string DETECTOR_PATH(getenv("DETECTOR_PATH"));
  std::string DETECTOR_CONFIG(getenv("DETECTOR_CONFIG"));
  if(DETECTOR_PATH.empty() || DETECTOR_CONFIG.empty()) {
    logger->error("cannot find default compact file, since env vars DETECTOR_PATH and DETECTOR_CONFIG are not set");
    return 1;
  }
  auto compactFile = DETECTOR_PATH + "/" + DETECTOR_CONFIG + ".xml";
  dd4hep::Detector & det = dd4hep::Detector::getInstance();
  det.fromXML(compactFile);
  dd4hep::rec::CellIDPositionConverter cellid_converter(det);

  // ReadoutGeo
  richgeo::ReadoutGeo geo("DRICH", &det, &cellid_converter, logger);
  richgeo::IrtGeoDRICH drichGeo(&det, &cellid_converter, logger);
  // open input file
  auto reader = podio::ROOTFrameReader();
  reader.openFile(root_file_name);
  const std::string tree_name = "events";

  // local hits histogram
  auto h = new TH1D("h","Photon Incidence Angle (quartz); angle[deg]",180,0,90);
  auto h1 = new TH2D("h1","Photon Incidence Angle (quartz) Vs Sectors; sector;angle[deg]",6,0,6,180,0,90);
  auto h2 = new TH2D("h2","PDU vs Incidence;pdu; angle[deg]",210,0,210,180,0.,90.);
  auto h0 = new TH2D("h0","PDU vs PDUIncidence; pdu; angle between pdu and quartz normal (deg)",210,0,210,360,-180.,180.);

  auto hp = new TH1D("hp","Photon Incidence Angle (PDU)",180,0,90);
  auto h1p = new TH2D("h1p","Photon Incidence Angle (PDU) Vs Sectors",6,0,6,180,0,90);
  auto h2p = new TH2D("h2p","PDU vs PDU Incidence",210,0,210,180,0.,90.);

  auto hcorr = new TH2D("hcorr","Angle Quartz Vs Angle PDU; angle (quartz) [deg]; angle (pdu) [degree]",180,0,90,180,0,90);
  //new TH2D("h","local MC SiPM hits",10000,-15,15,10000,-15,15);
  TGraph2D * gr = new TGraph2D();
  gr->SetName("Quartz");
  gr->SetTitle("Quartz");
  TGraph2D * gr2 = new TGraph2D();
  gr2->SetName("PDU");
  gr2->SetTitle("PDU");
  TVector3 normZ[6], phVec;   	
  // event loop to get normals
  for(unsigned e=0; e<reader.getEntries(tree_name); e++) {
 	logger->trace("EVENT {}", e);
    	auto frame = podio::Frame(reader.readNextEntry(tree_name));
    	const auto& hit_assocs  = frame.get<edm4eic::MCRecoTrackerHitAssociationCollection>("DRICHRawHitsAssociations");
    	if(!hit_assocs.isValid())
      	throw std::runtime_error("cannot find hit associations");
   
    	const auto readoutCoder = det.readout(wr.readoutName).idSpec().decoder();
    	int secID = -1;
    	for(const auto & hit_assoc : hit_assocs){
	  auto cellID = hit_assoc.getSimHit().getCellID();
	  auto m_pdu = readoutCoder->get(cellID,"pdu");
	  auto m_sec = readoutCoder->get(cellID,"sector");
	  auto m_sys = readoutCoder->get(cellID,"system");
	  auto m_sipm= readoutCoder->get(cellID,"sipm");
	  auto m_x   = readoutCoder->get(cellID,"x");
	  auto m_y   = readoutCoder->get(cellID,"y");
	  if(m_pdu!=105) continue; //pdu_normal
	  std::cout<<cellID<<" "<<m_sys<<" "<<m_sec<<" "<<m_sipm<<" "<<m_pdu<<" "<<m_x<<" "<<m_y<<std::endl;  
	  if(m_sec!=secID){ 
	    normZ[m_sec]  = drichGeo.GetSensorSurfaceNorm(cellID);
	// std::cout << "PDU 105, Sector: " << m_sec 
          //    << ", Normal: (" << normZ[m_sec].X() << ", "
            //  << normZ[m_sec].Y() << ", "
             // << normZ[m_sec].Z() << ")"
              //<< std::endl;
	    secID = m_sec;
	  }
	  //if(normZ[m_pdu].Mag()!=0)std:: cout<< "    NORMAL ________"<< normZ[m_sec].Mag()<<" "<<m_pdu<<" "<<m_sec<<" "<<std::endl;
	}    
	//std::cout<<normZ[0].Mag()<<" "<<normZ[1].Mag()<<" "<<normZ[2].Mag()<<" "<<normZ[3].Mag()<<std::endl;
  }
  auto reader2 = podio::ROOTFrameReader();
  reader2.openFile(root_file_name);
  const std::string tree_name2 = "events";
  //event loop
  int counter =0;
  for(unsigned e=0; e<reader2.getEntries(tree_name2); e++) {
    logger->trace("EVENT {}", e);
    auto frame = podio::Frame(reader2.readNextEntry(tree_name));
    const auto& hit_assocs  = frame.get<edm4eic::MCRecoTrackerHitAssociationCollection>("DRICHRawHitsAssociations");
    if(!hit_assocs.isValid())
      throw std::runtime_error("cannot find hit associations");
   
    const auto readoutCoder = det.readout(wr.readoutName).idSpec().decoder();
    for(const auto& hit_assoc : hit_assocs) {
      //for(const auto& sim_hit : hit_assoc.getSimHits()) {
      auto cellID = hit_assoc.getSimHit().getCellID();
      auto pos    = hit_assoc.getSimHit().getPosition();
      auto mom    = hit_assoc.getSimHit().getMomentum();
      auto m_sec = readoutCoder->get(cellID,"sector");
      auto m_pdu = readoutCoder->get(cellID,"pdu");

      auto pdu_normZ  = drichGeo.GetSensorSurfaceNorm(cellID);

      phVec.SetX( mom.x); phVec.SetY( mom.y); phVec.SetZ(mom.z);
      //if(normZ[m_sec].Mag() == 0) continue;
      //std::cout<<std::hex<<cellID<<"(hex) "<<std::endl;
      //std::cout<<"------------------------------------> NORM: "<<m_sec<<" "<<normZ[m_sec].Mag()<<std::endl;
      double cosAng= normZ[m_sec].Dot(phVec.Unit());
      double angle = M_PI- acos(cosAng);

      double cosAngPhPDU= pdu_normZ.Dot(phVec.Unit());
      double anglePhPDU = M_PI- acos(cosAngPhPDU);
      
      double cosAngPDU = normZ[m_sec].Dot(pdu_normZ);
      double anglePDU = acos(cosAngPDU);
      
      h0->Fill(m_pdu,anglePDU*(180/M_PI));
      h->Fill(angle*(180/M_PI));  
      h1->Fill(m_sec,angle*(180/M_PI));
      h2->Fill(m_pdu,angle*(180/M_PI));

      hp->Fill(anglePhPDU*(180/M_PI));  
      h1p->Fill(m_sec,anglePhPDU*(180/M_PI));
      h2p->Fill(m_pdu,anglePhPDU*(180/M_PI));
      
      gr->SetPoint(counter,pos.x,pos.y,angle*(180/M_PI));
      gr2->SetPoint(counter,pos.x,pos.y,anglePhPDU*(180/M_PI));
      counter++;

      hcorr->Fill(angle*(180/M_PI),anglePhPDU*(180/M_PI));
      dd4hep::Position pos_global(pos.x*dd4hep::mm, pos.y*dd4hep::mm, pos.z*dd4hep::mm);
        auto pos_local = geo.GetSensorLocalPosition(cellID, pos_global);
        h->Fill(pos_local.y()/dd4hep::mm, pos_local.x()/dd4hep::mm);
        //if(m_pdu == 109) 
        if(logger->level() <= spdlog::level::trace) {
          logger->trace("pixel hit on cellID={:#018x}",cellID);
          auto print_pos = [&] (std::string name, dd4hep::Position p) {
            logger->trace("  {:>30} x={:.2f} y={:.2f} z={:.2f} [mm]: ", name, p.x()/dd4hep::mm,  p.y()/dd4hep::mm,  p.z()/dd4hep::mm);
          };
          print_pos("pos_local",  pos_local);
          print_pos("pos_global", pos_global);
          // auto dim = m_cellid_converter->cellDimensions(cellID);
          // for (std::size_t j = 0; j < std::size(dim); ++j)
          //   logger->trace("   - dimension {:<5} size: {:.2}",  j, dim[j]);
        }
      }
    //}
  }

  gStyle->SetOptStat(0);
  auto c = new TCanvas();
  auto outfile = new TFile ("out/IncidenceAngle.root","RECREATE");
  gPad->SetLogy();
  //gPad->SetColZ();
  h->Write();
  h1->SetOption("colz");
  h1->Write();
  h2->SetOption("colz");
  h2->Write();
  h0->SetOption("colz");
  h0->Write();
  //gr->SetOption("PCOLZ");
  gr->Write();
  hp->Write();
  h1p->SetOption("colz");
  h1p->Write();
  h2p->SetOption("colz");
  h2p->Write();
  //gr2->SetOption("PCOLZ");
  gr2->Write();
  hcorr->SetOption("colz");
  hcorr->Write();
  outfile->Write();
  outfile->Close();
  fmt::print("NUMBER OF DIGITIZED PHOTONS: {}\n", h->GetEntries());
  if(interactiveOn) {
    fmt::print("\n\npress ^C to exit.\n\n");
    app->Run();
  } else {
    c->SaveAs("out/pixel_gaps.png");
  }
}
