// Copyright 2023, Christopher Dilks
// Subject to the terms in the LICENSE file found in the top-level directory.

#include "CherenkovPIDAnalysis.h"
#include <TFile.h>  

namespace benchmarks {

  // AlgorithmInit
  //---------------------------------------------------------------------------
  void CherenkovPIDAnalysis::AlgorithmInit(
      std::string                      rad_name,
      std::shared_ptr<spdlog::logger>& logger
      )
  {
    m_rad_name = rad_name;
    m_log      = logger;

    // set radiator title
    m_rad_title = TString(m_rad_name);
    if(m_rad_name=="Merged") m_rad_title += " Aerogel+Gas";

    // truncate `m_rad_name` (for object names)
    m_rad_name_trun = TString(m_rad_name);
    m_rad_name_trun(TRegexp(" .*")) = "";

    // distributions
    m_npe_dist = new TH1D(
        "npe_dist_"+m_rad_name_trun,
        "Overall NPE for "+m_rad_title+";NPE",
        Tools::npe_max, 0, Tools::npe_max
        );
    m_theta_dist = new TH1D(
        "theta_dist_"+m_rad_name_trun,
        "Estimated Cherenkov Angle for "+m_rad_title+";#theta [mrad]",
        Tools::theta_bins, 0, Tools::theta_max
        );
    m_thetaResid_dist = new TH1D(
        "thetaResid_dist_"+m_rad_name_trun,
        "Estimated Cherenkov Angle Residual for "+m_rad_title+";#Delta#theta [mrad]",
        Tools::theta_bins, -Tools::thetaResid_max, Tools::thetaResid_max
        );
    m_photonTheta_vs_photonPhi = new TH2D(
        "photonTheta_vs_photonPhi_"+m_rad_name_trun,
        "Estimated Photon #theta vs #phi for "+m_rad_title+";#phi [rad];#theta [mrad]",
        Tools::phi_bins, -TMath::Pi(), TMath::Pi(),
        Tools::theta_bins, 0, Tools::theta_max
        );

     m_particleEta_vs_particlePhi_1 = new TH2D(
    "particleEta_vs_particlesPhi_cut_1"+m_rad_name_trun,
    "Photon #eta vs #phi for "+m_rad_title+" (NPE < 5);#phi [rad];#eta",
    Tools::phi_bins, -TMath::Pi(), TMath::Pi(),
    Tools::eta_bins, Tools::eta_min, Tools::eta_max
       );
       
     m_particleEta_vs_particlePhi_2 = new TH2D(
    "particleEta_vs_particlesPhi_cut_2"+m_rad_name_trun,
    "Photon #eta vs #phi for "+m_rad_title+" (NPE < 7);#phi [rad];#eta",
    Tools::phi_bins, -TMath::Pi(), TMath::Pi(),
    Tools::eta_bins, Tools::eta_min, Tools::eta_max
       );
       
    m_particleEta_vs_particlePhi_3 = new TH2D(
    "particleEta_vs_particlesPhi_cut_3"+m_rad_name_trun,
    "Photon #eta vs #phi for "+m_rad_title+" (NPE < 9);#phi [rad];#eta",
    Tools::phi_bins, -TMath::Pi(), TMath::Pi(),
    Tools::eta_bins, Tools::eta_min, Tools::eta_max
       );
       
    m_particleEta_vs_particlePhi_4 = new TH2D(
    "particleEta_vs_particlesPhi_cut_4"+m_rad_name_trun,
    "Photon #eta vs #phi for "+m_rad_title+" (NPE < 10);#phi [rad];#eta",
    Tools::phi_bins, -TMath::Pi(), TMath::Pi(),
    Tools::eta_bins, Tools::eta_min, Tools::eta_max
       );
       
    m_particleEta_vs_particlePhi_5 = new TH2D(
    "particleEta_vs_particlesPhi_cut_5"+m_rad_name_trun,
    "Photon #eta vs #phi for "+m_rad_title+" (NPE < 12);#phi [rad];#eta",
    Tools::phi_bins, -TMath::Pi(), TMath::Pi(),
    Tools::eta_bins, Tools::eta_min, Tools::eta_max
       );            
    
    m_particleEta_vs_particlePhi_6 = new TH2D(
    "particleEta_vs_particlesPhi_cut_6"+m_rad_name_trun,
    "Photon #eta vs #phi for "+m_rad_title+" (NPE < 13);#phi [rad];#eta",
    Tools::phi_bins, -TMath::Pi(), TMath::Pi(),
    Tools::eta_bins, Tools::eta_min, Tools::eta_max
       );
       
    m_particleEta_vs_particlePhi_7 = new TH2D(
    "particleEta_vs_particlesPhi_cut_7"+m_rad_name_trun,
    "Photon #eta vs #phi for "+m_rad_title+" (NPE < 14);#phi [rad];#eta",
    Tools::phi_bins, -TMath::Pi(), TMath::Pi(),
    Tools::eta_bins, Tools::eta_min, Tools::eta_max
       );      
       
     m_particleEta_vs_particlePhi_Nocut = new TH2D(
    "particleEta_vs_particlesPhi_cut_Nocut"+m_rad_name_trun,
    "Particle #eta vs #phi for "+m_rad_title+";#phi [rad];#eta",
    Tools::phi_bins, -TMath::Pi(), TMath::Pi(),
    Tools::eta_bins, Tools::eta_min, Tools::eta_max
       );   
       

    // truth distributions
    m_mcWavelength_dist = new TH1D(
        "mcWavelength_"+m_rad_name_trun,
        "MC Photon Wavelength for "+m_rad_title+";#lambda [nm]",
        Tools::n_bins, 0, 1000
        );
    m_mcRindex_dist = new TH1D(
        "mcRindex_"+m_rad_name_trun,
        "MC Refractive Index for "+m_rad_title+";n",
        10*Tools::n_bins, 0.99, 1.03
        );

    // PID
    m_highestWeight_dist = new TH1D(
        "highestWeight_dist_"+m_rad_name_trun,
        "Highest PDG Weight for "+m_rad_title+";PDG",
        Tools::GetNumPDGs()+1, 0, Tools::GetNumPDGs()+1
        );

    // momentum scans
    m_npe_vs_p = new TH2D(
        "npe_vs_p_"+m_rad_name_trun,
        "Overall NPE vs. Particle Momentum for "+m_rad_title+";p [GeV];NPE",
        Tools::momentum_bins, 0, Tools::momentum_max,
        Tools::npe_max, 0, Tools::npe_max
        );
    m_theta_vs_p = new TH2D(
        "theta_vs_p_"+m_rad_name_trun,
        "Estimated Cherenkov Angle vs. Particle Momentum for "+m_rad_title+";p [GeV];#theta [mrad]",
        Tools::momentum_bins, 0, Tools::momentum_max,
        Tools::theta_bins, 0, Tools::theta_max
        );
    m_thetaResid_vs_p = new TH2D(
        "thetaResid_vs_p_"+m_rad_name_trun,
        "Estimated Cherenkov Angle Residual vs. Particle Momentum for "+m_rad_title+";p [GeV];#Delta#theta [mrad]",
        Tools::momentum_bins, 0, Tools::momentum_max,
        Tools::theta_bins, -Tools::thetaResid_max, Tools::thetaResid_max
        );
    m_highestWeight_vs_p = new TH2D(
        "highestWeight_vs_p_"+m_rad_name_trun,
        "Highest PDG Weight vs. Particle Momentum for "+m_rad_title+";p [GeV]",
        Tools::momentum_bins, 0, Tools::momentum_max,
        Tools::GetNumPDGs()+1, 0, Tools::GetNumPDGs()+1
        );

    // pseudorapidity scans
    m_npe_vs_eta = new TH2D(
        "npe_vs_eta_"+m_rad_name_trun,
        "Overall NPE vs. Pseudorapidity for "+m_rad_title+";#eta;NPE",
        Tools::eta_bins, Tools::eta_min, Tools::eta_max,
        Tools::npe_max, 0, Tools::npe_max
        );
    m_theta_vs_eta = new TH2D(
        "theta_vs_eta_"+m_rad_name_trun,
        "Estimated Cherenkov Angle vs. Pseudorapidity for "+m_rad_title+";#eta;#theta [mrad]",
        Tools::eta_bins, Tools::eta_min, Tools::eta_max,
        Tools::theta_bins, 0, Tools::theta_max
        );
    m_thetaResid_vs_eta = new TH2D(
        "thetaResid_vs_eta_"+m_rad_name_trun,
        "Estimated Cherenkov Angle Residual vs. Pseudorapidity for "+m_rad_title+";#eta;#Delta#theta [mrad]",
        Tools::eta_bins, Tools::eta_min, Tools::eta_max,
        Tools::theta_bins, -Tools::thetaResid_max, Tools::thetaResid_max
        );
    m_highestWeight_vs_eta = new TH2D(
        "highestWeight_vs_eta_"+m_rad_name_trun,
        "Highest PDG Weight vs. Pseudorapidity for "+m_rad_title+";#eta",
        Tools::eta_bins, Tools::eta_min, Tools::eta_max,
        Tools::GetNumPDGs()+1, 0, Tools::GetNumPDGs()+1
        );

    // format histograms
    auto format1D = [] (auto h) {
      h->SetLineColor(kAzure);
      h->SetFillColor(kAzure);
    };
    format1D(m_npe_dist);
    format1D(m_theta_dist);
    format1D(m_thetaResid_dist);
    format1D(m_mcWavelength_dist);
    format1D(m_mcRindex_dist);
    format1D(m_highestWeight_dist);
  }


  // AlgorithmProcess
  //---------------------------------------------------------------------------
  void CherenkovPIDAnalysis::AlgorithmProcess(
      const edm4hep::MCParticleCollection&          mc_parts,
      const edm4eic::CherenkovParticleIDCollection& cherenkov_pids
      )
  {
    m_log->trace("-> {} Radiator:", m_rad_name);

    // get thrown momentum from a single MCParticle
    auto part = std::make_unique<ChargedParticle>(m_log);
    part->SetSingleParticle(mc_parts);
    auto thrown_momentum = part->GetMomentum();
    auto thrown_eta      = part->GetEta();
    auto thrown_pdg      = part->GetPDG();

    // loop over `CherenkovParticleID` objects
    for(const auto& cherenkov_pid : cherenkov_pids) {

      // skip if NPE==0
      if(cherenkov_pid.getNpe() == 0) {
        m_log->warn("Event found with NPE=0");
        continue;
      }

      // estimate the charged particle momentum using the momentum of the first TrackPoint at this radiator's entrance
      auto charged_particle_momentum = thrown_momentum;
      auto charged_particle_eta      = thrown_eta;
      auto charged_particle_pdg      = thrown_pdg;
      auto charged_particle_mass     = Tools::GetPDGMass(charged_particle_pdg);
      m_log->trace("  Charged Particle PDG={}, mass={} GeV, p={} GeV from truth",
          charged_particle_pdg, charged_particle_mass, charged_particle_momentum);

      

      // calculate expected Cherenkov angle `theta_exp` and residual `theta_resid`
      auto mc_rindex = cherenkov_pid.getRefractiveIndex();
      auto theta_exp = TMath::ACos(
          TMath::Hypot( charged_particle_momentum, charged_particle_mass ) /
          ( mc_rindex * charged_particle_momentum )
          );
          
        
double theta_rec = 0.0;
int Npe = 0;
for (const auto& [theta, phi] : cherenkov_pid.getThetaPhiPhotons()) {
  if (TMath::Abs(theta - theta_exp) < 0.010) { // rad units
    theta_rec += theta;
    Npe++;
  }
  else theta_rec+=0;
}
theta_rec /= Npe;


      auto theta_resid = theta_rec - theta_exp;
      auto theta_resid_mrad = theta_resid * 1e3;
      auto theta_rec_mrad = theta_rec * 1e3; // [rad] -> [mrad]
      // fill PID histograms
      m_npe_dist->Fill(   cherenkov_pid.getNpe());
      m_npe_vs_p->Fill(   charged_particle_momentum, cherenkov_pid.getNpe());
      m_npe_vs_eta->Fill( charged_particle_eta,      cherenkov_pid.getNpe());
      m_theta_dist->Fill(   theta_rec_mrad);
      m_theta_vs_p->Fill(   charged_particle_momentum, theta_rec_mrad);
      m_theta_vs_eta->Fill( charged_particle_eta,      theta_rec_mrad);
      m_thetaResid_dist->Fill(   theta_resid_mrad);
      m_thetaResid_vs_p->Fill(   charged_particle_momentum, theta_resid_mrad);
      m_thetaResid_vs_eta->Fill( charged_particle_eta,      theta_resid_mrad);
      for(const auto& [theta,phi] : cherenkov_pid.getThetaPhiPhotons())
        m_photonTheta_vs_photonPhi->Fill( phi, theta*1e3);
      m_mcWavelength_dist->Fill(  Tools::HC / cherenkov_pid.getPhotonEnergy() );
      m_mcRindex_dist->Fill( mc_rindex);

      
     for (const auto& [theta, phi] : cherenkov_pid.getThetaPhiPhotons()) {
  //  double eta = -std::log(std::tan(theta/2.0)); // calculate eta from photon theta

    m_photonTheta_vs_photonPhi->Fill(phi, theta * 1e3); // [rad] -> [mrad]
   
   //added 
   auto R_eta = part->GetEta(); // track eta
   auto R_phi = part->GetPHI(); // track Phi
   
   m_particleEta_vs_particlePhi_Nocut->Fill(R_phi, R_eta);
   11
   if (cherenkov_pid.getNpe() < 5) {
       m_particleEta_vs_particlePhi_1->Fill(R_phi, R_eta);       
    }
    
   if (cherenkov_pid.getNpe() < 7) {
       m_particleEta_vs_particlePhi_2->Fill(R_phi, R_eta);       
    }
    
   if (cherenkov_pid.getNpe() < 9) {
       m_particleEta_vs_particlePhi_3->Fill(R_phi, R_eta);       
    }
       
   if (cherenkov_pid.getNpe() < 10) {
       m_particleEta_vs_particlePhi_4->Fill(R_phi, R_eta);       
    }
    
   if (cherenkov_pid.getNpe() < 12) {
       m_particleEta_vs_particlePhi_5->Fill(R_phi, R_eta);       
    }
    
   if (cherenkov_pid.getNpe() < 13) {
       m_particleEta_vs_particlePhi_6->Fill(R_phi, R_eta);       
    } 
   
   if (cherenkov_pid.getNpe() < 14) {
       m_particleEta_vs_particlePhi_7->Fill(R_phi, R_eta);       
    }      
    //added 
}

      // find the PDG hypothesis with the highest weight
      float max_weight     = -1000;
      int   pdg_max_weight = 0;
      for(const auto& hyp : cherenkov_pid.getHypotheses()) {
        if(hyp.weight > max_weight) {
          max_weight     = hyp.weight;
          pdg_max_weight = hyp.PDG;
        }
      }
      std::string pdg_max_weight_str = "UNKNOWN";
      if(pdg_max_weight!=0 && !std::isnan(pdg_max_weight))
        pdg_max_weight_str = std::to_string(pdg_max_weight);
      m_log->trace("  Highest weight is {} for PDG {} (string='{}')", max_weight, pdg_max_weight, pdg_max_weight_str);
      m_highestWeight_dist->Fill(   pdg_max_weight_str.c_str(), 1);
      m_highestWeight_vs_p->Fill(   charged_particle_momentum,  pdg_max_weight_str.c_str(), 1);
      m_highestWeight_vs_eta->Fill( charged_particle_eta,       pdg_max_weight_str.c_str(), 1);

    } // end loop over `CherenkovParticleID` objects
  }



  // AlgorithmFinish
  //---------------------------------------------------------------------------
  void CherenkovPIDAnalysis::AlgorithmFinish() {
  }

}
