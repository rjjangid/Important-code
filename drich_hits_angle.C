#include <TFile.h>
#include <TTree.h>
#include <TLeaf.h>
#include <iostream>
#include <cmath>
#include <TH1.h>
#include <TCanvas.h>
#include "TVector3.h"

using namespace std;

void drich_hits_angle() {
    // Open the ROOT file.
    TFile *file = TFile::Open("sim_mom_50_eic1.root", "READ");  
    

    // Get the TTree named "events".
    TTree *tree = (TTree*)file->Get("events");
  

    // Access the leaves for positions and momenta.
    TLeaf *Px = tree->GetLeaf("DRICHHits.momentum.x");
    TLeaf *Py = tree->GetLeaf("DRICHHits.momentum.y");
    TLeaf *Pz = tree->GetLeaf("DRICHHits.momentum.z");
    
    TLeaf *PosX = tree->GetLeaf("DRICHHits.position.x");
    TLeaf *PosY = tree->GetLeaf("DRICHHits.position.y");

   

    // Define histograms
    TH1F *hist_angle = new TH1F("hist_angle", "MC_photon angle;Angle (deg);Entries", 100, -100, 100);
    TH1F *hist_bla = new TH1F("hist_bla", "MC_photon bla;Angle (deg);Entries", 100, -100, 100);
    TH1F *hist_wavelength = new TH1F("hist_wavelength", "MC_photon Wavelength;Wavelength (nm);Entries", 1000, 0, 1000);
     TH1F *hist_pz = new TH1F("hist_pz", "MC_photon pz;Angle (deg);Entries", 100, -100, 100);
    
   // TH2F *hist_position = new TH2F("hist_position", "Hit Positions;X position (mm);Y position (mm)", 4000, -2000, 2000, 4000, -2000, 2000);
   
   TProfile2D *hist_position_pz = new TProfile2D("hist_position_pz", "Hit Positions with pz;X position (mm);Y position (mm);p_z (GeV)", 
                                               4000, -2000, 2000, 4000, -2000, 2000);
                                               
    TProfile2D *hist_position_theta_z = new TProfile2D("hist_position_theta_z", "Hit Positions with theta_z;X position (mm);Y position (mm);p_z (GeV)", 
                                               4000, -2000, 2000, 4000, -2000, 2000);                                           
                                               

    // Normalized PDU vector
    double x = 0.0658, y = -0.3314, z = 0.94;
    
   
   // double x = -0.342284, y = -0.376759, z= 0.860752; //normal of pdu 105 sec_1 //normal vector
    //(-0.342284, -0.376759, 0.860752)
    // Loop over all entries in the tree.
    Long64_t nEntries = tree->GetEntries();
    cout << "Processing " << nEntries << " entries..." << endl;

    for (Long64_t i = 0; i < nEntries; i++) {
        tree->GetEntry(i);
        Int_t nHits = Px->GetLen(); // Number of hits per event

        for (Int_t j = 0; j < nHits; j++) {
            double px = Px->GetValue(j);
            double py = Py->GetValue(j);
            double pz = Pz->GetValue(j);
            
            double pos_x = PosX->GetValue(j);
            double pos_y = PosY->GetValue(j);
           if (pz < 0  ) {  // sec_ 1 , 0 and 2
                double R = sqrt(x * x + y * y + z * z); //Normal vector
                double P = sqrt(px * px + py * py + pz * pz); //momentum vector
                double H = x * px + y * py + z * pz;

                if (R > 0 && P > 0 && fabs(H / (R * P)) <= 1.0) {
                //TVector3 normal(-0.0658,0.3314,-0.94);
                TVector3 normal(-0.342284,-0.376759,0.860752);
                TVector3 mom(px,py,pz);
                
                    double theta =normal.Angle(-mom);  // Angle in radians //chandra
                    double T = theta * (180.0 / M_PI); // Convert to degrees //chandr's
                    
                    
                    TVector3 s1norm(0,0,1);                      //unit z vector.....
                    //TVector3 mom(px,py,pz);
                  // double angle =  (180 / M_PI) * acos(pz*r3/ P); //pz or thetaZ ?
                  //double angle =  (180 / M_PI) * s1norm.Angle(-mom) ;  //the other way
                   double phi = acos(px/P);
                   double angle =  (180/M_PI)* acos(pz/(P*sin(phi)));
                   
                   //double bla = 0;
                   //if (angle>90){ //70 could be wrong!
                        //bla = -(90 - (180 / M_PI) * acos(pz / P) + 69.08); //Nebin //thetha_i
                     //   }
                       // else {
                        //double bla = 90 - (180 / M_PI) * acos(pz / P) + 69.08; //thetha_i //modified //directly using pz
                        
                        
                        
                        //may be correct here
                       double bla = 90 - angle + 69.08; 
                        // may be correct here
                        
                        
                          
                        //correct //
                      //  double bla =   90 + angle - 69.08; //old one // around 20 degree shift 
                        // correct //




                       // double bla = 90 + (180 / M_PI) * acos(pz / P) - 69.08; //intiall one //deepak 
                         
                       // double bla = 180 - (90 - (180 / M_PI) * acos(pz / P) + 69.08) ; 
                       // }
                        hist_bla->Fill(bla); //nebin
                    

                    double W = 1242 / (P * 1e9); // Wavelength in nm
                    hist_angle->Fill(T / 2);
                    hist_wavelength->Fill(W);
                   
                     //hist_position->Fill(pos_x, pos_y);
                     hist_position_pz->Fill(pos_x, pos_y, pz);
                     hist_position_theta_z->Fill(pos_x, pos_y , 180-angle);
                     hist_pz->Fill(180-angle);
                     

                }
            }
        }
    }

    // Close ROOT file
    //file->Close();

    // Plot results
    TCanvas *c1 = new TCanvas("c1", "Results", 1000, 800);
    c1->Divide(3, 2);
    c1->cd(1);
    hist_angle->Draw();
    c1->cd(2);
   hist_wavelength->Draw();
    c1->cd(3);
    hist_bla->Draw();
    c1->cd(4);
    hist_position_pz->Draw("COLZ");
    c1->cd(5);
    hist_pz->Draw();
    c1->cd(6);
     hist_position_theta_z->Draw("COLZ");
    
}

