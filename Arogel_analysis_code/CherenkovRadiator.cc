
#include <TH1D.h>
#include <TCanvas.h>
#include <TString.h>
#include <TFile.h>
#include <TMath.h>
#include<iostream>
#include "CherenkovRadiator.h"

#include <TH2D.h>  //RJ

// -------------------------------------------------------------------------------------

CherenkovRadiatorPlots::CherenkovRadiatorPlots(const char *tag):
  m_Tag(tag),
  m_hvtx(0),
  m_hri(0),
  m_hthtr(0)
{
  m_hnpe    = new TH1D((TString("npe")    + tag).Data(), "Detected MC photons per track",      60,   0.0,   60.0);
  m_hwl     = new TH1D((TString("wl")     + tag).Data(), "Wave Length",                       200, 200.0, 1000.0);
  m_hwl->GetXaxis()->SetTitle("[nm]");
  
  m_hnhits  = new TH1D((TString("nhits")  + tag).Data(), "Used digitized hits per track",      60,   0.0,   60.0);
  m_hthph   = new TH1D((TString("thph")   + tag).Data(), "Cherenkov angle offset (photons)",  100, -20.0,   20.0);
  m_hthph->GetXaxis()->SetTitle("[mrad]");
  m_hccdfph = new TH1D((TString("ccdfph") + tag).Data(), "Single photon chi^2 CCDF",           50,   0.0,    1.0);
  m_hccdfph->SetMinimum(0);
  
  ////////////RJ///////////////////////////////// 
  hEtaPhi_0  = new TH2D(Form("eta_phi_0_%s", tag),"Phi-Eta (NPE>=0)",6, -TMath::Pi(), TMath::Pi(),5, 0, 5);   
  hEtaPhi_5 = new TH2D(Form("eta_phi_5_%s", tag), "Eta-Phi (NPE>=5)",6, -TMath::Pi(), TMath::Pi(),5, 0, 5);
  hEtaPhi_7 = new TH2D(Form("eta_phi_7_%s", tag), "Eta-Phi (NPE>=7)",6, -TMath::Pi(), TMath::Pi(),5, 0, 5);
  hEtaPhi_9 = new TH2D(Form("eta_phi_9_%s", tag), "Eta-Phi (NPE>=9)",6, -TMath::Pi(), TMath::Pi(),5, 0, 5);
  hEtaPhi_11 = new TH2D(Form("eta_phi_11_%s", tag), "Eta-Phi (NPE>=11)",6, -TMath::Pi(), TMath::Pi(),5, 0, 5);
  hEtaPhi_13 = new TH2D(Form("eta_phi_13_%s", tag), "Eta-Phi (NPE>=13)",6, -TMath::Pi(), TMath::Pi(),5, 0, 5);
  
  TH2D* hists[] = {hEtaPhi_0, hEtaPhi_5, hEtaPhi_7,
                 hEtaPhi_9, hEtaPhi_11, hEtaPhi_13};

for (auto h : hists) {
    h->GetYaxis()->SetTitle("#eta");
    h->GetXaxis()->SetTitle("#phi [rad]");
    h->GetYaxis()->CenterTitle();
    h->GetXaxis()->CenterTitle();
}
               
  ////////////RJ/////////////////////////////////
  
  
} // CherenkovRadiatorPlots::CherenkovRadiatorPlots()

// -------------------------------------------------------------------------------------

void CherenkovRadiatorPlots::SetRefractiveIndexRange(double min, double max)
{
  if (m_hri) {
    delete m_hri;
    m_hri = 0;
  } //if

  m_hri = new TH1D((TString("ri") + m_Tag).Data(), "Refractive Index - 1.0", 500, min - 1.0, max - 10.);
  m_hri->GetXaxis()->SetNdivisions(408);
} // CherenkovRadiatorPlots::SetRefractiveIndexRange()

// -------------------------------------------------------------------------------------

void CherenkovRadiatorPlots::SetPhotonVertexRange(double min, double max)
{
  if (m_hvtx) {
    delete m_hvtx;
    m_hvtx = 0;
  } //if

  m_hvtx = new TH1D((TString("vtx") + m_Tag).Data(), "Emission point", 100, min, max);
  m_hvtx->GetXaxis()->SetTitle("[mm]");
  m_hvtx->GetXaxis()->SetNdivisions(408);
} // CherenkovRadiatorPlots::SetRefractiveIndexRange()

// -------------------------------------------------------------------------------------

void CherenkovRadiatorPlots::SetCherenkovAngleRange(double min, double max)
{
  if (m_hthtr) {
    delete m_hthtr;
    m_hthtr = 0;
  } //if

  m_hthtr   = new TH1D((TString("thtr")  + m_Tag).Data(),  "Cherenkov angle (tracks)", 100, min, max);
  m_hthtr->GetXaxis()->SetTitle("[mrad]");
} // CherenkovRadiatorPlots::SetCherenkovAngleRange()

// -------------------------------------------------------------------------------------
void CherenkovRadiatorPlots::FillEtaPhi(double eta, double phi, int npe, int npe_cut)
{
    std::cout << "eta = " << eta << "  phi = " << phi << "  npe = " << npe << "  cut = " << npe_cut << std::endl; //Printing 
    
    if(npe > 0)
        hEtaPhi_0->Fill(phi, eta);

    if(npe >= 5)
        hEtaPhi_5->Fill(phi, eta);

    if(npe >= 7)
        hEtaPhi_7->Fill(phi, eta);

    if(npe >= 9)
        hEtaPhi_9->Fill(phi, eta);
        
    if(npe >= 11)
        hEtaPhi_11->Fill(phi, eta);
        
    if(npe >= 13)
        hEtaPhi_13->Fill(phi, eta);        
    
    
} //RJ
TCanvas *CherenkovRadiator::DisplayStandardPlots(const char *cname, const char *wname, int wtopx,
						 unsigned wtopy, unsigned wx, unsigned wy) const
{
  if (!Plots()) return 0;

  auto cv = new TCanvas(cname, wname, wtopx, wtopy, wx, wy);
  cv->Divide(4, 2);
  
  cv->cd(1); if (Plots()->hvtx()) Plots()->hvtx()   ->Draw();
  cv->cd(2);                      Plots()->hnpe()   ->Draw();
  cv->cd(3);                      Plots()->hwl()    ->Draw();
  cv->cd(4); if (Plots()->hri())  Plots()->hri()    ->Draw();
  cv->cd(5);                      Plots()->hthph()  ->Fit("gaus");
  cv->cd(6);                      Plots()->hnhits() ->Draw();
  cv->cd(7);                      Plots()->hccdfph()->Draw();
  cv->cd(8);                      Plots()->hthtr()  ->Fit("gaus");
  cv->SaveAs("Info.png");
  TString name;
    name.Form("%s.root",cname);
    auto outfile = new TFile(name,"RECREATE");
    Plots()->hthph()->Write();
    Plots()->hnhits()->Write();
    Plots()->hthtr()->Write();
    //Plots()->hEtaPhiHist()->Write();    
    Plots()->hEtaPhi0()->Write();
    Plots()->hEtaPhi5()->Write();
    Plots()->hEtaPhi7()->Write();
    Plots()->hEtaPhi9()->Write();
    Plots()->hEtaPhi11()->Write();
    Plots()->hEtaPhi13()->Write();
    
    outfile->Close();
    std::cout<<name<<" created"<<std::endl;
    


  return cv;
} // CherenkovRadiator::DisplayStandardPlots()

// -------------------------------------------------------------------------------------
