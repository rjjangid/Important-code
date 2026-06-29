void merging(){
//merging both histograms
//declaring hstack
THStack *hstack=new THStack("hstack","momentum:30Gev_etaRange:1p5-2p5_Gas;#Theta_{ch}(mrad);No. of photons");
THStack *hstack1=new THStack("hstack","momentum:30Gev_etaRange:2p5-3p5_Gas;#Theta_{ch}(mrad);No. of photons");
THStack *hstack2=new THStack("hstack","momentum:32p5Gev_etaRange:1p5-2p5_Gas;#Theta_{ch}(mrad);No. of photons");
THStack *hstack3=new THStack("hstack","momentum:32p5Gev_etaRange:2p5-3p5_Gas;#Theta_{ch}(mrad);No. of photons");



                //range 1p5-2p5 //momentum_first
               //calling histogram , //kaon
              TFile *file = new TFile("kaon/ana_kaon-pos_1p5_2p5_30_1000.root");//name of file //kaon
              TH1D *kaon = (TH1D*)file->Get("pidGas/theta_dist_Gas");//name of histogram
               kaon->SetLineColor(kBlue);
               kaon->SetFillColor(kBlue);
              
               //calling histogram , //pion 
              TFile *file1 = new TFile("pion/ana_pi-pos_1p5_2p5_30_1000.root");//name of file
              TH1D *pion = (TH1D*)file1->Get("pidGas/theta_dist_Gas");//name of histogram
               pion->SetLineColor(kRed);
                pion->SetFillColor(kRed);
                
                
               
                 //calling histogram , //proton
              TFile *file2 = new TFile("proton/ana_p_1p5_2p5_30_1000.root");//name of file 
              TH1D *proton = (TH1D*)file2->Get("pidGas/theta_dist_Gas");//name of histogram
               proton->SetLineColor(kGreen);
               proton->SetFillColor(kGreen);  
             
                 //range 2p5-3p5 //momentum_first
                 //calling histogram
                 //1=2p5-3p5
              TFile *file3 = new TFile("kaon/ana_kaon-pos_2p5_3p5_30_1000.root");//name of file //kaon
              TH1D *kaon1 = (TH1D*)file3->Get("pidGas/theta_dist_Gas");//name of histogram
               kaon1->SetLineColor(kBlue);
               kaon1->SetFillColor(kBlue);
              
                
             
                //calling histogram   
              TFile *file4 = new TFile("pion/ana_pi-pos_2p5_3p5_30_1000.root");//name of file
              TH1D *pion1 = (TH1D*)file4->Get("pidGas/theta_dist_Gas");//name of histogram
               pion1->SetLineColor(kRed);
                pion1->SetFillColor(kRed);
               
              //proton
                //calling histogram
              TFile *file5 = new TFile("proton/ana_p_2p5_3p5_30_1000.root");//name of file
              TH1D *proton1 = (TH1D*)file5->Get("pidGas/theta_dist_Gas");//name of histogram
               proton1->SetLineColor(kGreen);
               proton1->SetFillColor(kGreen); 
                
  
              //range 1p5-2p5 //momentum_second
               //calling histogram , //kaon
              TFile *file6 = new TFile("kaon/ana_1k5_2k5_32p5_1000.root");//name of file //kaon
              TH1D *kaon2 = (TH1D*)file6->Get("pidGas/theta_dist_Gas");//name of histogram
               kaon2->SetLineColor(kBlue);
               kaon2->SetFillColor(kBlue);
              
               //calling histogram , //pion 
              TFile *file7 = new TFile("pion/ana.pi+_1p5_2p5_32p5_1000.root");//name of file
              TH1D *pion2 = (TH1D*)file7->Get("pidGas/theta_dist_Gas");//name of histogram
               pion2->SetLineColor(kRed);
                pion2->SetFillColor(kRed);
                
                
               
                 //calling histogram , //proton
              TFile *file8 = new TFile("proton/ana_p_1p5_2p5_32p5_1000.root");//name of file 
              TH1D *proton2 = (TH1D*)file8->Get("pidGas/theta_dist_Gas");//name of histogram
               proton2->SetLineColor(kGreen);
               proton2->SetFillColor(kGreen);
               
               
               
               
                 //range 2p5-3p5 //momentum_second
                 //calling histogram
                 //1=2p5-3p5
              TFile *file9 = new TFile("kaon/k+_2p5_3p5_32p5_1000.root");//name of file //kaon
              TH1D *kaon3 = (TH1D*)file9->Get("pidGas/theta_dist_Gas");//name of histogram
               kaon3->SetLineColor(kBlue);
               kaon3->SetFillColor(kBlue);
              
                
             
                //calling histogram   
              TFile *file10 = new TFile("pion/pi_2p5_3p5_32p5_1000.root");//name of file
              TH1D *pion3 = (TH1D*)file10->Get("pidGas/theta_dist_Gas");//name of histogram
               pion3->SetLineColor(kRed);
                pion3->SetFillColor(kRed);
               
              //proton
                //calling histogram
              TFile *file11 = new TFile("proton/ana_p_2p5_3p5_32p5_1000.root");//name of file
              TH1D *proton3 = (TH1D*)file11->Get("pidGas/theta_dist_Gas");//name of histogram
               proton3->SetLineColor(kGreen);
               proton3->SetFillColor(kGreen);   





                
 //range 1p5-2p5 //momentum_first
hstack->Add(kaon);
hstack->Add(pion);
hstack->Add(proton);
  
 //range 2p5-3p5 //momentum_first
hstack1->Add(kaon1);
hstack1->Add(pion1); 
hstack1->Add(proton1); 

//range 1p5-2p5 //momentum_second
hstack2->Add(kaon2);
hstack2->Add(pion2);
hstack2->Add(proton2);
//range 2p5-3p5 //momentum_second
hstack3->Add(kaon3);
hstack3->Add(pion3); 
hstack3->Add(proton3); 
  
TCanvas *c1 =new TCanvas();
c1->Divide(2,2);//splitting the histograms whithin the canvas
c1->cd(1);
hstack->Draw("nostack");  //range 1p5-2p5
c1->cd(2); 
hstack1->Draw("nostack");  //range 2p5-3p5
c1->cd(3);
hstack2->Draw("nostack");  //range 1p5-2p5
c1->cd(4);
hstack3->Draw("nostack"); //range 2p5-3p5




//range
hstack->GetXaxis()->SetRangeUser(0, 80);
hstack1->GetXaxis()->SetRangeUser(0,80);
hstack2->GetXaxis()->SetRangeUser(0,80);
hstack3->GetXaxis()->SetRangeUser(0,80);


//kaon->Draw();
//pion->Draw();
kaon->SetMarkerStyle(17);  
pion->SetMarkerStyle(21);
proton->SetMarkerStyle(22);


       c1->cd(1);
TLegend *legend = new TLegend(0.7, 0.7, 0.9, 0.9);
    legend->AddEntry(kaon, "Kaon", "f");
    legend->AddEntry(pion, "Pion", "f");  
    legend->AddEntry(proton, "Proton", "f");  
    legend->Draw();
    
     c1->cd(2);
TLegend *legend1 = new TLegend(0.7, 0.7, 0.9, 0.9);
    legend1->AddEntry(kaon, "Kaon", "f");
    legend1->AddEntry(pion, "Pion", "f");
    legend1->AddEntry(proton, "proton", "f");  
    legend1->Draw();
    
     c1->cd(3);
TLegend *legend2 = new TLegend(0.7, 0.7, 0.9, 0.9);
    legend2->AddEntry(kaon, "Kaon", "f");
    legend2->AddEntry(pion, "Pion", "f");
    legend2->AddEntry(proton, "proton", "f");  
    legend2->Draw();
    
    
      c1->cd(4);
TLegend *legend3 = new TLegend(0.7, 0.7, 0.9, 0.9);
    legend3->AddEntry(kaon, "Kaon", "f");
    legend3->AddEntry(pion, "Pion", "f");
    legend3->AddEntry(proton, "proton", "f");  
    legend3->Draw();
    /////////
    
     c1->cd(1);
  TLatex latex;
    latex.SetTextSize(0.05);  // Set text size
    latex.SetTextAlign(11);   // Align at the top-left
   //latex.DrawLatex(3, 80, "momentum:32p5Gev/c^2"); 
    //latex.DrawLatex(3, 75, "eta saparation:1.5-2.5");  
  latex.DrawLatex(3, 30, "N-sigma value(pi-k):2.7762");//value of N-sigma //pi-kaon
  //latex.DrawLatex(3, 73, "N-sigma value(pi-p):28.432");//value of N-sigma //pi-proton
  
  latex.DrawLatex(3, 40, "N-sigma value(k-p):12.703");//value of N-sigma //k-p
 

    
       c1->cd(2);
  TLatex latex1;
    latex1.SetTextSize(0.05);  // Set text size
    latex1.SetTextAlign(11);   // Align at the top-left
   // latex.DrawLatex(3, 80, "momentum:32p5Gev/c^2"); 
   // latex.DrawLatex(3, 75, "eta saparation:1.5-2.5");  
    latex1.DrawLatex(3, 73, "N-sigma value(pi-k):3.3087"); //value of N-sigma //pi-kaon
    //latex1.DrawLatex(3, 73, "N-sigma value(pi-p):27.305"); //value of N-sigma //pi-proton
    
      latex1.DrawLatex(3, 100, "N-sigma value(k-p):12.0859");//value of N-sigma //k-p
        c1->cd(3);
  TLatex latex2;
    latex2.SetTextSize(0.05);  // Set text size
    latex2.SetTextAlign(11);   // Align at the top-left
   // latex.DrawLatex(3, 80, "momentum:32p5Gev/c^2"); 
    //latex.DrawLatex(3, 75, "eta saparation:1.5-2.5");  
   latex2.DrawLatex(3, 30, "N-sigma value(pi-k):2.4666"); //value of N-sigma  //pi-kaon
     //latex2.DrawLatex(3, 73, "N-sigma value(pi-p):10.2859"); //value of N-sigma //pi-proton
     
       latex.DrawLatex(3, 23, "N-sigma value(k-p):");//value of N-sigma //k-p
    
    
        c1->cd(4);
  TLatex latex3;
    latex3.SetTextSize(0.05);  // Set text size
    latex3.SetTextAlign(11);   // Align at the top-left
   // latex.DrawLatex(3, 80, "momentum:32p5Gev/c^2"); 
    //latex.DrawLatex(3, 75, "eta saparation:1.5-2.5");  
    
  latex3.DrawLatex(3, 73, "N-sigma value(pi-k):"); //value of N-sigma  //pi-kaon
    //latex3.DrawLatex(3, 73, "N-sigma value(pi-p):19.7549"); //value of N-sigma //pi-proton
    
      latex3.DrawLatex(3, 100, "N-sigma value(k-p):");//value of N-sigma //k-p
      
    
      
    
    
//downloading pdf/jpg/root
//c1->SaveAs("10&27_Gev.root");
//c1->SaveAs("10&27_Gev.png");
}
