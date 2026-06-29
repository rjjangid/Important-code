void aerogel_normlized() {

    // --- Load the ROOT files ---
    TFile* file0 = TFile::Open("ana_pions_p20_alleta_allphi_noTiling_1L.root");
    TFile* file1 = TFile::Open("ana_pions_p20_alleta_allphi_sqTiling_1L.root");

    // --- Get histograms ---
    TH1D* npe0 = (TH1D*)file0->Get("pidAerogel/npe_dist_Aerogel");
    TH1D* npe1 = (TH1D*)file1->Get("pidAerogel/npe_dist_Aerogel");

    // --- Normalize npe1 ---
    double scale_factor = 100000.0 / 93062.0;
    npe1->Scale(scale_factor);

    // --- Style setup ---
    gStyle->SetOptStat(0);

    npe0->SetLineColor(kBlack);
    npe0->SetLineWidth(2);
    npe0->SetFillStyle(0);

    npe1->SetLineColor(kRed);
    npe1->SetLineWidth(2);
    npe1->SetFillStyle(0);
  
    // --- Create Canvas ---
    TCanvas *c = new TCanvas("c", "NPE Distribution with Ratio", 800, 700);
    c->cd();

    // --- Top pad (distribution) ---
    TPad *pad1 = new TPad("pad1", "pad1", 0, 0.3, 1, 1.0);
    pad1->SetBottomMargin(0.02); // small margin to bring pads close
    pad1->SetTicks(1, 1);
    pad1->Draw();
    pad1->cd();

    // Draw NPE distributions
    npe0->SetTitle("");
    npe0->GetYaxis()->SetTitle("Entries");
    npe0->GetYaxis()->SetTitleOffset(1.0);
    npe0->GetYaxis()->SetTitleSize(0.045);
    npe0->GetYaxis()->SetLabelSize(0.04);
    npe0->GetXaxis()->SetLabelSize(0); // hide x labels
    npe0->GetXaxis()->SetTitleSize(0);
    npe0->GetXaxis()->SetRangeUser(0, 30);

    npe0->Draw("HIST");
    npe1->Draw("HIST SAME");

    // Legend
    TLegend *legend = new TLegend(0.65, 0.75, 0.9, 0.9);
    legend->AddEntry(npe0, "No Tiling", "l");
    legend->AddEntry(npe1, "Square Tiling", "l");
    legend->Draw();

    // --- Bottom pad (ratio) ---
    c->cd();
    TPad *pad2 = new TPad("pad2", "pad2", 0, 0.05, 1, 0.3);
    pad2->SetTopMargin(0.0);   // minimal top gap
    pad2->SetBottomMargin(0.35); // enough space for x labels
    pad2->SetTicks(1, 1);
    pad2->Draw();
    pad2->cd();

    // Ratio plot
    TH1D* ratio = (TH1D*)npe1->Clone("ratio");
    ratio->Divide(npe0);
    ratio->SetTitle("");
    ratio->GetXaxis()->SetTitle("NPE");
    ratio->GetYaxis()->SetTitle("Ratio");

    ratio->GetXaxis()->SetRangeUser(0, 30);
    ratio->GetXaxis()->SetTitleSize(0.1);
    ratio->GetXaxis()->SetLabelSize(0.09);
    ratio->GetXaxis()->SetTitleOffset(1.0);
    ratio->GetYaxis()->SetTitleSize(0.09);
    ratio->GetYaxis()->SetLabelSize(0.08);
    ratio->GetYaxis()->SetTitleOffset(0.30);

    ratio->SetLineColor(kBlue);
    ratio->SetLineWidth(2);
    ratio->Draw("HIST");

    // Reference line at ratio = 1
    TLine *line = new TLine(0, 1.0, 30, 1.0);
    line->SetLineColor(kBlack);
    line->SetLineStyle(2);
    line->Draw("SAME");

    // Final update
    //c->Update();
     TCanvas *c1 = new TCanvas("c1", "NPE1", 800, 700);
     npe1->Draw();
     
     TCanvas *c2 = new TCanvas("c2", "NPE0", 800, 700);
     npe0->Draw();
     
    
}

