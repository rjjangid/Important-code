void probability() {
  double n1 = 1.00076; // C2F6
  double n2 = 1.472;   // Quartz
  double n3 = 1.0003;  // Nitrogen

  TGraph* grRS = new TGraph();
  TGraph* grTS = new TGraph();
  TGraph* grRP = new TGraph();
  TGraph* grTP = new TGraph();
  TGraph* grRavg = new TGraph();
  TGraph* grTavg = new TGraph();

  int point = 0;

  for (double angle_deg = 0; angle_deg <= 89.9; angle_deg += 1) { // up to 89.9° safely
    double theta_i = angle_deg * TMath::Pi() / 180.0;

    // Refraction 1 -> 2
    double sin_tt = (n1 / n2) * sin(theta_i);
    if (fabs(sin_tt) > 1.0) continue; // skip invalid total internal reflection
    double theta_t = asin(sin_tt);

    // Refraction 2 -> 3
    double sin_tt2 = (n2 / n3) * sin(theta_t);
    if (fabs(sin_tt2) > 1.0) continue;
    double theta_t2 = asin(sin_tt2);

    // s-polarized
    double rs12 = (n1 * cos(theta_i) - n2 * cos(theta_t)) / (n1 * cos(theta_i) + n2 * cos(theta_t));
    double ts12 = 2 * n2 * cos(theta_i) / (n1 * cos(theta_i) + n2 * cos(theta_t));

    double rs23 = (n2 * cos(theta_t) - n3 * cos(theta_t2)) / (n2 * cos(theta_t) + n3 * cos(theta_t2));
    double ts23 = 2 * n3 * cos(theta_t) / (n2 * cos(theta_t) + n3 * cos(theta_t2));

    // p-polarized
    double rp12 = (n2 * cos(theta_i) - n1 * cos(theta_t)) / (n2 * cos(theta_i) + n1 * cos(theta_t));
    double tp12 = 2 * n1 * cos(theta_i) / (n2 * cos(theta_i) + n1 * cos(theta_t));

    double rp23 = (n3 * cos(theta_t) - n2 * cos(theta_t2)) / (n3 * cos(theta_t) + n2 * cos(theta_t2));
    double tp23 = 2 * n2 * cos(theta_t) / (n3 * cos(theta_t) + n2 * cos(theta_t2));

    // total reflection and transmission (amplitude)
    double Rs = rs12 + (ts12 * rs23 * ts12) / (1 - rs12 * rs23);
    double Rp = rp12 + (tp12 * rp23 * tp12) / (1 - rp12 * rp23);
    double Ts = (ts12 * ts23) / (1 - rs12 * rs23);
    double Tp = (tp12 * tp23) / (1 - rp12 * rp23);

    // probabilities
    double RS = Rs * Rs;
    double RP = Rp * Rp;
    double Ravg = (RS + RP) / 2.0;
    double TS = Ts * Ts;
    double TP = Tp * Tp;
    double Tavg = (TS + TP) / 2.0;

    grRS->SetPoint(point, angle_deg, RS);
    grTS->SetPoint(point, angle_deg, TS);
    grRP->SetPoint(point, angle_deg, RP);
    grTP->SetPoint(point, angle_deg, TP);
    grRavg->SetPoint(point, angle_deg, Ravg);
    grTavg->SetPoint(point, angle_deg, Tavg);

    point++;
  }

  // Draw
  TCanvas* c = new TCanvas("c", "Fresnel Reflection and Transmission", 900, 600);
  c->SetGrid();

  grTavg->SetTitle("Reflection and Transmission Probabilities vs Incident Angle");
  grTavg->GetXaxis()->SetTitle("Impinging angle on quartz surface (#theta_{m}^{#circ})");
  grTavg->GetYaxis()->SetTitle("Probability");
  grTavg->GetYaxis()->SetRangeUser(0, 1.1);

  // Transmission colors
  grTS->SetLineColor(kGreen + 1);
  grTP->SetLineColor(kBlue + 1);
  grTavg->SetLineColor(kRed);
  grTavg->SetLineWidth(2);

  // Reflection colors and styles
  grRS->SetLineColor(kGreen + 1);
  grRP->SetLineColor(kBlue + 1);
  grRavg->SetLineColor(kRed);
  grRavg->SetLineWidth(2);

  grRS->SetLineStyle(2);
  grRP->SetLineStyle(2);
  grRavg->SetLineStyle(2);

  // Draw transmission first, then reflection (dashed)
  grTavg->Draw("AL");
  grTS->Draw("L SAME");
  grTP->Draw("L SAME");
  grRavg->Draw("L SAME");
  grRS->Draw("L SAME");
  grRP->Draw("L SAME");

  // Mark Brewster angle
  TLine* line55 = new TLine(55.79, 0, 55.79, 1.1);
  line55->SetLineColor(kMagenta + 2);
  line55->SetLineStyle(2);
  line55->SetLineWidth(2);
  line55->Draw();

  // Mark 28° (optional)
  TLine* line28 = new TLine(28, 0, 28, 1.1);
  line28->SetLineColor(kOrange + 7);
  line28->SetLineStyle(2);
  line28->SetLineWidth(2);
  line28->Draw();

  // Legend
  TLegend* legend = new TLegend(0.60, 0.60, 0.88, 0.88);
  legend->AddEntry(grTS, "Transmission Probability (s-pol)", "l");
  legend->AddEntry(grTP, "Transmission Probability (p-pol)", "l");
  legend->AddEntry(grRS, "Reflection Probability (s-pol, dashed)", "l");
  legend->AddEntry(grRP, "Reflection Probability (p-pol, dashed)", "l");
  legend->AddEntry(grTavg, "Average Transmission Probability", "l");
  legend->AddEntry(grRavg, "Average Reflection Probability (dashed)", "l");
  legend->AddEntry(line55, "C2F6 → Quartz Brewster Angle", "l");
  legend->Draw();

 // c->Update();
}

