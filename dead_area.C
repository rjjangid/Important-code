void dead_area()
{
    // ==========================
    // GEOMETRY
    // ==========================
    double Z     = 100.0;   // cm 
    
double etaMinTarget = 1.5; //eta dRICH
double etaMaxTarget = 3.5; //eta dRICH

double thetaMin = 2.0 * atan(exp(-etaMaxTarget)); //defination
double thetaMax = 2.0 * atan(exp(-etaMinTarget)); //defination

double Rin  = Z * tan(thetaMin);
double Rout = Z * tan(thetaMax);

    int nTilesX = 10;
    int nTilesY = 10;

    double ribThickness = 0.5;   // 5 mm = 0.5 cm //you can play with it

    // ==========================
    // Derived
    // ==========================
    double L = 2.0 * Rout;
    double tileSizeX = L / nTilesX;
    double tileSizeY = L / nTilesY;

    int Nv = nTilesX + 1;
    int Nh = nTilesY + 1;

    long N = 1e6; //random number approch not complete just loop idea

    TRandom3 rng(0);
    // ==========================
    // Histogram
    // ==========================
    TH2D *h = new TH2D("h",
        "Realistic Aerogel Tiling in #eta-#phi;#phi;#eta",
        300, 0, 2*TMath::Pi(), 
        300, 1.0, 4.0);
        
        TH2D *hXY = new TH2D("hXY",
    "Square Tiling in X-Y;x (cm);y (cm)",
    400, -Rout, Rout,
    400, -Rout, Rout);

    long insideTotal = 0;
    long insideDead  = 0;

    // ==========================
    // MONTE CARLO
    // ==========================
    for(long i=0;i<N;i++)
    {
        double x = rng.Uniform(-Rout, Rout);
        double y = rng.Uniform(-Rout, Rout);

        double r = sqrt(x*x + y*y);

        if(r > Rin && r < Rout)
        {
            insideTotal++;

            double xShift = x + Rout;
            double yShift = y + Rout;

            bool dead = false;

            // Vertical ribs
            for(int v=0; v<Nv; v++)
            {
                double xRib = v * tileSizeX;
                if(fabs(xShift - xRib) < ribThickness/2.0)
                {
                    dead = true;
                    break;
                }
            }

            // Horizontal ribs
            if(!dead)
            {
                for(int hline=0; hline<Nh; hline++)
                {
                    double yRib = hline * tileSizeY;
                    if(fabs(yShift - yRib) < ribThickness/2.0)
                    {
                        dead = true;
                        break;
                    }
                }
            }

            // Convert to eta-phi
            double phi = atan2(y,x);
            if(phi < 0) phi += 2*TMath::Pi();

            double theta = atan(r/Z);
            double eta = -log(tan(theta/2.0));

            if(dead)
            {
                insideDead++;
                h->Fill(phi, eta, 0); //dead
                hXY->Fill(x, y, 0); //dead
            }
            else
            {
                h->Fill(phi, eta, 1); //active
                hXY->Fill(x, y, 1); //active
            }
        }
    }

    // ==========================
    // Area Results
    // ==========================
    double totalArea = TMath::Pi()*(Rout*Rout - Rin*Rin); //FIXME
    double deadFraction = (double)insideDead/insideTotal; //FIXME
    double deadArea = deadFraction * totalArea;

    std::cout << "\n========== RESULTS ==========\n"; 
    std::cout << "Dead Fraction = "
              << deadFraction*100.0 << " %\n";
    std::cout << "Dead Area = "
              << deadArea << " cm^2\n";
    std::cout << "=============================\n"; //WRONG FIXME

    // ==========================
    // Draw
    // ==========================
    
    TCanvas *c1 = new TCanvas("c1","XY Geometry",900,800);
hXY->SetStats(0);
hXY->Draw("COLZ");
gPad->SetRightMargin(0.15);

TCanvas *c2 = new TCanvas("c2","Eta-Phi",900,800);
h->SetStats(0);
h->Draw("COLZ");
gPad->SetRightMargin(0.15);
}
