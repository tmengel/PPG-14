// note_iteration_tune.C
// Note figure fig:iterationtune: sigma_sim, sigma_data, sigma_bin-by-bin and sigma_conv (their quadrature sum) of the unfolded
// (pT,1, pT,2) distribution against the number of Bayes iterations, one PDF per class, with the nominal number marked.
// Inputs : an unfolding run directory with priorscan/final_iteration_cent<c>.txt (written by the unfolding chain: lines
//          "iterations sim data bin-by-bin conv" in percent, yield-weighted; "-" where undefined, i.e. bin-by-bin at 1 iteration).
// Outputs: <outdir>/iteration_tune_normalized_AA_cent_<c>_r03_nominal.pdf (names as in the note).
// Choices: the marked number is the frozen nominal (iters, iteration indices: default "2111" = 3 / 2 / 2 / 2 iterations;
//          CLAUDE.md 2026-12-11), not the scan minimum; the minimum is drawn separately so a disagreement is visible.
//   root -l -b -q 'note_iteration_tune.C+("<run dir>","out")'
#ifndef _NOTE_ITERATION_TUNE_C_
#define _NOTE_ITERATION_TUNE_C_

#include <sPhenixStyle.C>

#include <TCanvas.h>
#include <TGraph.h>
#include <TH1F.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TSystem.h>

#include <algorithm>
#include <cctype>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

int note_iteration_tune( const std::string & rundir = "archive/output/unfolding/candidate13_v002/emf_div/one_update",
                         const std::string & outdir = "plots/unfolding",
                         const std::string & iters = "2111",
                         const std::string & status = "Internal" )
{
    SetsPhenixStyle();
    if ( iters.size() < 4 )
    {
        std::cout << "note_iteration_tune - iters needs four digits (iteration index per class)" << std::endl;
        return 1;
    }
    gSystem -> Exec( Form( "mkdir -p %s", outdir.c_str() ) );

    const int k_ncent = 4;
    const int k_ce[k_ncent + 1] = { 0, 10, 30, 50, 90 };
    const char * k_name[4] = { "#sigma_{sim}", "#sigma_{data}", "#sigma_{bin-by-bin}", "#sigma_{conv}" };
    const int k_col[4] = { kAzure + 2, kRed + 1, kGreen + 3, kBlack };
    const int k_mrk[4] = { 25, 24, 27, 20 };

    int nwritten = 0;
    for ( int c = 0; c < k_ncent; ++c )
    {
        const std::string fn = Form( "%s/priorscan/final_iteration_cent%d.txt", rundir.c_str(), c );
        std::ifstream in( fn );
        if ( !in )
        {
            std::cout << "note_iteration_tune - cannot open " << fn << std::endl;
            return 1;
        }
        std::vector< TGraph * > g( 4 );
        for ( int k = 0; k < 4; ++k )
        {
            g[k] = new TGraph();
            g[k] -> SetMarkerStyle( k_mrk[k] );
            g[k] -> SetMarkerColor( k_col[k] );
            g[k] -> SetLineColor( k_col[k] );
            g[k] -> SetLineWidth( k == 3 ? 3 : 2 );
        }
        std::string line, header;
        std::getline( in, header );
        double ymax = 0, best = 1e9;
        int nbest = -1;
        while ( std::getline( in, line ) )
        {
            std::istringstream ss( line );
            std::string tok[5];
            if ( !( ss >> tok[0] >> tok[1] >> tok[2] >> tok[3] >> tok[4] ) )
            {
                continue;
            }
            if ( tok[0].empty() || !std::isdigit( static_cast< unsigned char >( tok[0][0] ) ) )
            {
                continue;
            }
            const int n = std::stoi( tok[0] );
            for ( int k = 0; k < 4; ++k )
            {
                if ( tok[k + 1] == "-" )
                {
                    continue;
                }
                const double v = std::stod( tok[k + 1] );
                g[k] -> SetPoint( g[k] -> GetN(), n, v );
                ymax = std::max( ymax, v );
                if ( k == 3 && v < best )
                {
                    best = v;
                    nbest = n;
                }
            }
        }
        if ( g[3] -> GetN() == 0 )
        {
            std::cout << "note_iteration_tune - no rows in " << fn << std::endl;
            continue;
        }
        const int nnom = iters[c] - '0' + 1;

        auto * cv = new TCanvas( Form( "c_iter_tune_%d", c ), "", 500, 500 );
        auto * fr = cv -> DrawFrame( 0.5, 0, 10.5, 1.7 * ymax );
        fr -> SetXTitle( "Number of Bayes iterations" );
        fr -> SetYTitle( "Yield-weighted uncertainty [%]" );
        fr -> GetXaxis() -> SetNdivisions( 510 );
        TLine lnom( nnom, 0, nnom, 0.65 * ymax );
        lnom.SetLineStyle( 2 );
        lnom.SetLineColor( kGray + 2 );
        lnom.SetLineWidth( 2 );
        lnom.Draw();
        for ( int k = 0; k < 4; ++k )
        {
            g[k] -> Draw( "LP same" );
        }
        TLatex l;
        l.SetNDC();
        l.SetTextSize( 0.050 );
        l.DrawLatex( 0.19, 0.88, Form( "#it{#bf{sPHENIX}} %s", status.c_str() ) );
        l.SetTextSize( 0.040 );
        l.DrawLatex( 0.19, 0.83, Form( "Au+Au #sqrt{s_{NN}} = 200 GeV, %d#minus%d%%", k_ce[c], k_ce[c + 1] ) );
        l.DrawLatex( 0.19, 0.78, "anti-#it{k}_{t} #it{R} = 0.3, (#it{p}_{T,1}, #it{p}_{T,2})" );
        l.SetTextSize( 0.035 );
        l.DrawLatex( 0.19, 0.73, Form( "Nominal: %d iterations; min. #sigma_{conv}: %d (%.1f%%)", nnom, nbest, best ) );
        auto * lg = new TLegend( 0.19, 0.50, 0.55, 0.70 );
        lg -> SetBorderSize( 0 );
        lg -> SetFillStyle( 0 );
        lg -> SetTextSize( 0.038 );
        for ( int k = 0; k < 4; ++k )
        {
            lg -> AddEntry( g[k], k_name[k], "lp" );
        }
        lg -> Draw();
        cv -> RedrawAxis();
        const std::string out = Form( "%s/iteration_tune_normalized_AA_cent_%d_r03_nominal.pdf", outdir.c_str(), c );
        cv -> SaveAs( out.c_str() );
        std::cout << "Wrote " << out << "  (nominal " << nnom << ", scan minimum " << nbest << ")" << std::endl;
        ++nwritten;
    }
    return nwritten > 0 ? 0 : 1;
}

#endif
