#ifndef _NOTE_ITER_NPNF_V2_C_
#define _NOTE_ITER_NPNF_V2_C_
// note_iter_npnf_v2.C (note worker, 2026-12-15): sigma_conv and its components, and <x_J>, against the number of Bayesian iterations
// with the pass that updates the prior and the final pass at the same number (primer = final), the scan that fixed 2 / 2 / 2 / 2.
// v2 (12-15, CEO): legend moved below the label stack in two columns, y maximum raised.
// Inputs : scandir  output/unfolding/iterscan_npnf_lead26_20261215/A1_scaled_nominal; np<N>/perbin/c<c>.txt of prior_scheme_scan_v6.C
//                   (lead 26, 12-15). From np<N> the row N_p = N, column N_f = N of the tables sigma_sim, sigma_data,
//                   sigma_bin-by-bin, sigma_conv and <x_J> is read. Only N = 2, 3, 4 were run.
// Outputs: <outdir>/iterscan_npnf_cent<c>.pdf
// The bin-to-bin term is the change of the final pass N against N - 1 at fixed primer N (as in the scan), not chain (N, N) against
// chain (N - 1, N - 1).
//   root -l -b -q 'note_iter_npnf_v2.C("<scandir>","plots")'
#include <sPhenixStyle.C>

#include <TCanvas.h>
#include <TGraph.h>
#include <TH1F.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TSystem.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

int note_iter_npnf_v2( const std::string & scandir = "",
                       const std::string & outdir = "plots" )
{
    SetsPhenixStyle();
    gSystem -> Exec( Form( "mkdir -p %s", outdir.c_str() ) );
    const int k_n[3] = { 2, 3, 4 };
    const char * k_tab[5] = { "sigma_sim", "sigma_data", "sigma_bin-by-bin", "sigma_conv", "<x_J>" };
    const char * k_lab[4] = { "#sigma_{sim}", "#sigma_{data}", "#sigma_{bin-by-bin}", "#sigma_{conv}" };
    const int k_col[4] = { kAzure + 2, kRed + 1, kGreen + 3, kBlack };
    const int k_mrk[4] = { 24, 25, 27, 20 };
    const char * k_cl[4] = { "0-10%", "10-30%", "30-50%", "50-90%" };

    // value of row n, column n of the table whose header line starts with tab
    auto read_val = [&]( const std::string & fn, const char * tab, int n, double & val ) -> bool
    {
        std::ifstream in( fn ); if ( !in ) return false;
        std::string line; bool intab = false;
        while ( std::getline( in, line ) )
        {
            if ( line.rfind( tab, 0 ) == 0 ) { intab = true; continue; }
            if ( !intab ) continue;
            std::stringstream ss( line ); int row = 0; if ( !( ss >> row ) ) continue;
            if ( row != n ) continue;
            double v = 0; for ( int k = 1; k <= n; ++k ) ss >> v;
            val = v; return true;
        }
        return false;
    };

    for ( int c = 0; c < 4; ++c )
    {
        TGraph * g[5]; for ( int t = 0; t < 5; ++t ) g[t] = new TGraph();
        for ( int i = 0; i < 3; ++i )
        {
            const std::string fn = Form( "%s/np%d/perbin/c%d.txt", scandir.c_str(), k_n[i], c );
            for ( int t = 0; t < 5; ++t )
            {
                double v = 0; if ( !read_val( fn, k_tab[t], k_n[i], v ) ) { std::cout << "note_iter_npnf_v2 - no " << k_tab[t] << " in " << fn << std::endl; return 1; }
                g[t] -> SetPoint( i, k_n[i], v );
            }
        }
        auto * cv = new TCanvas( Form( "c_iter_npnf_%d", c ), "", 500, 700 );
        auto * p1 = new TPad( "p1", "", 0, 0.30, 1, 1 ); p1 -> SetBottomMargin( 0.02 ); p1 -> Draw();
        auto * p2 = new TPad( "p2", "", 0, 0, 1, 0.30 ); p2 -> SetTopMargin( 0.02 ); p2 -> SetBottomMargin( 0.35 ); p2 -> Draw();
        p1 -> cd();
        double ymax = 0; for ( int t = 0; t < 4; ++t ) for ( int i = 0; i < 3; ++i ) ymax = std::max( ymax, g[t] -> GetPointY( i ) );
        auto * fr = p1 -> DrawFrame( 1.5, 0, 4.5, 2.3 * ymax );
        fr -> SetYTitle( "relative uncertainty [%]" ); fr -> GetXaxis() -> SetLabelSize( 0 ); fr -> GetXaxis() -> SetNdivisions( 3 );
        auto * lg = new TLegend( 0.19, 0.53, 0.75, 0.65 ); lg -> SetNColumns( 2 ); lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextSize( 0.04 );
        for ( int t = 0; t < 4; ++t )
        {
            g[t] -> SetMarkerStyle( k_mrk[t] ); g[t] -> SetMarkerColor( k_col[t] ); g[t] -> SetLineColor( k_col[t] ); g[t] -> SetLineWidth( 2 );
            g[t] -> Draw( "PL SAME" ); lg -> AddEntry( g[t], k_lab[t], "pl" );
        }
        lg -> Draw();
        TLatex tl; tl.SetNDC(); tl.SetTextSize( 0.045 );
        tl.DrawLatex( 0.19, 0.88, "#it{#bf{sPHENIX}} Internal" );
        tl.SetTextSize( 0.036 );
        tl.DrawLatex( 0.19, 0.83, "Au+Au #sqrt{s_{NN}} = 200 GeV" );
        tl.DrawLatex( 0.19, 0.78, Form( "anti-k_{t} R = 0.3, %s", k_cl[c] ) );
        tl.DrawLatex( 0.19, 0.73, "30 < p_{T,1} < 43.2 GeV, p_{T,2} > 10.1 GeV" );
        tl.DrawLatex( 0.19, 0.68, "prior pass = final pass iterations" );
        p1 -> RedrawAxis();
        p2 -> cd();
        double lo = 1, hi = 0; for ( int i = 0; i < 3; ++i ) { lo = std::min( lo, g[4] -> GetPointY( i ) ); hi = std::max( hi, g[4] -> GetPointY( i ) ); }
        lo = std::floor( ( lo - 0.01 ) / 0.05 ) * 0.05; hi = std::ceil( ( hi + 0.01 ) / 0.05 ) * 0.05;
        auto * fr2 = p2 -> DrawFrame( 1.5, lo, 4.5, hi );
        fr2 -> SetXTitle( "Bayesian iterations" ); fr2 -> SetYTitle( "#LTx_{J}#GT" );
        fr2 -> GetXaxis() -> SetLabelSize( 0.11 ); fr2 -> GetXaxis() -> SetTitleSize( 0.12 ); fr2 -> GetXaxis() -> SetTitleOffset( 1.2 ); fr2 -> GetXaxis() -> SetNdivisions( 3 );
        fr2 -> GetYaxis() -> SetLabelSize( 0.10 ); fr2 -> GetYaxis() -> SetTitleSize( 0.11 ); fr2 -> GetYaxis() -> SetTitleOffset( 0.65 ); fr2 -> GetYaxis() -> SetNdivisions( 503 );
        g[4] -> SetMarkerStyle( 20 ); g[4] -> SetLineWidth( 2 ); g[4] -> Draw( "PL SAME" );
        p2 -> RedrawAxis();
        const std::string fn = Form( "%s/iterscan_npnf_cent%d.pdf", outdir.c_str(), c );
        cv -> SaveAs( fn.c_str() ); std::cout << "Wrote " << fn << std::endl;
    }
    return 0;
}

#endif
