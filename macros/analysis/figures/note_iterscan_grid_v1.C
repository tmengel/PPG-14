// note_iterscan_grid_v1.C (PPG-14, 2026-12-21): <x_J> and the x_J distribution of the projection as a function of the number of
// Bayes iterations, from the grid written by crosschecks/iterscan_npnf_run_all_v2.sh (prior_scheme_scan_v6.C, N = 2 run:
// <scandir>/np2/perbin/c<c>.root with h_mean_xj (x = N_f, y = N_p), h_stat_mean_xj / h_stat_mean_xj_sim (row N_p = 2) and h_xj_np<p>_nf<f>).
// J. Nagle's final review, check 1: the dependence of the result on the number of iterations with the final response.
// Shown: closed markers = same number in both passes (N_p = N_f = N); open markers = prior pass fixed at 2, N_f = N, with the
// statistical uncertainty (data toys with the prior re-derived (+) response toys). The nominal is N_p = N_f = 2.
// These are projections (no binning correction), like the refold and the closures.
// Output: <outdir>/iterscan_meanxj.pdf, <outdir>/iterscan_xj_cent<c>.pdf, <outdir>/iterscan_grid.txt (also the size of the
// change to N = 3 and N = 1 per x_J bin and on <x_J>, the "iteration term" if one is assigned).
//   root -l -b -q 'note_iterscan_grid_v1.C("<scandir>","<outdir>")'
#ifndef _NOTE_ITERSCAN_GRID_V1_C_
#define _NOTE_ITERSCAN_GRID_V1_C_

#include <sPhenixStyle.C>

#include <TCanvas.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TSystem.h>

#include <cmath>
#include <fstream>
#include <iostream>
#include <string>

int note_iterscan_grid_v1( const std::string & scandir = "iterscan"
                         , const std::string & outdir  = "plots/iterscan_grid_v1" )
{
    SetsPhenixStyle();
    gSystem -> Exec( ( "mkdir -p " + outdir ).c_str() );
    const int k_ncls = 4, k_nmax = 10, k_np = 2, k_first = 9, k_nx = 7;   // x_J bins 9-15 of the 15-bin axis = 0.28-1
    const char * cls[k_ncls] = { "0-10 %", "10-30 %", "30-50 %", "50-90 %" };
    const int col[k_ncls] = { kBlack, kAzure + 2, kRed + 1, kGreen + 3 };
    const int mk[k_ncls] = { 20, 21, 33, 34 }, mko[k_ncls] = { 24, 25, 27, 28 };
    std::ofstream txt( outdir + "/iterscan_grid.txt" );
    txt << "note_iterscan_grid_v1: scan " << scandir << " (projection, no binning correction; nominal N_p = N_f = 2)\n";

    auto label = [ ]( double x, double y, const std::string & s, double size = 0.04 )
    {
        TLatex l; l.SetNDC(); l.SetTextFont( 42 ); l.SetTextSize( size ); l.DrawLatex( x, y, s.c_str() );
    };

    auto * c_mean = new TCanvas( "c_iterscan_meanxj", "", 500, 500 );
    auto * fr = c_mean -> DrawFrame( 0.5, 0.36, k_nmax + 0.5, 1.02, ";Iterations N;#LTx_{J}#GT" );
    fr -> GetXaxis() -> SetNdivisions( 510 );
    auto * leg = new TLegend( 0.62, 0.19, 0.93, 0.39 ); leg -> SetBorderSize( 0 ); leg -> SetFillStyle( 0 ); leg -> SetTextSize( 0.035 );
    TH1D * h_xj[k_ncls][k_nmax + 1] = { { nullptr } };
    for ( int c = 0; c < k_ncls; ++c )
    {
        const std::string fn = scandir + Form( "/np%d/perbin/c%d.root", k_np, c );
        auto * f = TFile::Open( fn.c_str() );
        if ( !f || f -> IsZombie() ) { std::cout << "ERROR: cannot open " << fn << std::endl; return 1; }
        auto * h_mean = dynamic_cast< TH2D * >( f -> Get( "h_mean_xj" ) );
        auto * h_sd = dynamic_cast< TH2D * >( f -> Get( "h_stat_mean_xj" ) );
        auto * h_ss = dynamic_cast< TH2D * >( f -> Get( "h_stat_mean_xj_sim" ) );
        if ( !h_mean || !h_sd || !h_ss ) { std::cout << "ERROR: grid histograms missing in " << fn << std::endl; return 1; }
        auto * g_diag = new TGraphErrors(); auto * g_np2 = new TGraphErrors();
        txt << "\nAu+Au " << cls[c] << "\n  N   <x_J>(N_p = N_f = N)   <x_J>(N_p = 2, N_f = N) +- stat\n";
        for ( int n = 1; n <= k_nmax; ++n )
        {
            const double md = h_mean -> GetBinContent( n, n ), m2 = h_mean -> GetBinContent( n, k_np );
            const double e2 = std::hypot( h_sd -> GetBinContent( n, k_np ), h_ss -> GetBinContent( n, k_np ) );
            g_diag -> SetPoint( n - 1, n - 0.08, md ); g_np2 -> SetPoint( n - 1, n + 0.08, m2 ); g_np2 -> SetPointError( n - 1, 0, e2 );
            txt << Form( "  %2d  %.4f                 %.4f +- %.4f\n", n, md, m2, e2 );
            h_xj[c][n] = dynamic_cast< TH1D * >( f -> Get( Form( "h_xj_np%d_nf%d", n, n ) ) );
            if ( !h_xj[c][n] ) { std::cout << "ERROR: no h_xj_np" << n << "_nf" << n << " in " << fn << std::endl; return 1; }
            h_xj[c][n] -> SetDirectory( nullptr );
        }
        // size of the change of one iteration more / less in both passes
        txt << "  change of the x_J distribution, N = 3 and N = 1 against N = 2, % per x_J bin (0.28-1):\n   N = 3:";
        for ( int b = 0; b < k_nx; ++b ) txt << Form( " %+6.1f", 100 * ( h_xj[c][3] -> GetBinContent( k_first + b ) / h_xj[c][2] -> GetBinContent( k_first + b ) - 1 ) );
        txt << "\n   N = 1:";
        for ( int b = 0; b < k_nx; ++b ) txt << Form( " %+6.1f", 100 * ( h_xj[c][1] -> GetBinContent( k_first + b ) / h_xj[c][2] -> GetBinContent( k_first + b ) - 1 ) );
        txt << Form( "\n  on <x_J>: N = 3 %+.4f, N = 1 %+.4f, N = 4 %+.4f, N = 6 %+.4f\n", h_mean -> GetBinContent( 3, 3 ) - h_mean -> GetBinContent( 2, 2 ),
                     h_mean -> GetBinContent( 1, 1 ) - h_mean -> GetBinContent( 2, 2 ), h_mean -> GetBinContent( 4, 4 ) - h_mean -> GetBinContent( 2, 2 ),
                     h_mean -> GetBinContent( 6, 6 ) - h_mean -> GetBinContent( 2, 2 ) );
        g_diag -> SetMarkerStyle( mk[c] ); g_diag -> SetMarkerColor( col[c] ); g_diag -> SetLineColor( col[c] );
        g_np2 -> SetMarkerStyle( mko[c] ); g_np2 -> SetMarkerColor( col[c] ); g_np2 -> SetLineColor( col[c] );
        c_mean -> cd(); g_diag -> Draw( "PL same" ); g_np2 -> Draw( "P same" );
        leg -> AddEntry( g_diag, cls[c], "p" );
        f -> Close();
    }
    c_mean -> cd(); leg -> Draw();
    label( 0.20, 0.88, "#it{#bf{sPHENIX}} Internal", 0.045 );
    label( 0.20, 0.83, "Au+Au #sqrt{s_{NN}} = 200 GeV, anti-k_{t} R = 0.3" );
    label( 0.20, 0.78, "closed: N in both passes; open: prior pass 2, final pass N", 0.03 );
    label( 0.20, 0.74, "projection, x_{J} > 0.28; nominal N = 2", 0.03 );
    c_mean -> RedrawAxis();
    c_mean -> SaveAs( ( outdir + "/iterscan_meanxj.pdf" ).c_str() );
    std::cout << "Wrote " << outdir << "/iterscan_meanxj.pdf" << std::endl;

    const int nshow = 5, show[nshow] = { 1, 2, 3, 4, 6 };
    const int scol[nshow] = { kAzure + 2, kBlack, kRed + 1, kGreen + 3, kViolet - 1 }, smk[nshow] = { 24, 20, 25, 27, 28 };
    for ( int c = 0; c < k_ncls; ++c )
    {
        auto * cx = new TCanvas( Form( "c_iterscan_xj_cent%d", c ), "", 500, 500 );
        double ymax = 0; for ( int s = 0; s < nshow; ++s ) ymax = std::max( ymax, h_xj[c][show[s]] -> GetMaximum() );
        cx -> DrawFrame( 0.28, 0, 1.0, 2.2 * ymax, ";x_{J};(1/N_{pair}) dN_{pair}/dx_{J}" );
        auto * lx = new TLegend( 0.20, 0.53, 0.55, 0.72 ); lx -> SetBorderSize( 0 ); lx -> SetFillStyle( 0 ); lx -> SetTextSize( 0.035 );
        for ( int s = 0; s < nshow; ++s )
        {
            auto * h = h_xj[c][show[s]];
            h -> SetMarkerStyle( smk[s] ); h -> SetMarkerColor( scol[s] ); h -> SetLineColor( scol[s] );
            if ( show[s] != 2 ) for ( int b = 1; b <= h -> GetNbinsX(); ++b ) h -> SetBinError( b, 0 );   // toy errors exist for the row N_p = 2 only
            h -> Draw( show[s] == 2 ? "PE same" : "P HIST same" );
            lx -> AddEntry( h, Form( "N = %d%s", show[s], show[s] == 2 ? " (nominal)" : "" ), "p" );
        }
        lx -> Draw();
        label( 0.20, 0.88, "#it{#bf{sPHENIX}} Internal", 0.045 );
        label( 0.20, 0.83, Form( "Au+Au #sqrt{s_{NN}} = 200 GeV, %s", cls[c] ) );
        label( 0.20, 0.78, "N iterations in both passes; projection", 0.03 );
        label( 0.20, 0.74, "bars: statistical, N = 2", 0.03 );
        cx -> RedrawAxis();
        cx -> SaveAs( ( outdir + Form( "/iterscan_xj_cent%d.pdf", c ) ).c_str() );
        std::cout << "Wrote " << outdir << Form( "/iterscan_xj_cent%d.pdf", c ) << std::endl;
    }
    txt.close();
    std::cout << "Wrote " << outdir << "/iterscan_grid.txt" << std::endl;
    return 0;
}

#endif
