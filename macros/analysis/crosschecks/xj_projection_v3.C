// xj_projection_v3.C (PPG-14, 2026-12-18): normalisation of xj_projection_v1/v2.C corrected. The stored histograms are not counts:
// createResponse_exclusive_v2_AA.cxx divides h_xj_truth by the bin width once (histo_opps::normalize_histo) and h_truth_xj twice
// (normalize_histo, then Scale( 1 / h_linear_truth_xj integral, "width" )). v1 / v2 treated both as counts and divided by the width
// again, so the direct histogram carried one more factor 1 / width than the projected one: with x_J bins whose width grows with x_J
// this made the projection look more balanced than the direct fill (ratio rising by the bin-width ratio 1.2 per bin, <x_J> +0.034 to
// +0.041), opposite to the direct-unfolding check on data. v3 turns both back into counts first (projected x width, direct x width^2)
// and then normalises each to unit area from xj_lo. Result: projected - direct <x_J> = -0.020 / -0.020 / -0.021 / -0.020.
//   root -l -b -q 'xj_projection_v3.C("<run dir>","<outdir>","nominal",0.30)'
// Driver: xj_projection_run_v2.sh. v2 header follows.
// xj_projection_v2.C (PPG-14, 2026-12-17): xj_projection_v1.C with the legend of the 12-17 note figure (xj_projection_filled_truth.pdf)
// kept inside the pad: smaller text, wider box. Numbers and the .txt body are those of v1. old_look = true draws the v1 legend.
//   root -l -b -q 'xj_projection_v2.C("<run dir>","<outdir>","nominal",0.30,false)'
// Driver: xj_projection_run_v1.sh. v1 header follows.
// xj_projection_v1.C (ppg14 lead 26, 2026-12-15; Tanner's order of 12-15 ~02:00: finite-binning (pT1, pT2) -> x_J projection).
// First, cheap step: the truth x_J of the simulation filled directly (pT2 / pT1 per pair, h_truth_xj) against the x_J projected
// from the binned truth (pT1, pT2) histogram as the analysis does (histo_opps::project_xj, h_xj_truth), same events, same
// leading window (30-43.2 GeV), per class. Both from response_matrices/response_matrix_AA_cent_<c>_r03_<sys>.root of a run
// directory (sys = nominal: with the prior weights of the result; PRIMER2_nominal: PYTHIA shape). Each normalised to unit sum over
// the x_J bins from xj_lo. Output: <outdir>/xj_projection_<sys>.pdf (top: both, bottom: projected / direct) and .txt.
//   (v1) root -l -b -q 'xj_projection_v1.C("<run dir>","<outdir>","nominal")'
#ifndef _XJ_PROJECTION_V3_C_
#define _XJ_PROJECTION_V3_C_

#include <sPhenixStyle.C>

#include <TCanvas.h>
#include <TFile.h>
#include <TH1D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TSystem.h>

#include <cmath>
#include <fstream>
#include <iostream>

int xj_projection_v3( const std::string & rundir = "", const std::string & outdir = "plots", const std::string & sys = "nominal", const double xj_lo = 0.30, const bool old_look = false )
{
    SetsPhenixStyle();
    const char * cl[4] = { "0-10 %", "10-30 %", "30-50 %", "50-90 %" };
    gSystem -> Exec( Form( "mkdir -p %s", outdir.c_str() ) );
    std::ofstream txt( outdir + "/xj_projection_" + sys + ".txt" );
    txt << "# xj_projection_v3.C (stored width factors undone) " << rundir << " " << sys << ": truth x_J direct (h_truth_xj) and projected from binned (pT1, pT2) (h_xj_truth), unit area from x_J " << xj_lo << "\n";
    auto * c_proj = new TCanvas( "c_proj", "", 1600, 620 );
    for ( int c = 0; c < 4; ++c )
    {
        auto * f = TFile::Open( Form( "%s/response_matrices/response_matrix_AA_cent_%d_r03_%s.root", rundir.c_str(), c, sys.c_str() ) );
        if ( !f || f -> IsZombie() ) { std::cerr << "missing response file of class " << c << std::endl; return 1; }
        auto * hd = (TH1D *) f -> Get( "h_truth_xj" ); auto * hp = (TH1D *) f -> Get( "h_xj_truth" );
        if ( !hd || !hp ) { std::cerr << "missing histograms" << std::endl; return 1; }
        hd = (TH1D *) hd -> Clone( Form( "h_direct_%d", c ) ); hp = (TH1D *) hp -> Clone( Form( "h_projected_%d", c ) );
        hd -> SetDirectory( nullptr ); hp -> SetDirectory( nullptr );
        const int b0 = hd -> FindBin( xj_lo + 1e-4 ), nb = hd -> GetNbinsX();
        for ( int b = 1; b <= nb; ++b )   // v3: back to counts (up to a constant): projected x width, direct x width^2
        {
            const double w = hd -> GetBinWidth( b );
            hp -> SetBinContent( b, hp -> GetBinContent( b ) * w ); hp -> SetBinError( b, hp -> GetBinError( b ) * w );
            hd -> SetBinContent( b, hd -> GetBinContent( b ) * w * w ); hd -> SetBinError( b, hd -> GetBinError( b ) * w * w );
        }
        for ( auto * h : { hd, hp } )
        {
            double s = 0; for ( int b = b0; b <= nb; ++b ) s += h -> GetBinContent( b );
            for ( int b = 1; b <= nb; ++b )
            {
                const double w = h -> GetBinWidth( b ) * s;
                if ( b < b0 || s <= 0 ) { h -> SetBinContent( b, 0 ); h -> SetBinError( b, 0 ); continue; }
                h -> SetBinContent( b, h -> GetBinContent( b ) / w ); h -> SetBinError( b, h -> GetBinError( b ) / w );
            }
        }
        auto * hr = (TH1D *) hp -> Clone( Form( "h_ratio_%d", c ) ); hr -> SetDirectory( nullptr );
        double md = 0, mp = 0, sd = 0, sp = 0;
        for ( int b = b0; b <= nb; ++b )
        {
            const double d = hd -> GetBinContent( b ), p = hp -> GetBinContent( b ), w = hd -> GetBinWidth( b ), x = hd -> GetBinCenter( b );
            hr -> SetBinContent( b, d > 0 ? p / d : 0 ); hr -> SetBinError( b, 0 );   // same events: no independent error
            md += d * w * x; sd += d * w; mp += p * w * x; sp += p * w;
            txt << "class " << c << " xJ " << hd -> GetBinLowEdge( b ) << "-" << hd -> GetBinLowEdge( b + 1 ) << " direct " << d << " projected " << p << " ratio " << ( d > 0 ? p / d : 0 ) << "\n";
        }
        txt << "class " << c << " <xJ> (bin centres) direct " << md / sd << " projected " << mp / sp << "\n";
        c_proj -> cd();
        const double x0 = 0.04 + 0.24 * c, x1 = x0 + 0.24;
        auto * p1 = new TPad( Form( "p1_%d", c ), "", x0, 0.36, x1, 1.0 ); p1 -> SetBottomMargin( 0.02 ); p1 -> SetLeftMargin( 0.20 ); p1 -> SetRightMargin( 0.03 ); p1 -> Draw();
        auto * p2 = new TPad( Form( "p2_%d", c ), "", x0, 0.0, x1, 0.36 ); p2 -> SetTopMargin( 0.03 ); p2 -> SetBottomMargin( 0.33 ); p2 -> SetLeftMargin( 0.20 ); p2 -> SetRightMargin( 0.03 ); p2 -> Draw();
        p1 -> cd();
        auto * fr = p1 -> DrawFrame( xj_lo, 0, 1.0, 1.9 * std::max( hd -> GetMaximum(), hp -> GetMaximum() ), ";x_{J};(1/N) dN/dx_{J}" );
        fr -> GetXaxis() -> SetLabelSize( 0 ); fr -> GetYaxis() -> SetTitleSize( 0.06 ); fr -> GetYaxis() -> SetLabelSize( 0.055 ); fr -> GetYaxis() -> SetTitleOffset( 1.5 );
        hd -> SetLineColor( kAzure + 2 ); hd -> SetLineWidth( 2 ); hd -> Draw( "HIST SAME" );
        hp -> SetMarkerStyle( 24 ); hp -> SetMarkerColor( kRed + 1 ); hp -> SetLineColor( kRed + 1 ); hp -> Draw( "P SAME" );
        TLatex t; t.SetNDC(); t.SetTextSize( 0.055 );
        t.DrawLatex( 0.24, 0.90, "#it{#bf{sPHENIX}} Simulation" );
        t.SetTextSize( 0.047 );
        t.DrawLatex( 0.24, 0.84, Form( "PYTHIA 8 in Au+Au, %s", cl[c] ) );
        t.DrawLatex( 0.24, 0.78, "truth anti-k_{t} R = 0.3" );
        t.DrawLatex( 0.24, 0.72, "leading 30-43.2 GeV" );
        auto * lg = old_look ? new TLegend( 0.24, 0.56, 0.9, 0.70 ) : new TLegend( 0.24, 0.57, 0.95, 0.70 );
        lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextSize( old_look ? 0.045 : 0.038 );   // v2: 0.045 clipped the second entry at the pad edge
        lg -> AddEntry( hd, "x_{J} filled per pair", "l" ); lg -> AddEntry( hp, "projected from (p_{T,1}, p_{T,2}) bins", "p" ); lg -> Draw();
        p2 -> cd();
        auto * fr2 = p2 -> DrawFrame( xj_lo, 0.5, 1.0, 1.5, ";x_{J};projected / direct" );
        fr2 -> GetXaxis() -> SetTitleSize( 0.11 ); fr2 -> GetXaxis() -> SetLabelSize( 0.10 ); fr2 -> GetYaxis() -> SetTitleSize( 0.10 ); fr2 -> GetYaxis() -> SetLabelSize( 0.09 );
        fr2 -> GetYaxis() -> SetTitleOffset( 0.9 ); fr2 -> GetYaxis() -> SetNdivisions( 505 );
        auto * l1 = new TLine( xj_lo, 1, 1, 1 ); l1 -> SetLineStyle( 2 ); l1 -> SetLineColor( kGray + 2 ); l1 -> Draw();
        hr -> SetMarkerStyle( 20 ); hr -> SetMarkerColor( kBlack ); hr -> Draw( "P SAME" );
        p2 -> RedrawAxis();
    }
    const std::string out = outdir + "/xj_projection_" + sys + ".pdf";
    c_proj -> SaveAs( out.c_str() );
    std::cout << "Wrote " << out << std::endl;
    return 0;
}

#endif
