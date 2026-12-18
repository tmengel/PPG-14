// note_closure_full_aajes_v2.C (ppg14 worker 3, 2026-12-17): note figure closure_FULL_cent<c>.pdf for the nominal A2W_AAJES_IS.
// Full closure: the simulation unfolded (2 Bayes iterations, index 1) with its own response against its truth, x_J projection of
// the measurement region (30.0 < pT,1 < 43.2 GeV), with the ratio. Ratio 1 by construction up to the prior and the weights.
// Closure section of crosschecks/overview_plots_lead26_v2.C (FULL only), pointed at the outputs of condor/analysis/closure_full_v1.sh.
// Inputs: closuredir/cent<c>/response_matrices/response_matrix_AA_cent_<c>_r03_FULL_nominal.root; binning config of the nominal.
// Output: outdir/closure_FULL_cent<c>.pdf and outdir/closure_FULL_ratios.txt.
// v2 (PPG-14 port, 2026-12-17): only the status word changes; argument status = "Simulation" (default, MC-only figure) or
// "Internal" (the look of v1 and of the note figure of 2026-12-17). Numbers and ratios are those of v1.
// Run with macros/analysis/unfolding of full-analysis in ROOT_INCLUDE_PATH:
//   root -l -b -q 'note_closure_full_aajes_v2.C("<closuredir>", "<config>", "<outdir>", "Simulation")'
#ifndef _NOTE_CLOSURE_FULL_AAJES_V2_C_
#define _NOTE_CLOSURE_FULL_AAJES_V2_C_

#include "read_binning.h"
#include "histo_opps.h"

#include <sPhenixStyle.C>

#include <TCanvas.h>
#include <TFile.h>
#include <TGraph.h>
#include <TGraphAsymmErrors.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TSystem.h>

#include <algorithm>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

int note_closure_full_aajes_v2( const std::string & closuredir = "",
                                const std::string & config = "",
                                const std::string & outdir = "plots",
                                const std::string & status = "Simulation" )
{
    SetsPhenixStyle();
    gSystem -> Exec( Form( "mkdir -p %s", outdir.c_str() ) );
    const char * k_cls[4] = { "0-10%", "10-30%", "30-50%", "50-90%" }; const double k_xmin = 0.281;
    int id = 0;
    auto head = [&]( const std::string & l2, const std::string & l3 )
    {
        TLatex l; l.SetNDC(); l.SetTextFont( 42 ); l.SetTextSize( 0.05 ); l.DrawLatex( 0.20, 0.88, ( "#it{#bf{sPHENIX}} " + status ).c_str() );
        l.SetTextSize( 0.036 ); l.DrawLatex( 0.20, 0.83, l2.c_str() ); l.DrawLatex( 0.20, 0.785, "anti-k_{t} R = 0.3, 30.0 < p_{T,1} < 43.2 GeV" );
        l.DrawLatex( 0.20, 0.74, l3.c_str() );
    };
    auto points = [&]( TH1 * h, int col, int mk ) -> TGraphAsymmErrors *
    {
        auto * g = new TGraphAsymmErrors();
        for ( int b = 1; b <= h -> GetNbinsX(); ++b )
        {
            if ( h -> GetBinCenter( b ) < k_xmin || h -> GetBinContent( b ) <= 0 ) continue;
            const int n = g -> GetN(); g -> SetPoint( n, h -> GetBinCenter( b ), h -> GetBinContent( b ) ); g -> SetPointError( n, 0, 0, h -> GetBinError( b ), h -> GetBinError( b ) );
        }
        g -> SetMarkerStyle( mk ); g -> SetMarkerColor( col ); g -> SetLineColor( col ); g -> SetLineWidth( 2 ); g -> SetMarkerSize( 1.1 ); return g;
    };
    read_binning rb( config.c_str() ); const int nb = rb.get_nbins(); float fpt[64], fxj[64]; rb.get_pt_bins( fpt ); rb.get_xj_bins( fxj );
    std::vector< double > ptb( nb + 1 ), xjb( nb + 1 ); for ( int i = 0; i <= nb; ++i ) { ptb[i] = fpt[i]; xjb[i] = fxj[i]; }
    const int sub_bin = rb.get_measure_subleading_bin(), l0 = rb.get_measure_region( 1 ), l1 = rb.get_measure_region( 2 );
    auto get_xj = [&]( TFile * f, const char * hist ) -> TH1D *
    {
        TH1D * hf = (TH1D *) f -> Get( hist ); if ( !hf ) return nullptr; ++id;
        TH2D * h2 = new TH2D( Form( "h2_%d", id ), "", nb, ptb.data(), nb, ptb.data() ); h2 -> SetDirectory( 0 );
        for ( int ib = 0; ib < nb * nb; ++ib ) h2 -> SetBinContent( h2 -> GetBin( ib / nb + 1, ib % nb + 1 ), hf -> GetBinContent( ib + 1 ) );
        TH1D * hx = new TH1D( Form( "hx_%d", id ), "", nb, xjb.data() ); hx -> SetDirectory( 0 ); histo_opps::project_xj( h2, hx, nb, l0, l1, sub_bin, nb - 2 ); delete h2;
        double n = 0; for ( int b = 1; b <= nb; ++b ) n += hx -> GetBinContent( b );
        for ( int b = 1; b <= nb; ++b ) { hx -> SetBinContent( b, n > 0 ? hx -> GetBinContent( b ) / n / hx -> GetBinWidth( b ) : 0 ); hx -> SetBinError( b, 0 ); }
        return hx;
    };
    std::ofstream txt( outdir + "/closure_FULL_ratios.txt" );
    txt << "# note_closure_full_aajes_v2.C: full closure, unfolded / truth per x_J bin above 0.28" << std::endl;
    int nmade = 0;
    for ( int c = 0; c < 4; ++c )
    {
        auto * f = TFile::Open( Form( "%s/cent%d/response_matrices/response_matrix_AA_cent_%d_r03_FULL_nominal.root", closuredir.c_str(), c, c ) );
        if ( !f || f -> IsZombie() ) { std::cout << "no closure file " << c << std::endl; continue; }
        TH1D * ht = get_xj( f, "h_truth_flat_pt1pt2" ), * hu = get_xj( f, "h_flat_unfold_pt1pt2_1" ); if ( !ht || !hu ) { std::cout << "closure histograms missing " << c << std::endl; continue; }
        auto * cv = new TCanvas( Form( "c_closure_FULL_%d", c ), "", 500, 700 );
        auto * p1 = new TPad( "p1", "", 0, 0.30, 1, 1 ); p1 -> SetBottomMargin( 0.02 ); p1 -> Draw(); auto * p2 = new TPad( "p2", "", 0, 0, 1, 0.30 ); p2 -> SetTopMargin( 0.02 ); p2 -> SetBottomMargin( 0.35 ); p2 -> Draw();
        p1 -> cd(); double ymax = 0; for ( int b = 1; b <= nb; ++b ) if ( ht -> GetBinCenter( b ) > k_xmin ) ymax = std::max( ymax, std::max( ht -> GetBinContent( b ), hu -> GetBinContent( b ) ) );
        auto * fr = p1 -> DrawFrame( 0.25, 0, 1.0, 1.9 * ymax, ";x_{J};(1/#it{N}_{pair}) d#it{N}_{pair}/d#it{x}_{J}" ); fr -> GetXaxis() -> SetLabelSize( 0 ); fr -> GetXaxis() -> SetNdivisions( 505 );
        ht -> SetLineColor( kAzure + 2 ); ht -> SetFillColorAlpha( kAzure + 2, 0.35 ); ht -> GetXaxis() -> SetRangeUser( 0.281, 0.999 ); ht -> Draw( "hist same" );
        auto * gu = points( hu, kBlack, 24 ); gu -> Draw( "P same" );
        head( Form( "PYTHIA 8 + HIJING embedding, %s", k_cls[c] ), "full closure, 2 iterations" );
        auto * lg = new TLegend( 0.20, 0.60, 0.93, 0.71 ); lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextSize( 0.036 ); lg -> AddEntry( ht, "truth", "f" ); lg -> AddEntry( gu, "unfolded simulation", "p" ); lg -> Draw();
        p1 -> RedrawAxis();
        p2 -> cd(); auto * fr2 = p2 -> DrawFrame( 0.25, 0.7, 1.0, 1.3, ";x_{J};unfolded / truth" ); fr2 -> GetXaxis() -> SetNdivisions( 505 ); fr2 -> GetYaxis() -> SetNdivisions( 505 );
        fr2 -> GetXaxis() -> SetLabelSize( 0.11 ); fr2 -> GetXaxis() -> SetTitleSize( 0.12 ); fr2 -> GetYaxis() -> SetLabelSize( 0.10 ); fr2 -> GetYaxis() -> SetTitleSize( 0.10 ); fr2 -> GetYaxis() -> SetTitleOffset( 0.7 );
        auto * un = new TLine( 0.25, 1, 1.0, 1 ); un -> SetLineStyle( 2 ); un -> SetLineColor( kGray + 2 ); un -> Draw();
        auto * gr = new TGraph(); txt << "closure FULL " << k_cls[c] << " unfolded / truth:";
        for ( int b = 1; b <= nb; ++b ) { const double t = ht -> GetBinContent( b ); if ( ht -> GetBinCenter( b ) < k_xmin || t <= 0 ) continue; gr -> SetPoint( gr -> GetN(), ht -> GetBinCenter( b ), hu -> GetBinContent( b ) / t ); txt << " " << Form( "%.3f", hu -> GetBinContent( b ) / t ); }
        txt << std::endl; gr -> SetMarkerStyle( 24 ); gr -> Draw( "P same" ); p2 -> RedrawAxis();
        const std::string fn = Form( "%s/closure_FULL_cent%d.pdf", outdir.c_str(), c );
        cv -> SaveAs( fn.c_str() ); std::cout << "Wrote " << fn << std::endl; f -> Close(); ++nmade;
    }
    return nmade == 4 ? 0 : 1;
}

#endif
