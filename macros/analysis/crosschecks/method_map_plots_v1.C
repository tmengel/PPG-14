// method_map_plots_v1.C
// Figures of the method-map deck (slides/method_map_lead25_20261214):
//  (1) the combinatoric subtraction of one data cell, redone exactly as makeUnfoldingHists_v3.C does it for the nominal
//      (eta-gap inclusive delta-phi fitted over 0-2.5 with v22 and v33 fixed to the trend at min(pT2 centre, plateau),
//      level scaled to the exclusive sideband 0.8-2.5, background = integral over 7pi/8-pi), with the numbers printed;
//  (2) the sub-leading efficiency per class (h_pt2_bin_log_correction_<c>) that divides each comb-subtracted cell.
// Inputs: the run directory of the nominal (unfolding_hists/) and its binning config. Output: PDFs in outdir.
// Read only; no input is changed.

#ifndef _METHOD_MAP_PLOTS_V1_C_
#define _METHOD_MAP_PLOTS_V1_C_

#include <sPhenixStyle.C>

#include <TCanvas.h>
#include <TEnv.h>
#include <TF1.h>
#include <TFile.h>
#include <TH1D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TBox.h>
#include <TMath.h>
#include <TSystem.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <iostream>
#include <string>

int method_map_plots_v1( const std::string & rundir = "",
                         const std::string & config = "",
                         const std::string & outdir = "plots",
                         const int lead_bin = 8,
                         const int sub_bin  = 3 )
{
    SetsPhenixStyle();
    gSystem -> Exec( Form( "mkdir -p %s", outdir.c_str() ) );

    const double edges[16] = { 7.0, 8.39655, 10.0717, 12.0812, 14.4915, 17.3829, 20.8510, 25.0103, 30.0,
                               35.9852, 43.1645, 51.7762, 62.1060, 74.4965, 89.3596, 107.193 };
    const char * cent_name[4] = { "0-10 %", "10-30 %", "30-50 %", "50-90 %" };
    const double dphicut  = 7.0 * TMath::Pi() / 8.0;
    const double fit_low  = 0.0, fit_high = 2.5;   // read_binning.h defaults (FLOW_FIT_LOW / HIGH absent in the config)
    const double zyam_low = 0.8, zyam_high = 2.5;  // sideband of the level (FLOW_NORM_MODE 1)

    TEnv env( config.c_str() );
    auto * fprob = TFile::Open( ( rundir + "/unfolding_hists/probability_hists_AA_r03.root" ).c_str() );
    if( !fprob || fprob -> IsZombie() ) { std::cout << "no probability file" << std::endl; return 1; }

    auto label = [&]( double x, double y, const std::string & l2, const std::string & l3 )
    {
        TLatex t; t.SetNDC(); t.SetTextFont( 42 );
        t.SetTextSize( 0.045 ); t.DrawLatex( x, y, "#it{#bf{sPHENIX}} Internal" );
        t.SetTextSize( 0.038 ); t.DrawLatex( x, y - 0.055, "Au+Au #sqrt{s_{NN}} = 200 GeV" );
        t.DrawLatex( x, y - 0.105, l2.c_str() );
        if( !l3.empty() ) t.DrawLatex( x, y - 0.155, l3.c_str() );
    };

    // ---- (1) comb example, one cell per class
    for( int c : { 0, 3 } )
    {
        auto * f = TFile::Open( Form( "%s/unfolding_hists/unfolding_hists_preload_AA_cent_%d_r03_nominal.root", rundir.c_str(), c ) );
        if( !f || f -> IsZombie() ) { std::cout << "no preload file for class " << c << std::endl; return 1; }
        auto * hex = (TH1D *) f -> Get( Form( "h_dphi_exclusive_%d_%d", lead_bin, sub_bin ) );
        auto * hin = (TH1D *) f -> Get( Form( "h_dphi_eta_inclusive_%d_%d", lead_bin, sub_bin ) );
        if( !hex || !hin ) { std::cout << "missing cell histograms" << std::endl; return 1; }

        double a2p0 = 0, a2p1 = 0, a3p0 = 0, a3p1 = 0;
        sscanf( env.GetValue( Form( "FLOW_A2_TREND_C%d", c ), "0:0" ), "%lf:%lf", &a2p0, &a2p1 );
        sscanf( env.GetValue( Form( "FLOW_A3_TREND_C%d", c ), "0:0" ), "%lf:%lf", &a3p0, &a3p1 );
        const double a2max = env.GetValue( Form( "FLOW_A2_TREND_MAX_C%d", c ), 1e9 );
        const double a3max = env.GetValue( Form( "FLOW_A3_TREND_MAX_C%d", c ), 1e9 );
        const double ptc   = 0.5 * ( edges[sub_bin] + edges[sub_bin + 1] );
        const double v22   = std::min( 0.5, std::max( 0.0, a2p0 + a2p1 * std::min( ptc, a2max ) ) );
        const double v33   = std::min( 0.5, std::max( 0.0, a3p0 + a3p1 * std::min( ptc, a3max ) ) );

        TF1 ffit( "ffit", "[0]*(1+2*[1]*cos(2*x)+2*[2]*cos(3*x))", fit_low, fit_high );
        ffit.SetParLimits( 0, 0, 10000 );
        ffit.SetParameters( 0, 0, 0 );
        ffit.FixParameter( 1, v22 );
        ffit.FixParameter( 2, v33 );
        hin -> Fit( &ffit, "0RlQ" );

        const int b1 = hex -> FindBin( zyam_low ), b2 = hex -> FindBin( zyam_high );
        const double side = hex -> Integral( b1, b2 ) / ( b2 - b1 + 1 );
        const double fside = ffit.Integral( zyam_low, zyam_high ) / ( zyam_high - zyam_low );
        TF1 fex( "fex", "[0]*(1+2*[1]*cos(2*x)+2*[2]*cos(3*x))", 0, TMath::Pi() );
        fex.SetParameters( ffit.GetParameter( 0 ) * side / fside, v22, v33 );

        const double nbins_diff = ( TMath::Pi() - dphicut ) / ( TMath::Pi() / 32. );
        const double bkg  = nbins_diff * fex.Integral( dphicut, TMath::Pi() ) / ( TMath::Pi() - dphicut );
        const double nwin = hex -> Integral( hex -> FindBin( dphicut ), -1 );
        auto * hp = (TH1D *) fprob -> Get( Form( "h_pt2_bin_log_correction_%d", c ) );
        const double eff = hp -> GetBinContent( std::min( lead_bin, sub_bin ) + 1 );
        const double sig = std::max( 0.0, nwin - bkg );
        std::cout << "COMB class " << c << " cell " << lead_bin << "," << sub_bin << ": v22 " << v22 << " v33 " << v33
                  << " N_window " << nwin << " B " << bkg << " S " << sig << " eff " << eff
                  << " (bin " << hp -> GetBinLowEdge( std::min( lead_bin, sub_bin ) + 1 ) << ") S/eff " << sig / eff << std::endl;

        // scaled eta-gap shape for display: inclusive histogram normalised to the exclusive sideband
        auto * hin_s = (TH1D *) hin -> Clone( "hin_s" );
        const double sin_ = hin -> Integral( b1, b2 ) / ( b2 - b1 + 1 );
        if( sin_ > 0 ) hin_s -> Scale( side / sin_ );

        TCanvas cv( Form( "c_comb_example_c%d", c ), "", 500, 500 );
        const double ymax = 2.3 * std::max( hex -> GetMaximum(), hin_s -> GetMaximum() );
        auto * fr = cv.DrawFrame( 0, 0, TMath::Pi(), ymax, ";#Delta#phi [rad];Pairs / (#pi/32)" );
        fr -> GetXaxis() -> SetNdivisions( 505 );
        TBox sb( zyam_low, 0, zyam_high, ymax * 0.50 ); sb.SetFillColorAlpha( kAzure + 2, 0.12 ); sb.Draw();
        TBox sw( dphicut, 0, TMath::Pi(), ymax * 0.50 ); sw.SetFillColorAlpha( kRed + 1, 0.15 ); sw.Draw();
        hin_s -> SetMarkerStyle( 24 ); hin_s -> SetMarkerColor( kGray + 2 ); hin_s -> SetLineColor( kGray + 2 );
        hin_s -> Draw( "PE same" );
        hex -> SetMarkerStyle( 20 ); hex -> SetMarkerColor( kBlack ); hex -> SetLineColor( kBlack );
        hex -> Draw( "PE same" );
        fex.SetLineColor( kRed + 1 ); fex.SetLineWidth( 2 ); fex.Draw( "same" );
        label( 0.19, 0.88, Form( "%s, p_{T,1} %.0f-%.0f, p_{T,2} %.1f-%.1f GeV", cent_name[c],
                                 edges[lead_bin], edges[lead_bin + 1], edges[sub_bin], edges[sub_bin + 1] ),
               Form( "B = %.0f of N = %.0f in #Delta#phi > 7#pi/8", bkg, nwin ) );
        TLegend lg( 0.19, 0.53, 0.60, 0.70 ); lg.SetBorderSize( 0 ); lg.SetFillStyle( 0 ); lg.SetTextSize( 0.033 );
        lg.AddEntry( hex, "leading + sub-leading (data)", "PE" );
        lg.AddEntry( hin_s, "|#Delta#eta| > 0.8, all partners", "PE" );
        lg.AddEntry( &fex, Form( "background, v_{2}^{2} %.3f, v_{3}^{2} %.3f", v22, v33 ), "L" );
        lg.Draw();
        cv.RedrawAxis();
        const std::string out = outdir + Form( "/comb_example_c%d_lead%d_sub%d.pdf", c, lead_bin, sub_bin );
        cv.SaveAs( out.c_str() );
        std::cout << "Wrote " << out << std::endl;
        f -> Close();
    }

    // ---- (2) sub-leading efficiency per class
    {
        TCanvas cv( "c_subleading_eff", "", 500, 500 );
        cv.SetLogx();
        auto * fr = cv.DrawFrame( 7.0, 0, 60, 1.6, ";p_{T,2}^{reco} [GeV];Sub-leading efficiency" );
        fr -> GetXaxis() -> SetMoreLogLabels();
        TLine l1( 7.0, 1, 60, 1 ); l1.SetLineStyle( 2 ); l1.SetLineColor( kGray + 2 ); l1.Draw();
        TLine l2( 10.0717, 0, 10.0717, 1.0 ); l2.SetLineStyle( 3 ); l2.SetLineColor( kGray + 2 ); l2.Draw();
        const int col[4] = { kBlack, kAzure + 2, kRed + 1, kGreen + 3 };
        const int mk[4]  = { 20, 21, 33, 34 };
        TLegend lg( 0.62, 0.18, 0.92, 0.40 ); lg.SetBorderSize( 0 ); lg.SetFillStyle( 0 ); lg.SetTextSize( 0.035 );
        for( int c = 0; c < 4; c++ )
        {
            auto * h = (TH1D *) fprob -> Get( Form( "h_pt2_bin_log_correction_%d", c ) );
            if( !h ) continue;
            h -> SetMarkerStyle( mk[c] ); h -> SetMarkerColor( col[c] ); h -> SetLineColor( col[c] );
            h -> Draw( "P same" );
            lg.AddEntry( h, cent_name[c], "P" );
            std::cout << "EFF class " << c << ":";
            for( int b = 1; b <= h -> GetNbinsX(); b++ ) std::cout << " [" << h -> GetBinLowEdge( b ) << "] " << h -> GetBinContent( b );
            std::cout << std::endl;
        }
        lg.Draw();
        label( 0.19, 0.88, "anti-k_{t} R = 0.3, minimum-bias jets", "dotted: measured p_{T,2} floor" );
        cv.RedrawAxis();
        const std::string out = outdir + "/subleading_eff_per_class.pdf";
        cv.SaveAs( out.c_str() );
        std::cout << "Wrote " << out << std::endl;
    }
    return 0;
}

#endif
