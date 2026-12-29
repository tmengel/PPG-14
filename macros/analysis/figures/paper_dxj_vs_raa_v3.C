// paper_dxj_vs_raa_v3.C (2026-12-29, T. Mengel's third round of figure comments): v2 with
//   - the sPHENIX data legend entry on one line ("sPHENIX #Delta<x_J> at PHENIX pi0 R_AA") in its own legend above the dotted
//     zero line; the model legend stays below it;
//   - less white space: margins left 0.15, right 0.03, top 0.03, bottom 0.13 (as Fig. 4 v6), axis title offsets 1.4 / 1.7.
// Data, model points and fonts unchanged from v2 (model points and PHENIX R_AA DIGITIZED). Header of v2:
// paper_dxj_vs_raa_v2.C (2026-12-29, T. Mengel's second round of figure comments): v1 with
//   - the data point read from the published result (results/final) instead of typed in: <x_J> 0-10 % and its stat from
//     sys/unfold_sys_v3_projcorr.root (mean_cent0, mean_stat_cent0), p+p from pp/pp_final_hists_aajes_projcorr.root (mean_pp,
//     mean_stat_pp); Delta<x_J> = difference, stat in quadrature; sys = h_dmean_sys_corr bin 1 of sys/sys_corr_update_v1.root
//     (JES / JER correlated between Au+Au and p+p, recipe v13);
//   - one font size (16 px) for every text, tick lengths at the sPhenixStyle default, y range to 0.15 and the text stack moved up so
//     it clears the zero line;
//   - the data legend entry says what the point is (sPHENIX Delta<x_J> placed at the digitized PHENIX pi0 R_AA).
// The model points and the PHENIX pi0 R_AA stay DIGITIZED from J. Nagle's image (as v1). Header of v1:
// paper_dxj_vs_raa_v1.C
// Paper Fig. 5: Delta<x_J> (Au+Au 0-10 % minus p+p) against the hadron R_AA (7 < pT^h < 14 GeV).
// Remake of J. Nagle's figure (paper/dxj_vs_raa_rhic_nagle_20261223.png) in the style of the other paper figures:
// pixel fonts as Fig. 4 (600-px canvas at 0.75 \linewidth), legend inside the frame, model colors of Figs. 3-4
// (Hybrid kAzure+2, X-SCAPE kGreen+3, JEWEL kRed+1).
// Inputs:
//   - data Delta<x_J>, stat and sys: arguments (default = recipe v13, correlated JES / JER, f123_values of paper_f123_drafts_v4.C)
//   - PHENIX pi0 R_AA and all model points: DIGITIZED from J. Nagle's PNG (about +-0.005 in both coordinates); no model
//     files exist here for the Hybrid-C kappa_sc variants, X-SCAPE MATTER+LBT or JEWEL R_AA.
// Output: <outdir>/dxj_vs_raa_v1.pdf
//   root -l -b -q 'paper_dxj_vs_raa_v2.C+("<results/final>","<outdir>")'

#ifndef _PAPER_DXJ_VS_RAA_V3_C_
#define _PAPER_DXJ_VS_RAA_V3_C_

#include <sPhenixStyle.C>

#include <TBox.h>
#include <TCanvas.h>
#include <TFile.h>
#include <TGraph.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TParameter.h>
#include <TSystem.h>

#include <cmath>
#include <iostream>
#include <string>

int paper_dxj_vs_raa_v3( const std::string & resdir = "/sphenix/user/tmengel/ppg14/results/final",
                         const std::string & outdir = "plots/paper" )
{
    SetsPhenixStyle();
    // ---- data point from the published result
    auto * fa = TFile::Open( ( resdir + "/sys/unfold_sys_v3_projcorr.root" ).c_str() );
    auto * fp = TFile::Open( ( resdir + "/pp/pp_final_hists_aajes_projcorr.root" ).c_str() );
    auto * fc = TFile::Open( ( resdir + "/sys/sys_corr_update_v1.root" ).c_str() );
    if ( !fa || fa -> IsZombie() || !fp || fp -> IsZombie() || !fc || fc -> IsZombie() )
    {
        std::cout << "paper_dxj_vs_raa_v3 - cannot open the result files in " << resdir << std::endl;
        return 1;
    }
    auto par = [ ]( TFile * f, const char * n ) -> double
    {
        auto * q = dynamic_cast< TParameter< double > * >( f -> Get( n ) );
        if ( !q ) { std::cout << "paper_dxj_vs_raa_v3 - missing " << n << std::endl; return -999; }
        return q -> GetVal();
    };
    auto * h_sys = dynamic_cast< TH1 * >( fc -> Get( "h_dmean_sys_corr" ) );
    const double mu_aa = par( fa, "mean_cent0" ), st_aa = par( fa, "mean_stat_cent0" );
    const double mu_pp = par( fp, "mean_pp" ), st_pp = par( fp, "mean_stat_pp" );
    if ( !h_sys || mu_aa < -900 || st_aa < -900 || mu_pp < -900 || st_pp < -900 ) return 1;
    const double dxj = mu_aa - mu_pp, dxj_stat = std::hypot( st_aa, st_pp ), dxj_sys = h_sys -> GetBinContent( 1 );
    std::cout << "Delta<x_J> 0-10 % = " << mu_aa << " - " << mu_pp << " = " << dxj << " +- " << dxj_stat << " (stat) +- " << dxj_sys << " (sys)" << std::endl;
    gSystem -> Exec( Form( "mkdir -p %s", outdir.c_str() ) );

    const int k_font = 43, k_sz = 16;   // one font size for every text
    auto text = [ & ]( double x, double y, const char * s, int sz, int align = 13 )
    {
        TLatex l; l.SetNDC(); l.SetTextFont( k_font ); l.SetTextSize( sz ); l.SetTextAlign( align ); l.DrawLatex( x, y, s );
    };
    // model region as a filled box (legend handle = the box itself)
    auto mbox = [ ]( double x1, double x2, double y1, double y2, int col, double alpha, int style = 1001 ) -> TBox *
    {
        auto * b = new TBox( x1, y1, x2, y2 );
        b -> SetFillColorAlpha( col, alpha ); b -> SetFillStyle( style ); b -> SetLineColor( col ); b -> SetLineWidth( 2 );
        b -> Draw( "l" );
        return b;
    };

    // PHENIX pi0 R_AA, 0-10 %, 7 < pT < 14 GeV (digitized)
    const double raa = 0.201, raa_lo = 0.166, raa_hi = 0.237;

    auto * cv = new TCanvas( "c_dxj_vs_raa", "", 600, 500 );
    cv -> SetLeftMargin( 0.15 ); cv -> SetRightMargin( 0.03 ); cv -> SetTopMargin( 0.03 ); cv -> SetBottomMargin( 0.13 );
    auto * fr = new TH1D( "h_frame_raa", ";R_{AA}^{h} (7 < p_{T}^{h} < 14 GeV);#Delta#LTx_{J}#GT", 10, 0.0, 1.0 );
    fr -> SetDirectory( nullptr );
    for ( auto * a : { fr -> GetXaxis(), fr -> GetYaxis() } )
    {
        a -> SetLabelFont( k_font ); a -> SetLabelSize( k_sz ); a -> SetTitleFont( k_font ); a -> SetTitleSize( k_sz );
        a -> SetNdivisions( 505 );
    }
    fr -> GetXaxis() -> SetTitleOffset( 1.4 ); fr -> GetYaxis() -> SetTitleOffset( 1.7 );
    fr -> SetMinimum( -0.30 ); fr -> SetMaximum( 0.15 ); fr -> Draw( "AXIS" );
    TLine zero; zero.SetLineStyle( 2 ); zero.SetLineColor( kGray + 2 ); zero.DrawLine( 0, 0, 1, 0 );

    // Hybrid-C, kappa_sc scanned from 0 to 0.60 (curve) and the two tuned values (regions)
    auto * g_hyb = new TGraph();
    const double hx[] = { 0.20, 0.39, 0.50, 0.75, 1.00 }, hy[] = { -0.13, -0.10, -0.045, -0.03, 0.0 };
    for ( int i = 0; i < 5; ++i ) g_hyb -> SetPoint( i, hx[ i ], hy[ i ] );
    g_hyb -> SetLineColor( kAzure + 2 ); g_hyb -> SetLineWidth( 2 ); g_hyb -> SetLineStyle( 7 );
    g_hyb -> Draw( "L SAME" );
    auto * b_h404 = mbox( 0.320, 0.417, -0.114, -0.072, kAzure + 2, 0.40 );
    auto * b_h600 = mbox( 0.167, 0.246, -0.135, -0.115, kAzure - 4, 0.40 );
    auto * b_xsc  = mbox( 0.178, 0.237, -0.103, -0.093, kGreen + 3, 0.40 );
    auto * b_jwl  = mbox( 0.331, 0.357, -0.135, -0.108, kRed + 1,   0.40 );

    // data: grey box = sys on Delta<x_J> x R_AA uncertainty; bar = stat
    auto * b_dat = new TBox( raa_lo, dxj - dxj_sys, raa_hi, dxj + dxj_sys );
    b_dat -> SetFillColorAlpha( kGray + 1, 0.6 ); b_dat -> SetLineWidth( 0 ); b_dat -> Draw();
    auto * g_dat = new TGraphErrors( 1 );
    g_dat -> SetPoint( 0, raa, dxj ); g_dat -> SetPointError( 0, 0.0, dxj_stat );
    g_dat -> SetMarkerStyle( 20 ); g_dat -> SetMarkerSize( 1.2 ); g_dat -> SetLineWidth( 2 );
    g_dat -> SetFillColorAlpha( kGray + 1, 0.6 ); g_dat -> SetFillStyle( 1001 );
    g_dat -> Draw( "P SAME" );

    text( 0.19, 0.94, "#it{#bf{sPHENIX}} Internal", k_sz );
    text( 0.19, 0.895, "Au+Au #sqrt{s_{NN}} = 200 GeV, 0-10%", k_sz );
    text( 0.19, 0.85, "anti-k_{t} R = 0.3, 30 < p_{T,1} < 43.2 GeV, p_{T,2} > 10.1 GeV", k_sz );

    // data entry on one line, above the zero line
    auto * lg_d = new TLegend( 0.18, 0.735, 0.90, 0.795 );
    lg_d -> SetBorderSize( 0 ); lg_d -> SetFillStyle( 0 ); lg_d -> SetTextFont( k_font ); lg_d -> SetTextSize( k_sz );
    lg_d -> AddEntry( g_dat, "sPHENIX #Delta#LTx_{J}#GT at PHENIX #pi^{0} R_{AA}", "PEF" );
    lg_d -> Draw();
    // models, below the zero line
    auto * lg = new TLegend( 0.50, 0.30, 0.97, 0.575 );
    lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextFont( k_font ); lg -> SetTextSize( k_sz );
    lg -> AddEntry( g_hyb, "Hybrid, #kappa_{sc} = 0 - 0.60", "L" );
    lg -> AddEntry( b_h404, "Hybrid, #kappa_{sc} = 0.404", "F" );
    lg -> AddEntry( b_h600, "Hybrid, #kappa_{sc} = 0.60", "F" );
    lg -> AddEntry( b_xsc, "X-SCAPE (MATTER+LBT)", "F" );
    lg -> AddEntry( b_jwl, "JEWEL", "F" );
    lg -> Draw();

    cv -> RedrawAxis();
    const std::string out = outdir + "/dxj_vs_raa_v3.pdf";
    cv -> SaveAs( out.c_str() );
    std::cout << "Wrote " << out << std::endl;
    return 0;
}

#endif
