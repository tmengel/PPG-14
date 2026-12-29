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

#ifndef _PAPER_DXJ_VS_RAA_V1_C_
#define _PAPER_DXJ_VS_RAA_V1_C_

#include <sPhenixStyle.C>

#include <TBox.h>
#include <TCanvas.h>
#include <TGraph.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TSystem.h>

#include <iostream>
#include <string>

int paper_dxj_vs_raa_v1( const std::string & outdir = "plots/paper",
                         double dxj = -0.2015,
                         double dxj_stat = 0.0135,
                         double dxj_sys = 0.0535 )
{
    SetsPhenixStyle();
    gSystem -> Exec( Form( "mkdir -p %s", outdir.c_str() ) );

    const int k_font = 43;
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
    cv -> SetLeftMargin( 0.18 );
    auto * fr = new TH1D( "h_frame_raa", ";R_{AA}^{h} (7 < p_{T}^{h} < 14 GeV);#Delta#LTx_{J}#GT", 10, 0.0, 1.0 );
    fr -> SetDirectory( nullptr );
    for ( auto * a : { fr -> GetXaxis(), fr -> GetYaxis() } )
    {
        a -> SetLabelFont( k_font ); a -> SetLabelSize( 18 ); a -> SetTitleFont( k_font ); a -> SetTitleSize( 20 );
        a -> SetNdivisions( 505 );
    }
    fr -> GetXaxis() -> SetTitleOffset( 1.3 ); fr -> GetYaxis() -> SetTitleOffset( 1.8 );
    fr -> SetMinimum( -0.30 ); fr -> SetMaximum( 0.10 ); fr -> Draw( "AXIS" );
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

    text( 0.22, 0.89, "#it{#bf{sPHENIX}} Internal", 20 );
    text( 0.22, 0.835, "Au+Au #sqrt{s_{NN}} = 200 GeV, 0-10%", 17 );
    text( 0.22, 0.79, "anti-k_{t} R = 0.3, 30 < p_{T,1} < 43.2 GeV, p_{T,2} > 10.1 GeV", 17 );

    auto * lg = new TLegend( 0.50, 0.20, 0.93, 0.50 );
    lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextFont( k_font ); lg -> SetTextSize( 16 );
    lg -> AddEntry( g_dat, "Data (PHENIX #pi^{0} R_{AA})", "PEF" );
    lg -> AddEntry( g_hyb, "Hybrid, #kappa_{sc} = 0 - 0.60", "L" );
    lg -> AddEntry( b_h404, "Hybrid, #kappa_{sc} = 0.404", "F" );
    lg -> AddEntry( b_h600, "Hybrid, #kappa_{sc} = 0.60", "F" );
    lg -> AddEntry( b_xsc, "X-SCAPE (MATTER+LBT)", "F" );
    lg -> AddEntry( b_jwl, "JEWEL", "F" );
    lg -> Draw();

    cv -> RedrawAxis();
    const std::string out = outdir + "/dxj_vs_raa_v1.pdf";
    cv -> SaveAs( out.c_str() );
    std::cout << "Wrote " << out << std::endl;
    return 0;
}

#endif
