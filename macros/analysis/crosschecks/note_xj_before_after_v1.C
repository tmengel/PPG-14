// note_xj_before_after_v1.C
// Purpose: figure of the analysis note "x_J before and after the binning correction" with the systematic boxes of
//          the published systematics. Same layout as figure 2 of systematics/sys_binning_correction.C, but read from the stored
//          v13 file instead of recomputed, so the boxes are the ones of the final result.
// Input:   proj_correction_v13.root (results/final/sys): h_xj_{before,after}_<tag> (bin error = stat),
//          g_sys_{before,after}_<tag> (asymmetric total systematic), h_rel_method_after_<tag> (RMS of the three
//          correction methods, in %), mean_{before,after}_<tag>; tag = cent0..cent3, pp.
// Output:  <outdir>/xj_before_after.pdf
// Run:     root -l -b -q 'note_xj_before_after_v1.C("proj_correction_v13.root","outdir")'

#ifndef _NOTE_XJ_BEFORE_AFTER_V1_C_
#define _NOTE_XJ_BEFORE_AFTER_V1_C_

#include <sPhenixStyle.C>

#include <TCanvas.h>
#include <TFile.h>
#include <TGraphAsymmErrors.h>
#include <TH1.h>
#include <TH1D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TParameter.h>
#include <TSystem.h>

#include <iostream>
#include <string>

int note_xj_before_after_v1( const std::string & infile = "proj_correction_v13.root",
                             const std::string & outdir = "plots/note_xj_before_after_v1" )
{
    SetsPhenixStyle();
    TH1::AddDirectory( false );

    auto * f = TFile::Open( infile.c_str() );
    if ( !f || f -> IsZombie() )
    {
        std::cout << "note_xj_before_after_v1 - cannot open " << infile << std::endl;
        return 1;
    }
    gSystem -> Exec( ( "mkdir -p " + outdir ).c_str() );

    const int k_ns = 5;
    const char * tags[k_ns] = { "cent0", "cent1", "cent2", "cent3", "pp" };
    const char * sl[k_ns] = { "Au+Au #sqrt{s_{NN}} = 200 GeV, 0-10 %", "Au+Au #sqrt{s_{NN}} = 200 GeV, 10-30 %",
                              "Au+Au #sqrt{s_{NN}} = 200 GeV, 30-50 %", "Au+Au #sqrt{s_{NN}} = 200 GeV, 50-90 %",
                              "p+p #sqrt{s} = 200 GeV" };
    const double pw = 1.0 / k_ns;

    auto pad = []( const char * name, const double x1, const double y1, const double x2, const double y2, const double bottom, const double top )
    {
        auto * p = new TPad( name, "", x1, y1, x2, y2 );
        p -> SetLeftMargin( 0.19 ); p -> SetRightMargin( 0.03 ); p -> SetTopMargin( top ); p -> SetBottomMargin( bottom );
        p -> Draw();
        return p;
    };
    TLine un; un.SetLineStyle( 2 ); un.SetLineColor( kGray + 2 );

    auto * c_xj = new TCanvas( "c_xj_before_after", "", 2500, 700 );
    for ( int s = 0; s < k_ns; ++s )
    {
        const std::string t = tags[s];
        auto * h_b = dynamic_cast< TH1D * >( f -> Get( ( "h_xj_before_" + t ).c_str() ) );
        auto * h_a = dynamic_cast< TH1D * >( f -> Get( ( "h_xj_after_" + t ).c_str() ) );
        auto * g_b = dynamic_cast< TGraphAsymmErrors * >( f -> Get( ( "g_sys_before_" + t ).c_str() ) );
        auto * g_a = dynamic_cast< TGraphAsymmErrors * >( f -> Get( ( "g_sys_after_" + t ).c_str() ) );
        auto * h_m = dynamic_cast< TH1D * >( f -> Get( ( "h_rel_method_after_" + t ).c_str() ) );
        auto * p_mb = dynamic_cast< TParameter< double > * >( f -> Get( ( "mean_before_" + t ).c_str() ) );
        auto * p_ma = dynamic_cast< TParameter< double > * >( f -> Get( ( "mean_after_" + t ).c_str() ) );
        if ( !h_b || !h_a || !g_b || !g_a || !h_m || !p_mb || !p_ma )
        {
            std::cout << "note_xj_before_after_v1 - missing object for " << t << std::endl;
            return 1;
        }
        const int nx = h_b -> GetNbinsX();

        c_xj -> cd(); auto * p1 = pad( Form( "p_xj1_%d", s ), pw * s, 0.34, pw * ( s + 1 ), 1.0, 0.02, 0.05 );
        c_xj -> cd(); auto * p2 = pad( Form( "p_xj2_%d", s ), pw * s, 0.0, pw * ( s + 1 ), 0.34, 0.34, 0.03 );

        p1 -> cd();
        auto * f1 = p1 -> DrawFrame( 0.28, 0, 1.0, 7.5, ";x_{J};(1/N) dN/dx_{J}" );
        f1 -> GetXaxis() -> SetLabelSize( 0 ); f1 -> GetYaxis() -> SetTitleSize( 0.065 ); f1 -> GetYaxis() -> SetLabelSize( 0.055 ); f1 -> GetYaxis() -> SetTitleOffset( 1.3 );
        auto * g_bs = new TGraphAsymmErrors( nx ), * g_as = new TGraphAsymmErrors( nx );
        for ( int b = 0; b < nx; ++b )
        {
            const double x = h_b -> GetBinCenter( b + 1 );
            g_bs -> SetPoint( b, x, h_b -> GetBinContent( b + 1 ) ); g_bs -> SetPointError( b, 0, 0, h_b -> GetBinError( b + 1 ), h_b -> GetBinError( b + 1 ) );
            g_as -> SetPoint( b, x, h_a -> GetBinContent( b + 1 ) ); g_as -> SetPointError( b, 0, 0, h_a -> GetBinError( b + 1 ), h_a -> GetBinError( b + 1 ) );
        }
        g_b -> SetFillColorAlpha( kGray + 1, 0.40 ); g_b -> SetLineColor( kGray + 2 ); g_b -> Draw( "2 SAME" );
        g_a -> SetFillColorAlpha( kRed + 1, 0.30 ); g_a -> SetLineColor( kRed + 1 ); g_a -> Draw( "2 SAME" );
        g_bs -> SetMarkerStyle( 24 ); g_bs -> Draw( "P SAME" );
        g_as -> SetMarkerStyle( 20 ); g_as -> SetMarkerColor( kRed + 1 ); g_as -> SetLineColor( kRed + 1 ); g_as -> Draw( "P SAME" );

        TLatex l; l.SetNDC(); l.SetTextFont( 42 ); l.SetTextSize( 0.055 );
        l.DrawLatex( 0.23, 0.87, "#it{#bf{sPHENIX}} Internal" ); l.DrawLatex( 0.23, 0.87 - 1.25 * 0.055, sl[s] );
        l.DrawLatex( 0.23, 0.87 - 2.5 * 0.055, "anti-k_{t} R = 0.3" ); l.DrawLatex( 0.23, 0.87 - 3.75 * 0.055, "30 < p_{T,1} < 43.2 GeV" );
        l.SetTextSize( 0.048 ); l.DrawLatex( 0.23, 0.585, Form( "#LTx_{J}#GT %.4f #rightarrow %.4f", p_mb -> GetVal(), p_ma -> GetVal() ) );
        if ( s == 4 )
        {
            auto * lg = new TLegend( 0.23, 0.38, 0.95, 0.55 ); lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextSize( 0.045 );
            lg -> AddEntry( g_bs, "projection", "p" ); lg -> AddEntry( g_as, "corrected", "p" ); lg -> Draw();
        }
        p1 -> RedrawAxis();

        p2 -> cd();
        auto * f2 = p2 -> DrawFrame( 0.28, 0.4, 1.0, 1.6, ";x_{J};After / before" );
        f2 -> GetXaxis() -> SetNdivisions( 505 ); f2 -> GetYaxis() -> SetNdivisions( 505 );
        f2 -> GetXaxis() -> SetTitleSize( 0.12 ); f2 -> GetXaxis() -> SetLabelSize( 0.10 ); f2 -> GetYaxis() -> SetTitleSize( 0.11 ); f2 -> GetYaxis() -> SetLabelSize( 0.10 ); f2 -> GetYaxis() -> SetTitleOffset( 0.75 );
        auto * g_rb = new TGraphAsymmErrors( nx ), * g_rr = new TGraphAsymmErrors( nx );
        for ( int b = 0; b < nx; ++b )
        {
            const double y0 = h_b -> GetBinContent( b + 1 ), rr = h_a -> GetBinContent( b + 1 ) / y0, ex = 0.5 * h_b -> GetBinWidth( b + 1 );
            g_rb -> SetPoint( b, h_b -> GetBinCenter( b + 1 ), 1.0 ); g_rb -> SetPointError( b, ex, ex, g_b -> GetErrorYlow( b ) / y0, g_b -> GetErrorYhigh( b ) / y0 );
            g_rr -> SetPoint( b, h_b -> GetBinCenter( b + 1 ), rr ); const double er = rr * h_m -> GetBinContent( b + 1 ) / 100; g_rr -> SetPointError( b, 0, 0, er, er );
        }
        g_rb -> SetFillColorAlpha( kGray + 1, 0.40 ); g_rb -> Draw( "2 SAME" ); un.DrawLine( 0.28, 1, 1.0, 1 );
        g_rr -> SetMarkerStyle( 20 ); g_rr -> SetMarkerColor( kRed + 1 ); g_rr -> SetLineColor( kRed + 1 ); g_rr -> Draw( "P SAME" );
        if ( s == 0 ) { TLatex lr; lr.SetNDC(); lr.SetTextFont( 42 ); lr.SetTextSize( 0.075 ); lr.DrawLatex( 0.23, 0.86, "band: sys. of the projection, bars: RMS of the methods" ); }
        p2 -> RedrawAxis();
    }
    const std::string out = outdir + "/xj_before_after.pdf";
    c_xj -> SaveAs( out.c_str() );
    std::cout << "Wrote " << out << std::endl;
    f -> Close();
    return 0;
}

#endif
