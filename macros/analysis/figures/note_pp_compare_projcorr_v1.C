#ifndef _NOTE_PP_COMPARE_PROJCORR_V1_C_
#define _NOTE_PP_COMPARE_PROJCORR_V1_C_
// note_pp_compare_projcorr_v1.C (2026-12-18): the projection-corrected p+p reference of this analysis against the September and the
// preliminary p+p results (drawing of note_pp_compare_aajes_v2.C; that macro builds the uncorrected reference from the unfolding runs,
// this one reads a finished result file, so that the corrected reference of proj_correction_v3.C can be shown).
// Inputs : ppfile      h_final_xj_pp_unfold_range_1_iter_1 (stat errors), g_final_xj_pp_systematics_range_1_iter_1 (JER (+) JES per side)
//                      e.g. pp_final_hists_aajes_projcorr.root of proj_correction_v3.C
//          resultsdir  directory with {september,preliminary}/final_hists/final_hists_AA_cent_0_r03.root (shown as they were released)
// Outputs: <outdir>/pp_compare_projcorr.pdf, <outdir>/pp_compare_projcorr.txt
//   root -l -b -q 'macros/analysis/figures/note_pp_compare_projcorr_v1.C("<pp file>","<resultsdir>","<outdir>")'
#include <sPhenixStyle.C>

#include <TCanvas.h>
#include <TFile.h>
#include <TGraphAsymmErrors.h>
#include <TGraphErrors.h>
#include <TH1.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TSystem.h>

#include <cmath>
#include <fstream>
#include <iostream>
#include <string>

int note_pp_compare_projcorr_v1( const std::string & ppfile, const std::string & resultsdir, const std::string & outdir )
{
    SetsPhenixStyle();
    gSystem -> Exec( ( "mkdir -p " + outdir ).c_str() );

    const std::string k_files[ 3 ] = { ppfile, resultsdir + "/september/final_hists/final_hists_AA_cent_0_r03.root",
                                       resultsdir + "/preliminary/final_hists/final_hists_AA_cent_0_r03.root" };
    TH1 * hh[ 3 ] = { nullptr, nullptr, nullptr };
    TGraphAsymmErrors * gg[ 3 ] = { nullptr, nullptr, nullptr };
    for ( int k = 0; k < 3; ++k )
    {
        auto * f = TFile::Open( k_files[ k ].c_str() );
        if ( !f || f -> IsZombie() )
        {
            std::cout << "note_pp_compare_projcorr_v1 - cannot open " << k_files[ k ] << std::endl;
            return 1;
        }
        hh[ k ] = dynamic_cast< TH1 * >( f -> Get( "h_final_xj_pp_unfold_range_1_iter_1" ) );
        gg[ k ] = dynamic_cast< TGraphAsymmErrors * >( f -> Get( "g_final_xj_pp_systematics_range_1_iter_1" ) );
        if ( !hh[ k ] || !gg[ k ] )
        {
            std::cout << "note_pp_compare_projcorr_v1 - objects missing in " << k_files[ k ] << std::endl;
            return 1;
        }
    }
    auto mean = [&]( const TH1 * h )
    {
        double s = 0, n = 0;
        for ( int b = 1; b <= h -> GetNbinsX(); ++b )
        {
            if ( h -> GetBinCenter( b ) < 0.28 ) continue;
            s += h -> GetBinContent( b ) * h -> GetBinWidth( b );
            n += h -> GetBinContent( b ) * h -> GetBinWidth( b ) * h -> GetBinCenter( b );
        }
        return s > 0 ? n / s : 0.0;
    };
    std::ofstream txt( outdir + "/pp_compare_projcorr.txt" );
    txt << "# note_pp_compare_projcorr_v1: " << ppfile << "\n# x_J centre, this analysis (value, stat), September / this, preliminary / this\n";
    for ( int b = 1; b <= hh[ 0 ] -> GetNbinsX(); ++b )
    {
        const double x = hh[ 0 ] -> GetBinCenter( b ), y = hh[ 0 ] -> GetBinContent( b );
        if ( x < 0.28 || y <= 0 ) continue;
        txt << Form( "  %.3f  %.4f  %.4f  %.3f  %.3f\n", x, y, hh[ 0 ] -> GetBinError( b ),
                     hh[ 1 ] -> GetBinContent( hh[ 1 ] -> FindBin( x ) ) / y, hh[ 2 ] -> GetBinContent( hh[ 2 ] -> FindBin( x ) ) / y );
    }
    txt << Form( "<x_J> this analysis %.4f  September %.4f  preliminary %.4f (x_J > 0.28)\n", mean( hh[ 0 ] ), mean( hh[ 1 ] ), mean( hh[ 2 ] ) );
    txt.close();

    const int k_col[ 3 ] = { kBlack, kAzure + 2, kRed + 1 };
    const int k_mk[ 3 ] = { 20, 25, 24 };
    const double k_dx[ 3 ] = { 0.0, 0.012, -0.012 };
    auto points = [&]( const TH1 * h, int i )
    {
        auto * g = new TGraphErrors();
        for ( int b = 1; b <= h -> GetNbinsX(); ++b )
        {
            if ( h -> GetBinCenter( b ) < 0.28 ) continue;
            const int n = g -> GetN();
            g -> SetPoint( n, h -> GetBinCenter( b ) + k_dx[ i ], h -> GetBinContent( b ) );
            g -> SetPointError( n, 0, h -> GetBinError( b ) );
        }
        g -> SetMarkerStyle( k_mk[ i ] ); g -> SetMarkerColor( k_col[ i ] ); g -> SetLineColor( k_col[ i ] );
        return g;
    };
    auto boxes = [&]( const TGraphAsymmErrors * gin, int i, bool fill )
    {
        auto * g = new TGraphAsymmErrors();
        for ( int p = 0; p < gin -> GetN(); ++p )
        {
            if ( gin -> GetX()[ p ] < 0.28 ) continue;
            const int n = g -> GetN();
            g -> SetPoint( n, gin -> GetX()[ p ] + k_dx[ i ], gin -> GetY()[ p ] );
            const double hw = fill ? 0.018 : 0.010;
            g -> SetPointError( n, hw, hw, gin -> GetErrorYlow( p ), gin -> GetErrorYhigh( p ) );
        }
        g -> SetLineColor( k_col[ i ] );
        if ( fill ) g -> SetFillColorAlpha( kGray + 1, 0.45 ); else g -> SetFillStyle( 0 );
        g -> Draw( fill ? "2 same" : "5 same" );
        return g;
    };

    auto * cv = new TCanvas( "c_pp_compare_projcorr", "", 500, 700 );
    auto * p1 = new TPad( "p1", "", 0, 0.30, 1, 1 ); p1 -> SetBottomMargin( 0.02 ); p1 -> Draw();
    auto * p2 = new TPad( "p2", "", 0, 0, 1, 0.30 ); p2 -> SetTopMargin( 0.02 ); p2 -> SetBottomMargin( 0.35 ); p2 -> Draw();
    p1 -> cd();
    auto * fr = p1 -> DrawFrame( 0.25, 0, 1.0, 5.8, ";x_{J};(1/N_{pair}) dN_{pair}/dx_{J}" );
    fr -> GetXaxis() -> SetLabelSize( 0 ); fr -> GetXaxis() -> SetNdivisions( 505 );
    auto * b0 = boxes( gg[ 0 ], 0, true ); boxes( gg[ 1 ], 1, false ); boxes( gg[ 2 ], 2, false );
    auto * g1 = points( hh[ 1 ], 1 ); auto * g2 = points( hh[ 2 ], 2 ); auto * g0 = points( hh[ 0 ], 0 );
    g2 -> Draw( "P same" ); g1 -> Draw( "P same" ); g0 -> Draw( "P same" );
    TLatex tl; tl.SetNDC(); tl.SetTextFont( 42 ); tl.SetTextSize( 0.05 );
    tl.DrawLatex( 0.20, 0.87, "#it{#bf{sPHENIX}} Internal" );
    tl.SetTextSize( 0.04 );
    tl.DrawLatex( 0.20, 0.81, "p+p #sqrt{s} = 200 GeV" );
    tl.DrawLatex( 0.20, 0.76, "anti-k_{t} R = 0.3, 30 #leq p_{T,1} < 43.2 GeV" );
    auto * lg = new TLegend( 0.20, 0.52, 0.80, 0.73 ); lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextSize( 0.034 );
    lg -> AddEntry( g0, Form( "this note, #LTx_{J}#GT = %.3f", mean( hh[ 0 ] ) ), "pe" );
    lg -> AddEntry( b0, "JER #oplus JES uncertainty (boxes)", "f" );
    lg -> AddEntry( g1, Form( "September, %.3f", mean( hh[ 1 ] ) ), "pe" );
    lg -> AddEntry( g2, Form( "preliminary, %.3f", mean( hh[ 2 ] ) ), "pe" );
    lg -> Draw();
    p1 -> RedrawAxis();
    p2 -> cd();
    auto * fr2 = p2 -> DrawFrame( 0.25, 0.5, 1.0, 1.5, ";x_{J};ratio to this note" );
    fr2 -> GetXaxis() -> SetNdivisions( 505 ); fr2 -> GetYaxis() -> SetNdivisions( 505 );
    fr2 -> GetXaxis() -> SetLabelSize( 0.11 ); fr2 -> GetXaxis() -> SetTitleSize( 0.12 );
    fr2 -> GetYaxis() -> SetLabelSize( 0.10 ); fr2 -> GetYaxis() -> SetTitleSize( 0.10 ); fr2 -> GetYaxis() -> SetTitleOffset( 0.7 );
    auto * un = new TLine( 0.25, 1, 1.0, 1 ); un -> SetLineStyle( 2 ); un -> SetLineColor( kGray + 2 ); un -> Draw();
    for ( int k = 1; k < 3; ++k )
    {
        auto * gr = new TGraphErrors();
        for ( int b = 1; b <= hh[ k ] -> GetNbinsX(); ++b )
        {
            const double x = hh[ k ] -> GetBinCenter( b );
            if ( x < 0.28 ) continue;
            const double o = hh[ 0 ] -> GetBinContent( hh[ 0 ] -> FindBin( x ) );
            if ( o <= 0 ) continue;
            const int n = gr -> GetN();
            gr -> SetPoint( n, x + k_dx[ k ], hh[ k ] -> GetBinContent( b ) / o );
            gr -> SetPointError( n, 0, hh[ k ] -> GetBinError( b ) / o );
        }
        gr -> SetMarkerStyle( k_mk[ k ] ); gr -> SetMarkerColor( k_col[ k ] ); gr -> SetLineColor( k_col[ k ] );
        gr -> Draw( "P same" );
    }
    p2 -> RedrawAxis();
    cv -> SaveAs( ( outdir + "/pp_compare_projcorr.pdf" ).c_str() );
    std::cout << "Wrote " << outdir << "/pp_compare_projcorr.pdf" << std::endl;
    return 0;
}
#endif
