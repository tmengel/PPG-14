#ifndef _NOTE_PP_COMPARE_AAJES_V2_C_
#define _NOTE_PP_COMPARE_AAJES_V2_C_
// note_pp_compare_aajes_v2.C (2026-12-17, ppg14 CEO): the p+p reference re-unfolded with the A2W_AAJES_IS settings
// (condor/analysis/pp_unfold_v2.sh: D. Lis's trees, data pT / 0.9311, his pT-dependent JER, Au+Au binning, per-bin prior, 2 iterations).
// Inputs : cmptxt   compare.txt of fiveidx_unfold_compare_v3.C run on the three p+p runs with the labels "p+p", "JER up", "JER down"
//                   (the x_J values, (1/N) dN/dx_J; first class line of each label)
//          rundir   the nominal p+p run directory: uncertainties/{uncertainties,datastat}_AA_cent_0_r03_nominal.root, hp_xj_range_1_1
//                   (response toys and data toys with the prior fixed; relative errors added in quadrature = statistical error)
//          results/{september,preliminary}/final_hists/final_hists_AA_cent_0_r03.root (relative to the current directory)
//          cmptxt_jes  the same for the runs "p+p", "JES up", "JES down" (pp_unfold_v3.sh: data pT x 1.026 and x 0.974)
// Systematic: JER (+) JES in quadrature, each per side from its two runs (up = max(0, d+, d-), down = max(0, -d+, -d-)).
// v1 had the JER only.
// Outputs: <outdir>/pp_compare.pdf   re-unfolded p+p (stat bars, JER (+) JES boxes) against the September and the preliminary p+p, ratio below
//          <outdir>/pp_final_hists_aajes.root  h_final_xj_pp_unfold_range_1_iter_1, g_final_xj_pp_systematics_range_1_iter_1
//                   (names of the September final_hists, so that paper_xj_aajes_v2.C reads it as the p+p reference)
//          <outdir>/pp_values.txt
//   root -l -b -q 'macros/analysis/figures/note_pp_compare_aajes_v2.C("<compare.txt>","<compare_jes.txt>","<rundir>","<outdir>")'
#include <sPhenixStyle.C>

#include <TCanvas.h>
#include <TFile.h>
#include <TGraphAsymmErrors.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TProfile.h>
#include <TSystem.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>

int note_pp_compare_aajes_v2( const std::string & cmptxt, const std::string & cmptxt_jes, const std::string & rundir, const std::string & outdir )
{
    SetsPhenixStyle();
    gSystem -> Exec( ( "mkdir -p " + outdir ).c_str() );
    const int k_nb = 7;
    const double k_xe[ k_nb + 1 ] = { 0.28, 0.336, 0.403, 0.483, 0.579, 0.695, 0.834, 1.0 };
    const char * k_lab[ 5 ] = { "| p+p |", "| JER up |", "| JER down |", "| JES up |", "| JES down |" };

    TH1D * hv[ 5 ] = { nullptr, nullptr, nullptr, nullptr, nullptr };
    for ( int v = 0; v < 5; ++v )
    {
        hv[ v ] = new TH1D( Form( "h_pp_%d", v ), ";x_{J};(1/N_{pair}) dN_{pair}/dx_{J}", k_nb, k_xe );
        hv[ v ] -> SetDirectory( nullptr );
        std::ifstream in( v < 3 ? cmptxt : cmptxt_jes );
        std::string line;
        bool done = false;
        while ( !done && std::getline( in, line ) )
        {
            if ( line.find( k_lab[ v ] ) == std::string::npos ) continue;
            const size_t p0 = line.find( "xJ:" );
            const size_t p1 = line.find( "| refold 30-36 vs" );
            if ( p0 == std::string::npos ) continue;
            std::istringstream ss( line.substr( p0 + 3, p1 == std::string::npos ? std::string::npos : p1 - p0 - 3 ) );
            std::string a, val;
            while ( ss >> a >> val )
            {
                double lo = 0, y = 0, e = 0;
                if ( sscanf( a.c_str(), "[%lf]", &lo ) != 1 || sscanf( val.c_str(), "%lf+-%lf", &y, &e ) != 2 || lo < 0.27 ) continue;
                hv[ v ] -> SetBinContent( hv[ v ] -> FindBin( lo + 0.01 ), y );
            }
            done = true;
        }
        if ( !done || hv[ v ] -> Integral() <= 0 )
        {
            std::cout << "note_pp_compare_aajes_v2 - no line " << k_lab[ v ] << " in " << cmptxt << std::endl;
            return 1;
        }
        hv[ v ] -> Scale( 1.0 / hv[ v ] -> Integral( "width" ) );   // unit area over 0.28-1, as the Au+Au result
    }

    // statistical error: response toys (+) data toys with the prior fixed
    const char * k_tf[ 2 ] = { "uncertainties", "datastat" };
    for ( int b = 1; b <= k_nb; ++b )
    {
        double r2 = 0;
        for ( int k = 0; k < 2; ++k )
        {
            auto * f = TFile::Open( Form( "%s/uncertainties/%s_AA_cent_0_r03_nominal.root", rundir.c_str(), k_tf[ k ] ) );
            if ( !f || f -> IsZombie() )
            {
                std::cout << "note_pp_compare_aajes_v2 - missing toy file " << k_tf[ k ] << std::endl;
                return 1;
            }
            auto * p = dynamic_cast< TProfile * >( f -> Get( "hp_xj_range_1_1" ) );
            if ( !p )
            {
                std::cout << "note_pp_compare_aajes_v2 - missing hp_xj_range_1_1 in " << k_tf[ k ] << std::endl;
                return 1;
            }
            const int pb = p -> FindBin( hv[ 0 ] -> GetBinCenter( b ) );
            if ( p -> GetBinContent( pb ) > 0 ) r2 += std::pow( p -> GetBinError( pb ) / p -> GetBinContent( pb ), 2 );
            f -> Close();
        }
        hv[ 0 ] -> SetBinError( b, hv[ 0 ] -> GetBinContent( b ) * std::sqrt( r2 ) );
    }

    auto * gsys = new TGraphAsymmErrors();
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
    std::ofstream txt( outdir + "/pp_values.txt" );
    txt << "p+p re-unfolded (pp_unfold_v2.sh, pp_unfold_v3.sh), unit area over 0.28-1: x_J lo, hi, value, stat, sys low, sys high (JER (+) JES)\n";
    for ( int b = 1; b <= k_nb; ++b )
    {
        const double y = hv[ 0 ] -> GetBinContent( b ), dp = hv[ 1 ] -> GetBinContent( b ) - y, dm = hv[ 2 ] -> GetBinContent( b ) - y;
        const double ep = hv[ 3 ] -> GetBinContent( b ) - y, em = hv[ 4 ] -> GetBinContent( b ) - y;
        // per side: envelope of the two JER runs (+) envelope of the two JES runs
        const double up = std::hypot( std::max( { 0.0, dp, dm } ), std::max( { 0.0, ep, em } ) );
        const double dn = std::hypot( std::max( { 0.0, -dp, -dm } ), std::max( { 0.0, -ep, -em } ) );
        const double jer = std::max( std::abs( dp ), std::abs( dm ) ) / y, jes = std::max( std::abs( ep ), std::abs( em ) ) / y;
        std::cout << Form( "  x_J %.3f-%.3f  JER %.1f %%  JES %.1f %%", k_xe[ b - 1 ], k_xe[ b ], 100 * jer, 100 * jes ) << std::endl;
        gsys -> SetPoint( b - 1, hv[ 0 ] -> GetBinCenter( b ), y );
        gsys -> SetPointError( b - 1, 0.5 * hv[ 0 ] -> GetBinWidth( b ), 0.5 * hv[ 0 ] -> GetBinWidth( b ), dn, up );
        txt << Form( "  %.3f  %.3f  %.4f  %.4f  %.4f  %.4f\n", k_xe[ b - 1 ], k_xe[ b ], y, hv[ 0 ] -> GetBinError( b ), dn, up );
    }
    const double m0 = mean( hv[ 0 ] ), mu = mean( hv[ 1 ] ), md = mean( hv[ 2 ] );
    txt << Form( "<x_J> %.4f  JER up run %.4f  JER down run %.4f  JES up run %.4f  JES down run %.4f\n", m0, mu, md, mean( hv[ 3 ] ), mean( hv[ 4 ] ) );

    auto * fo = TFile::Open( ( outdir + "/pp_final_hists_aajes.root" ).c_str(), "RECREATE" );
    hv[ 0 ] -> Clone( "h_final_xj_pp_unfold_range_1_iter_1" ) -> Write();
    gsys -> Write( "g_final_xj_pp_systematics_range_1_iter_1" );
    fo -> Close();
    std::cout << "Wrote " << outdir << "/pp_final_hists_aajes.root" << std::endl;

    // September and preliminary p+p
    TH1 * ho[ 2 ] = { nullptr, nullptr };
    TGraphAsymmErrors * go[ 2 ] = { nullptr, nullptr };
    const char * k_old[ 2 ] = { "results/september/final_hists/final_hists_AA_cent_0_r03.root", "results/preliminary/final_hists/final_hists_AA_cent_0_r03.root" };
    for ( int k = 0; k < 2; ++k )
    {
        auto * f = TFile::Open( k_old[ k ] );
        if ( !f || f -> IsZombie() )
        {
            std::cout << "note_pp_compare_aajes_v2 - cannot open " << k_old[ k ] << std::endl;
            return 1;
        }
        ho[ k ] = dynamic_cast< TH1 * >( f -> Get( "h_final_xj_pp_unfold_range_1_iter_1" ) );
        go[ k ] = dynamic_cast< TGraphAsymmErrors * >( f -> Get( "g_final_xj_pp_systematics_range_1_iter_1" ) );
        if ( !ho[ k ] || !go[ k ] ) return 1;
    }
    txt << Form( "September <x_J> %.4f  preliminary %.4f (x_J > 0.28)\n", mean( ho[ 0 ] ), mean( ho[ 1 ] ) );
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

    auto * cv = new TCanvas( "c_pp_compare", "", 500, 700 );
    auto * p1 = new TPad( "p1", "", 0, 0.30, 1, 1 ); p1 -> SetBottomMargin( 0.02 ); p1 -> Draw();
    auto * p2 = new TPad( "p2", "", 0, 0, 1, 0.30 ); p2 -> SetTopMargin( 0.02 ); p2 -> SetBottomMargin( 0.35 ); p2 -> Draw();
    p1 -> cd();
    auto * fr = p1 -> DrawFrame( 0.25, 0, 1.0, 5.4, ";x_{J};(1/N_{pair}) dN_{pair}/dx_{J}" );
    fr -> GetXaxis() -> SetLabelSize( 0 ); fr -> GetXaxis() -> SetNdivisions( 505 );
    auto * b0 = boxes( gsys, 0, true ); boxes( go[ 0 ], 1, false ); boxes( go[ 1 ], 2, false );
    auto * g1 = points( ho[ 0 ], 1 ); auto * g2 = points( ho[ 1 ], 2 ); auto * g0 = points( hv[ 0 ], 0 );
    g2 -> Draw( "P same" ); g1 -> Draw( "P same" ); g0 -> Draw( "P same" );
    TLatex tl; tl.SetNDC(); tl.SetTextFont( 42 ); tl.SetTextSize( 0.05 );
    tl.DrawLatex( 0.20, 0.87, "#it{#bf{sPHENIX}} Internal" );
    tl.SetTextSize( 0.04 );
    tl.DrawLatex( 0.20, 0.81, "p+p #sqrt{s} = 200 GeV" );
    tl.DrawLatex( 0.20, 0.76, "anti-k_{t} R = 0.3, 30 #leq p_{T,1} < 43.2 GeV" );
    auto * lg = new TLegend( 0.20, 0.52, 0.80, 0.73 ); lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextSize( 0.034 );
    lg -> AddEntry( g0, Form( "this note, #LTx_{J}#GT = %.3f", m0 ), "pe" );
    lg -> AddEntry( b0, "JER #oplus JES uncertainty (boxes)", "f" );
    lg -> AddEntry( g1, Form( "September, %.3f", mean( ho[ 0 ] ) ), "pe" );
    lg -> AddEntry( g2, Form( "preliminary, %.3f", mean( ho[ 1 ] ) ), "pe" );
    lg -> Draw();
    p1 -> RedrawAxis();
    p2 -> cd();
    auto * fr2 = p2 -> DrawFrame( 0.25, 0.5, 1.0, 1.5, ";x_{J};ratio to this note" );
    fr2 -> GetXaxis() -> SetNdivisions( 505 ); fr2 -> GetYaxis() -> SetNdivisions( 505 );
    fr2 -> GetXaxis() -> SetLabelSize( 0.11 ); fr2 -> GetXaxis() -> SetTitleSize( 0.12 );
    fr2 -> GetYaxis() -> SetLabelSize( 0.10 ); fr2 -> GetYaxis() -> SetTitleSize( 0.10 ); fr2 -> GetYaxis() -> SetTitleOffset( 0.7 );
    auto * un = new TLine( 0.25, 1, 1.0, 1 ); un -> SetLineStyle( 2 ); un -> SetLineColor( kGray + 2 ); un -> Draw();
    for ( int k = 0; k < 2; ++k )
    {
        auto * gr = new TGraphErrors();
        for ( int b = 1; b <= ho[ k ] -> GetNbinsX(); ++b )
        {
            const double x = ho[ k ] -> GetBinCenter( b );
            if ( x < 0.28 ) continue;
            const double o = hv[ 0 ] -> GetBinContent( hv[ 0 ] -> FindBin( x ) );
            if ( o <= 0 ) continue;
            const int n = gr -> GetN();
            gr -> SetPoint( n, x + k_dx[ k + 1 ], ho[ k ] -> GetBinContent( b ) / o );
            gr -> SetPointError( n, 0, ho[ k ] -> GetBinError( b ) / o );
        }
        gr -> SetMarkerStyle( k_mk[ k + 1 ] ); gr -> SetMarkerColor( k_col[ k + 1 ] ); gr -> SetLineColor( k_col[ k + 1 ] );
        gr -> Draw( "P same" );
    }
    p2 -> RedrawAxis();
    cv -> SaveAs( ( outdir + "/pp_compare.pdf" ).c_str() );
    std::cout << "Wrote " << outdir << "/pp_compare.pdf" << std::endl;
    return 0;
}
#endif
