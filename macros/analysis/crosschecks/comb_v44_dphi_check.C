#ifndef _COMB_V44_DPHI_CHECK_C_
#define _COMB_V44_DPHI_CHECK_C_
// comb_v44_dphi_check.C: delta-phi distributions of the exclusive pairs and of the inclusive (|Delta eta| > 0.8) pairs scaled to the
// exclusive sideband yield per (pT,1, pT,2) bin, summed over pT,1 >= 25 GeV and pT,2 >= 8.4 GeV, with the combinatoric background
// built three ways: (1) v22, v33 from the pT,2 trend of the analysis, (2) v22, v33 fitted freely to the inclusive pairs in every
// bin, (3) v22, v33, v44 fitted freely in every bin. The level is taken from the exclusive sideband (0.8 < delta phi < 2.5) in all
// three, as in the analysis. Lower panels: background / scaled inclusive pairs. Answers whether the near-side difference between the
// inclusive pairs and the background in 10-30 % and 30-50 % comes from the trend or from the missing fourth harmonic.
// Inputs : histdir  unfolding_hists of the nominal run (unfolding_hists_preload_AA_cent_<c>_r03_nominal.root)
//          config   binning_AA.config of the analysis (FLOW_A2_TREND_C<c>, FLOW_A3_TREND_C<c>: intercept:slope)
// Output : <outdir>/comb_v44_dphi_check.pdf and .txt (ratios per delta-phi bin)
//   root -l -b -q 'comb_v44_dphi_check.C("<histdir>","<config>","<outdir>")'
#include <sPhenixStyle.C>

#include <TCanvas.h>
#include <TEnv.h>
#include <TF1.h>
#include <TFile.h>
#include <TH1D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TStyle.h>
#include <TSystem.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

int comb_v44_dphi_check( const std::string & histdir, const std::string & config, const std::string & outdir )
{
    SetsPhenixStyle();
    TH1::AddDirectory( kFALSE );
    gSystem -> Exec( ( "mkdir -p " + outdir ).c_str() );
    TEnv env( config.c_str() );
    auto pair = [ & ]( const char * key, double & a, double & b )
    {
        std::stringstream ss( env.GetValue( key, "0:0" ) ); std::string t;
        std::getline( ss, t, ':' ); a = std::stod( t ); std::getline( ss, t, ':' ); b = std::stod( t );
    };
    const double k_ptmin = env.GetValue( "MINIMUM", 7.0 ), k_alpha = 1.19951;
    const double k_side_lo = 0.8, k_side_hi = 2.5;
    const std::vector< int > cls = { 1, 2 };
    const char * cname[ 4 ] = { "0-10%", "10-30%", "30-50%", "50-90%" };
    auto shape = []( double v2, double v3, double v4, double a, double b )
    {
        return ( b - a ) + v2 * ( std::sin( 2 * b ) - std::sin( 2 * a ) ) + 2.0 / 3.0 * v3 * ( std::sin( 3 * b ) - std::sin( 3 * a ) )
               + 0.5 * v4 * ( std::sin( 4 * b ) - std::sin( 4 * a ) );
    };

    gStyle -> SetPaperSize( 25, 17.5 );
    auto * cv = new TCanvas( "c_comb_v44_dphi_check", "", 1000, 700 );
    std::ofstream txt( outdir + "/comb_v44_dphi_check.txt" );
    txt << "# comb_v44_dphi_check: background / scaled inclusive pairs per delta-phi bin; level from the exclusive sideband\n";
    for ( size_t ip = 0; ip < cls.size(); ++ip )
    {
        const int c = cls[ ip ];
        double a2 = 0, b2 = 0, a3 = 0, b3 = 0;
        pair( Form( "FLOW_A2_TREND_C%d", c ), a2, b2 ); pair( Form( "FLOW_A3_TREND_C%d", c ), a3, b3 );
        auto * f = TFile::Open( Form( "%s/unfolding_hists_preload_AA_cent_%d_r03_nominal.root", histdir.c_str(), c ) );
        if ( !f || f -> IsZombie() ) { std::cout << "comb_v44_dphi_check - cannot open the histograms of class " << c << std::endl; return 1; }
        TH1D * h_ex = nullptr, * h_inc = nullptr, * h_tr = nullptr, * h_ff = nullptr, * h_f4 = nullptr;
        for ( int i = 7; i < 15; ++i )
        {
            for ( int j = 1; j <= i; ++j )
            {
                auto * h = dynamic_cast< TH1D * >( f -> Get( Form( "h_dphi_exclusive_%d_%d", i, j ) ) );
                auto * g = dynamic_cast< TH1D * >( f -> Get( Form( "h_dphi_eta_inclusive_%d_%d", i, j ) ) );
                if ( !h || !g ) continue;
                if ( !h_ex )
                {
                    h_ex = static_cast< TH1D * >( h -> Clone( Form( "h_ex_%d", c ) ) ); h_ex -> Reset(); h_ex -> SetDirectory( nullptr );
                    h_inc = static_cast< TH1D * >( h_ex -> Clone( Form( "h_inc_%d", c ) ) );
                    h_tr = static_cast< TH1D * >( h_ex -> Clone( Form( "h_tr_%d", c ) ) );
                    h_ff = static_cast< TH1D * >( h_ex -> Clone( Form( "h_ff_%d", c ) ) );
                    h_f4 = static_cast< TH1D * >( h_ex -> Clone( Form( "h_f4_%d", c ) ) );
                }
                const int s0 = h -> FindBin( k_side_lo + 1e-4 ), s1 = h -> FindBin( k_side_hi - 1e-4 );
                if ( g -> Integral( s0, s1 ) <= 0 || g -> Integral() < 60 ) continue;
                h_ex -> Add( h );
                h_inc -> Add( g, h -> Integral( s0, s1 ) / g -> Integral( s0, s1 ) );
                const double ptc = 0.5 * k_ptmin * ( std::pow( k_alpha, j ) + std::pow( k_alpha, j + 1 ) );
                auto add = [ & ]( TH1D * out, double v2, double v3, double v4 )
                {
                    const double lo = h -> GetBinLowEdge( s0 ), hi = h -> GetBinLowEdge( s1 + 1 );
                    const double level = h -> Integral( s0, s1 ) / ( s1 - s0 + 1 ) / ( shape( v2, v3, v4, lo, hi ) / ( hi - lo ) );
                    for ( int k = 1; k <= out -> GetNbinsX(); ++k )
                    {
                        const double a = out -> GetBinLowEdge( k ), b = a + out -> GetBinWidth( k );
                        out -> AddBinContent( k, level * shape( v2, v3, v4, a, b ) / out -> GetBinWidth( k ) );
                    }
                };
                add( h_tr, std::max( 0.0, a2 + b2 * ptc ), std::max( 0.0, a3 + b3 * ptc ), 0.0 );
                TF1 f3( "f3", "[0]*(1+2*[1]*cos(2*x)+2*[2]*cos(3*x))", 0, 2.5 );
                f3.SetParameters( g -> Integral() / g -> GetNbinsX(), 0.1, 0.02 ); g -> Fit( &f3, "QNRL" );
                add( h_ff, f3.GetParameter( 1 ), f3.GetParameter( 2 ), 0.0 );
                TF1 f4( "f4", "[0]*(1+2*[1]*cos(2*x)+2*[2]*cos(3*x)+2*[3]*cos(4*x))", 0, 2.5 );
                f4.SetParameters( g -> Integral() / g -> GetNbinsX(), 0.1, 0.02, 0.0 ); g -> Fit( &f4, "QNRL" );
                add( h_f4, f4.GetParameter( 1 ), f4.GetParameter( 2 ), f4.GetParameter( 3 ) );
            }
        }
        f -> Close();
        if ( !h_ex ) { std::cout << "comb_v44_dphi_check - no histograms for class " << c << std::endl; return 1; }
        const double k_scale = 1e-3;
        for ( auto * hh : { h_ex, h_inc, h_tr, h_ff, h_f4 } ) hh -> Scale( k_scale );

        const double x0 = ip * 0.5, x1 = x0 + 0.5;
        cv -> cd();
        auto * p1 = new TPad( Form( "p1_%zu", ip ), "", x0, 0.36, x1, 1.0 );
        p1 -> SetLeftMargin( 0.17 ); p1 -> SetRightMargin( 0.03 ); p1 -> SetTopMargin( 0.04 ); p1 -> SetBottomMargin( 0.02 ); p1 -> Draw(); p1 -> cd();
        auto * fr = p1 -> DrawFrame( 0, 0, TMath::Pi(), 1.95 * h_ex -> GetMaximum(), ";;Pairs / (#pi/32) [10^{3}]" );
        fr -> GetXaxis() -> SetLabelSize( 0 ); fr -> GetYaxis() -> SetTitleOffset( 1.5 );
        h_ex -> SetMarkerStyle( 20 ); h_ex -> SetMarkerSize( 0.9 ); h_ex -> SetMarkerColor( kBlack ); h_ex -> SetLineColor( kBlack );
        h_inc -> SetMarkerStyle( 21 ); h_inc -> SetMarkerSize( 0.9 ); h_inc -> SetMarkerColor( kTeal + 3 ); h_inc -> SetLineColor( kTeal + 3 );
        h_tr -> SetLineColor( kAzure + 2 ); h_tr -> SetLineWidth( 3 );
        h_ff -> SetLineColor( kRed + 1 ); h_ff -> SetLineWidth( 3 ); h_ff -> SetLineStyle( 2 );
        h_f4 -> SetLineColor( kGreen + 3 ); h_f4 -> SetLineWidth( 3 ); h_f4 -> SetLineStyle( 7 );
        for ( auto * hh : { h_tr, h_ff, h_f4 } ) hh -> Draw( "HIST SAME" );
        h_inc -> Draw( "PE SAME" ); h_ex -> Draw( "PE SAME" );
        // no tag text on this debug plot: the legend header names the centrality, and the legend sits above every point
        // (the frame maximum is 1.95 x the highest point, the legend starts at 0.60 of the pad height)
        {
            auto * lg = new TLegend( 0.21, 0.60, 0.95, 0.93 ); lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextSize( 0.045 ); lg -> SetMargin( 0.12 );
            lg -> SetHeader( cname[ c ] );
            lg -> AddEntry( h_ex, "Exclusive pairs", "PE" );
            lg -> AddEntry( h_inc, "Inclusive, |#Delta#eta| > 0.8 (scaled)", "PE" );
            lg -> AddEntry( h_tr, "trend (nominal)", "L" );
            lg -> AddEntry( h_ff, "free v_{2,2}, v_{3,3}", "L" );
            lg -> AddEntry( h_f4, "free v_{2,2}, v_{3,3}, v_{4,4}", "L" );
            lg -> Draw();
        }
        p1 -> RedrawAxis();

        cv -> cd();
        auto * p2 = new TPad( Form( "p2_%zu", ip ), "", x0, 0.0, x1, 0.36 );
        p2 -> SetLeftMargin( 0.17 ); p2 -> SetRightMargin( 0.03 ); p2 -> SetTopMargin( 0.03 ); p2 -> SetBottomMargin( 0.30 ); p2 -> Draw(); p2 -> cd();
        auto * fr2 = p2 -> DrawFrame( 0, 0.72, TMath::Pi(), 1.28, ";#Delta#phi [rad];Background / inclusive" );
        fr2 -> GetXaxis() -> SetLabelSize( 0.10 ); fr2 -> GetXaxis() -> SetTitleSize( 0.11 ); fr2 -> GetXaxis() -> SetTitleOffset( 1.1 );
        fr2 -> GetYaxis() -> SetLabelSize( 0.09 ); fr2 -> GetYaxis() -> SetTitleSize( 0.085 ); fr2 -> GetYaxis() -> SetTitleOffset( 0.85 ); fr2 -> GetYaxis() -> SetNdivisions( 505 );
        TLine one; one.SetLineStyle( 2 ); one.SetLineColor( kGray + 2 ); one.DrawLine( 0, 1, TMath::Pi(), 1 );
        txt << "class " << cname[ c ] << "\n  dphi   trend   free v22,v33   free v22,v33,v44\n";
        std::vector< TH1D * > rat;
        for ( auto * hb : { h_tr, h_ff, h_f4 } )
        {
            // ratio in bins of 2 x (pi / 32) to reduce the statistical scatter of the inclusive pairs
            auto * r = static_cast< TH1D * >( hb -> Clone( Form( "%s_ratio", hb -> GetName() ) ) ); r -> Rebin( 2 );
            auto * h_den = static_cast< TH1D * >( h_inc -> Clone( Form( "%s_den", hb -> GetName() ) ) ); h_den -> Rebin( 2 );
            for ( int k = 1; k <= r -> GetNbinsX(); ++k )
            {
                const double d = h_den -> GetBinContent( k );
                r -> SetBinContent( k, d > 0 ? r -> GetBinContent( k ) / d : 0 );
                r -> SetBinError( k, 0 );
            }
            // the inclusive pairs are only a background template below the signal region
            r -> GetXaxis() -> SetRangeUser( 0, 2.5 );
            r -> Draw( "HIST SAME" );
            rat.push_back( r );
        }
        for ( int k = 1; k <= rat[ 0 ] -> GetNbinsX(); ++k )
        {
            if ( rat[ 0 ] -> GetBinCenter( k ) > 2.5 ) break;
            txt << Form( "  %.3f  %.3f   %.3f          %.3f\n", rat[ 0 ] -> GetBinCenter( k ), rat[ 0 ] -> GetBinContent( k ), rat[ 1 ] -> GetBinContent( k ), rat[ 2 ] -> GetBinContent( k ) );
        }
        p2 -> RedrawAxis();
    }
    const std::string out = outdir + "/comb_v44_dphi_check.pdf";
    cv -> SaveAs( out.c_str() );
    std::cout << "Wrote " << out << std::endl;
    return 0;
}

#endif
