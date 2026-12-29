// unf_structure_plots_v2.C: figures of unf_structure_v1.C / unf_structure_v2.C (structure of the 0-30 % unfolding; cross check,
// not part of the result). v2 of unf_structure_plots_v1.C: readable log axes and legends, Tikhonov x axis in lambda (v1 drew the
// grid index on a lambda axis), and the tilt test of unf_structure_v2.C.
// Inputs: <indir>/unf_structure_c<c>.root (v1, 20 pseudo-data replicas) and <tiltdir>/unf_structure_v2_c<c>.txt (TILT lines),
// for the classes in <cents> (digits, e.g. "012"). Output: <outdir>/*_cent<lo>-<hi>.pdf and <outdir>/*_allcent.pdf.
// Figures per class:
//   mean_vs_iter      <x_J> of the window (truth p_T,1 30-43.2 GeV, p_T,2 > 10.1 GeV) against the final-pass iterations, data;
//   chi2_vs_iter      refold chi2 / ndf (half plane), data and pseudo-data, nominal and without the 25-30 GeV reco row;
//   bias_vs_iter      <x_J>(unfolded) - <x_J>(true) of pseudo-data ("mc" mode, see README), mean and rms over replicas;
//   rows_vs_iter      fraction of the unfolded truth per truth-leading row (whole plane), prior and 2 / 10 / 1000 iterations;
//   decomp_it2        refold at 2 iterations per reco cell split by truth origin, with the data;
//   singular_values   singular values of the (efficiency-weighted) response with the fake column;
//   tikhonov          penalized least squares toward the prior: <x_J> and chi2 / ndf against lambda;
//   tilt_slope_window / tilt_slope_wholeplane  d<x_J>_unfolded / d<x_J>_true for truth tilts in x_J (window rows only / whole plane).
// Across classes: tilt_slope_window_allcent, chi2_nouf_allcent.
// Run: root -l -b -q 'unf_structure_plots_v2.C("<indir>","<tiltdir>","<outdir>","012")'
#ifndef _UNF_STRUCTURE_PLOTS_V2_C_
#define _UNF_STRUCTURE_PLOTS_V2_C_

#include <sPhenixStyle.C>

#include <TCanvas.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TH2D.h>
#include <THStack.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TParameter.h>
#include <TSystem.h>

#include <cmath>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

int unf_structure_plots_v2( const std::string & indir = ".", const std::string & tiltdir = ".", const std::string & outdir = "plots",
                            const std::string & cents = "012" )
{
    SetsPhenixStyle();
    gSystem -> Exec( Form( "mkdir -p %s", outdir.c_str() ) );
    const int k_lo[ 4 ] = { 0, 10, 30, 50 };
    const int k_hi[ 4 ] = { 10, 30, 50, 90 };
    const std::vector< int > k_col = { kBlack, kAzure + 2, kRed + 1, kGreen + 3, kViolet - 1, kOrange + 7, kGray + 2 };
    const std::vector< int > k_mrk = { 20, 21, 33, 34, 22, 24, 25 };
    const double k_xlo = 0.8;
    const double k_xhi = 1500;

    auto labels = [ & ]( const int c, const double x, const double y, const bool sim )
    {
        TLatex t;
        t.SetNDC();
        t.SetTextSize( 0.045 );
        t.DrawLatex( x, y, sim ? "#it{#bf{sPHENIX}} Simulation" : "#it{#bf{sPHENIX}} Internal" );
        t.SetTextSize( 0.035 );
        if ( c >= 0 ) { t.DrawLatex( x, y - 0.05, Form( "Au+Au #sqrt{s_{NN}} = 200 GeV, %d-%d %%", k_lo[ c ], k_hi[ c ] ) ); }
        else { t.DrawLatex( x, y - 0.05, "Au+Au #sqrt{s_{NN}} = 200 GeV" ); }
        t.DrawLatex( x, y - 0.095, "anti-k_{t} R = 0.3, 30 < p_{T,1}^{truth} < 43.2 GeV" );
    };
    auto style = [ & ]( TGraph * g, const int i )
    {
        g -> SetLineColor( k_col[ i % k_col.size() ] );
        g -> SetMarkerColor( k_col[ i % k_col.size() ] );
        g -> SetMarkerStyle( k_mrk[ i % k_mrk.size() ] );
        g -> SetMarkerSize( 1.0 );
        g -> SetLineWidth( 2 );
    };
    auto save = [ & ]( TCanvas * cv, const std::string & name )
    {
        const std::string f = outdir + "/" + name + ".pdf";
        cv -> SaveAs( f.c_str() );
        std::cout << "Wrote " << f << std::endl;
    };
    auto iter_frame = [ & ]( TCanvas * cv, const double ylo, const double yhi, const std::string & ytitle )
    {
        auto * fr = cv -> DrawFrame( k_xlo, ylo, k_xhi, yhi, ( ";iterations of the final pass;" + ytitle ).c_str() );
        fr -> GetXaxis() -> SetNoExponent( true );
        return fr;
    };
    auto unity = [ & ]( const double y )
    {
        auto * l = new TLine( k_xlo, y, k_xhi, y );
        l -> SetLineStyle( 2 );
        l -> SetLineColor( kGray + 2 );
        l -> Draw();
    };
    // TILT lines of unf_structure_v2.C: slope per (scope, config) against the grid (Bayes configurations only)
    auto read_tilt = [ & ]( const int c )
    {
        std::map< std::string, std::pair< std::vector< double >, std::vector< double > > > out;
        std::ifstream in( tiltdir + Form( "/unf_structure_v2_c%d.txt", c ) );
        std::string line;
        while ( std::getline( in, line ) )
        {
            if ( line.rfind( "TILT", 0 ) != 0 || line.find( " grid " ) == std::string::npos ) { continue; }
            std::istringstream ss( line );
            std::string tilt, scope, cfg, gw;
            int grid = 0;
            ss >> tilt >> scope >> cfg >> gw >> grid;
            if ( cfg.find( "TIKHONOV" ) != std::string::npos ) { continue; }
            const auto p = line.find( "slope " );
            if ( p == std::string::npos ) { continue; }
            const double s = std::stod( line.substr( p + 6 ) );
            out[ scope + " " + cfg ].first.push_back( grid );
            out[ scope + " " + cfg ].second.push_back( s );
        }
        return out;
    };

    std::map< int, std::map< std::string, std::pair< std::vector< double >, std::vector< double > > > > tilt_all;
    std::map< int, TGraphErrors * > nouf_chi2;
    std::map< int, TGraphErrors * > nouf_chi2_mc;
    std::map< int, TGraphErrors * > nom_chi2;

    for ( const char ch : cents )
    {
        const int c = ch - '0';
        const std::string fn = indir + Form( "/unf_structure_c%d.root", c );
        auto * f = TFile::Open( fn.c_str() );
        if ( !f || f -> IsZombie() ) { std::cout << "ERROR: cannot open " << fn << std::endl; return 1; }
        const std::string tag = Form( "cent%d-%d", k_lo[ c ], k_hi[ c ] );
        auto ndf_of = [ & ]( const std::string & cfg )
        {
            auto * p = dynamic_cast< TParameter< int > * >( f -> Get( ( "ndf_" + cfg ).c_str() ) );
            return p ? p -> GetVal() : 1;
        };
        auto scaled = [ & ]( const std::string & name, const double s, const bool lambda )
        {
            auto * g0 = dynamic_cast< TGraphErrors * >( f -> Get( name.c_str() ) );
            if ( !g0 ) { return static_cast< TGraphErrors * >( nullptr ); }
            auto * g = static_cast< TGraphErrors * >( g0 -> Clone() );
            for ( int i = 0; i < g -> GetN(); ++i )
            {
                const double x = lambda ? std::pow( 10.0, g -> GetX()[ i ] / 2.0 - 3.0 ) : g -> GetX()[ i ];
                g -> SetPoint( i, x, g -> GetY()[ i ] * s );
                g -> SetPointError( i, 0, g -> GetEY()[ i ] * s );
            }
            return g;
        };

        // <x_J> against iterations
        {
            auto * cv = new TCanvas( "c_mean", "", 500, 500 );
            cv -> SetLogx();
            iter_frame( cv, 0.30, 1.80, "#LTx_{J}#GT (truth window)" );
            const std::vector< std::pair< std::string, std::string > > cf = { { "nominal", "nominal" }, { "primeronly", "primer pass alone" },
                { "NOUF", "no 25-30 GeV reco row" }, { "SUB10", "reco p_{T,2} > 10.1 GeV" }, { "NOUF_SUB10", "both" }, { "FAKESUB", "fakes subtracted" },
                { "COARSE_LOW", "coarse truth below 25 GeV" } };
            auto * lg = new TLegend( 0.55, 0.53, 0.93, 0.76 );
            lg -> SetTextSize( 0.028 );
            for ( size_t i = 0; i < cf.size(); ++i )
            {
                auto * g = dynamic_cast< TGraphErrors * >( f -> Get( ( "g_mean_data_" + cf[ i ].first ).c_str() ) );
                if ( !g ) { continue; }
                style( g, i );
                g -> Draw( "PL same" );
                lg -> AddEntry( g, cf[ i ].second.c_str(), "pl" );
            }
            lg -> Draw();
            labels( c, 0.20, 0.88, false );
            cv -> RedrawAxis();
            save( cv, "mean_vs_iter_" + tag );
            delete cv;
        }

        // chi2 / ndf against iterations, data and pseudo-data
        {
            auto * cv = new TCanvas( "c_chi2", "", 500, 500 );
            cv -> SetLogx();
            cv -> SetLogy();
            iter_frame( cv, 0.03, 1e6, "refold #chi^{2} / ndf (half plane)" );
            auto * lg = new TLegend( 0.40, 0.56, 0.93, 0.76 );
            lg -> SetTextSize( 0.026 );
            int i = 0;
            for ( const std::string cfg : { "nominal", "NOUF" } )
            {
                const double s = 1.0 / ndf_of( cfg );
                const std::string nm = cfg == "nominal" ? "nominal" : "no 25-30";
                const std::vector< std::pair< std::string, std::string > > curves = { { "g_chi2_data_", "data, stat" }, { "g_chi2s_data_", "data, stat#oplussim" },
                    { "g_chi2s_mc_", "pseudo, stat#oplussim" } };
                for ( size_t q = 0; q < curves.size(); ++q )
                {
                    auto * g = scaled( curves[ q ].first + cfg, s, false );
                    if ( !g ) { continue; }
                    style( g, i );
                    g -> SetLineStyle( q == 0 ? 1 : ( q == 1 ? 2 : 3 ) );
                    g -> SetMarkerStyle( q == 0 ? k_mrk[ i ] : ( q == 1 ? 24 + i : 27 ) );
                    g -> Draw( "PL same" );
                    lg -> AddEntry( g, Form( "%s (%d): %s", nm.c_str(), ndf_of( cfg ), curves[ q ].second.c_str() ), "pl" );
                }
                ++i;
            }
            unity( 1.0 );
            lg -> Draw();
            labels( c, 0.20, 0.88, false );
            cv -> RedrawAxis();
            save( cv, "chi2_vs_iter_" + tag );
            delete cv;
            nom_chi2[ c ] = scaled( "g_chi2s_data_nominal", 1.0 / ndf_of( "nominal" ), false );
            nouf_chi2[ c ] = scaled( "g_chi2s_data_NOUF", 1.0 / ndf_of( "NOUF" ), false );
            nouf_chi2_mc[ c ] = scaled( "g_chi2s_mc_NOUF", 1.0 / ndf_of( "NOUF" ), false );
        }

        // pseudo-data bias against iterations
        {
            auto * cv = new TCanvas( "c_bias", "", 500, 500 );
            cv -> SetLogx();
            iter_frame( cv, -0.40, 0.70, "#LTx_{J}#GT_{unfolded} - #LTx_{J}#GT_{true} (pseudo-data)" );
            auto * lg = new TLegend( 0.20, 0.58, 0.62, 0.76 );
            lg -> SetTextSize( 0.03 );
            lg -> SetNColumns( 2 );
            int i = 0;
            for ( const std::string cfg : { "nominal", "NOUF", "NOUF_SUB10", "FAKESUB" } )
            {
                auto * g = dynamic_cast< TGraphErrors * >( f -> Get( ( "g_bias_mc_" + cfg ).c_str() ) );
                if ( !g ) { continue; }
                style( g, i++ );
                g -> Draw( "PL same" );
                lg -> AddEntry( g, cfg.c_str(), "pl" );
            }
            unity( 0.0 );
            lg -> Draw();
            labels( c, 0.20, 0.88, true );
            TLatex t;
            t.SetNDC();
            t.SetTextSize( 0.028 );
            t.DrawLatex( 0.20, 0.20, "error bars: rms over 20 replicas" );
            cv -> RedrawAxis();
            save( cv, "bias_vs_iter_" + tag );
            delete cv;
        }

        // truth-leading rows
        {
            auto * cv = new TCanvas( "c_rows", "", 500, 500 );
            cv -> SetLogx();
            if ( f -> Get( "h_rows_final_it0" ) )
            {
                auto * fr = cv -> DrawFrame( 7, 0, 107, 1.2, ";truth p_{T,1} [GeV];fraction of the unfolded truth (whole plane)" );
                fr -> GetXaxis() -> SetNoExponent( true );
                auto * lg = new TLegend( 0.58, 0.58, 0.93, 0.76 );
                lg -> SetTextSize( 0.03 );
                int i = 0;
                for ( const int it : { 0, 2, 10, 1000 } )
                {
                    auto * h = dynamic_cast< TH1D * >( f -> Get( Form( "h_rows_final_it%d", it ) ) );
                    if ( !h ) { continue; }
                    h -> SetLineColor( k_col[ i ] );
                    h -> SetLineWidth( 2 );
                    h -> SetLineStyle( i == 0 ? 2 : 1 );
                    h -> Draw( "hist same" );
                    lg -> AddEntry( h, it == 0 ? "prior of the final pass" : Form( "%d iterations", it ), "l" );
                    ++i;
                }
                lg -> Draw();
                labels( c, 0.20, 0.88, false );
                cv -> RedrawAxis();
                save( cv, "rows_vs_iter_" + tag );
            }
            delete cv;
        }

        // decomposition at 2 iterations
        {
            auto * hd = dynamic_cast< TH2D * >( f -> Get( "h_decomp_it2" ) );
            auto * hdat = dynamic_cast< TH1D * >( f -> Get( "h_decomp_data" ) );
            auto * pn = dynamic_cast< TParameter< int > * >( f -> Get( "decomp_ncells" ) );
            if ( hd && hdat && pn )
            {
                const int n = pn -> GetVal();
                auto * cv = new TCanvas( "c_decomp", "", 900, 500 );
                cv -> SetLogy();
                cv -> SetBottomMargin( 0.20 );
                cv -> SetRightMargin( 0.03 );
                cv -> SetLeftMargin( 0.10 );
                auto * st = new THStack( "st", "" );
                const std::vector< std::string > nm = { "in window", "feed-up (truth p_{T,1} < 30 GeV)", "truth p_{T,1} > 43.2 GeV", "truth p_{T,2} < 10.1 GeV", "fake" };
                const std::vector< int > fc = { kRed + 1, kAzure + 2, kGreen + 3, kOrange + 7, kGray + 1 };
                auto * lg = new TLegend( 0.62, 0.62, 0.96, 0.92 );
                lg -> SetTextSize( 0.032 );
                for ( int q = 0; q < 5; ++q )
                {
                    auto * h = new TH1D( Form( "h_dec_%d", q ), "", n, -0.5, n - 0.5 );
                    for ( int j = 0; j < n; ++j ) { h -> SetBinContent( j + 1, hd -> GetBinContent( j + 1, q + 1 ) ); }
                    h -> SetFillColor( fc[ q ] );
                    h -> SetLineColor( fc[ q ] );
                    st -> Add( h );
                    lg -> AddEntry( h, nm[ q ].c_str(), "f" );
                }
                auto * hdd = new TH1D( "h_dd", ";reco cell p_{T,1}|p_{T,2} [GeV];pairs (after combinatoric subtraction)", n, -0.5, n - 0.5 );
                for ( int j = 0; j < n; ++j )
                {
                    hdd -> SetBinContent( j + 1, hdat -> GetBinContent( j + 1 ) );
                    hdd -> SetBinError( j + 1, hdat -> GetBinError( j + 1 ) );
                    hdd -> GetXaxis() -> SetBinLabel( j + 1, hdat -> GetXaxis() -> GetBinLabel( j + 1 ) );
                }
                hdd -> SetMinimum( 0.5 );
                hdd -> SetMaximum( hdd -> GetMaximum() * 300 );
                hdd -> GetXaxis() -> LabelsOption( "v" );
                hdd -> GetXaxis() -> SetLabelSize( 0.03 );
                hdd -> GetYaxis() -> SetTitleOffset( 0.9 );
                hdd -> Draw( "P" );
                st -> Draw( "hist same" );
                hdd -> Draw( "P same" );
                lg -> AddEntry( hdd, "data", "pe" );
                lg -> Draw();
                labels( c, 0.13, 0.88, false );
                TLatex t;
                t.SetNDC();
                t.SetTextSize( 0.032 );
                t.DrawLatex( 0.13, 0.74, "refold of the nominal at 2 iterations, by truth origin" );
                cv -> RedrawAxis();
                save( cv, "decomp_it2_" + tag );
                delete cv;
            }
        }

        // singular values
        {
            auto * h = dynamic_cast< TH1D * >( f -> Get( "h_singular_values" ) );
            if ( h )
            {
                auto * cv = new TCanvas( "c_sv", "", 500, 500 );
                cv -> SetLogy();
                auto * hc = static_cast< TH1D * >( h -> Clone( "h_sv_norm" ) );
                hc -> SetMarkerStyle( 20 );
                hc -> GetXaxis() -> SetTitle( "index" );
                hc -> GetYaxis() -> SetTitle( "singular value / largest" );
                hc -> Scale( 1.0 / h -> GetMaximum() );
                int nlast = 1;
                for ( int i = 1; i <= hc -> GetNbinsX(); ++i ) { hc -> SetBinError( i, 0 ); if ( hc -> GetBinContent( i ) > 0 ) { nlast = i; } }
                hc -> GetXaxis() -> SetRange( 1, nlast + 2 );
                double mn = 1;
                for ( int i = 1; i <= hc -> GetNbinsX(); ++i ) { if ( hc -> GetBinContent( i ) > 0 ) { mn = std::min( mn, hc -> GetBinContent( i ) ); } }
                hc -> SetMinimum( mn * 0.3 );
                hc -> SetMaximum( 30 );
                hc -> Draw( "P" );
                labels( c, 0.20, 0.88, true );
                save( cv, "singular_values_" + tag );
                delete cv;
            }
        }

        // Tikhonov scan (x = lambda = 10^(grid / 2 - 3))
        {
            auto * gm = scaled( "g_mean_data_NOUF_TIKHONOV", 1.0, true );
            auto * gm2 = scaled( "g_mean_data_TIKHONOV", 1.0, true );
            if ( gm && gm2 )
            {
                auto * cv = new TCanvas( "c_tik", "", 500, 500 );
                cv -> SetLogx();
                cv -> SetLogy();
                auto * fr = cv -> DrawFrame( 3e-4, 0.1, 3e3, 1000, ";#lambda (penalty toward the prior);#LTx_{J}#GT  or  refold #chi^{2} / ndf" );
                fr -> GetXaxis() -> SetNoExponent( false );
                auto * lg = new TLegend( 0.20, 0.56, 0.62, 0.76 );
                lg -> SetTextSize( 0.028 );
                style( gm2, 0 );
                style( gm, 1 );
                gm2 -> Draw( "PL same" );
                gm -> Draw( "PL same" );
                lg -> AddEntry( gm2, "#LTx_{J}#GT, nominal reco region", "pl" );
                lg -> AddEntry( gm, "#LTx_{J}#GT, no 25-30 GeV reco row", "pl" );
                auto * g1 = scaled( "g_chi2s_data_TIKHONOV", 1.0 / ndf_of( "TIKHONOV" ), true );
                auto * g2 = scaled( "g_chi2s_data_NOUF_TIKHONOV", 1.0 / ndf_of( "NOUF_TIKHONOV" ), true );
                if ( g1 && g2 )
                {
                    style( g1, 0 );
                    style( g2, 1 );
                    g1 -> SetLineStyle( 2 );
                    g2 -> SetLineStyle( 2 );
                    g1 -> SetMarkerStyle( 24 );
                    g2 -> SetMarkerStyle( 25 );
                    g1 -> Draw( "PL same" );
                    g2 -> Draw( "PL same" );
                    lg -> AddEntry( g1, "#chi^{2} / ndf (stat #oplus sim), nominal", "pl" );
                    lg -> AddEntry( g2, "#chi^{2} / ndf (stat #oplus sim), no 25-30 row", "pl" );
                }
                lg -> Draw();
                labels( c, 0.20, 0.88, false );
                cv -> RedrawAxis();
                save( cv, "tikhonov_" + tag );
                delete cv;
            }
        }

        // tilt slopes
        tilt_all[ c ] = read_tilt( c );
        for ( const std::string sc : { "win", "all" } )
        {
            if ( tilt_all[ c ].empty() ) { break; }
            auto * cv = new TCanvas( "c_tilt", "", 500, 500 );
            cv -> SetLogx();
            if ( sc == "win" ) { iter_frame( cv, -0.2, 2.0, "d#LTx_{J}#GT_{unfolded} / d#LTx_{J}#GT_{true}, window tilt" ); }
            else { iter_frame( cv, -0.5, 4.5, "d#LTx_{J}#GT_{unfolded} / d#LTx_{J}#GT_{true}, whole-plane tilt" ); }
            auto * lg = new TLegend( 0.20, 0.56, 0.55, 0.76 );
            lg -> SetTextSize( 0.03 );
            int i = 0;
            for ( const std::string cfg : { "nominal", "NOUF", "NOUF_SUB10", "FAKESUB" } )
            {
                const auto it = tilt_all[ c ].find( sc + " " + cfg );
                if ( it == tilt_all[ c ].end() ) { ++i; continue; }
                auto * g = new TGraphErrors( it -> second.first.size(), it -> second.first.data(), it -> second.second.data() );
                style( g, i++ );
                g -> Draw( "PL same" );
                lg -> AddEntry( g, cfg.c_str(), "pl" );
            }
            unity( 1.0 );
            unity( 0.0 );
            lg -> Draw();
            labels( c, 0.20, 0.88, true );
            TLatex t;
            t.SetNDC();
            t.SetTextSize( 0.028 );
            t.DrawLatex( 0.45, 0.20, "1 = follows the truth, 0 = returns the prior" );
            cv -> RedrawAxis();
            save( cv, std::string( sc == "win" ? "tilt_slope_window_" : "tilt_slope_wholeplane_" ) + tag );
            delete cv;
        }
        f -> Close();
    }

    // across classes: window tilt slope (nominal) and NOUF chi2
    {
        auto * cv = new TCanvas( "c_tiltall", "", 500, 500 );
        cv -> SetLogx();
        iter_frame( cv, -0.2, 2.5, "d#LTx_{J}#GT_{unfolded} / d#LTx_{J}#GT_{true} (window tilt)" );
        auto * lg = new TLegend( 0.20, 0.56, 0.70, 0.76 );
        lg -> SetTextSize( 0.03 );
        int i = 0;
        for ( const auto & kv : tilt_all )
        {
            for ( const std::string cfg : { "nominal", "NOUF" } )
            {
                const auto it = kv.second.find( "win " + cfg );
                if ( it == kv.second.end() ) { continue; }
                auto * g = new TGraphErrors( it -> second.first.size(), it -> second.first.data(), it -> second.second.data() );
                style( g, i );
                g -> SetLineStyle( cfg == "nominal" ? 1 : 2 );
                if ( cfg == "NOUF" ) { g -> SetMarkerStyle( 24 + i ); }
                g -> Draw( "PL same" );
                lg -> AddEntry( g, Form( "%d-%d %%, %s", k_lo[ kv.first ], k_hi[ kv.first ], cfg == "nominal" ? "nominal" : "no 25-30 GeV reco row" ), "pl" );
            }
            ++i;
        }
        unity( 1.0 );
        unity( 0.0 );
        lg -> Draw();
        labels( -1, 0.20, 0.88, true );
        cv -> RedrawAxis();
        save( cv, "tilt_slope_window_allcent" );
        delete cv;
    }
    {
        auto * cv = new TCanvas( "c_chi2all", "", 500, 500 );
        cv -> SetLogx();
        cv -> SetLogy();
        iter_frame( cv, 0.1, 3e4, "refold #chi^{2} / ndf (stat #oplus sim)" );
        auto * lg = new TLegend( 0.42, 0.56, 0.93, 0.76 );
        lg -> SetTextSize( 0.028 );
        int i = 0;
        for ( const auto & kv : nouf_chi2 )
        {
            const int c = kv.first;
            if ( nom_chi2[ c ] ) { style( nom_chi2[ c ], i ); nom_chi2[ c ] -> Draw( "PL same" ); lg -> AddEntry( nom_chi2[ c ], Form( "%d-%d %%, nominal, data", k_lo[ c ], k_hi[ c ] ), "pl" ); }
            if ( kv.second ) { style( kv.second, i ); kv.second -> SetLineStyle( 2 ); kv.second -> SetMarkerStyle( 24 + i ); kv.second -> Draw( "PL same" ); lg -> AddEntry( kv.second, Form( "%d-%d %%, no 25-30 row, data", k_lo[ c ], k_hi[ c ] ), "pl" ); }
            ++i;
        }
        unity( 1.0 );
        lg -> Draw();
        labels( -1, 0.20, 0.88, false );
        cv -> RedrawAxis();
        save( cv, "chi2_nouf_allcent" );
        delete cv;
    }
    return 0;
}

#endif
