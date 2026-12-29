// unf_structure_plots_v1.C: figures of unf_structure_v1.C (structure of the 0-30 % unfolding; cross check, not part of the result).
// Input: <indir>/unf_structure_c<c>.root for the classes in <cents> (digits, e.g. "012"). Output: <outdir>/*_cent<lo>-<hi>.pdf.
// Figures per class:
//   mean_vs_iter      <x_J> of the window (truth p_T,1 30-43.2 GeV, p_T,2 > 10.1 GeV) against the final-pass iterations, data;
//   chi2_vs_iter      refold chi2 / ndf (half plane) with data errors and with data (+) simulation errors, data and pseudo-data;
//   bias_vs_iter      <x_J>(unfolded) - <x_J>(true) of pseudo-data (truth reweighted to the unfolded data, generator response
//                     fluctuated within the simulation statistics, data-like fluctuations), mean and rms over replicas;
//   rows_vs_iter      fraction of the unfolded truth per truth-leading row (whole plane), prior and 2 / 10 / 1000 iterations;
//   decomp_it2        refold at 2 iterations per reco cell split by truth origin, with the data;
//   singular_values   singular values of the (efficiency-weighted) response with the fake column;
//   tikhonov          penalized NNLS (Tikhonov toward the prior): chi2 / ndf and <x_J> against lambda, data and pseudo-data bias.
// Run: root -l -b -q 'unf_structure_plots_v1.C("<indir>","<outdir>","012")'
#ifndef _UNF_STRUCTURE_PLOTS_V1_C_
#define _UNF_STRUCTURE_PLOTS_V1_C_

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

#include <iostream>
#include <string>
#include <vector>

int unf_structure_plots_v1( const std::string & indir = ".", const std::string & outdir = "plots", const std::string & cents = "012" )
{
    SetsPhenixStyle();
    gSystem -> Exec( Form( "mkdir -p %s", outdir.c_str() ) );
    const int k_lo[ 4 ] = { 0, 10, 30, 50 };
    const int k_hi[ 4 ] = { 10, 30, 50, 90 };
    const std::vector< int > k_col = { kBlack, kAzure + 2, kRed + 1, kGreen + 3, kViolet - 1, kOrange + 7, kGray + 2 };
    const std::vector< int > k_mrk = { 20, 21, 33, 34, 22, 24, 25 };

    auto labels = [ & ]( const int c, const double x, const double y, const bool sim )
    {
        TLatex t;
        t.SetNDC();
        t.SetTextSize( 0.045 );
        t.DrawLatex( x, y, sim ? "#it{#bf{sPHENIX}} Simulation" : "#it{#bf{sPHENIX}} Internal" );
        t.SetTextSize( 0.035 );
        t.DrawLatex( x, y - 0.05, Form( "Au+Au #sqrt{s_{NN}} = 200 GeV, %d-%d %%", k_lo[ c ], k_hi[ c ] ) );
        t.DrawLatex( x, y - 0.095, "anti-k_{t} R = 0.3, 30 < p_{T,1}^{truth} < 43.2 GeV" );
    };
    auto style = [ & ]( TGraph * g, const int i )
    {
        g -> SetLineColor( k_col[ i % k_col.size() ] );
        g -> SetMarkerColor( k_col[ i % k_col.size() ] );
        g -> SetMarkerStyle( k_mrk[ i % k_mrk.size() ] );
        g -> SetLineWidth( 2 );
    };
    auto save = [ & ]( TCanvas * cv, const std::string & name )
    {
        const std::string f = outdir + "/" + name + ".pdf";
        cv -> SaveAs( f.c_str() );
        std::cout << "Wrote " << f << std::endl;
    };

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
        auto scaled = [ & ]( const std::string & name, const double s )
        {
            auto * g0 = dynamic_cast< TGraphErrors * >( f -> Get( name.c_str() ) );
            if ( !g0 ) { return static_cast< TGraphErrors * >( nullptr ); }
            auto * g = static_cast< TGraphErrors * >( g0 -> Clone() );
            for ( int i = 0; i < g -> GetN(); ++i ) { g -> SetPoint( i, g -> GetX()[ i ], g -> GetY()[ i ] * s ); g -> SetPointError( i, 0, g -> GetEY()[ i ] * s ); }
            return g;
        };

        // <x_J> against iterations
        {
            auto * cv = new TCanvas( "c_mean", "", 500, 500 );
            cv -> SetLogx();
            auto * fr = cv -> DrawFrame( 0.7, 0.45, 2000, 1.05, ";iterations of the final pass;#LTx_{J}#GT (truth window)" );
            fr -> GetXaxis() -> SetMoreLogLabels();
            const std::vector< std::pair< std::string, std::string > > cf = { { "nominal", "nominal (2 / 2 at N = 2)" }, { "primeronly", "primer pass alone" },
                { "NOUF", "no 25-30 GeV reco row" }, { "SUB10", "reco p_{T,2} > 10.1 GeV" }, { "NOUF_SUB10", "both" }, { "FAKESUB", "fakes subtracted" },
                { "COARSE_LOW", "coarse truth below 25 GeV" } };
            auto * lg = new TLegend( 0.20, 0.52, 0.60, 0.76 );
            lg -> SetTextSize( 0.03 );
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
            auto * fr = cv -> DrawFrame( 0.7, 0.01, 2000, 500, ";iterations of the final pass;refold #chi^{2} / ndf (half plane)" );
            fr -> GetXaxis() -> SetMoreLogLabels();
            auto * lg = new TLegend( 0.42, 0.60, 0.93, 0.78 );
            lg -> SetTextSize( 0.028 );
            int i = 0;
            for ( const std::string cfg : { "nominal", "NOUF_SUB10" } )
            {
                const double s = 1.0 / ndf_of( cfg );
                const std::vector< std::pair< std::string, std::string > > curves = { { "g_chi2_data_", "data, data err" }, { "g_chi2s_data_", "data, data #oplus sim err" },
                    { "g_chi2_mc_", "pseudo-data, data err" }, { "g_chi2s_mc_", "pseudo-data, data #oplus sim err" } };
                for ( size_t q = 0; q < curves.size(); ++q )
                {
                    auto * g = scaled( curves[ q ].first + cfg, s );
                    if ( !g ) { continue; }
                    style( g, i );
                    g -> SetLineStyle( q % 2 ? 2 : 1 );
                    if ( q >= 2 ) { g -> SetMarkerStyle( 24 + ( q % 2 ) ); }
                    g -> Draw( "PL same" );
                    lg -> AddEntry( g, Form( "%s: %s (ndf %d)", cfg.c_str(), curves[ q ].second.c_str(), ndf_of( cfg ) ), "pl" );
                }
                ++i;
            }
            TLine l( 0.7, 1, 2000, 1 );
            l.SetLineStyle( 2 );
            l.SetLineColor( kGray + 2 );
            l.Draw();
            lg -> Draw();
            labels( c, 0.20, 0.88, false );
            cv -> RedrawAxis();
            save( cv, "chi2_vs_iter_" + tag );
            delete cv;
        }

        // pseudo-data bias against iterations
        {
            auto * cv = new TCanvas( "c_bias", "", 500, 500 );
            cv -> SetLogx();
            auto * fr = cv -> DrawFrame( 0.7, -0.25, 2000, 0.45, ";iterations of the final pass;#LTx_{J}#GT_{unfolded} - #LTx_{J}#GT_{true} (pseudo-data)" );
            fr -> GetXaxis() -> SetMoreLogLabels();
            auto * lg = new TLegend( 0.20, 0.56, 0.62, 0.74 );
            lg -> SetTextSize( 0.03 );
            int i = 0;
            for ( const std::string cfg : { "nominal", "NOUF", "NOUF_SUB10", "FAKESUB" } )
            {
                auto * g = dynamic_cast< TGraphErrors * >( f -> Get( ( "g_bias_mc_" + cfg ).c_str() ) );
                if ( !g ) { continue; }
                style( g, i++ );
                g -> Draw( "PL same" );
                lg -> AddEntry( g, cfg.c_str(), "pl" );
            }
            TLine l( 0.7, 0, 2000, 0 );
            l.SetLineStyle( 2 );
            l.SetLineColor( kGray + 2 );
            l.Draw();
            lg -> Draw();
            labels( c, 0.20, 0.88, true );
            TLatex t;
            t.SetNDC();
            t.SetTextSize( 0.028 );
            t.DrawLatex( 0.20, 0.20, "error bars: rms over replicas" );
            cv -> RedrawAxis();
            save( cv, "bias_vs_iter_" + tag );
            delete cv;
        }

        // truth-leading rows
        {
            auto * cv = new TCanvas( "c_rows", "", 500, 500 );
            cv -> SetLogx();
            auto * h0 = dynamic_cast< TH1D * >( f -> Get( "h_rows_final_it0" ) );
            if ( h0 )
            {
                auto * fr = cv -> DrawFrame( 7, 0, 107, 1.0, ";truth p_{T,1} [GeV];fraction of the unfolded truth (whole plane)" );
                fr -> GetXaxis() -> SetMoreLogLabels();
                auto * lg = new TLegend( 0.58, 0.55, 0.93, 0.75 );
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
                h -> SetMarkerStyle( 20 );
                h -> GetXaxis() -> SetTitle( "index" );
                h -> GetYaxis() -> SetTitle( "singular value / largest" );
                auto * hc = static_cast< TH1D * >( h -> Clone( "h_sv_norm" ) );
                const double m = h -> GetMaximum();
                hc -> Scale( 1.0 / m );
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

        // Tikhonov scan
        {
            auto * gm = dynamic_cast< TGraphErrors * >( f -> Get( "g_mean_data_NOUF_TIKHONOV" ) );
            auto * gm2 = dynamic_cast< TGraphErrors * >( f -> Get( "g_mean_data_TIKHONOV" ) );
            if ( gm && gm2 )
            {
                auto * cv = new TCanvas( "c_tik", "", 500, 500 );
                cv -> SetLogx();
                auto * fr = cv -> DrawFrame( 3e-4, 0.3, 3e3, 1.2, ";#lambda (penalty toward the prior);#LTx_{J}#GT, refold #chi^{2} / ndf / 20" );
                fr -> GetXaxis() -> SetMoreLogLabels( false );
                auto * lg = new TLegend( 0.20, 0.56, 0.62, 0.74 );
                lg -> SetTextSize( 0.028 );
                style( gm2, 0 );
                style( gm, 1 );
                gm2 -> Draw( "PL same" );
                gm -> Draw( "PL same" );
                lg -> AddEntry( gm2, "#LTx_{J}#GT, nominal reco region", "pl" );
                lg -> AddEntry( gm, "#LTx_{J}#GT, no 25-30 GeV reco row", "pl" );
                auto * g1 = scaled( "g_chi2s_data_TIKHONOV", 1.0 / ndf_of( "TIKHONOV" ) / 20.0 );
                auto * g2 = scaled( "g_chi2s_data_NOUF_TIKHONOV", 1.0 / ndf_of( "NOUF_TIKHONOV" ) / 20.0 );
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
                    lg -> AddEntry( g1, "#chi^{2} / ndf / 20 (data #oplus sim err), nominal", "pl" );
                    lg -> AddEntry( g2, "#chi^{2} / ndf / 20, no 25-30 GeV row", "pl" );
                }
                lg -> Draw();
                labels( c, 0.20, 0.88, false );
                cv -> RedrawAxis();
                save( cv, "tikhonov_" + tag );
                delete cv;
            }
        }
        f -> Close();
    }
    return 0;
}

#endif
