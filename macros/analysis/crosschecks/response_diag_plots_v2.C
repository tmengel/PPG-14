#ifndef _RESPONSE_DIAG_PLOTS_V2_C_
#define _RESPONSE_DIAG_PLOTS_V2_C_

// response_diag_plots_v2.C: figures of response_diag_v2 (refold of the stored result at 2 iterations against the reco-level data,
// with the statistical uncertainty of the simulation added to the refolded prediction).
// Input: <indir>/<label>_c{0..3}.root written by response_diag_v2.C. Output (PDF) in <outdir>:
//   pull_map_<label>_c<c>.pdf    (data - refold) / sigma per reco half-plane cell; left sigma = sigma_data, middle sigma^2 = sigma_data^2 +
//                                 sigma_sim^2 (forward toys: stored truth folded with fluctuated responses), right the same with the full toys
//                                 (data unfolded and refolded with each fluctuated response); values printed in the cells
//   sigma_ratio_<label>.pdf      sigma_sim (forward) / sigma_data per cell, four classes
//   xj_refold_<label>.pdf        reco x_J: data against the refold, band = sigma_sim (forward), ratio data / refold; four classes
//   chi2_summary.pdf             half-plane chi2 / ndf per class and run: data errors only, + forward, + full (labels given as a list)
// Run: root -l -b -q 'response_diag_plots_v2.C("in","out","nominal MIRROR")'

#include <sPhenixStyle.C>

#include <TCanvas.h>
#include <TFile.h>
#include <TGraph.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TStyle.h>
#include <TSystem.h>

#include <cmath>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

int response_diag_plots_v2( const std::string & indir = "."
                          , const std::string & outdir = "."
                          , const std::string & labels = "nominal MIRROR" )
{
    SetsPhenixStyle();
    gSystem -> Exec( Form( "mkdir -p %s", outdir.c_str() ) );
    const std::vector< std::string > cname = { "0-10 %", "10-30 %", "30-50 %", "50-90 %" };
    const std::vector< int > col = { kBlack, kAzure + 2, kRed + 1, kGreen + 3, kViolet - 1, kOrange + 7 };
    const std::vector< int > mk = { 20, 21, 33, 34, 22 };

    std::vector< std::string > runs;
    {
        std::istringstream is( labels );
        std::string s;
        while ( is >> s ) { runs.push_back( s ); }
    }
    if ( runs.empty() ) { std::cout << "no labels" << std::endl; return 1; }

    auto open = [ & ]( const std::string & label, const int c ) -> TFile *
    {
        auto * f = TFile::Open( Form( "%s/%s_c%d.root", indir.c_str(), label.c_str(), c ) );
        if ( !f || f -> IsZombie() ) { std::cout << "missing " << indir << "/" << label << "_c" << c << ".root" << std::endl; return nullptr; }
        return f;
    };

    auto style_map = []( TH2D * h, const std::string & ztitle )
    {
        h -> GetXaxis() -> SetRangeUser( 25.0, 74.4 );
        h -> GetYaxis() -> SetRangeUser( 8.4, 62.0 );
        h -> GetXaxis() -> SetTitle( "reco p_{T,1} [GeV]" );
        h -> GetYaxis() -> SetTitle( "reco p_{T,2} [GeV]" );
        h -> GetZaxis() -> SetTitle( ztitle.c_str() );
        h -> GetXaxis() -> SetTitleOffset( 1.1 );
        h -> GetYaxis() -> SetTitleOffset( 1.1 );
        h -> GetZaxis() -> SetTitleOffset( 1.45 );
        h -> GetXaxis() -> SetNdivisions( 505 );
    };

    for ( const auto & label : runs )
    {
        std::vector< TFile * > files( 4, nullptr );
        for ( int c = 0; c < 4; ++c ) { files[ c ] = open( label, c ); if ( !files[ c ] ) { return 1; } }

        // 1. pull maps, three error definitions
        for ( int c = 0; c < 4; ++c )
        {
            auto * hs = dynamic_cast< TH1D * >( files[ c ] -> Get( "h_summary" ) );
            auto * c1 = new TCanvas( Form( "c_pull_%s_%d", label.c_str(), c ), "", 2100, 700 );
            const std::vector< std::string > which = { "h_pull_data", "h_pull_fwd", "h_pull_full" };
            const std::vector< std::string > what = { "#sigma = #sigma_{data}", "#sigma^{2} = #sigma_{data}^{2} + #sigma_{sim}^{2} (forward toys)",
                                                      "#sigma^{2} = #sigma_{data}^{2} + #sigma_{sim}^{2} (full toys)" };
            const std::vector< int > ichi = { 1, 4, 7 };
            const std::vector< int > ixj = { 3, 5, 8 };
            // common z range from the data-only map
            double amax = 0.0;
            {
                auto * h0 = dynamic_cast< TH2D * >( files[ c ] -> Get( "h_pull_data" ) );
                for ( int ix = 1; ix <= h0 -> GetNbinsX(); ++ix )
                {
                    for ( int iy = 1; iy <= h0 -> GetNbinsY(); ++iy ) { amax = std::max( amax, std::fabs( h0 -> GetBinContent( ix, iy ) ) ); }
                }
            }
            const double z = std::max( 3.0, std::ceil( amax ) );
            for ( int p = 0; p < 3; ++p )
            {
                c1 -> cd();
                auto * pad = new TPad( Form( "p%d", p ), "", p / 3.0, 0.0, ( p + 1 ) / 3.0, 1.0 );
                pad -> SetRightMargin( 0.20 );
                pad -> SetLeftMargin( 0.14 );
                pad -> SetTopMargin( 0.23 );
                pad -> SetBottomMargin( 0.14 );
                pad -> Draw();
                pad -> cd();
                auto * h = dynamic_cast< TH2D * >( files[ c ] -> Get( which[ p ].c_str() ) -> Clone( Form( "hp_%s_%d_%d", label.c_str(), c, p ) ) );
                auto * ht = dynamic_cast< TH2D * >( h -> Clone( Form( "ht_%s_%d_%d", label.c_str(), c, p ) ) );
                for ( int ix = 1; ix <= h -> GetNbinsX(); ++ix )
                {
                    for ( int iy = 1; iy <= h -> GetNbinsY(); ++iy ) { if ( h -> GetBinContent( ix, iy ) == 0.0 ) { h -> SetBinContent( ix, iy, -1.0e4 ); } }
                }
                h -> SetMinimum( -z );
                h -> SetMaximum( z );
                style_map( h, "(data #minus refold) / #sigma" );
                gStyle -> SetPalette( kLightTemperature );
                gStyle -> SetPaintTextFormat( ".0f" );
                ht -> SetMarkerSize( 1.5 );
                h -> Draw( "COLZ" );
                ht -> Draw( "TEXT SAME" );
                TLatex tl;
                tl.SetNDC();
                tl.SetTextSize( 0.042 );
                tl.DrawLatex( 0.14, 0.94, "#it{#bf{sPHENIX}} Internal" );
                tl.SetTextSize( 0.036 );
                tl.DrawLatex( 0.14, 0.895, Form( "Au+Au #sqrt{s_{NN}} = 200 GeV, %s, %s", cname[ c ].c_str(), label.c_str() ) );
                const double chi = hs ? hs -> GetBinContent( ichi[ p ] ) : 0.0;
                const double ndf = hs ? hs -> GetBinContent( 2 ) : 0.0;
                const double xj = hs ? hs -> GetBinContent( ixj[ p ] ) : 0.0;
                tl.SetTextSize( 0.034 );
                tl.DrawLatex( 0.14, 0.85, what[ p ].c_str() );
                tl.DrawLatex( 0.14, 0.805, Form( "refold, 2 iterations: #chi^{2} = %.0f / %.0f, x_{J} #chi^{2} = %.1f / 7", chi, ndf, xj ) );
                pad -> RedrawAxis();
            }
            const std::string out = Form( "%s/pull_map_%s_c%d.pdf", outdir.c_str(), label.c_str(), c );
            c1 -> SaveAs( out.c_str() );
            std::cout << "Wrote " << out << std::endl;
        }

        // 2. sigma_sim / sigma_data maps
        {
            auto * c2 = new TCanvas( Form( "c_sig_%s", label.c_str() ), "", 1400, 1400 );
            for ( int c = 0; c < 4; ++c )
            {
                c2 -> cd();
                auto * pad = new TPad( Form( "ps%d", c ), "", 0.5 * ( c % 2 ), 0.5 * ( 1 - c / 2 ), 0.5 * ( c % 2 + 1 ), 0.5 * ( 2 - c / 2 ) );
                pad -> SetRightMargin( 0.20 );
                pad -> SetLeftMargin( 0.14 );
                pad -> SetTopMargin( 0.15 );
                pad -> SetBottomMargin( 0.14 );
                pad -> SetLogz();
                pad -> Draw();
                pad -> cd();
                auto * hd = dynamic_cast< TH2D * >( files[ c ] -> Get( "h_sigma_data" ) );
                auto * h = dynamic_cast< TH2D * >( files[ c ] -> Get( "h_sigma_sim_fwd" ) -> Clone( Form( "hr_%s_%d", label.c_str(), c ) ) );
                for ( int ix = 1; ix <= h -> GetNbinsX(); ++ix )
                {
                    for ( int iy = 1; iy <= h -> GetNbinsY(); ++iy )
                    {
                        const double d = hd -> GetBinContent( ix, iy );
                        h -> SetBinContent( ix, iy, d > 0 ? h -> GetBinContent( ix, iy ) / d : 0.0 );
                        h -> SetBinError( ix, iy, 0.0 );
                    }
                }
                auto * ht = dynamic_cast< TH2D * >( h -> Clone( Form( "hrt_%s_%d", label.c_str(), c ) ) );
                h -> SetMinimum( 0.05 );
                h -> SetMaximum( 20.0 );
                style_map( h, "#sigma_{sim} (forward) / #sigma_{data}" );
                gStyle -> SetPalette( kBird );
                gStyle -> SetPaintTextFormat( ".1f" );
                ht -> SetMarkerSize( 1.2 );
                h -> Draw( "COLZ" );
                ht -> Draw( "TEXT SAME" );
                TLatex tl;
                tl.SetNDC();
                tl.SetTextSize( 0.042 );
                tl.DrawLatex( 0.14, 0.92, "#it{#bf{sPHENIX}} Internal" );
                tl.SetTextSize( 0.036 );
                tl.DrawLatex( 0.14, 0.88, Form( "Au+Au #sqrt{s_{NN}} = 200 GeV, %s, %s", cname[ c ].c_str(), label.c_str() ) );
                pad -> RedrawAxis();
            }
            const std::string out = Form( "%s/sigma_ratio_%s.pdf", outdir.c_str(), label.c_str() );
            c2 -> SaveAs( out.c_str() );
            std::cout << "Wrote " << out << std::endl;
        }

        // 3. reco x_J: data against the refold with the simulation band
        {
            auto * c3 = new TCanvas( Form( "c_xj_%s", label.c_str() ), "", 1600, 700 );
            for ( int c = 0; c < 4; ++c )
            {
                auto * hs = dynamic_cast< TH1D * >( files[ c ] -> Get( "h_summary" ) );
                auto * hd = dynamic_cast< TH1D * >( files[ c ] -> Get( "h_xj_data" ) );
                auto * hf = dynamic_cast< TH1D * >( files[ c ] -> Get( "h_xj_refold_fwd" ) );
                const double x0 = 0.25 * c;
                const double x1 = 0.25 * ( c + 1 );
                c3 -> cd();
                auto * pt = new TPad( Form( "pt%d", c ), "", x0, 0.30, x1, 1.0 );
                pt -> SetBottomMargin( 0.02 );
                pt -> SetLeftMargin( 0.18 );
                pt -> SetRightMargin( 0.04 );
                pt -> SetTopMargin( 0.06 );
                pt -> Draw();
                c3 -> cd();
                auto * pb = new TPad( Form( "pb%d", c ), "", x0, 0.0, x1, 0.30 );
                pb -> SetTopMargin( 0.02 );
                pb -> SetBottomMargin( 0.35 );
                pb -> SetLeftMargin( 0.18 );
                pb -> SetRightMargin( 0.04 );
                pb -> Draw();
                pt -> cd();
                double ymax = 0.0;
                for ( int b = 1; b <= hd -> GetNbinsX(); ++b ) { if ( hd -> GetBinLowEdge( b ) > 0.27 ) { ymax = std::max( ymax, hd -> GetBinContent( b ) + hd -> GetBinError( b ) ); } }
                auto * fr = pt -> DrawFrame( 0.28, 0.0, 1.0, 1.6 * ymax );
                fr -> GetYaxis() -> SetTitle( "1/N dN/dx_{J}^{reco}" );
                fr -> GetXaxis() -> SetLabelSize( 0.0 );
                fr -> GetYaxis() -> SetTitleSize( 0.06 );
                fr -> GetYaxis() -> SetLabelSize( 0.05 );
                fr -> GetYaxis() -> SetNdivisions( 505 );
                auto * band = dynamic_cast< TH1D * >( hf -> Clone( Form( "band_%s_%d", label.c_str(), c ) ) );
                band -> SetFillColorAlpha( kAzure + 2, 0.35 );
                band -> SetLineColor( kAzure + 2 );
                band -> SetMarkerSize( 0 );
                band -> Draw( "E2 SAME" );
                auto * line = dynamic_cast< TH1D * >( hf -> Clone( Form( "line_%s_%d", label.c_str(), c ) ) );
                for ( int b = 1; b <= line -> GetNbinsX(); ++b ) { line -> SetBinError( b, 0.0 ); }
                line -> SetLineColor( kAzure + 2 );
                line -> SetLineWidth( 2 );
                line -> Draw( "HIST SAME" );
                hd -> SetMarkerStyle( 20 );
                hd -> SetMarkerColor( kBlack );
                hd -> SetLineColor( kBlack );
                hd -> Draw( "PE SAME" );
                TLatex tl;
                tl.SetNDC();
                tl.SetTextSize( 0.055 );
                if ( c == 0 ) { tl.DrawLatex( 0.22, 0.86, "#it{#bf{sPHENIX}} Internal" ); }
                tl.SetTextSize( 0.048 );
                tl.DrawLatex( 0.22, c == 0 ? 0.79 : 0.86, Form( "Au+Au %s, %s", cname[ c ].c_str(), label.c_str() ) );
                if ( hs )
                {
                    tl.DrawLatex( 0.22, c == 0 ? 0.72 : 0.79, Form( "#chi^{2}/7: %.1f (data), %.1f (+sim)", hs -> GetBinContent( 3 ), hs -> GetBinContent( 5 ) ) );
                }
                if ( c == 0 )
                {
                    auto * lg = new TLegend( 0.42, 0.40, 0.95, 0.56 );
                    lg -> SetBorderSize( 0 );
                    lg -> SetFillStyle( 0 );
                    lg -> SetTextSize( 0.045 );
                    lg -> AddEntry( hd, "data (reco level)", "PE" );
                    lg -> AddEntry( band, "refold, 2 it., #sigma_{sim} (fwd)", "LF" );
                    lg -> Draw();
                }
                pt -> RedrawAxis();
                pb -> cd();
                auto * frr = pb -> DrawFrame( 0.28, 0.5, 1.0, 1.5 );
                frr -> GetXaxis() -> SetTitle( "x_{J}^{reco}" );
                frr -> GetYaxis() -> SetTitle( "data / refold" );
                frr -> GetXaxis() -> SetLabelSize( 0.11 );
                frr -> GetXaxis() -> SetTitleSize( 0.13 );
                frr -> GetYaxis() -> SetLabelSize( 0.11 );
                frr -> GetYaxis() -> SetTitleSize( 0.11 );
                frr -> GetYaxis() -> SetTitleOffset( 0.75 );
                frr -> GetXaxis() -> SetTitleOffset( 1.1 );
                frr -> GetYaxis() -> SetNdivisions( 505 );
                frr -> GetXaxis() -> SetNdivisions( 505 );
                auto * rb = dynamic_cast< TH1D * >( band -> Clone( Form( "rb_%s_%d", label.c_str(), c ) ) );
                auto * rd = dynamic_cast< TH1D * >( hd -> Clone( Form( "rd_%s_%d", label.c_str(), c ) ) );
                for ( int b = 1; b <= rb -> GetNbinsX(); ++b )
                {
                    const double r = line -> GetBinContent( b );
                    rb -> SetBinContent( b, r > 0 ? 1.0 : 0.0 );
                    rb -> SetBinError( b, r > 0 ? band -> GetBinError( b ) / r : 0.0 );
                    rd -> SetBinContent( b, r > 0 ? hd -> GetBinContent( b ) / r : 0.0 );
                    rd -> SetBinError( b, r > 0 ? hd -> GetBinError( b ) / r : 0.0 );
                }
                rb -> Draw( "E2 SAME" );
                TLine one( 0.28, 1.0, 1.0, 1.0 );
                one.SetLineStyle( 2 );
                one.SetLineColor( kGray + 2 );
                one.DrawClone();
                rd -> Draw( "PE SAME" );
                pb -> RedrawAxis();
            }
            const std::string out = Form( "%s/xj_refold_%s.pdf", outdir.c_str(), label.c_str() );
            c3 -> SaveAs( out.c_str() );
            std::cout << "Wrote " << out << std::endl;
        }
        for ( auto * f : files ) { f -> Close(); }
    }

    // 4. chi2 / ndf summary over the runs
    {
        auto * c4 = new TCanvas( "c_chi2_summary", "", 700, 600 );
        c4 -> SetLogy();
        c4 -> SetLeftMargin( 0.16 );
        auto * fr = c4 -> DrawFrame( -0.5, 0.1, 3.5, 3000.0 );
        fr -> GetXaxis() -> SetNdivisions( 4, false );
        fr -> GetXaxis() -> SetLabelSize( 0.0 );
        fr -> GetXaxis() -> SetTitle( "centrality class" );
        fr -> GetYaxis() -> SetTitle( "half-plane #chi^{2} / ndf, refold at 2 iterations" );
        TLatex tc;
        tc.SetTextSize( 0.04 );
        tc.SetTextAlign( 23 );
        for ( int c = 0; c < 4; ++c ) { tc.DrawLatex( c, 0.085, cname[ c ].c_str() ); }
        auto * lg = new TLegend( 0.62, 0.70, 0.95, 0.90 );
        auto * lk = new TLegend( 0.62, 0.48, 0.95, 0.64 );
        lk -> SetBorderSize( 0 );
        lk -> SetFillStyle( 0 );
        lk -> SetTextSize( 0.032 );
        lg -> SetBorderSize( 0 );
        lg -> SetFillStyle( 0 );
        lg -> SetTextSize( 0.032 );
        const std::vector< int > ichi = { 1, 4, 7 };
        const std::vector< std::string > tag = { "data only", "+ sim (fwd)", "+ sim (full)" };
        const int nr = static_cast< int >( runs.size() );
        for ( int r = 0; r < nr; ++r )
        {
            for ( int k = 0; k < 3; ++k )
            {
                auto * g = new TGraph();
                for ( int c = 0; c < 4; ++c )
                {
                    auto * f = open( runs[ r ], c );
                    if ( !f ) { return 1; }
                    auto * hs = dynamic_cast< TH1D * >( f -> Get( "h_summary" ) );
                    const double x = c - 0.3 + 0.6 * ( r * 3 + k + 0.5 ) / ( 3.0 * nr );
                    g -> SetPoint( g -> GetN(), x, hs -> GetBinContent( ichi[ k ] ) / hs -> GetBinContent( 2 ) );
                    f -> Close();
                }
                const int m = mk[ r % mk.size() ];
                const std::vector< int > open_mk = { 24, 25, 27, 28, 26 };
                g -> SetMarkerStyle( k == 0 ? m : open_mk[ r % open_mk.size() ] );
                g -> SetMarkerColor( col[ r % col.size() ] );
                g -> SetLineColor( col[ r % col.size() ] );
                g -> SetMarkerSize( k == 2 ? 1.0 : 1.4 );
                g -> Draw( "P SAME" );
                if ( k == 0 ) { lg -> AddEntry( g, runs[ r ].c_str(), "P" ); }
                if ( r == 0 )
                {
                    auto * gk = dynamic_cast< TGraph * >( g -> Clone() );
                    gk -> SetMarkerColor( kBlack );
                    lk -> AddEntry( gk, tag[ k ].c_str(), "P" );
                }
            }
        }
        TLine one( -0.5, 1.0, 3.5, 1.0 );
        one.SetLineStyle( 2 );
        one.SetLineColor( kGray + 2 );
        one.DrawClone();
        lg -> Draw();
        lk -> Draw();
        TLatex tl;
        tl.SetNDC();
        tl.SetTextSize( 0.04 );
        tl.DrawLatex( 0.20, 0.88, "#it{#bf{sPHENIX}} Internal" );
        tl.SetTextSize( 0.035 );
        tl.DrawLatex( 0.20, 0.83, "Au+Au #sqrt{s_{NN}} = 200 GeV" );
        tl.DrawLatex( 0.20, 0.78, "anti-k_{t} R = 0.3, reco (p_{T,1}, p_{T,2})" );
        c4 -> RedrawAxis();
        const std::string out = Form( "%s/chi2_summary.pdf", outdir.c_str() );
        c4 -> SaveAs( out.c_str() );
        std::cout << "Wrote " << out << std::endl;
    }
    return 0;
}

#endif
