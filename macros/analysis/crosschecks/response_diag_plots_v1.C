#ifndef _RESPONSE_DIAG_PLOTS_V1_C_
#define _RESPONSE_DIAG_PLOTS_V1_C_

// response_diag_plots_v1.C: figures of response_diag_v1 (where in the reco (pT1, pT2) plane the response fails to describe the data).
// Input: <indir>/<label>_c{0..3}.root written by response_diag_v1.C. Output (PDF) in <outdir>:
//   pull_map_<label>_c<c>.pdf       (data - fold) / sigma_data per reco half-plane cell, left the refold of the result at 2 iterations,
//                                    right the fold of the simulation truth; symmetric z range, values printed in the cells
//   fake_fraction_<label>.pdf       fake share of the final (prior-weighted) response yield against reco pT2 for the reco leading rows
//                                    25-30, 30-36, 36-43.2 GeV; four classes; closed = all fakes, open dashed = fakes with truth outside
//   fake_scan_<label>.pdf           half-plane chi2 / ndf of the fold against the fake scale f (all fakes, fakes outside), 0-10 and 10-30 %
// Run: root -l -b -q 'response_diag_plots_v1.C("in","out","nominal")'

#include <sPhenixStyle.C>

#include <TCanvas.h>
#include <TFile.h>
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
#include <string>
#include <vector>

int response_diag_plots_v1( const std::string & indir = "."
                          , const std::string & outdir = "."
                          , const std::string & label = "nominal" )
{
    SetsPhenixStyle();
    gSystem -> Exec( Form( "mkdir -p %s", outdir.c_str() ) );
    const std::vector< std::string > cname = { "0-10 %", "10-30 %", "30-50 %", "50-90 %" };
    const std::vector< int > col = { kBlack, kAzure + 2, kRed + 1, kGreen + 3 };
    const std::vector< int > mk = { 20, 21, 33, 34 };
    const std::vector< int > mko = { 24, 25, 27, 28 };

    auto label_stack = []( double x, double y, const std::vector< std::string > & lines, double size )
    {
        TLatex tl;
        tl.SetNDC();
        tl.SetTextSize( size + 0.005 );
        tl.DrawLatex( x, y, "#it{#bf{sPHENIX}} Internal" );
        tl.SetTextSize( size );
        for ( size_t i = 0; i < lines.size(); ++i ) { tl.DrawLatex( x, y - 0.055 * ( i + 1 ), lines[ i ].c_str() ); }
    };

    std::vector< TFile * > files( 4, nullptr );
    for ( int c = 0; c < 4; ++c )
    {
        files[ c ] = TFile::Open( Form( "%s/%s_c%d.root", indir.c_str(), label.c_str(), c ) );
        if ( !files[ c ] || files[ c ] -> IsZombie() ) { std::cout << "missing " << indir << "/" << label << "_c" << c << ".root" << std::endl; return 1; }
    }

    // 1. pull maps
    for ( int c = 0; c < 4; ++c )
    {
        auto * hs = dynamic_cast< TH1D * >( files[ c ] -> Get( "h_summary" ) );
        auto * c1 = new TCanvas( Form( "c_pull_%d", c ), "", 1400, 700 );
        const std::vector< std::string > which = { "h_pull_refold", "h_pull_simtruth" };
        const std::vector< std::string > what = { "refold of the result, 2 iterations", "fold of the simulation truth" };
        for ( int p = 0; p < 2; ++p )
        {
            c1 -> cd();
            auto * pad = new TPad( Form( "p%d", p ), "", 0.5 * p, 0.0, 0.5 * ( p + 1 ), 1.0 );
            pad -> SetRightMargin( 0.20 );
            pad -> SetLeftMargin( 0.14 );
            pad -> SetTopMargin( 0.21 );
            pad -> SetBottomMargin( 0.14 );
            pad -> Draw();
            pad -> cd();
            auto * h = dynamic_cast< TH2D * >( files[ c ] -> Get( which[ p ].c_str() ) -> Clone( Form( "hp_%d_%d", c, p ) ) );
            double amax = 0.0;
            for ( int ix = 1; ix <= h -> GetNbinsX(); ++ix )
            {
                for ( int iy = 1; iy <= h -> GetNbinsY(); ++iy ) { amax = std::max( amax, std::fabs( h -> GetBinContent( ix, iy ) ) ); }
            }
            const double z = std::max( 3.0, std::ceil( amax ) );
            auto * ht = dynamic_cast< TH2D * >( h -> Clone( Form( "ht_%d_%d", c, p ) ) );
            for ( int ix = 1; ix <= h -> GetNbinsX(); ++ix )
            {
                for ( int iy = 1; iy <= h -> GetNbinsY(); ++iy ) { if ( h -> GetBinContent( ix, iy ) == 0.0 ) { h -> SetBinContent( ix, iy, -1.0e4 ); } }
            }
            h -> SetMinimum( -z );
            h -> SetMaximum( z );
            h -> GetXaxis() -> SetRangeUser( 25.0, 74.4 );
            h -> GetYaxis() -> SetRangeUser( 8.4, 62.0 );
            h -> GetXaxis() -> SetTitle( "reco p_{T,1} [GeV]" );
            h -> GetYaxis() -> SetTitle( "reco p_{T,2} [GeV]" );
            h -> GetZaxis() -> SetTitle( "(data #minus fold) / #sigma_{data}" );
            h -> GetXaxis() -> SetTitleOffset( 1.1 );
            h -> GetYaxis() -> SetTitleOffset( 1.1 );
            h -> GetZaxis() -> SetTitleOffset( 1.45 );
            h -> GetXaxis() -> SetNdivisions( 505 );
            gStyle -> SetPalette( kLightTemperature );
            gStyle -> SetPaintTextFormat( ".0f" );
            ht -> SetMarkerSize( 1.5 );
            h -> Draw( "COLZ" );
            ht -> Draw( "TEXT SAME" );
            TLatex tl;
            tl.SetNDC();
            tl.SetTextSize( 0.042 );
            tl.DrawLatex( 0.14, 0.94, "#it{#bf{sPHENIX}} Internal" );
            tl.SetTextSize( 0.038 );
            tl.DrawLatex( 0.47, 0.94, Form( "Au+Au #sqrt{s_{NN}} = 200 GeV, %s", cname[ c ].c_str() ) );
            const double chi = hs ? hs -> GetBinContent( p == 0 ? 1 : 4 ) : 0.0;
            const double ndf = hs ? hs -> GetBinContent( 2 ) : 0.0;
            const double xj = hs ? hs -> GetBinContent( p == 0 ? 3 : 5 ) : 0.0;
            tl.SetTextSize( 0.036 );
            tl.DrawLatex( 0.14, 0.885, Form( "%s", what[ p ].c_str() ) );
            tl.DrawLatex( 0.14, 0.835, Form( "half plane #chi^{2} = %.0f / %.0f, x_{J} #chi^{2} = %.1f / 7", chi, ndf, xj ) );
            pad -> RedrawAxis();
        }
        const std::string out = Form( "%s/pull_map_%s_c%d.pdf", outdir.c_str(), label.c_str(), c );
        c1 -> SaveAs( out.c_str() );
        std::cout << "Wrote " << out << std::endl;
    }

    // 2. fake fraction against reco pT2 for three leading rows
    {
        const std::vector< int > rows = { 8, 9, 10 };  // TH2 x bins (1-based): 25-30, 30-36, 36-43.2 GeV
        auto * c2 = new TCanvas( "c_fakefrac", "", 1500, 520 );
        for ( size_t ir = 0; ir < rows.size(); ++ir )
        {
            c2 -> cd();
            auto * pad = new TPad( Form( "pf%zu", ir ), "", ir / 3.0, 0.0, ( ir + 1 ) / 3.0, 1.0 );
            pad -> SetTopMargin( 0.06 );
            pad -> SetRightMargin( 0.04 );
            pad -> Draw();
            pad -> cd();
            auto * fr = pad -> DrawFrame( 8.4, 0.0, 43.2, 1.6 );
            fr -> GetXaxis() -> SetTitle( "reco p_{T,2} [GeV]" );
            fr -> GetYaxis() -> SetTitle( "fake fraction of the simulated reco yield" );
            TLegend * leg = new TLegend( 0.62, 0.64, 0.93, 0.90 );
            leg -> SetBorderSize( 0 );
            leg -> SetFillStyle( 0 );
            leg -> SetTextSize( 0.038 );
            double lo = 0.0;
            double hi = 0.0;
            for ( int c = 0; c < 4; ++c )
            {
                auto * fm = dynamic_cast< TH2D * >( files[ c ] -> Get( "h_frac_matched_final" ) );
                auto * fn = dynamic_cast< TH2D * >( files[ c ] -> Get( "h_frac_matchednk_final" ) );
                auto * fo = dynamic_cast< TH2D * >( files[ c ] -> Get( "h_frac_fakeout_final" ) );
                const int ix = rows[ ir ];
                lo = fm -> GetXaxis() -> GetBinLowEdge( ix );
                hi = fm -> GetXaxis() -> GetBinUpEdge( ix );
                auto * ha = fm -> ProjectionY( Form( "fa_%d_%zu", c, ir ), ix, ix );
                auto * hb = fm -> ProjectionY( Form( "fb_%d_%zu", c, ir ), ix, ix );
                ha -> Reset();
                hb -> Reset();
                for ( int iy = 1; iy <= ix; ++iy )
                {
                    const double m = fm -> GetBinContent( ix, iy );
                    if ( m <= 0.0 ) { continue; }
                    ha -> SetBinContent( iy, 1.0 - m - fn -> GetBinContent( ix, iy ) );
                    hb -> SetBinContent( iy, fo -> GetBinContent( ix, iy ) );
                }
                ha -> SetMarkerStyle( mk[ c ] );
                ha -> SetMarkerColor( col[ c ] );
                ha -> SetLineColor( col[ c ] );
                hb -> SetMarkerStyle( mko[ c ] );
                hb -> SetMarkerColor( col[ c ] );
                hb -> SetLineColor( col[ c ] );
                hb -> SetLineStyle( 2 );
                ha -> Draw( "P HIST SAME" );
                hb -> Draw( "P HIST SAME" );
                leg -> AddEntry( ha, cname[ c ].c_str(), "p" );
            }
            leg -> Draw();
            label_stack( 0.20, 0.88, { "Au+Au #sqrt{s_{NN}} = 200 GeV", Form( "reco p_{T,1} %.1f-%.1f GeV", lo, hi ), "closed: all fakes", "open: truth outside binning" }, 0.036 );
            pad -> RedrawAxis();
        }
        const std::string out = Form( "%s/fake_fraction_%s.pdf", outdir.c_str(), label.c_str() );
        c2 -> SaveAs( out.c_str() );
        std::cout << "Wrote " << out << std::endl;
    }

    // 3. fake scale scans
    {
        auto * c3 = new TCanvas( "c_scan", "", 1000, 520 );
        for ( int c = 0; c < 2; ++c )
        {
            c3 -> cd();
            auto * pad = new TPad( Form( "ps%d", c ), "", 0.5 * c, 0.0, 0.5 * ( c + 1 ), 1.0 );
            pad -> SetTopMargin( 0.06 );
            pad -> SetRightMargin( 0.04 );
            pad -> Draw();
            pad -> cd();
            auto * hs = dynamic_cast< TH1D * >( files[ c ] -> Get( "h_summary" ) );
            const double ndf = hs -> GetBinContent( 2 );
            const double ndfnu = hs -> GetBinContent( 8 );
            const std::vector< std::string > nm = { "h_scan_allfake", "h_scan_outfake", "h_scan_allfake_nounder", "h_scan_outfake_nounder" };
            const std::vector< std::string > lg = { "all fakes #times f", "fakes outside #times f", "all fakes, no 25-30 GeV row", "fakes outside, no 25-30 GeV row" };
            const std::vector< int > cc = { kBlack, kAzure + 2, kRed + 1, kGreen + 3 };
            const std::vector< int > ls = { 1, 1, 2, 2 };
            double ymax = 0.0;
            std::vector< TH1D * > hh;
            for ( size_t i = 0; i < nm.size(); ++i )
            {
                auto * h = dynamic_cast< TH1D * >( files[ c ] -> Get( nm[ i ].c_str() ) -> Clone( Form( "sc_%d_%zu", c, i ) ) );
                h -> Scale( 1.0 / ( i < 2 ? ndf : ndfnu ) );
                ymax = std::max( ymax, h -> GetMaximum() );
                hh.push_back( h );
            }
            auto * fr = pad -> DrawFrame( 0.5, 0.0, 2.0, 1.6 * ymax );
            fr -> GetXaxis() -> SetTitle( "fake scale f" );
            fr -> GetYaxis() -> SetTitle( "half-plane #chi^{2} / ndf of the fold" );
            TLegend * leg = new TLegend( 0.20, 0.44, 0.62, 0.66 );
            leg -> SetBorderSize( 0 );
            leg -> SetFillStyle( 0 );
            leg -> SetTextSize( 0.033 );
            for ( size_t i = 0; i < hh.size(); ++i )
            {
                hh[ i ] -> SetLineColor( cc[ i ] );
                hh[ i ] -> SetLineStyle( ls[ i ] );
                hh[ i ] -> SetLineWidth( 2 );
                hh[ i ] -> Draw( "HIST L SAME" );
                leg -> AddEntry( hh[ i ], lg[ i ].c_str(), "l" );
            }
            leg -> Draw();
            TLine ln;
            ln.SetLineStyle( 2 );
            ln.SetLineColor( kGray + 2 );
            ln.DrawLine( 1.0, 0.0, 1.0, 1.6 * ymax );
            label_stack( 0.20, 0.88, { Form( "Au+Au #sqrt{s_{NN}} = 200 GeV, %s", cname[ c ].c_str() ), "no re-unfolding" }, 0.038 );
            pad -> RedrawAxis();
        }
        const std::string out = Form( "%s/fake_scan_%s.pdf", outdir.c_str(), label.c_str() );
        c3 -> SaveAs( out.c_str() );
        std::cout << "Wrote " << out << std::endl;
    }
    for ( auto * f : files ) { f -> Close(); }
    return 0;
}

#endif
