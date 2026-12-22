// forward_fold_plots_v1.C (2026-12-22): figures of the forward-folded comparison (forward_fold_v1.C).
// Input: <indir>/c<class>.root with h_rxj_data (reco-level x_J of the data, toy errors) and h_rxj_<hypothesis> (truth hypotheses folded
// with the response: simulation truth, unfolded p+p shape, models, and the unfolded result refolded at 2 and 10 iterations).
// Output: <outdir>/forward_fold_cent<class>.pdf (distributions and ratio to the data, 0.28 < x_J < 1) and forward_fold_chi2.txt.
// The chi2 is over the 7 x_J bins with the diagonal statistical errors of the data only; the Hybrid band is the envelope of the four
// medium variants. Everything is drawn as stored (per unit x_J, normalized over the full x_J axis), no renormalization.
//   root -l -b -q 'forward_fold_plots_v1.C("<indir>","<outdir>")'
#ifndef _FORWARD_FOLD_PLOTS_V1_C_
#define _FORWARD_FOLD_PLOTS_V1_C_

#include <sPhenixStyle.C>

#include <TCanvas.h>
#include <TFile.h>
#include <TGraphAsymmErrors.h>
#include <TH1D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TSystem.h>

#include <cmath>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

int forward_fold_plots_v1( const std::string & indir = "."
                         , const std::string & outdir = "plots/forward_fold_v1" )
{
    SetsPhenixStyle();
    gSystem -> Exec( ( "mkdir -p " + outdir ).c_str() );
    const char * cname[ 4 ] = { "0-10%", "10-30%", "30-50%", "50-90%" };
    const double xlo = 0.28;
    const int nx = 7;
    std::ofstream txt( outdir + "/forward_fold_chi2.txt" );
    txt << "# chi2 over the 7 reco x_J bins (0.28-1), diagonal statistical errors of the data; reco <x_J> in brackets" << std::endl;
    struct Curve { std::string key; std::string label; int color; int style; };
    const std::vector< Curve > curves = {
        { "pp", "p+p shape", kBlack, 1 },
        { "simtruth", "PYTHIA 8 truth", kGray + 2, 2 },
        { "jewel_recoil_4momsub", "JEWEL, recoils (4MomSub)", kRed + 1, 1 },
        { "xscape_medium", "X-SCAPE", kGreen + 3, 1 },
        { "result_it2", "Unfolded result, refolded (2 it.)", kViolet - 1, 1 },
        { "result_it10", "Unfolded result, refolded (10 it.)", kOrange + 7, 2 } };
    const std::vector< std::string > hyb = { "hybrid_tc145_nowake", "hybrid_tc145_wake", "hybrid_tc170_nowake", "hybrid_tc170_wake" };
    const std::vector< std::string > all = { "pp", "simtruth", "perbindata", "hybrid_vacuum", "hybrid_tc145_nowake", "hybrid_tc145_wake", "hybrid_tc170_nowake"
                                           , "hybrid_tc170_wake", "xscape_vacuum", "xscape_medium", "jewel_vacuum", "jewel_norecoil", "jewel_recoil_4momsub"
                                           , "result_it2", "result_it10" };
    for ( int c = 0; c < 4; ++c )
    {
        auto * f = TFile::Open( Form( "%s/c%d.root", indir.c_str(), c ) );
        if ( !f || f -> IsZombie() ) { std::cout << "no file for class " << c << std::endl; return 1; }
        auto * hd = dynamic_cast< TH1D * >( f -> Get( "h_rxj_data" ) );
        if ( !hd ) { return 1; }
        const int nb = hd -> GetNbinsX();
        auto mean_of = [ & ]( TH1 * h )
        {
            double s = 0;
            double sx = 0;
            for ( int b = nb - nx + 1; b <= nb; ++b ) { const double w = h -> GetBinContent( b ) * h -> GetBinWidth( b ); s += w; sx += w * h -> GetBinCenter( b ); }
            return ( s > 0 ? sx / s : 0.0 );
        };
        txt << "class " << cname[ c ] << "  data <x_J> " << Form( "%.4f", mean_of( hd ) ) << std::endl;
        for ( const auto & k : all )
        {
            auto * h = dynamic_cast< TH1D * >( f -> Get( ( "h_rxj_" + k ).c_str() ) );
            if ( !h ) { continue; }
            double c2 = 0;
            for ( int b = nb - nx + 1; b <= nb; ++b ) { const double d = h -> GetBinContent( b ) - hd -> GetBinContent( b ); c2 += d * d / ( hd -> GetBinError( b ) * hd -> GetBinError( b ) ); }
            txt << Form( "  %-24s chi2 %8.1f  [%.4f]", k.c_str(), c2, mean_of( h ) ) << std::endl;
        }
        auto * cv = new TCanvas( Form( "c_forward_fold_%d", c ), "", 500, 700 );
        auto * p1 = new TPad( "p1", "", 0, 0.30, 1, 1 );
        auto * p2 = new TPad( "p2", "", 0, 0, 1, 0.30 );
        p1 -> SetBottomMargin( 0.02 );
        p2 -> SetTopMargin( 0.03 );
        p2 -> SetBottomMargin( 0.35 );
        p1 -> Draw();
        p2 -> Draw();
        double ymax = 0;
        for ( int b = nb - nx + 1; b <= nb; ++b ) { ymax = std::max( ymax, hd -> GetBinContent( b ) ); }
        p1 -> cd();
        auto * fr = p1 -> DrawFrame( xlo, 0, 1.0, 2.6 * ymax );
        fr -> SetTitle( ";x_{J}^{reco};1/N dN/dx_{J}^{reco}" );
        fr -> GetXaxis() -> SetLabelSize( 0 );
        p2 -> cd();
        auto * fr2 = p2 -> DrawFrame( xlo, 0.4, 1.0, 1.6 );
        fr2 -> SetTitle( ";x_{J}^{reco};Folded / data" );
        fr2 -> GetXaxis() -> SetLabelSize( 0.11 );
        fr2 -> GetXaxis() -> SetTitleSize( 0.12 );
        fr2 -> GetYaxis() -> SetLabelSize( 0.10 );
        fr2 -> GetYaxis() -> SetTitleSize( 0.11 );
        fr2 -> GetYaxis() -> SetTitleOffset( 0.65 );
        fr2 -> GetYaxis() -> SetNdivisions( 505 );
        // Hybrid envelope
        auto * gb = new TGraphAsymmErrors( nx );
        auto * gbr = new TGraphAsymmErrors( nx );
        for ( int m = 0; m < nx; ++m )
        {
            const int b = nb - nx + 1 + m;
            double lo = 1e9;
            double hi = -1e9;
            for ( const auto & k : hyb )
            {
                auto * h = dynamic_cast< TH1D * >( f -> Get( ( "h_rxj_" + k ).c_str() ) );
                if ( !h ) { continue; }
                lo = std::min( lo, h -> GetBinContent( b ) );
                hi = std::max( hi, h -> GetBinContent( b ) );
            }
            const double x = hd -> GetBinCenter( b );
            const double w = 0.5 * hd -> GetBinWidth( b );
            const double d = hd -> GetBinContent( b );
            gb -> SetPoint( m, x, 0.5 * ( lo + hi ) );
            gb -> SetPointError( m, w, w, 0.5 * ( hi - lo ), 0.5 * ( hi - lo ) );
            gbr -> SetPoint( m, x, 0.5 * ( lo + hi ) / d );
            gbr -> SetPointError( m, w, w, 0.5 * ( hi - lo ) / d, 0.5 * ( hi - lo ) / d );
        }
        gb -> SetFillColorAlpha( kAzure + 2, 0.35 );
        gb -> SetLineColor( kAzure + 2 );
        gbr -> SetFillColorAlpha( kAzure + 2, 0.35 );
        p1 -> cd();
        gb -> Draw( "2 SAME" );
        p2 -> cd();
        gbr -> Draw( "2 SAME" );
        auto * leg = new TLegend( 0.19, 0.40, 0.62, 0.70 );
        leg -> SetBorderSize( 0 );
        leg -> SetFillStyle( 0 );
        leg -> SetTextSize( 0.036 );
        leg -> AddEntry( hd, "Data, reconstructed", "PE" );
        leg -> AddEntry( gb, "Hybrid, medium variants", "F" );
        for ( const auto & cu : curves )
        {
            auto * h = dynamic_cast< TH1D * >( f -> Get( ( "h_rxj_" + cu.key ).c_str() ) );
            if ( !h ) { continue; }
            auto * hc = dynamic_cast< TH1D * >( h -> Clone( Form( "hc_%s_%d", cu.key.c_str(), c ) ) );
            hc -> SetLineColor( cu.color );
            hc -> SetLineStyle( cu.style );
            hc -> SetLineWidth( 2 );
            hc -> SetMarkerSize( 0 );
            for ( int b = 1; b <= nb; ++b ) { hc -> SetBinError( b, 0 ); }
            hc -> GetXaxis() -> SetRangeUser( xlo + 1e-4, 1.0 - 1e-4 );
            p1 -> cd();
            hc -> Draw( "HIST SAME" );
            auto * hr = dynamic_cast< TH1D * >( hc -> Clone( Form( "hr_%s_%d", cu.key.c_str(), c ) ) );
            for ( int b = 1; b <= nb; ++b ) { hr -> SetBinContent( b, hd -> GetBinContent( b ) > 0 ? hc -> GetBinContent( b ) / hd -> GetBinContent( b ) : 0 ); }
            hr -> GetXaxis() -> SetRangeUser( xlo + 1e-4, 1.0 - 1e-4 );
            p2 -> cd();
            hr -> Draw( "HIST SAME" );
            leg -> AddEntry( hc, cu.label.c_str(), "L" );
        }
        hd -> SetMarkerStyle( 20 );
        hd -> SetMarkerColor( kBlack );
        hd -> SetLineColor( kBlack );
        hd -> GetXaxis() -> SetRangeUser( xlo + 1e-4, 1.0 - 1e-4 );
        p1 -> cd();
        hd -> Draw( "PE SAME" );
        leg -> Draw();
        TLatex tl;
        tl.SetNDC();
        tl.SetTextSize( 0.05 );
        tl.DrawLatex( 0.19, 0.88, "#it{#bf{sPHENIX}} Internal" );
        tl.SetTextSize( 0.04 );
        tl.DrawLatex( 0.19, 0.83, Form( "Au+Au #sqrt{s_{NN}} = 200 GeV, %s", cname[ c ] ) );
        tl.DrawLatex( 0.19, 0.78, "anti-k_{t} R = 0.3, reconstructed level" );
        tl.DrawLatex( 0.19, 0.73, "30 < p_{T,1}^{reco} < 43.2 GeV, p_{T,2}^{reco} > 10.1 GeV" );
        p1 -> RedrawAxis();
        p2 -> cd();
        auto * hdr = dynamic_cast< TH1D * >( hd -> Clone( Form( "hdr_%d", c ) ) );
        for ( int b = 1; b <= nb; ++b ) { const double d = hd -> GetBinContent( b ); hdr -> SetBinContent( b, d > 0 ? 1.0 : 0.0 ); hdr -> SetBinError( b, d > 0 ? hd -> GetBinError( b ) / d : 0.0 ); }
        hdr -> Draw( "PE SAME" );
        TLine ln;
        ln.SetLineStyle( 2 );
        ln.SetLineColor( kGray + 2 );
        ln.DrawLine( xlo, 1, 1, 1 );
        p2 -> RedrawAxis();
        const std::string out = Form( "%s/forward_fold_cent%d.pdf", outdir.c_str(), c );
        cv -> SaveAs( out.c_str() );
        std::cout << "Wrote " << out << std::endl;
    }
    std::cout << "Wrote " << outdir << "/forward_fold_chi2.txt" << std::endl;
    return 0;
}
#endif
