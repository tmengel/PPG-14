#ifndef _XCHK_OVERLAY_PLOT_V1_C_
#define _XCHK_OVERLAY_PLOT_V1_C_
// xchk_overlay_plot_v1.C (2026-12-23): figure version of xchk_readout_corr_v1.C: per class the unit-area x_J distribution of the nominal
// (points, statistical errors of the toys) and of cross-check runs (lines), all with the nominal binning correction, and the ratio.
// Inputs : entries "label=pattern;..." (%d = class), nominal pattern, proj_correction_v11.root (h_corr_nominal_cent<c>),
//          statdir (proj_correction_stat_c<c>.root: h_xj_after with the statistical errors), outdir, tag of the output files
// Output : <outdir>/<tag>_cent<c>.pdf
#include "histo_opps.h"

#include <sPhenixStyle.C>

#include <TCanvas.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TSystem.h>

#include <cmath>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

int xchk_overlay_plot_v1( const std::string & entries, const std::string & nominal, const std::string & corrfile, const std::string & statdir,
                          const std::string & outdir, const std::string & tag = "xchk", const double rlo = 0.7, const double rhi = 1.3 )
{
    SetsPhenixStyle();
    TH1::AddDirectory( kFALSE );
    gSystem -> Exec( ( "mkdir -p " + outdir ).c_str() );
    const int k_nx = 7, k_first = 9, n = 15;
    const double xe[ k_nx + 1 ] = { 0.28, 0.336, 0.403, 0.483, 0.579, 0.695, 0.834, 1.0 };
    const char * cn[ 4 ] = { "0-10%", "10-30%", "30-50%", "50-90%" };
    const int col[ 5 ] = { kAzure + 2, kRed + 1, kGreen + 3, kViolet - 1, kOrange + 7 };
    const double alpha = std::pow( 30.0 / 7.0, 1.0 / 8 );
    auto * f_c = TFile::Open( corrfile.c_str() );
    if ( !f_c || f_c -> IsZombie() ) return 1;
    auto project = [ & ]( const std::string & pattern, int c, TH1 * hc, TH1D * out ) -> bool
    {
        auto * f = TFile::Open( Form( pattern.c_str(), c ) );
        if ( !f || f -> IsZombie() ) return false;
        auto * hf = static_cast< TH1 * >( f -> Get( "h_flat_unfold_pt1pt2_1" ) );
        if ( !hf ) return false;
        std::vector< double > pe( n + 1 ), xx( n + 1 );
        for ( int i = 0; i <= n; ++i )
        {
            pe[ i ] = 7.0 * std::pow( alpha, i );
            xx[ i ] = std::pow( alpha, i - n );
        }
        TH2D h2( "h2_tmp", "", n, pe.data(), n, pe.data() );
        TH1D hx( "hx_tmp", "", n, xx.data() );
        for ( int ib = 0; ib < n * n; ++ib ) h2.SetBinContent( ib / n + 1, ib % n + 1, hf -> GetBinContent( ib + 1 ) );
        histo_opps::project_xj( &h2, &hx, n, 8, 10, 2, 13 );
        double a = 0;
        for ( int b = 0; b < k_nx; ++b )
        {
            out -> SetBinContent( b + 1, hx.GetBinContent( k_first + b ) / ( xe[ b + 1 ] - xe[ b ] ) * hc -> GetBinContent( b + 1 ) );
            a += out -> GetBinContent( b + 1 ) * ( xe[ b + 1 ] - xe[ b ] );
        }
        out -> Scale( 1.0 / a );
        f -> Close();
        return true;
    };
    std::vector< std::pair< std::string, std::string > > ent;
    std::stringstream ss( entries );
    std::string tok;
    while ( std::getline( ss, tok, ';' ) )
    {
        const size_t p = tok.find( '=' );
        if ( p != std::string::npos ) ent.emplace_back( tok.substr( 0, p ), tok.substr( p + 1 ) );
    }
    for ( int c = 0; c < 4; ++c )
    {
        auto * hc = static_cast< TH1 * >( f_c -> Get( Form( "h_corr_nominal_cent%d", c ) ) );
        auto * hn = new TH1D( Form( "hn%d", c ), "", k_nx, xe );
        if ( !hc || !project( nominal, c, hc, hn ) ) return 1;
        auto * f_s = TFile::Open( Form( "%s/proj_correction_stat_c%d.root", statdir.c_str(), c ) );
        auto * hs = f_s ? static_cast< TH1 * >( f_s -> Get( "h_xj_after" ) ) : nullptr;
        for ( int b = 1; b <= k_nx; ++b ) hn -> SetBinError( b, hs && hs -> GetBinContent( b ) > 0 ? hn -> GetBinContent( b ) * hs -> GetBinError( b ) / hs -> GetBinContent( b ) : 0.0 );
        auto * cv = new TCanvas( Form( "c_%s_%d", tag.c_str(), c ), "", 500, 700 );
        auto * p1 = new TPad( "p1", "", 0, 0.30, 1, 1 );
        auto * p2 = new TPad( "p2", "", 0, 0, 1, 0.30 );
        p1 -> SetBottomMargin( 0.02 );
        p2 -> SetTopMargin( 0.03 );
        p2 -> SetBottomMargin( 0.35 );
        p1 -> Draw();
        p2 -> Draw();
        p1 -> cd();
        auto * fr = p1 -> DrawFrame( 0.28, 0, 1.0, 2.1 * hn -> GetMaximum(), ";x_{J};(1/N_{pair}) dN_{pair}/dx_{J}" );
        fr -> GetXaxis() -> SetLabelSize( 0 );
        auto * lg = new TLegend( 0.20, 0.60, 0.80, 0.76 );
        lg -> SetBorderSize( 0 );
        lg -> SetFillStyle( 0 );
        lg -> SetTextSize( 0.04 );
        lg -> AddEntry( hn, "Nominal (statistical errors)", "PE" );
        std::vector< TH1D * > hv;
        for ( size_t e = 0; e < ent.size(); ++e )
        {
            auto * h = new TH1D( Form( "hv%d_%zu", c, e ), "", k_nx, xe );
            if ( !project( ent[ e ].second, c, hc, h ) ) continue;
            h -> SetLineColor( col[ e % 5 ] );
            h -> SetLineWidth( 2 );
            h -> SetLineStyle( 1 + e % 3 );
            h -> Draw( "HIST SAME" );
            lg -> AddEntry( h, ent[ e ].first.c_str(), "L" );
            hv.push_back( h );
        }
        hn -> SetMarkerStyle( 20 );
        hn -> Draw( "PE SAME" );
        lg -> Draw();
        TLatex lx;
        lx.SetNDC();
        lx.SetTextSize( 0.05 );
        lx.DrawLatex( 0.20, 0.88, "#it{#bf{sPHENIX}} Internal" );
        lx.SetTextSize( 0.04 );
        lx.DrawLatex( 0.20, 0.83, Form( "Au+Au #sqrt{s_{NN}} = 200 GeV, %s", cn[ c ] ) );
        lx.DrawLatex( 0.20, 0.78, "anti-k_{t} R = 0.3, 30 #leq p_{T,1} < 43.2 GeV" );
        p2 -> cd();
        auto * fr2 = p2 -> DrawFrame( 0.28, rlo, 1.0, rhi, ";x_{J};Ratio to nominal" );
        fr2 -> GetXaxis() -> SetLabelSize( 0.11 );
        fr2 -> GetXaxis() -> SetTitleSize( 0.12 );
        fr2 -> GetYaxis() -> SetLabelSize( 0.10 );
        fr2 -> GetYaxis() -> SetTitleSize( 0.10 );
        fr2 -> GetYaxis() -> SetTitleOffset( 0.7 );
        fr2 -> GetYaxis() -> SetNdivisions( 505 );
        auto * rn = static_cast< TH1D * >( hn -> Clone( "rn" ) );
        for ( int b = 1; b <= k_nx; ++b )
        {
            rn -> SetBinError( b, hn -> GetBinError( b ) / hn -> GetBinContent( b ) );
            rn -> SetBinContent( b, 1 );
        }
        rn -> Draw( "PE SAME" );
        for ( auto * h : hv )
        {
            auto * r = static_cast< TH1D * >( h -> Clone( Form( "r_%s", h -> GetName() ) ) );
            r -> Divide( hn );
            for ( int b = 1; b <= k_nx; ++b ) r -> SetBinError( b, 0 );
            r -> Draw( "HIST SAME" );
        }
        TLine ln;
        ln.SetLineStyle( 2 );
        ln.SetLineColor( kGray + 2 );
        ln.DrawLine( 0.28, 1, 1.0, 1 );
        cv -> SaveAs( ( outdir + "/" + tag + Form( "_cent%d.pdf", c ) ).c_str() );
    }
    return 0;
}

#endif
