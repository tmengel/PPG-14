#ifndef _PLOT_XJ_SYS_C_
#define _PLOT_XJ_SYS_C_
// plot_xj_sys.C: relative uncertainties of the unfolded x_J per source, one pdf per centrality class, from the result file of
// xjSystematics.C (plotting/make_results.sh). Nothing is recomputed here: the histograms h_rel_<source>_cent<c> are drawn as
// stored, in percent (up sides positive, down sides negative; symmetric sources on both sides).
// Inputs : infile  <run base>/sys/<scheme>_perbin_w30.root (h_rel_{stat,jes_up,jes_dn,jer_up,jer_dn,prior,comb,nc,tot_up,tot_dn}_cent<c>,
//                  TParameter win_lo/hi_cent<c>)
//          outdir, tag
// Outputs: <outdir>/xj_sys_<tag>_cent<c>.pdf. Bins below x_J = 0.281 are not drawn (empty after the pT,2 cut).
// The combinatoric non-closure ("nc") is drawn dashed: it is a cross check and not part of the total.
//   root -l -b -q 'plot_xj_sys.C+("A1_scaled_perbin_w30.root","output/plots/results","nominal")'
#include <sPhenixStyle.C>

#include <TCanvas.h>
#include <TFile.h>
#include <TH1D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TParameter.h>
#include <TSystem.h>

#include <cmath>
#include <iostream>
#include <string>

int plot_xj_sys( const std::string & infile = "",
                 const std::string & outdir = "plots",
                 const std::string & tag = "nominal" )
{
    SetsPhenixStyle();
    gSystem -> Exec( Form( "mkdir -p %s", outdir.c_str() ) );
    auto * f = TFile::Open( infile.c_str() );
    if ( !f || f -> IsZombie() )
    {
        std::cout << "plot_xj_sys - cannot open " << infile << std::endl;
        return 1;
    }

    const int k_ce[5] = { 0, 10, 30, 50, 90 };
    const double k_xmin = 0.281;
    const int k_nsrc = 5;
    const char * k_up[k_nsrc]  = { "tot_up", "jes_up", "jer_up", "prior", "comb" };
    const char * k_dn[k_nsrc]  = { "tot_dn", "jes_dn", "jer_dn", "prior", "comb" };
    const char * k_lab[k_nsrc] = { "Total", "JES", "JER", "Prior", "Combinatoric" };
    const int    k_col[k_nsrc] = { kBlack, kAzure + 2, kRed + 1, kGreen + 3, kViolet - 1 };

    auto par = [&]( const char * n ) { auto * p = (TParameter<double> *) f -> Get( n ); return p ? p -> GetVal() : -1.; };
    // copy of a stored histogram with sign applied to the absolute value, bins below k_xmin emptied
    auto side = [&]( const char * src, int c, double sign ) -> TH1D *
    {
        auto * h0 = (TH1D *) f -> Get( Form( "h_rel_%s_cent%d", src, c ) );
        if ( !h0 ) return nullptr;
        auto * h = (TH1D *) h0 -> Clone( Form( "h_%s_%d_%s", src, c, sign > 0 ? "p" : "m" ) );
        h -> SetDirectory( 0 );
        for ( int b = 1; b <= h -> GetNbinsX(); ++b )
        {
            h -> SetBinContent( b, h -> GetBinCenter( b ) < k_xmin ? 0. : sign * std::fabs( h0 -> GetBinContent( b ) ) );
            h -> SetBinError( b, 0. );
        }
        return h;
    };

    for ( int c = 0; c < 4; ++c )
    {
        auto * hs = side( "stat", c, 1. );
        auto * ht = side( "tot_up", c, 1. );
        if ( !hs || !ht )
        {
            std::cout << "plot_xj_sys - missing histograms for class " << c << " in " << infile << std::endl;
            return 1;
        }
        double ymax = 0.;
        for ( int b = 1; b <= ht -> GetNbinsX(); ++b ) ymax = std::max( { ymax, ht -> GetBinContent( b ), hs -> GetBinContent( b ) } );
        auto * htd = side( "tot_dn", c, -1. );
        if ( htd ) for ( int b = 1; b <= htd -> GetNbinsX(); ++b ) ymax = std::max( ymax, -htd -> GetBinContent( b ) );
        ymax = std::max( ymax, 5. );

        auto * cv = new TCanvas( Form( "c_xj_sys_%d", c ), "", 500, 500 );
        auto * fr = cv -> DrawFrame( 0.25, -1.4 * ymax, 1.0, 2.6 * ymax );
        fr -> SetXTitle( "x_{J}" );
        fr -> SetYTitle( "Relative uncertainty [%]" );
        fr -> GetXaxis() -> SetNdivisions( 505 );
        auto * lg = new TLegend( 0.53, 0.64, 0.93, 0.92 );
        lg -> SetBorderSize( 0 );
        lg -> SetFillStyle( 0 );
        lg -> SetTextSize( 0.028 );

        for ( const double sg : { 1., -1. } )
        {
            auto * h = side( "stat", c, sg );
            h -> SetFillColorAlpha( kGray + 1, 0.35 );
            h -> SetLineColor( kGray + 1 );
            h -> GetXaxis() -> SetRangeUser( k_xmin, 1.0 );
            h -> Draw( "hist same" );
            if ( sg > 0 ) lg -> AddEntry( h, "Statistical", "f" );
        }
        for ( int k = 0; k < k_nsrc; ++k )
        {
            for ( const double sg : { 1., -1. } )
            {
                auto * h = side( sg > 0 ? k_up[k] : k_dn[k], c, sg );
                if ( !h ) continue;
                h -> SetLineColor( k_col[k] );
                h -> SetLineWidth( k == 0 ? 3 : 2 );
                h -> GetXaxis() -> SetRangeUser( k_xmin, 1.0 );
                h -> Draw( "hist same" );
                if ( sg > 0 ) lg -> AddEntry( h, k_lab[k], "l" );
            }
        }
        for ( const double sg : { 1., -1. } )
        {
            auto * h = side( "nc", c, sg );
            if ( !h ) continue;
            h -> SetLineColor( kOrange + 7 );
            h -> SetLineStyle( 2 );
            h -> GetXaxis() -> SetRangeUser( k_xmin, 1.0 );
            h -> Draw( "hist same" );
            if ( sg > 0 ) lg -> AddEntry( h, "Non-closure (not in total)", "l" );
        }
        auto * l0 = new TLine( 0.25, 0., 1.0, 0. );
        l0 -> SetLineStyle( 2 );
        l0 -> SetLineColor( kGray + 2 );
        l0 -> Draw();
        lg -> Draw();

        TLatex l;
        l.SetNDC();
        l.SetTextFont( 42 );
        l.SetTextSize( 0.045 );
        l.DrawLatex( 0.20, 0.88, "#it{#bf{sPHENIX}} Internal" );
        l.SetTextSize( 0.032 );
        l.DrawLatex( 0.20, 0.835, "Au+Au #sqrt{s_{NN}} = 200 GeV" );
        l.DrawLatex( 0.20, 0.790, Form( "%d-%d %%, anti-k_{t} R = 0.3", k_ce[c], k_ce[c + 1] ) );
        l.DrawLatex( 0.20, 0.745, Form( "%.1f < p_{T,1} < %.1f GeV", par( Form( "win_lo_cent%d", c ) ), par( Form( "win_hi_cent%d", c ) ) ) );
        cv -> RedrawAxis();
        const std::string fn = Form( "%s/xj_sys_%s_cent%d.pdf", outdir.c_str(), tag.c_str(), c );
        cv -> SaveAs( fn.c_str() );
        std::cout << "Wrote " << fn << std::endl;
    }
    f -> Close();
    return 0;
}
#endif
