#ifndef _PLOT_XJ_RESULT_C_
#define _PLOT_XJ_RESULT_C_
// plot_xj_result.C: the unfolded x_J of the result file of xjSystematics.C (plotting/make_results.sh) with the JEWEL 2.6 truth and
// the September p+p result overlaid, one pdf per centrality class. From the working-area macro plot_xj_result.C (2026-12-15);
// difference: the boxes are the total systematic g_sys_cent<c> (the combinatoric non-closure is a cross check and not in the total).
// Inputs : infile   <run base>/sys/<scheme>_perbin_w30.root (h_xj_cent<c>, g_sys_cent<c>, TParameter win_lo/hi_cent<c>, mean_cent<c>)
//          label    legend label of the data
//          jewel    output/unfolding/inputs/model_truth/jewel_recoil.root (h_pt1pt2_truth_{vacuum,medium,medium_recoil}: ordered
//                   pT,1 >= pT,2 on the analysis edges). Projected to x_J with histo_opps::project_xj after symmetrizing, i.e. as
//                   the unfolded data, in the same leading window and with the same pT,2 cut. One JEWEL medium setting, not tuned
//                   per centrality: the same curves in every class.
//          pp       output/unfolding/inputs/final_plots_pp_r03.root of the September p+p result
//                   (g_final_xj_{statistics,systematics}_<range>_1); pprange 2 = 43.2-62.1 GeV, 1 = 30-43.2 GeV; the legend
//                   states the p+p range
//          config   binning config (pT and x_J edges, subleading bin)
// Outputs: <outdir>/xj_result_<tag>_cent<c>.pdf. Points below x_J = 0.281 are not drawn (empty after the pT,2 cut).
//   root -l -b -q 'plot_xj_result.C+("A1_scaled_perbin_w30.root","data","jewel_recoil.root","final_plots_pp_r03.root",1,"binning_AA.config","output/plots/results","nominal")'
#include <sPhenixStyle.C>

#include "read_binning.h"
#include "histo_opps.h"

#include <TBox.h>
#include <TCanvas.h>
#include <TFile.h>
#include <TGraphAsymmErrors.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TParameter.h>
#include <TSystem.h>

#include <cmath>
#include <iostream>
#include <string>
#include <vector>

int plot_xj_result( const std::string & infile = "",
                        const std::string & label = "data",
                        const std::string & jewel = "",
                        const std::string & pp = "",
                        const int pprange = 1,
                        const std::string & config = "",
                        const std::string & outdir = "plots",
                        const std::string & tag = "nominal" )
{
    SetsPhenixStyle();
    gStyle -> SetErrorX( 0 );
    gSystem -> Exec( Form( "mkdir -p %s", outdir.c_str() ) );
    auto * fd = TFile::Open( infile.c_str() ); if ( !fd || fd -> IsZombie() ) { std::cout << "plot_xj_result - cannot open " << infile << std::endl; return 1; }
    auto * fj = TFile::Open( jewel.c_str() );  if ( !fj || fj -> IsZombie() ) { std::cout << "plot_xj_result - cannot open " << jewel << std::endl; return 1; }
    auto * fp = TFile::Open( pp.c_str() );     if ( !fp || fp -> IsZombie() ) { std::cout << "plot_xj_result - cannot open " << pp << std::endl; return 1; }

    read_binning rb( config.c_str() );
    const int nbins = rb.get_nbins();
    float fpt[64], fxj[64]; rb.get_pt_bins( fpt ); rb.get_xj_bins( fxj );
    std::vector<double> ptb( nbins + 1 ), xjb( nbins + 1 );
    for ( int i = 0; i <= nbins; ++i ) { ptb[i] = fpt[i]; xjb[i] = fxj[i]; }
    const int sub_bin = rb.get_measure_subleading_bin();

    const int k_ce[5] = { 0, 10, 30, 50, 90 };
    const double k_xmin = 0.281;
    const double pp_lo[3] = { 20.8, 30.0, 43.2 }, pp_hi[3] = { 30.0, 43.2, 62.1 };
    const char * k_jw[3]   = { "vacuum", "medium", "medium_recoil" };
    const char * k_jwl[3]  = { "JEWEL 2.6 vacuum", "JEWEL 2.6 medium", "JEWEL 2.6 medium + recoils" };
    const int    k_jwc[3]  = { kAzure + 2, kRed + 1, kOrange + 7 };
    const int    k_jws[3]  = { 2, 1, 7 };

    auto par = [&]( const char * n ) { auto * p = (TParameter<double> *) fd -> Get( n ); return p ? p -> GetVal() : -1.; };
    auto edge_index = [&]( double v ) { for ( int i = 0; i <= nbins; ++i ) if ( std::fabs( ptb[i] - v ) < 0.06 ) return i; return -1; };

    // JEWEL ordered 2D -> symmetric analysis-binned 2D -> x_J in window [ilo, ihi), (1/N) dN/dx_J
    auto jewel_xj = [&]( const char * smp, int ilo, int ihi, int c ) -> TH1D *
    {
        auto * hj = (TH2D *) fj -> Get( Form( "h_pt1pt2_truth_%s", smp ) ); if ( !hj ) return nullptr;
        auto * h2 = new TH2D( Form( "h2_%s_%d", smp, c ), "", nbins, ptb.data(), nbins, ptb.data() ); h2 -> SetDirectory( 0 );
        for ( int ix = 1; ix <= hj -> GetNbinsX(); ++ix )
            for ( int iy = 1; iy <= hj -> GetNbinsY(); ++iy )
            {
                const double v = hj -> GetBinContent( ix, iy ), e = hj -> GetBinError( ix, iy ); if ( v == 0 ) continue;
                const int ax = h2 -> GetXaxis() -> FindBin( hj -> GetXaxis() -> GetBinCenter( ix ) ), ay = h2 -> GetYaxis() -> FindBin( hj -> GetYaxis() -> GetBinCenter( iy ) );
                if ( ax == ay ) { h2 -> SetBinContent( ax, ay, h2 -> GetBinContent( ax, ay ) + v ); h2 -> SetBinError( ax, ay, std::hypot( h2 -> GetBinError( ax, ay ), e ) ); continue; }
                for ( const auto & [ px, py ] : { std::pair<int,int>{ ax, ay }, std::pair<int,int>{ ay, ax } } )
                { h2 -> SetBinContent( px, py, h2 -> GetBinContent( px, py ) + 0.5 * v ); h2 -> SetBinError( px, py, std::hypot( h2 -> GetBinError( px, py ), 0.5 * e ) ); }
            }
        auto * hx = new TH1D( Form( "hj_%s_%d", smp, c ), "", nbins, xjb.data() ); hx -> SetDirectory( 0 );
        histo_opps::project_xj( h2, hx, nbins, ilo, ihi, sub_bin, nbins - 2 );
        double s = 0; for ( int b = 1; b <= nbins; ++b ) if ( hx -> GetBinCenter( b ) > k_xmin ) s += hx -> GetBinContent( b );
        for ( int b = 1; b <= nbins; ++b )
        {
            if ( s <= 0 || hx -> GetBinCenter( b ) < k_xmin ) { hx -> SetBinContent( b, 0 ); hx -> SetBinError( b, 0 ); continue; }
            hx -> SetBinContent( b, hx -> GetBinContent( b ) / ( s * hx -> GetBinWidth( b ) ) ); hx -> SetBinError( b, hx -> GetBinError( b ) / ( s * hx -> GetBinWidth( b ) ) );
        }
        double sw = 0, sx = 0; for ( int b = 1; b <= nbins; ++b ) { const double w = hx -> GetBinContent( b ) * hx -> GetBinWidth( b ); sw += w; sx += w * hx -> GetBinCenter( b ); }
        hx -> SetTitle( Form( "%.3f", sw > 0 ? sx / sw : 0. ) );
        return hx;
    };

    for ( int c = 0; c < 4; ++c )
    {
        const double wlo = par( Form( "win_lo_cent%d", c ) ), whi = par( Form( "win_hi_cent%d", c ) );
        const int ilo = edge_index( wlo ), ihi = edge_index( whi );
        if ( ilo < 0 || ihi < 0 ) { std::cout << "plot_xj_result - window " << wlo << "-" << whi << " not on the bin edges" << std::endl; return 1; }
        auto * h = (TH1D *) fd -> Get( Form( "h_xj_cent%d", c ) );
        auto * gs = (TGraphAsymmErrors *) fd -> Get( Form( "g_sys_cent%d", c ) );
        auto * gpst = (TGraphAsymmErrors *) fp -> Get( Form( "g_final_xj_statistics_%d_1", pprange ) );
        auto * gpsy = (TGraphAsymmErrors *) fp -> Get( Form( "g_final_xj_systematics_%d_1", pprange ) );
        if ( !h || !gs || !gpst || !gpsy ) { std::cout << "plot_xj_result - missing input for class " << c << std::endl; return 1; }

        auto * cv = new TCanvas( Form( "c_xj_result_%d", c ), "", 500, 500 );
        auto * fr = cv -> DrawFrame( 0.25, 0, 1.0, 4.2 * std::max( h -> GetMaximum(), 2.3 ) );
        fr -> SetXTitle( "x_{J}" ); fr -> SetYTitle( "(1/#it{N}_{pair}) d#it{N}_{pair}/d#it{x}_{J}" ); fr -> GetXaxis() -> SetNdivisions( 505 );
        auto * lg = new TLegend( 0.19, 0.48, 0.62, 0.725 ); lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextSize( 0.030 );

        // JEWEL curves
        for ( int k = 0; k < 3; ++k )
        {
            auto * hj = jewel_xj( k_jw[k], ilo, ihi, c ); if ( !hj ) continue;
            hj -> GetXaxis() -> SetRangeUser( k_xmin, 1.0 );
            hj -> SetLineColor( k_jwc[k] ); hj -> SetLineStyle( k_jws[k] ); hj -> SetLineWidth( 3 ); hj -> Draw( "hist same" );
            lg -> AddEntry( hj, Form( "%s, <x_{J}> = %s", k_jwl[k], hj -> GetTitle() ), "l" );
        }
        // September p+p: open markers, grey boxes, small x offset
        auto * gpp = new TGraphAsymmErrors();
        for ( int i = 0; i < gpst -> GetN(); ++i )
        {
            const double x = gpst -> GetPointX( i ); if ( x < k_xmin ) continue;
            const double xo = x + 0.012;
            for ( int k = 0; k < gpsy -> GetN(); ++k )
            {
                if ( std::fabs( gpsy -> GetPointX( k ) - x ) > 1e-4 ) continue;
                auto * bx = new TBox( xo - 0.010, gpsy -> GetPointY( k ) - gpsy -> GetErrorYlow( k ), xo + 0.010, gpsy -> GetPointY( k ) + gpsy -> GetErrorYhigh( k ) );
                bx -> SetFillColorAlpha( kGray + 2, 0.35 ); bx -> SetLineColor( kGray + 2 ); bx -> Draw( "l" );
            }
            const int n = gpp -> GetN(); gpp -> SetPoint( n, xo, gpst -> GetPointY( i ) ); gpp -> SetPointError( n, 0, 0, gpst -> GetErrorYlow( i ), gpst -> GetErrorYhigh( i ) );
        }
        gpp -> SetMarkerStyle( 24 ); gpp -> SetMarkerColor( kGray + 2 ); gpp -> SetLineColor( kGray + 2 ); gpp -> SetMarkerSize( 1.1 ); gpp -> Draw( "P same" );
        // data
        auto * gd = new TGraphAsymmErrors();
        for ( int b = 1; b <= h -> GetNbinsX(); ++b )
        {
            const double x = h -> GetBinCenter( b ); if ( x < k_xmin || h -> GetBinContent( b ) <= 0 ) continue;
            for ( int k = 0; k < gs -> GetN(); ++k )
            {
                if ( std::fabs( gs -> GetPointX( k ) - x ) > 1e-4 ) continue;
                auto * bx = new TBox( x - 0.010, gs -> GetPointY( k ) - gs -> GetErrorYlow( k ), x + 0.010, gs -> GetPointY( k ) + gs -> GetErrorYhigh( k ) );
                bx -> SetFillColorAlpha( kBlack, 0.25 ); bx -> SetLineColor( kBlack ); bx -> Draw( "l" );
            }
            const int n = gd -> GetN(); gd -> SetPoint( n, x, h -> GetBinContent( b ) ); gd -> SetPointError( n, 0, 0, h -> GetBinError( b ), h -> GetBinError( b ) );
        }
        gd -> SetMarkerStyle( 20 ); gd -> SetMarkerColor( kBlack ); gd -> SetLineColor( kBlack ); gd -> SetMarkerSize( 1.1 ); gd -> Draw( "P same" );

        auto * lg2 = new TLegend( 0.19, 0.725, 0.62, 0.775 ); lg2 -> SetBorderSize( 0 ); lg2 -> SetFillStyle( 0 ); lg2 -> SetTextSize( 0.030 );
        lg2 -> AddEntry( gd, Form( "Au+Au %s, <x_{J}> = %.3f", label.c_str(), par( Form( "mean_cent%d", c ) ) ), "p" );
        lg -> AddEntry( gpp, Form( "#it{p}+#it{p} (September), %.1f-%.1f GeV", pp_lo[pprange], pp_hi[pprange] ), "p" );
        lg -> Draw(); lg2 -> Draw();
        TLatex l; l.SetNDC(); l.SetTextFont( 42 ); l.SetTextSize( 0.045 ); l.DrawLatex( 0.20, 0.88, "#it{#bf{sPHENIX}} Internal" );
        l.SetTextSize( 0.034 );
        l.DrawLatex( 0.20, 0.835, Form( "Au+Au #sqrt{s_{NN}} = 200 GeV, %d-%d %%, anti-k_{t} R = 0.3", k_ce[c], k_ce[c + 1] ) );
        l.DrawLatex( 0.20, 0.790, Form( "unfolded, %.1f < p_{T,1} < %.1f GeV, p_{T,2} > 10.1 GeV", wlo, whi ) );
        l.SetTextSize( 0.026 ); l.DrawLatex( 0.20, 0.450, "bars: stat., boxes: sys." );
        l.DrawLatex( 0.20, 0.420, "JEWEL: truth, same cuts, one medium setting" );
        cv -> RedrawAxis();
        const std::string fn = Form( "%s/xj_result_%s_cent%d.pdf", outdir.c_str(), tag.c_str(), c ); cv -> SaveAs( fn.c_str() ); std::cout << "Wrote " << fn << std::endl;
    }
    fd -> Close(); fj -> Close(); fp -> Close();
    return 0;
}
#endif
