#ifndef _SYS_SINGLE_UNFOLD_V1_C_
#define _SYS_SINGLE_UNFOLD_V1_C_
// sys_single_unfold_v1.C (2026-12-29): candidate systematic recipe with ONE unfolding term, compared with the published recipe v11.
// v11:        total = JES (+) JER (+) comb (+) max(prior update, closure) (+) method (+) iterations (+) inclusive
// candidate:  total = JES (+) JER (+) comb (+) max(prior update, closure, iterations) (+) method (+) inclusive
// per x_J bin of the unit-area distribution and on <x_J> (T. Mengel, 2026-12-28: one unfolding term, the three parts test the same
// dependence on the prior). Post-processor: reads the components of the published file, changes nothing in it. The v11 total is
// recomputed from the components and checked against the stored one. p+p has only the iteration term and does not change.
// Inputs : sysfile  unfold_sys_v3_projcorr.root of recipe v11 (h_xj_cent<c>, h_rel_<part>_cent<c>, mean_<part>_cent<c>)
// Outputs: <outdir>/sys_single_unfold_v1.{txt,root} and xj_boxes_v11_vs_single_cent<c>.pdf, mean_xj_boxes_v11_vs_single.pdf
//   root -l -b -q 'sys_single_unfold_v1.C("results/final/sys/unfold_sys_v3_projcorr.root","plots/sys_single_unfold_v1")'
#include <sPhenixStyle.C>

#include <TBox.h>
#include <TCanvas.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TParameter.h>
#include <TSystem.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

int sys_single_unfold_v1( const std::string & sysfile = "unfold_sys_v3_projcorr.root"
                        , const std::string & outdir  = "plots/sys_single_unfold_v1" )
{
    SetsPhenixStyle();
    auto * f = TFile::Open( sysfile.c_str() );
    if ( !f || f -> IsZombie() ) { std::cout << "no " << sysfile << std::endl; return 1; }
    gSystem -> Exec( Form( "mkdir -p %s", outdir.c_str() ) );
    const char * cname[ 4 ] = { "0-10", "10-30", "30-50", "50-90" };
    const char * parts[ 8 ] = { "jes", "jer", "comb", "prior_update", "closure", "method", "iterations", "inclusive" };
    auto par = [ & ]( const std::string & n )
    {
        auto * p = dynamic_cast< TParameter< double > * >( f -> Get( n.c_str() ) );
        if ( !p ) { std::cout << "missing " << n << std::endl; return -1.0; }
        return p -> GetVal();
    };
    std::ofstream txt( Form( "%s/sys_single_unfold_v1.txt", outdir.c_str() ) );
    txt << "# sys_single_unfold_v1: recipe v11 against the candidate with one unfolding term = max(prior update, closure, iterations)\n";
    auto * fo = TFile::Open( Form( "%s/sys_single_unfold_v1.root", outdir.c_str() ), "RECREATE" );
    double m[ 4 ], mst[ 4 ], m11[ 4 ], m12[ 4 ];
    for ( int c = 0; c < 4; ++c )
    {
        auto * hx = dynamic_cast< TH1D * >( f -> Get( Form( "h_xj_cent%d", c ) ) );
        auto * hs = dynamic_cast< TH1D * >( f -> Get( Form( "h_rel_stat_cent%d", c ) ) );
        auto * ht = dynamic_cast< TH1D * >( f -> Get( Form( "h_rel_tot_cent%d", c ) ) );
        TH1D * hp[ 8 ];
        bool ok = hx && hs && ht;
        for ( int p = 0; p < 8; ++p ) { hp[ p ] = dynamic_cast< TH1D * >( f -> Get( Form( "h_rel_%s_cent%d", parts[ p ], c ) ) ); ok = ok && hp[ p ]; }
        if ( !ok ) { std::cout << "missing histograms for class " << c << std::endl; return 1; }
        // the stored relative uncertainties are in percent; work in fractions (on copies)
        hs = dynamic_cast< TH1D * >( hs -> Clone( Form( "hs_frac_%d", c ) ) ); hs -> Scale( 0.01 );
        ht = dynamic_cast< TH1D * >( ht -> Clone( Form( "ht_frac_%d", c ) ) ); ht -> Scale( 0.01 );
        for ( int p = 0; p < 8; ++p ) { hp[ p ] = dynamic_cast< TH1D * >( hp[ p ] -> Clone( Form( "hp_frac_%d_%d", p, c ) ) ); hp[ p ] -> Scale( 0.01 ); }
        // bins of the measurement: those with content in the total
        std::vector< int > bins;
        for ( int b = 1; b <= hx -> GetNbinsX(); ++b ) { if ( ht -> GetBinContent( b ) > 0 && hx -> GetBinContent( b ) > 0 ) { bins.push_back( b ); } }
        auto * h11 = dynamic_cast< TH1D * >( ht -> Clone( Form( "h_rel_tot_v11_cent%d", c ) ) );
        auto * h12 = dynamic_cast< TH1D * >( ht -> Clone( Form( "h_rel_tot_single_cent%d", c ) ) );
        auto * hu  = dynamic_cast< TH1D * >( ht -> Clone( Form( "h_rel_unfolding_single_cent%d", c ) ) );
        h11 -> Reset(); h12 -> Reset(); hu -> Reset();
        double maxdiff = 0;
        txt << "\n===== Au+Au " << cname[ c ] << " % =====\n  x_J bin        (1/N)dN/dx_J  stat%   v11 tot%  single tot%  | prior  closure  iter  -> unfolding%\n";
        for ( const int b : bins )
        {
            double v[ 8 ];
            for ( int p = 0; p < 8; ++p ) { v[ p ] = hp[ p ] -> GetBinContent( b ); }
            const double base = v[ 0 ] * v[ 0 ] + v[ 1 ] * v[ 1 ] + v[ 2 ] * v[ 2 ] + v[ 5 ] * v[ 5 ] + v[ 7 ] * v[ 7 ];
            const double t11 = std::sqrt( base + std::pow( std::max( v[ 3 ], v[ 4 ] ), 2 ) + v[ 6 ] * v[ 6 ] );
            const double unf = std::max( { v[ 3 ], v[ 4 ], v[ 6 ] } );
            const double t12 = std::sqrt( base + unf * unf );
            h11 -> SetBinContent( b, t11 ); h12 -> SetBinContent( b, t12 ); hu -> SetBinContent( b, unf );
            maxdiff = std::max( maxdiff, std::fabs( t11 - ht -> GetBinContent( b ) ) );
            txt << Form( "  %.3f-%.3f      %7.3f     %5.1f    %5.1f     %5.1f      | %5.1f  %5.1f  %5.1f  -> %5.1f\n", hx -> GetBinLowEdge( b ), hx -> GetBinLowEdge( b + 1 ),
                         hx -> GetBinContent( b ), 100 * hs -> GetBinContent( b ), 100 * t11, 100 * t12, 100 * v[ 3 ], 100 * v[ 4 ], 100 * v[ 6 ], 100 * unf );
        }
        double mv[ 8 ];
        for ( int p = 0; p < 8; ++p ) { mv[ p ] = par( Form( "mean_%s_cent%d", parts[ p ], c ) ); }
        const double mbase = mv[ 0 ] * mv[ 0 ] + mv[ 1 ] * mv[ 1 ] + mv[ 2 ] * mv[ 2 ] + mv[ 5 ] * mv[ 5 ] + mv[ 7 ] * mv[ 7 ];
        m[ c ] = par( Form( "mean_cent%d", c ) ); mst[ c ] = par( Form( "mean_stat_cent%d", c ) );
        m11[ c ] = std::sqrt( mbase + std::pow( std::max( mv[ 3 ], mv[ 4 ] ), 2 ) + mv[ 6 ] * mv[ 6 ] );
        m12[ c ] = std::sqrt( mbase + std::pow( std::max( { mv[ 3 ], mv[ 4 ], mv[ 6 ] } ), 2 ) );
        const double mstored = par( Form( "mean_sys_cent%d", c ) );
        txt << Form( "  <x_J> %.4f +- %.4f (stat); sys v11 %.4f (stored %.4f), single unfolding term %.4f; check per bin: max |recomputed - stored v11| = %.2e\n",
                     m[ c ], mst[ c ], m11[ c ], mstored, m12[ c ], maxdiff );
        fo -> cd(); h11 -> Write(); h12 -> Write(); hu -> Write();

        // figure: distribution with both boxes, relative uncertainties below
        auto * cv = new TCanvas( Form( "c_boxes_%d", c ), "", 500, 700 );
        auto * p1 = new TPad( "p1", "", 0, 0.30, 1, 1 ); p1 -> SetBottomMargin( 0.02 ); p1 -> Draw();
        auto * p2 = new TPad( "p2", "", 0, 0, 1, 0.30 ); p2 -> SetTopMargin( 0.03 ); p2 -> SetBottomMargin( 0.35 ); p2 -> Draw();
        const double x0 = hx -> GetBinLowEdge( bins.front() ), x1 = hx -> GetBinLowEdge( bins.back() + 1 );
        double ymax = 0;
        for ( const int b : bins ) { ymax = std::max( ymax, hx -> GetBinContent( b ) * ( 1 + h11 -> GetBinContent( b ) ) ); }
        p1 -> cd();
        auto * fr = p1 -> DrawFrame( x0, 0, x1, 1.75 * ymax );
        fr -> SetTitle( ";x_{J};(1/N) dN/dx_{J}" ); fr -> GetXaxis() -> SetLabelSize( 0 );
        auto * g = new TGraphErrors();
        for ( const int b : bins )
        {
            const double xc = hx -> GetBinCenter( b ), y = hx -> GetBinContent( b ), w = hx -> GetBinWidth( b );
            auto * b11 = new TBox( xc - 0.42 * w, y * ( 1 - h11 -> GetBinContent( b ) ), xc + 0.42 * w, y * ( 1 + h11 -> GetBinContent( b ) ) );
            b11 -> SetFillStyle( 0 ); b11 -> SetLineColor( kGray + 2 ); b11 -> SetLineWidth( 2 ); b11 -> Draw();
            auto * b12 = new TBox( xc - 0.30 * w, y * ( 1 - h12 -> GetBinContent( b ) ), xc + 0.30 * w, y * ( 1 + h12 -> GetBinContent( b ) ) );
            b12 -> SetFillColorAlpha( kAzure + 2, 0.35 ); b12 -> SetLineColor( kAzure + 2 ); b12 -> Draw();
            const int n = g -> GetN(); g -> SetPoint( n, xc, y ); g -> SetPointError( n, 0, y * hs -> GetBinContent( b ) );
        }
        g -> SetMarkerStyle( 20 ); g -> Draw( "PE SAME" );
        auto * lb11 = new TBox(); lb11 -> SetFillStyle( 0 ); lb11 -> SetLineColor( kGray + 2 ); lb11 -> SetLineWidth( 2 );
        auto * lb12 = new TBox(); lb12 -> SetFillColorAlpha( kAzure + 2, 0.35 ); lb12 -> SetLineColor( kAzure + 2 );
        auto * leg = new TLegend( 0.19, 0.60, 0.93, 0.76 );
        leg -> SetBorderSize( 0 ); leg -> SetFillStyle( 0 ); leg -> SetTextSize( 0.036 );
        leg -> AddEntry( g, "data, statistical uncertainty", "pe" );
        leg -> AddEntry( lb11, Form( "published boxes (#LTx_{J}#GT #pm %.4f)", m11[ c ] ), "f" );
        leg -> AddEntry( lb12, Form( "one unfolding term (#LTx_{J}#GT #pm %.4f)", m12[ c ] ), "f" );
        leg -> Draw();
        TLatex t; t.SetNDC(); t.SetTextSize( 0.055 );
        t.DrawLatex( 0.19, 0.90, "#it{#bf{sPHENIX}} Internal" );
        t.SetTextSize( 0.040 );
        t.DrawLatex( 0.19, 0.845, Form( "Au+Au #sqrt{s_{NN}} = 200 GeV, %s %%", cname[ c ] ) );
        t.DrawLatex( 0.19, 0.795, "anti-k_{t} R = 0.3, 30 < p_{T,1} < 43.2 GeV" );
        p1 -> RedrawAxis();
        p2 -> cd();
        double rmax = 0;
        for ( const int b : bins ) { rmax = std::max( rmax, h11 -> GetBinContent( b ) ); }
        auto * fr2 = p2 -> DrawFrame( x0, 0, x1, 115 * rmax );
        fr2 -> SetTitle( ";x_{J};sys. [%]" );
        fr2 -> GetXaxis() -> SetLabelSize( 0.11 ); fr2 -> GetXaxis() -> SetTitleSize( 0.13 ); fr2 -> GetYaxis() -> SetLabelSize( 0.10 );
        fr2 -> GetYaxis() -> SetTitleSize( 0.12 ); fr2 -> GetYaxis() -> SetTitleOffset( 0.6 ); fr2 -> GetYaxis() -> SetNdivisions( 505 );
        auto * d11 = dynamic_cast< TH1D * >( h11 -> Clone() ); d11 -> Scale( 100 ); d11 -> SetLineColor( kGray + 2 ); d11 -> SetLineWidth( 2 );
        auto * d12 = dynamic_cast< TH1D * >( h12 -> Clone() ); d12 -> Scale( 100 ); d12 -> SetLineColor( kAzure + 2 ); d12 -> SetLineWidth( 2 );
        d11 -> GetXaxis() -> SetRangeUser( x0 + 1e-6, x1 - 1e-6 ); d12 -> GetXaxis() -> SetRangeUser( x0 + 1e-6, x1 - 1e-6 );
        d11 -> Draw( "HIST SAME" ); d12 -> Draw( "HIST SAME" );
        p2 -> RedrawAxis();
        const std::string out = Form( "%s/xj_boxes_v11_vs_single_cent%s.pdf", outdir.c_str(), cname[ c ] );
        cv -> SaveAs( out.c_str() );
        std::cout << "Wrote " << out << std::endl;
    }
    // <x_J> against class with both boxes
    auto * cm = new TCanvas( "c_mean_boxes", "", 500, 500 );
    auto * frm = cm -> DrawFrame( -0.5, 0.45, 3.5, 0.90 );
    frm -> SetTitle( ";centrality class;#LTx_{J}#GT" );
    for ( int c = 0; c < 4; ++c ) { frm -> GetXaxis() -> SetBinLabel( frm -> GetXaxis() -> FindBin( c ), Form( "%s %%", cname[ c ] ) ); }
    frm -> GetXaxis() -> SetLabelSize( 0.05 ); frm -> GetXaxis() -> LabelsOption( "h" ); frm -> GetXaxis() -> SetTitleOffset( 1.3 );
    auto * gm = new TGraphErrors();
    for ( int c = 0; c < 4; ++c )
    {
        auto * b11 = new TBox( c - 0.28, m[ c ] - m11[ c ], c + 0.28, m[ c ] + m11[ c ] );
        b11 -> SetFillStyle( 0 ); b11 -> SetLineColor( kGray + 2 ); b11 -> SetLineWidth( 2 ); b11 -> Draw();
        auto * b12 = new TBox( c - 0.20, m[ c ] - m12[ c ], c + 0.20, m[ c ] + m12[ c ] );
        b12 -> SetFillColorAlpha( kAzure + 2, 0.35 ); b12 -> SetLineColor( kAzure + 2 ); b12 -> Draw();
        gm -> SetPoint( c, c, m[ c ] ); gm -> SetPointError( c, 0, mst[ c ] );
    }
    gm -> SetMarkerStyle( 20 ); gm -> Draw( "PE SAME" );
    auto * lb11 = new TBox(); lb11 -> SetFillStyle( 0 ); lb11 -> SetLineColor( kGray + 2 ); lb11 -> SetLineWidth( 2 );
    auto * lb12 = new TBox(); lb12 -> SetFillColorAlpha( kAzure + 2, 0.35 ); lb12 -> SetLineColor( kAzure + 2 );
    auto * legm = new TLegend( 0.19, 0.66, 0.80, 0.80 );
    legm -> SetBorderSize( 0 ); legm -> SetFillStyle( 0 ); legm -> SetTextSize( 0.036 );
    legm -> AddEntry( gm, "data, statistical uncertainty", "pe" );
    legm -> AddEntry( lb11, "published boxes", "f" );
    legm -> AddEntry( lb12, "one unfolding term", "f" );
    legm -> Draw();
    TLatex t; t.SetNDC(); t.SetTextSize( 0.05 );
    t.DrawLatex( 0.19, 0.88, "#it{#bf{sPHENIX}} Internal" );
    t.SetTextSize( 0.036 );
    t.DrawLatex( 0.19, 0.83, "Au+Au #sqrt{s_{NN}} = 200 GeV, 30 < p_{T,1} < 43.2 GeV" );
    cm -> RedrawAxis();
    const std::string outm = Form( "%s/mean_xj_boxes_v11_vs_single.pdf", outdir.c_str() );
    cm -> SaveAs( outm.c_str() );
    std::cout << "Wrote " << outm << std::endl;
    fo -> Close(); txt.close();
    return 0;
}
#endif
