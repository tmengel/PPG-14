// iterscan_stat_plots_v1.C (2026-12-22): <x_J> against the number of iterations of the final pass, with the statistical uncertainty.
// Input: <indir>/c<class>.txt of the stored iteration scan (prior_scheme_scan, N_p = 2 row of the tables "<x_J>", "statistical error of
// <x_J>, data toys with the prior re-derived", "response-toy error of <x_J> (prior fixed)" and "sigma_conv [%]").
// Output: <outdir>/iterscan_stat_meanxj.pdf (four classes; bars = data-toy (+) response-toy uncertainty; band = uncertainty at the nominal
// 2 iterations) and <outdir>/iterscan_stat_sigma.pdf (uncertainty of <x_J> and the convergence measure sigma_conv against iterations).
// These are projections before the binning correction (the scan is stored that way).
//   root -l -b -q 'iterscan_stat_plots_v1.C("<S>/iterscan_npnf/np2/perbin","<outdir>")'
#ifndef _ITERSCAN_STAT_PLOTS_V1_C_
#define _ITERSCAN_STAT_PLOTS_V1_C_

#include <sPhenixStyle.C>

#include <TBox.h>
#include <TCanvas.h>
#include <TGraphErrors.h>
#include <TH1.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TSystem.h>

#include <cmath>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

int iterscan_stat_plots_v1( const std::string & indir = "."
                          , const std::string & outdir = "plots/iterscan_stat_v1" )
{
    SetsPhenixStyle();
    gSystem -> Exec( ( "mkdir -p " + outdir ).c_str() );
    const char * cname[ 4 ] = { "0-10%", "10-30%", "30-50%", "50-90%" };
    const int col[ 4 ] = { kBlack, kAzure + 2, kRed + 1, kGreen + 3 };
    const int mk[ 4 ] = { 20, 21, 33, 34 };
    const int nit = 10;
    // row "2" of the table that follows the first line starting with <key>
    auto row = [ & ]( const std::string & file, const std::string & key )
    {
        std::vector< double > v;
        std::ifstream in( file );
        std::string line;
        bool on = false;
        while ( std::getline( in, line ) )
        {
            if ( !on ) { on = ( line.rfind( key, 0 ) == 0 ); continue; }
            std::istringstream ss( line );
            std::string first;
            ss >> first;
            if ( first != "2" ) { continue; }
            double x = 0;
            while ( ss >> x ) { v.push_back( x ); }
            break;
        }
        return v;
    };
    auto * c1 = new TCanvas( "c_iterscan_stat_meanxj", "", 500, 500 );
    auto * fr = c1 -> DrawFrame( 0.5, 0.45, 10.5, 1.05 );
    fr -> SetTitle( ";Iterations of the final pass;#LTx_{J}#GT" );
    auto * leg = new TLegend( 0.72, 0.70, 0.93, 0.90 );
    leg -> SetBorderSize( 0 );
    leg -> SetFillStyle( 0 );
    leg -> SetTextSize( 0.038 );
    auto * c2 = new TCanvas( "c_iterscan_stat_sigma", "", 500, 500 );
    auto * fr2 = c2 -> DrawFrame( 0.5, 0, 10.5, 45 );
    fr2 -> SetTitle( ";Iterations of the final pass;#sigma_{conv} [%]" );
    for ( int c = 0; c < 4; ++c )
    {
        const std::string f = Form( "%s/c%d.txt", indir.c_str(), c );
        const auto m = row( f, "<x_J> (x_J" );
        const auto es = row( f, "statistical error of <x_J>" );
        const auto er = row( f, "response-toy error of <x_J>" );
        const auto sc = row( f, "sigma_conv" );
        if ( ( int ) m.size() < nit || ( int ) es.size() < nit || ( int ) er.size() < nit || ( int ) sc.size() < nit ) { std::cout << "tables not found in " << f << std::endl; return 1; }
        auto * g = new TGraphErrors( nit );
        auto * gs = new TGraphErrors( nit - 1 );
        for ( int i = 0; i < nit; ++i )
        {
            g -> SetPoint( i, i + 1 + 0.08 * ( c - 1.5 ), m[ i ] );
            g -> SetPointError( i, 0, std::hypot( es[ i ], er[ i ] ) );
            if ( i > 0 ) { gs -> SetPoint( i - 1, i + 1, sc[ i ] ); }
        }
        std::cout << cname[ c ] << ": <x_J> at 1, 2, 3 iterations " << Form( "%.4f %.4f %.4f", m[ 0 ], m[ 1 ], m[ 2 ] ) << "; uncertainty at 2: " << Form( "%.4f", std::hypot( es[ 1 ], er[ 1 ] ) )
                  << "; change 1->2 " << Form( "%+.4f", m[ 1 ] - m[ 0 ] ) << ", 2->3 " << Form( "%+.4f", m[ 2 ] - m[ 1 ] ) << std::endl;
        c1 -> cd();
        auto * bx = new TBox( 0.5, m[ 1 ] - std::hypot( es[ 1 ], er[ 1 ] ), 10.5, m[ 1 ] + std::hypot( es[ 1 ], er[ 1 ] ) );
        bx -> SetFillColorAlpha( col[ c ], 0.15 );
        bx -> SetLineWidth( 0 );
        bx -> Draw();
        for ( auto * gg : { g, gs } ) { gg -> SetMarkerStyle( mk[ c ] ); gg -> SetMarkerColor( col[ c ] ); gg -> SetLineColor( col[ c ] ); }
        g -> Draw( "PE SAME" );
        leg -> AddEntry( g, cname[ c ], "PE" );
        c2 -> cd();
        gs -> Draw( "PL SAME" );
    }
    for ( auto * cv : { c1, c2 } )
    {
        cv -> cd();
        TLine ln;
        ln.SetLineStyle( 2 );
        ln.SetLineColor( kGray + 2 );
        ln.DrawLine( 2, cv == c1 ? 0.45 : 0, 2, cv == c1 ? 0.88 : 30 );
        leg -> Draw();
        TLatex tl;
        tl.SetNDC();
        tl.SetTextSize( 0.05 );
        tl.DrawLatex( 0.19, 0.88, "#it{#bf{sPHENIX}} Internal" );
        tl.SetTextSize( 0.036 );
        tl.DrawLatex( 0.19, 0.83, "Au+Au #sqrt{s_{NN}} = 200 GeV" );
        tl.DrawLatex( 0.19, 0.785, "anti-k_{t} R = 0.3" );
        tl.DrawLatex( 0.19, 0.74, cv == c1 ? "bands: stat. at 2 iterations" : "dashed line: nominal" );
        cv -> RedrawAxis();
    }
    c1 -> SaveAs( ( outdir + "/iterscan_stat_meanxj.pdf" ).c_str() );
    c2 -> SaveAs( ( outdir + "/iterscan_stat_sigma.pdf" ).c_str() );
    std::cout << "Wrote " << outdir << "/iterscan_stat_meanxj.pdf" << std::endl;
    std::cout << "Wrote " << outdir << "/iterscan_stat_sigma.pdf" << std::endl;
    return 0;
}
#endif
