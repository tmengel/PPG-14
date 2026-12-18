// note_flow_trend_aajes_v1.C (worker 3 of the ppg14 CEO, 2026-12-17). Note figure fig:flow_trend on the nominal A2W_AAJES_IS.
// v22 (top row) and v33 (bottom row) against p_T,2 for the four centrality classes:
//   filled points = merged p_T,2 groups, open points = single p_T,2 bins (both from comb_closure_v2_plots_v9.C "data" mode on the
//   preload files of the stored run, file points_<tag>.txt);
//   solid line = the trend used in the result (FLOW_A2/A3_TREND_C<c> of the config, held constant above FLOW_*_TREND_MAX_C<c>),
//   dotted = the same line without the limit, dashed = linear refit to the groups of these data (trend_<tag>.txt of v9).
// The nominal config keeps the 12-15 constants (from the 127cnn data); the refit shows how far the new data are from them.
// Run: root -l -b -q 'note_flow_trend_aajes_v1.C("<v9 outdir>","aajes_is","<config>","<out.pdf>")'
#ifndef _NOTE_FLOW_TREND_AAJES_V1_C_
#define _NOTE_FLOW_TREND_AAJES_V1_C_

#include <sPhenixStyle.C>

#include <TCanvas.h>
#include <TEnv.h>
#include <TF1.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TSystem.h>

#include <algorithm>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>

int note_flow_trend_aajes_v1( const std::string & indir = "",
                              const std::string & tag = "aajes_is",
                              const std::string & config = "",
                              const std::string & outpdf = "flow_trend_data127.pdf" )
{
    SetsPhenixStyle();
    const int ncl = 4;
    const char * cname[ ncl ] = { "0-10%", "10-30%", "30-50%", "50-90%" };
    const double xlo = 7.0, xhi = 42.0;
    // points
    TGraphErrors * gp[ 2 ][ 2 ][ ncl ];   // [grp/nom][v22/v33][class]
    for( int a = 0; a < 2; a++ ) for( int h = 0; h < 2; h++ ) for( int c = 0; c < ncl; c++ ) gp[ a ][ h ][ c ] = new TGraphErrors();
    std::ifstream pf( indir + "/points_" + tag + ".txt" );
    if( !pf ) { std::cout << "missing points file in " << indir << std::endl; return 1; }
    std::string line;
    while( std::getline( pf, line ) )
    {
        if( line.empty() || line[ 0 ] == '#' ) continue;
        std::istringstream ss( line ); std::string kind; int c, hn; double x, y, e;
        ss >> kind >> c >> hn >> x >> y >> e;
        auto * g = gp[ kind == "grp" ? 0 : 1 ][ hn == 2 ? 0 : 1 ][ c ];
        const int n = g -> GetN(); g -> SetPoint( n, x, y ); g -> SetPointError( n, 0, e );
    }
    // refit (ii) of v9
    double rf[ ncl ][ 6 ] = {};
    std::ifstream tf( indir + "/trend_" + tag + ".txt" );
    while( std::getline( tf, line ) )
    {
        if( line.rfind( "c ", 0 ) != 0 ) continue;
        std::istringstream ss( line ); std::string s; int c;
        ss >> s >> c >> s >> rf[ c ][ 0 ] >> rf[ c ][ 1 ] >> s >> rf[ c ][ 2 ] >> rf[ c ][ 3 ] >> s >> rf[ c ][ 4 ] >> rf[ c ][ 5 ];
    }
    // used trend from the config
    TEnv env( config.c_str() );
    double used[ ncl ][ 6 ] = {};
    for( int c = 0; c < ncl; c++ )
    {
        double a = 0, b = 0;
        sscanf( env.GetValue( Form( "FLOW_A2_TREND_C%d", c ), "0:0" ), "%lf:%lf", &a, &b ); used[ c ][ 0 ] = a; used[ c ][ 1 ] = b;
        sscanf( env.GetValue( Form( "FLOW_A3_TREND_C%d", c ), "0:0" ), "%lf:%lf", &a, &b ); used[ c ][ 2 ] = a; used[ c ][ 3 ] = b;
        used[ c ][ 4 ] = env.GetValue( Form( "FLOW_A2_TREND_MAX_C%d", c ), 999.0 );
        used[ c ][ 5 ] = env.GetValue( Form( "FLOW_A3_TREND_MAX_C%d", c ), 999.0 );
        std::cout << Form( "used c%d v22 %.6f %.6f v33 %.6f %.6f max %.2f", c, used[ c ][ 0 ], used[ c ][ 1 ], used[ c ][ 2 ], used[ c ][ 3 ], used[ c ][ 4 ] ) << std::endl;
    }
    auto clampv = []( double v ) { return std::min( 0.5, std::max( 0.0, v ) ); };

    auto * cv = new TCanvas( "c_flow_trend", "", 1600, 1000 );
    const double ymax[ 2 ] = { 0.80, 0.45 };
    const double xl = 0.04, xr = 0.995, yb = 0.0, ym = 0.43, yt = 0.86;
    // header band above the panels: label stack and legends (nothing drawn over the data)
    auto * ph = new TPad( "p_head", "", 0.0, yt, 1.0, 1.0 ); ph -> SetMargin( 0, 0, 0, 0 ); cv -> cd(); ph -> Draw();
    TGraphErrors * leg_g[ 2 ] = { nullptr, nullptr }; TF1 * leg_f[ 3 ] = { nullptr, nullptr, nullptr };
    for( int h = 0; h < 2; h++ ) for( int c = 0; c < ncl; c++ )
    {
        const double w = ( xr - xl ) / ncl;
        const double x0 = c == 0 ? 0.0 : xl + c * w, x1 = xl + ( c + 1 ) * w;
        auto * p = new TPad( Form( "p_%d_%d", h, c ), "", x0, h == 0 ? ym : yb, x1, h == 0 ? yt : ym );
        p -> SetLeftMargin( c == 0 ? 0.20 : 0.02 ); p -> SetRightMargin( 0.02 );
        p -> SetTopMargin( h == 0 ? 0.03 : 0.0 ); p -> SetBottomMargin( h == 0 ? 0.0 : 0.17 );
        cv -> cd(); p -> Draw(); p -> cd();
        auto * fr = p -> DrawFrame( xlo, 0.0, xhi, ymax[ h ] );
        fr -> GetXaxis() -> SetTitle( "p_{T,2} [GeV]" );
        fr -> GetYaxis() -> SetTitle( h == 0 ? "v_{2,2}" : "v_{3,3}" );
        const double ls = 0.075;
        fr -> GetXaxis() -> SetLabelSize( ls ); fr -> GetXaxis() -> SetTitleSize( ls ); fr -> GetXaxis() -> SetTitleOffset( 1.0 );
        fr -> GetYaxis() -> SetLabelSize( c == 0 ? 0.075 : 0 ); fr -> GetYaxis() -> SetTitleSize( 0.085 ); fr -> GetYaxis() -> SetTitleOffset( 1.05 );
        fr -> GetXaxis() -> SetNdivisions( 505 ); fr -> GetYaxis() -> SetNdivisions( 505 );
        // used trend (solid), its continuation without the limit (dotted), refit (dashed)
        const double a = used[ c ][ 2 * h ], b = used[ c ][ 2 * h + 1 ], mx = used[ c ][ 4 + h ];
        auto * fu = new TF1( Form( "fu_%d_%d", h, c ), [ = ]( double * x, double * ) { return std::min( 0.5, std::max( 0.0, a + b * std::min( x[ 0 ], mx ) ) ); }, xlo, xhi, 0 );
        fu -> SetLineColor( kRed + 1 ); fu -> SetLineWidth( 2 ); fu -> SetLineStyle( 1 ); fu -> SetNpx( 400 );
        auto * fx = new TF1( Form( "fx_%d_%d", h, c ), [ = ]( double * x, double * ) { return std::min( 0.5, std::max( 0.0, a + b * x[ 0 ] ) ); }, std::min( mx, xhi ), xhi, 0 );
        fx -> SetLineColor( kRed + 1 ); fx -> SetLineWidth( 2 ); fx -> SetLineStyle( 3 ); fx -> SetNpx( 400 );
        const double ra = rf[ c ][ 2 * h ], rb = rf[ c ][ 2 * h + 1 ], rm = rf[ c ][ 4 + h ];
        auto * fr2 = new TF1( Form( "fr_%d_%d", h, c ), [ = ]( double * x, double * ) { return std::min( 0.5, std::max( 0.0, ra + rb * std::min( x[ 0 ], rm ) ) ); }, xlo, xhi, 0 );
        fr2 -> SetLineColor( kAzure + 2 ); fr2 -> SetLineWidth( 2 ); fr2 -> SetLineStyle( 2 ); fr2 -> SetNpx( 400 );
        if( mx < xhi && b != 0 ) fx -> Draw( "same" );
        fu -> Draw( "same" ); fr2 -> Draw( "same" );
        auto * gn = gp[ 1 ][ h ][ c ]; gn -> SetMarkerStyle( 24 ); gn -> SetMarkerSize( 1.3 ); gn -> SetMarkerColor( kGray + 2 ); gn -> SetLineColor( kGray + 2 );
        if( gn -> GetN() ) gn -> Draw( "PE same" );
        auto * gg = gp[ 0 ][ h ][ c ]; gg -> SetMarkerStyle( 20 ); gg -> SetMarkerSize( 1.1 ); gg -> SetMarkerColor( kBlack ); gg -> SetLineColor( kBlack );
        gg -> Draw( "PE same" );
        TLatex lt; lt.SetNDC(); lt.SetTextFont( 42 );
        const double xt = c == 0 ? 0.25 : 0.07;
        lt.SetTextSize( 0.075 );
        const double ytop = h == 0 ? 0.86 : 0.88;
        lt.DrawLatex( xt, ytop, cname[ c ] );
        if( h == 0 && c == 0 ) { leg_g[ 0 ] = gg; leg_g[ 1 ] = gn; leg_f[ 0 ] = fu; leg_f[ 1 ] = fx; leg_f[ 2 ] = fr2; }
        p -> RedrawAxis();
    }
    ph -> cd();
    {
        TLatex lt; lt.SetNDC(); lt.SetTextFont( 42 );
        lt.SetTextSize( 0.30 ); lt.DrawLatex( 0.05, 0.60, "#it{#bf{sPHENIX}} Internal" );
        lt.SetTextSize( 0.24 ); lt.DrawLatex( 0.05, 0.32, "Au+Au #sqrt{s_{NN}} = 200 GeV" );
        lt.DrawLatex( 0.05, 0.06, "anti-k_{t} R = 0.3, p_{T,1} > 25 GeV, |#Delta#eta| > 0.8" );
        auto * l1 = new TLegend( 0.36, 0.05, 0.60, 0.92 ); l1 -> SetBorderSize( 0 ); l1 -> SetFillStyle( 0 ); l1 -> SetTextSize( 0.24 );
        l1 -> AddEntry( leg_g[ 0 ], "merged p_{T,2} groups", "pe" ); l1 -> AddEntry( leg_g[ 1 ], "single p_{T,2} bins", "pe" ); l1 -> Draw();
        auto * l2 = new TLegend( 0.60, 0.0, 0.97, 0.97 ); l2 -> SetBorderSize( 0 ); l2 -> SetFillStyle( 0 ); l2 -> SetTextSize( 0.21 );
        l2 -> AddEntry( leg_f[ 0 ], "trend used (constant above last point)", "l" ); l2 -> AddEntry( leg_f[ 1 ], "trend used, without the limit", "l" );
        l2 -> AddEntry( leg_f[ 2 ], "linear refit to these groups", "l" ); l2 -> Draw();
    }
    gSystem -> Exec( Form( "mkdir -p $(dirname %s)", outpdf.c_str() ) );
    cv -> SaveAs( outpdf.c_str() );
    std::cout << "Wrote " << outpdf << std::endl;
    return 0;
}

#endif
