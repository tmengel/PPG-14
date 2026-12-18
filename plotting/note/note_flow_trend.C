// note_flow_trend.C
// Replacement of note figure fig:fitrangescan (Sec. "Combinatoric subtraction"): the second- and third-order
// coefficients v22, v33 of the combinatoric shape against sub-leading pT,2, measured on the |delta eta| > 0.8
// inclusive pairs with all leading bins added, and the linear trends p0 + p1 pT,2 (band = 1 sigma from the fit
// covariance) that the nominal configuration fixes in every bin.
// Inputs : <v22_txt>  trend/v22_trend/v22_trend.txt of macros/analysis/combinatoric/v22_trend.C ("all leading > X GeV:" line per class)
//          <a3_txts>  comma-separated list, one a3_trend_allpt1.txt (macros/analysis/combinatoric/a3_trend_allpt1.C) per class 0..2;
//                     the candidate uses trend/a3_allpt1 for 0-10 and 10-30 % and trend/a3_allpt1_l5 for 30-50 %
//          <conffile> binning_AA.config of the run (FLOW_A2_TREND_C<c>, FLOW_A3_TREND_C<c> and their _COV): the trend
//                     lines are drawn from the config, i.e. from what the run used, not from the text files.
// Outputs: <outdir>/comb_v22_trend.pdf, <outdir>/comb_v33_trend.pdf
// 50-90 % has no fitted point and uses the 30-50 % trend; it is not drawn.
//   root -l -b -q 'note_flow_trend.C+("v22_trend.txt","a.txt,a.txt,b.txt","binning_AA.config","out")'
#ifndef _NOTE_FLOW_TREND_C_
#define _NOTE_FLOW_TREND_C_

#include <sPhenixStyle.C>

#include <TCanvas.h>
#include <TEnv.h>
#include <TGraphErrors.h>
#include <TH1F.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TSystem.h>

#include <cmath>
#include <fstream>
#include <iostream>
#include <regex>
#include <sstream>
#include <string>
#include <vector>

int note_flow_trend( const std::string & v22_txt = "trend/v22_trend/v22_trend.txt",
                     const std::string & a3_txts = "trend/a3_allpt1/a3_trend_allpt1.txt,trend/a3_allpt1/a3_trend_allpt1.txt,trend/a3_allpt1_l5/a3_trend_allpt1.txt",
                     const std::string & conffile = "binning_AA.config",
                     const std::string & outdir = "plots/combsub",
                     const std::string & status = "Internal" )
{
    SetsPhenixStyle();

    const int k_nclass = 3;
    const char * k_cent_label[k_nclass] = { "0#minus10%", "10#minus30%", "30#minus50% (#it{p}_{T,1} > 17.4 GeV)" };   // leading floors of v22_trend.C / a3_trend_allpt1.C
    const int k_color[k_nclass] = { kBlack, kAzure + 2, kRed + 1 };
    const int k_marker[k_nclass] = { 20, 21, 33 };

    auto file_ok = []( const std::string & p ) { return !gSystem -> AccessPathName( p.c_str() ); };
    std::vector< std::string > a3_file;
    {
        std::stringstream ss( a3_txts );
        std::string tok;
        while ( std::getline( ss, tok, ',' ) ) a3_file.push_back( tok );
    }
    if ( a3_file.size() != static_cast< size_t >( k_nclass ) )
    {
        std::cout << "note_flow_trend - a3_txts must list " << k_nclass << " files (classes 0..2)" << std::endl;
        return 1;
    }
    for ( const auto & p : std::vector< std::string >{ v22_txt, conffile, a3_file[0], a3_file[1], a3_file[2] } )
    {
        if ( !file_ok( p ) )
        {
            std::cout << "note_flow_trend - cannot open " << p << std::endl;
            return 1;
        }
    }
    gSystem -> Exec( Form( "mkdir -p %s", outdir.c_str() ) );

    // the "all leading" line of class c; v22 file: "  all leading > X GeV:  pT: v+-e ...", a3 file: "  all leading:  pT2 x: a3 v+-e a2 ..."
    auto read_points = []( const std::string & path, int c, bool a3 )
    {
        auto * g = new TGraphErrors();
        std::ifstream in( path );
        std::string line;
        bool in_class = false;
        const std::regex head( "^class ([0-9])" );
        const std::regex pt_v22( "([0-9.]+): ([-0-9.]+)\\+-([0-9.]+)" );
        const std::regex pt_a3( "pT2 ([0-9.]+): a3 ([-0-9.]+)\\+-([0-9.]+)" );
        std::smatch m;
        while ( std::getline( in, line ) )
        {
            if ( std::regex_search( line, m, head ) )
            {
                in_class = ( std::stoi( m[1] ) == c );
                continue;
            }
            if ( !in_class || line.find( "all leading" ) == std::string::npos ) continue;
            const std::string body = line.substr( line.find( ':' ) + 1 );
            const auto & re = a3 ? pt_a3 : pt_v22;
            for ( auto it = std::sregex_iterator( body.begin(), body.end(), re ); it != std::sregex_iterator(); ++it )
            {
                const int n = g -> GetN();
                g -> SetPoint( n, std::stod( ( *it )[1] ), std::stod( ( *it )[2] ) );
                g -> SetPointError( n, 0, std::stod( ( *it )[3] ) );
            }
            break;
        }
        return g;
    };

    TEnv env( conffile.c_str() );
    auto read_trend = [&]( const char * key, int c, std::vector< double > & p, std::vector< double > & cov )
    {
        const std::string s_p = env.GetValue( Form( "%s_C%d", key, c ), "" );
        const std::string s_c = env.GetValue( Form( "%s_COV_C%d", key, c ), "" );
        p.clear();
        cov.clear();
        auto split = []( const std::string & s, std::vector< double > & v )
        {
            std::stringstream ss( s );
            std::string tok;
            while ( std::getline( ss, tok, ':' ) ) v.push_back( std::stod( tok ) );
        };
        split( s_p, p );
        split( s_c, cov );
        return p.size() == 2 && cov.size() == 3;
    };

    auto draw_labels = [&]( double x, double y )
    {
        TLatex l;
        l.SetNDC();
        l.SetTextFont( 42 );
        l.SetTextSize( 0.045 );
        l.DrawLatex( x, y, Form( "#it{#bf{sPHENIX}} %s", status.c_str() ) );
        l.SetTextSize( 0.036 );
        l.DrawLatex( x, y - 0.05, "Au+Au #sqrt{s_{NN}} = 200 GeV" );
        l.DrawLatex( x, y - 0.095, "anti-#it{k}_{t} #it{R} = 0.3, |#eta^{jet}| < 0.7" );
        l.DrawLatex( x, y - 0.14, "|#Delta#eta| > 0.8 pairs, #it{p}_{T,1} > 25 GeV" );
    };

    const double x_lo = 8.4;
    const double x_hi = 30.0;
    int n_written = 0;
    for ( int order : { 2, 3 } )
    {
        auto * cv = new TCanvas( Form( "c_v%d%d_trend", order, order ), "", 500, 500 );
        const double ymax = order == 2 ? 1.2 : 0.40;
        auto * fr = cv -> DrawFrame( x_lo, order == 2 ? 0.0 : -0.02, x_hi, ymax );
        fr -> GetXaxis() -> SetTitle( "#it{p}_{T,2} [GeV]" );
        fr -> GetYaxis() -> SetTitle( Form( "#it{v}_{%d,%d} of the combinatoric shape", order, order ) );
        fr -> GetXaxis() -> SetNdivisions( 505 );
        fr -> GetYaxis() -> SetNdivisions( 505 );
        auto * leg = new TLegend( 0.20, 0.52, 0.55, 0.70 );
        leg -> SetBorderSize( 0 );
        leg -> SetFillStyle( 0 );
        leg -> SetTextSize( 0.034 );
        for ( int c = 0; c < k_nclass; ++c )
        {
            std::vector< double > p, cov;
            if ( !read_trend( order == 2 ? "FLOW_A2_TREND" : "FLOW_A3_TREND", c, p, cov ) )
            {
                std::cout << "note_flow_trend - no " << ( order == 2 ? "FLOW_A2_TREND" : "FLOW_A3_TREND" ) << " for class " << c << " in " << conffile << std::endl;
                return 1;
            }
            const int n_band = 50;
            auto * band = new TGraphErrors( n_band + 1 );
            auto * line = new TGraphErrors( n_band + 1 );
            for ( int k = 0; k <= n_band; ++k )
            {
                const double x = x_lo + ( x_hi - x_lo ) * k / n_band;
                const double y = p[0] + p[1] * x;
                const double e = std::sqrt( std::max( 0.0, cov[0] + 2 * x * cov[1] + x * x * cov[2] ) );
                band -> SetPoint( k, x, y );
                band -> SetPointError( k, 0, e );
                line -> SetPoint( k, x, y );
            }
            band -> SetFillColorAlpha( k_color[c], 0.25 );
            band -> SetLineWidth( 0 );
            band -> Draw( "3 same" );
            line -> SetLineColor( k_color[c] );
            line -> SetLineWidth( 2 );
            line -> Draw( "L same" );
            auto * g = read_points( order == 2 ? v22_txt : a3_file[c], c, order == 3 );
            g -> SetMarkerStyle( k_marker[c] );
            g -> SetMarkerSize( k_marker[c] == 33 ? 1.7 : 1.2 );
            g -> SetMarkerColor( k_color[c] );
            g -> SetLineColor( k_color[c] );
            g -> Draw( "PE same" );
            std::cout << "  v" << order << order << " class " << c << ": " << g -> GetN() << " points, trend " << p[0] << " + " << p[1] << " pT2" << std::endl;
            g -> SetFillColorAlpha( k_color[c], 0.25 );
            leg -> AddEntry( g, k_cent_label[c], "PEF" );
        }
        draw_labels( 0.20, 0.88 );
        leg -> Draw();
        TLatex tb;
        tb.SetNDC();
        tb.SetTextFont( 42 );
        tb.SetTextSize( 0.032 );
        tb.DrawLatex( 0.20, 0.48, "lines: trends used in the fit, bands: #pm1#sigma" );
        cv -> RedrawAxis();
        const std::string out = outdir + Form( "/comb_v%d%d_trend.pdf", order, order );
        cv -> SaveAs( out.c_str() );
        std::cout << "Wrote " << out << std::endl;
        ++n_written;
    }
    return n_written == 2 ? 0 : 1;
}

#endif
