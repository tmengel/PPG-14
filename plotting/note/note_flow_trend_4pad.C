// note_flow_trend_4pad.C
// v22 and v33 of the combinatoric shape against pT,2 in four centrality pads (layout of Tanner's reference of 2026-12-11,
// context/note_review_20261211/v33_vs_pt2_trend_reference_tanner_20261211.png). Version 2 of note_flow_trend.C (one pad, three
// classes; unchanged). Per pad: black points = |delta eta| > 0.8 pairs with all leading bins added (pT,1 > 25 GeV in 0-10 and
// 10-30 %, pT,1 > 17.4 GeV in 30-50 %), open blue points = the leading bin 30-36 GeV alone (0-30 % only), red line and band = the
// linear trend p0 + p1 pT,2 +- 1 sigma from the FLOW_A<n>_TREND_C<c> / _COV_C<c> keys of the config (what the run uses).
// 50-90 % has no sideband fit; the pad shows the 30-50 % trend dashed, as the config does (FLOW_*_C3 = FLOW_*_C2).
// Optional: a second config drawn as a dashed grey line (e.g. the previous data_v001 trends) for comparison.
// Inputs : <trenddir>  $COMB_DIR/trend (a3_allpt1/, a3_allpt1_l5/, v22_trend/ of combinatoric/run_trend.sh)
//          <conffile>  binning_AA.config of the run
//          <outdir>    output directory; writes comb_v22_trend_4pad<suffix>.pdf and comb_v33_trend_4pad<suffix>.pdf
//          <tag>       extra label line (e.g. "PARTIAL 116 runs"), empty for none
//          <refconf>   optional config of a reference trend, <reflabel> its legend text; <suffix> appended to the file names
//   root -l -b -q 'note_flow_trend_4pad.C+("trend","binning_AA.config","plots","PARTIAL 116 runs")'
#ifndef _NOTE_FLOW_TREND_4PAD_C_
#define _NOTE_FLOW_TREND_4PAD_C_

#include <sPhenixStyle.C>

#include <TCanvas.h>
#include <TEnv.h>
#include <TGraphErrors.h>
#include <TH1F.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TSystem.h>

#include <cmath>
#include <fstream>
#include <iostream>
#include <regex>
#include <sstream>
#include <string>
#include <vector>

int note_flow_trend_4pad( const std::string & trenddir = "trend",
                        const std::string & conffile = "binning_AA.config",
                        const std::string & outdir = "plots/combsub",
                        const std::string & tag = "",
                        const std::string & refconf = "",
                        const std::string & reflabel = "previous trend",
                        const std::string & suffix = "" )
{
    SetsPhenixStyle();

    const std::string a3_main = trenddir + "/a3_allpt1/a3_trend_allpt1.txt";
    const std::string a3_l5 = trenddir + "/a3_allpt1_l5/a3_trend_allpt1.txt";
    const std::string v22_txt = trenddir + "/v22_trend/v22_trend.txt";
    for ( const auto & p : { a3_main, a3_l5, v22_txt, conffile } )
    {
        if ( gSystem -> AccessPathName( p.c_str() ) )
        {
            std::cout << "note_flow_trend_4pad - cannot open " << p << std::endl;
            return 1;
        }
    }
    if ( !refconf.empty() && gSystem -> AccessPathName( refconf.c_str() ) )
    {
        std::cout << "note_flow_trend_4pad - cannot open " << refconf << std::endl;
        return 1;
    }
    gSystem -> Exec( Form( "mkdir -p %s", outdir.c_str() ) );

    // points of class c from the line of a trend text that contains <key>; a3 file: "pT2 x: a3 v+-e", v22 file: "x: v+-e"
    auto read_points = []( const std::string & path, int c, bool a3, const std::string & key, double dx )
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
            if ( !in_class || line.find( key ) == std::string::npos ) continue;
            const std::string body = line.substr( line.find( ':' ) + 1 );
            const auto & re = a3 ? pt_a3 : pt_v22;
            for ( auto it = std::sregex_iterator( body.begin(), body.end(), re ); it != std::sregex_iterator(); ++it )
            {
                const int n = g -> GetN();
                g -> SetPoint( n, std::stod( ( *it )[1] ) + dx, std::stod( ( *it )[2] ) );
                g -> SetPointError( n, 0, std::stod( ( *it )[3] ) );
            }
            break;
        }
        return g;
    };

    auto read_trend = []( const std::string & conf, const char * key, int c, std::vector< double > & p, std::vector< double > & cov )
    {
        TEnv env( conf.c_str() );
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

    const int k_nclass = 4;
    const char * k_cent[k_nclass] = { "0#minus10%", "10#minus30%", "30#minus50%", "50#minus90%" };
    const char * k_floor[k_nclass] = { "#it{p}_{T,1} > 25 GeV", "#it{p}_{T,1} > 25 GeV", "#it{p}_{T,1} > 17.4 GeV", "too few pairs: 30#minus50% trend" };
    const double x_lo = 7.5;
    const double x_hi = 25.5;
    int n_written = 0;
    for ( int order : { 2, 3 } )
    {
        const char * key = order == 2 ? "FLOW_A2_TREND" : "FLOW_A3_TREND";
        const double y_lo = order == 2 ? -0.02 : -0.04;
        const double y_hi = order == 2 ? 1.20 : 0.45;
        auto * cv = new TCanvas( Form( "c_v%d%d_trend_4pad", order, order ), "", 1800, 560 );
        // four pads sharing the y axis: the first is wider by the left margin, the last by the right margin
        const double lm = 0.16, rm = 0.02, w_in = 1.0 / ( 4 + lm / ( 1 - lm ) + rm / ( 1 - rm ) );   // inner (frame) width of one pad
        double x0 = 0;
        for ( int c = 0; c < k_nclass; ++c )
        {
            const double w = w_in / ( 1 - ( c == 0 ? lm : 0 ) - ( c == 3 ? rm : 0 ) );
            cv -> cd();
            auto * pad = new TPad( Form( "p_%d_%d", order, c ), "", x0, 0, c == 3 ? 1.0 : x0 + w, 1 );
            x0 += w;
            pad -> SetLeftMargin( c == 0 ? lm : 0 );
            pad -> SetRightMargin( c == 3 ? rm : 0 );
            pad -> SetTopMargin( 0.12 );
            pad -> SetBottomMargin( 0.18 );
            pad -> Draw();
            pad -> cd();
            auto * fr = pad -> DrawFrame( x_lo, y_lo, x_hi, y_hi );
            fr -> GetXaxis() -> SetTitle( "#it{p}_{T,2} [GeV]" );
            fr -> GetYaxis() -> SetTitle( c == 0 ? Form( "#it{v}_{%d,%d}", order, order ) : "" );
            fr -> GetXaxis() -> SetNdivisions( 505 );
            fr -> GetYaxis() -> SetNdivisions( 505 );
            const double fsz = 0.062 * w_in / w;   // pad-relative text size: same absolute size in every pad
            fr -> GetXaxis() -> SetLabelSize( fsz );
            fr -> GetXaxis() -> SetTitleSize( fsz * 1.1 );
            fr -> GetXaxis() -> SetTitleOffset( 1.15 );
            fr -> GetYaxis() -> SetLabelSize( fsz );
            fr -> GetYaxis() -> SetTitleSize( fsz * 1.2 );
            fr -> GetYaxis() -> SetTitleOffset( 1.0 );

            const int ct = c == 3 ? 2 : c;   // class of the trend keys actually drawn (the config holds C3 = C2)
            std::vector< double > p, cov;
            if ( !read_trend( conffile, key, c, p, cov ) )
            {
                std::cout << "note_flow_trend_4pad - no " << key << " for class " << c << " in " << conffile << std::endl;
                return 1;
            }
            const int n_band = 60;
            auto * band = new TGraphErrors( n_band + 1 );
            auto * line = new TGraphErrors( n_band + 1 );
            const double b_lo = 8.4, b_hi = 25.0;
            for ( int k = 0; k <= n_band; ++k )
            {
                const double x = b_lo + ( b_hi - b_lo ) * k / n_band;
                band -> SetPoint( k, x, p[0] + p[1] * x );
                band -> SetPointError( k, 0, std::sqrt( std::max( 0.0, cov[0] + 2 * x * cov[1] + x * x * cov[2] ) ) );
                line -> SetPoint( k, x, p[0] + p[1] * x );
            }
            band -> SetFillColorAlpha( kRed + 1, 0.25 );
            band -> SetLineWidth( 0 );
            band -> Draw( "3 same" );
            line -> SetLineColor( kRed + 1 );
            line -> SetLineWidth( 3 );
            line -> SetLineStyle( c == 3 ? 2 : 1 );
            line -> Draw( "L same" );

            TGraphErrors * gref = nullptr;
            if ( !refconf.empty() )
            {
                std::vector< double > rp, rcov;
                if ( read_trend( refconf, key, c, rp, rcov ) )
                {
                    gref = new TGraphErrors( 2 );
                    gref -> SetPoint( 0, b_lo, rp[0] + rp[1] * b_lo );
                    gref -> SetPoint( 1, b_hi, rp[0] + rp[1] * b_hi );
                    gref -> SetLineColor( kGray + 2 );
                    gref -> SetLineStyle( 7 );
                    gref -> SetLineWidth( 3 );
                    gref -> Draw( "L same" );
                }
            }

            TGraphErrors * g_all = nullptr;
            TGraphErrors * g_one = nullptr;
            if ( c < 3 )
            {
                const std::string a3f = c < 2 ? a3_main : a3_l5;
                g_all = order == 3 ? read_points( a3f, ct, true, "all leading", 0 ) : read_points( v22_txt, ct, false, "all leading", 0 );
                if ( c < 2 ) g_one = order == 3 ? read_points( a3_main, ct, true, "leading 30-36 GeV:", 0.3 ) : read_points( v22_txt, ct, false, "leading bin 30 GeV up", 0.3 );
                if ( g_one && g_one -> GetN() )
                {
                    g_one -> SetMarkerStyle( 24 );
                    g_one -> SetMarkerSize( 1.4 );
                    g_one -> SetMarkerColor( kAzure + 2 );
                    g_one -> SetLineColor( kAzure + 2 );
                    g_one -> SetLineWidth( 2 );
                    g_one -> Draw( "PZ same" );
                }
                g_all -> SetMarkerStyle( 20 );
                g_all -> SetMarkerSize( 1.5 );
                g_all -> SetLineWidth( 2 );
                g_all -> Draw( "PZ same" );
                std::cout << "  v" << order << order << " class " << c << ": " << g_all -> GetN() << " points (all leading), "
                          << ( g_one ? g_one -> GetN() : 0 ) << " (30-36 GeV); trend " << p[0] << " + " << p[1] << " pT2" << std::endl;
            }

            TLatex tl;
            tl.SetNDC();
            tl.SetTextFont( 42 );
            const double xl = c == 0 ? lm + 0.05 : 0.06;
            tl.SetTextSize( fsz * 1.25 );
            tl.DrawLatex( xl, 0.80, k_cent[c] );
            tl.SetTextSize( fsz * 1.0 );
            tl.DrawLatex( xl, 0.71, k_floor[c] );
            if ( c == 3 )
            {
                auto * leg = new TLegend( 0.05, 0.50, 0.97, 0.67 );
                leg -> SetBorderSize( 0 );
                leg -> SetFillStyle( 0 );
                leg -> SetTextSize( fsz * 0.95 );
                auto * m_all = new TGraphErrors( 1 );
                m_all -> SetMarkerStyle( 20 );
                m_all -> SetMarkerSize( 1.5 );
                auto * m_one = new TGraphErrors( 1 );
                m_one -> SetMarkerStyle( 24 );
                m_one -> SetMarkerSize( 1.4 );
                m_one -> SetMarkerColor( kAzure + 2 );
                m_one -> SetLineColor( kAzure + 2 );
                leg -> AddEntry( m_all, "all leading bins added", "P" );
                leg -> AddEntry( m_one, "30 < #it{p}_{T,1} < 36 GeV alone", "P" );
                leg -> AddEntry( band, "linear trend #pm 1#sigma", "LF" );
                if ( gref ) leg -> AddEntry( gref, reflabel.c_str(), "L" );
                leg -> Draw();
            }
            pad -> RedrawAxis();
        }
        cv -> cd();
        TLatex th;
        th.SetNDC();
        th.SetTextFont( 42 );
        th.SetTextSize( 0.052 );
        th.DrawLatex( 0.045, 0.925, Form( "#it{#bf{sPHENIX}} Internal    Au+Au #sqrt{s_{NN}} = 200 GeV    |#Delta#eta| > 0.8 pairs, fit #propto 1 + 2#it{v}_{2,2}cos2#Delta#phi + 2#it{v}_{3,3}cos3#Delta#phi%s%s",
                                          tag.empty() ? "" : "    ", tag.c_str() ) );
        const std::string out = outdir + Form( "/comb_v%d%d_trend_4pad%s.pdf", order, order, suffix.c_str() );
        cv -> SaveAs( out.c_str() );
        std::cout << "Wrote " << out << std::endl;
        ++n_written;
    }
    return n_written == 2 ? 0 : 1;
}

#endif
