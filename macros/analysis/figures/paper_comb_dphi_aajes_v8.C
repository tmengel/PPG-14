// paper_comb_dphi_aajes_v8.C (2026-12-29, T. Mengel after discussion with J. Nagle): v7 (vertical layout) with the conventions of the review checks
//   (comb_bkg_checks_v2.C): (1) the |Delta eta| > 0.8 inclusive pairs are scaled to the exclusive sideband PER (pT1, pT2) BIN before the bins are
//   summed (v1-v7 scaled the sum once, which pulls them off the background curve); (2) the background is drawn with its +-1 sigma band =
//   quadrature of the larger of the up / down changes of the level, v22 and v33 variations per delta-phi bin. To be run on the FINAL chain:
//   histdir = <final_v2 store>/views/nominal/unfolding_hists, confdir = configs/unfolding_final_v2 (refitted trend). Header of v7:
// paper_comb_dphi_aajes_v7.C (2026-12-29, T. Mengel: "Test out figure 1 as a vertical col panel"): v6 with the three panels STACKED in one
//   column (canvas 700 x 1500 px, for \columnwidth in the two-column layout): shared x axis (labels and title on the bottom pad only),
//   "Counts" on every pad, label stack in (a), legends in (b) and (c) as before; text positions are relative to the frame of each pad.
//   Histograms, colors and content as v6. Output dphi_comb_vertical<suffix>.pdf. Header of v6:
// paper_comb_dphi_aajes_v6.C (2026-12-29, style pass across Figs. 1-5): v5 with all point markers at size 1.3 (as in
//   Figs. 2-5), legend boxes of the shaded regions drawn without outlines (fill only), and the v5 header corrected (the legend
//   starts at lm + 0.03, not lm + 0.01). Colors, order and histograms as v5. Header of v5:
// paper_comb_dphi_aajes_v5.C (2026-12-29, overlap check after round 3): v4 with the legend text pulled left (legend from
//   lm + 0.03, symbol margin 0.09) so "Flow-modulated background" ends inside the frame of (b) and clear of the right ticks, and
//   a little more headroom (k_dfrac 0.52 -> 0.48) so the (a) label stack and the (b) legend clear the near-side peak. Header of v4:
#ifndef _PAPER_COMB_DPHI_AAJES_V8_C_
#define _PAPER_COMB_DPHI_AAJES_V8_C_
// v4 (2026-12-29, Tanner's third round): legend split over (b) and (c), so the data can fill more of the frame (headroom
// fraction 0.40 -> 0.52, less white space). Otherwise as v3.
// v3 (2026-12-29, Tanner's comments on v2): narrower gaps between panels, thicker lines (width 3 / 4), panel labels top left
// so the y axis starts at 0 (no negative range), legend of (c) below its panel label, y label "0" hidden (corner overlap); one font
// size (28 px) for all text, tick lengths at the style default.
// paper_comb_dphi_aajes_v2.C (2026-12-29): Fig. 1 of the paper (delta-phi of the combinatoric subtraction) as ONE canvas with three
// pads (0-10, 10-30, 30-50 %), on T. Mengel's comments of 12-29. Histograms and background identical to paper_comb_dphi_aajes_v1.C
// (copied unchanged up to the drawing); changes are in the drawing only:
//   - one 1500 x 700 px canvas, pixel fonts (43) so every text has the same printed size at \linewidth
//   - label stack (sPHENIX Internal, system, jets, pT cuts) only in panel (a); bold "(a) 0-10%" at the bottom left of each panel
//   - legend only in panel (c); y axis "Counts" (the histograms are counts per bin, not divided by the bin width)
//   - prints the largest |variation - nominal| of the subtracted pairs in the signal window (the dotted lines lie under the points)
// Inputs : as v1. Output: <outdir>/dphi_comb_three_panel<suffix>.pdf
//   root -l -b -q 'paper_comb_dphi_aajes_v8.C+("unfolding_hists","configs/unfolding_aajes_is","out","_v6")'
#include <sPhenixStyle.C>

#include <TCanvas.h>
#include <TEnv.h>
#include <TFile.h>
#include <TH1D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TMath.h>
#include <TGraphAsymmErrors.h>
#include <TPad.h>
#include <TStyle.h>
#include <TSystem.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <iostream>
#include <string>
#include <vector>

int paper_comb_dphi_aajes_v8( const std::string & histdir, const std::string & confdir, const std::string & outdir,
                              const std::string & suffix = "_v5", const std::string & classes = "012" )
{
    SetsPhenixStyle();
    TH1::AddDirectory( kFALSE );   // clones must survive the Close() of the input file
    gSystem -> Exec( ( "mkdir -p " + outdir ).c_str() );

    const int k_ncent = 4;
    const double k_pi = TMath::Pi();
    const double k_side_lo = 0.8, k_side_hi = 2.5;   // level region of makeUnfoldingHists.C (read_binning.h)
    const char * k_cent[ k_ncent ] = { "0 - 10 %", "10 - 30 %", "30 - 50 %", "50 - 90 %" };
    const char * k_pan[ k_ncent ] = { "(a)", "(b)", "(c)", "(d)" };
    const std::vector< std::string > k_vars = { "COMBFIT2Up", "COMBFIT2Dn", "COMBFIT3Up", "COMBFIT3Dn", "COMBLVLUp", "COMBLVLDown" };

    struct Conf
    {
        bool ok { false };
        int nb { 15 };
        double ptmin { 7 }, alpha { 1.19951 }, dcut { 7 * TMath::Pi() / 8 }, low_fit { 0 }, high_fit { 2.5 };
        double err_shift { 0 }, lvl_shift { 0 };
        int err_which { 0 };
        double a2[ 4 ][ 2 ] {}, a3[ 4 ][ 2 ] {}, c2[ 4 ][ 3 ] {}, c3[ 4 ][ 3 ] {};
        bool a2_on[ 4 ] {}, a3_on[ 4 ] {};
    };
    auto read_conf = [ & ]( const std::string & name ) -> Conf
    {
        Conf c;
        const std::string path = confdir + "/" + name;
        if ( gSystem -> AccessPathName( path.c_str() ) )
        {
            std::cout << "paper_comb_dphi_aajes_v8 - missing config " << path << std::endl;
            return c;
        }
        TEnv e( path.c_str() );
        if ( std::string( e.GetValue( "COMB_EXTERNAL", "" ) ).size() > 0 )
        {
            std::cout << "paper_comb_dphi_aajes_v8 - " << path << " uses COMB_EXTERNAL (constrained fit), not supported here" << std::endl;
            return c;
        }
        c.ok = true;
        c.nb = e.GetValue( "nbins", 15 );
        c.ptmin = e.GetValue( "minimum", 7.0 );
        c.alpha = e.GetValue( "alpha", 1.19951 );
        c.dcut = e.GetValue( "dphi_top", 1.0 ) * k_pi / e.GetValue( "dphi_bottom", 2.0 );
        c.low_fit = e.GetValue( "FLOW_FIT_LOW", 0.0 );
        c.high_fit = e.GetValue( "FLOW_FIT_HIGH", 2.5 );
        c.err_shift = e.GetValue( "FLOW_ERR_SHIFT", 0.0 );
        c.err_which = e.GetValue( "FLOW_ERR_WHICH", 0 );
        c.lvl_shift = e.GetValue( "FLOW_LEVEL_SHIFT", 0.0 );
        for ( int k = 0; k < k_ncent; ++k )
        {
            const std::string t2 = e.GetValue( Form( "FLOW_A2_TREND_C%d", k ), "" ), t3 = e.GetValue( Form( "FLOW_A3_TREND_C%d", k ), "" );
            c.a2_on[ k ] = !t2.empty() && sscanf( t2.c_str(), "%lf:%lf", &c.a2[ k ][ 0 ], &c.a2[ k ][ 1 ] ) == 2;
            c.a3_on[ k ] = !t3.empty() && sscanf( t3.c_str(), "%lf:%lf", &c.a3[ k ][ 0 ], &c.a3[ k ][ 1 ] ) == 2;
            const std::string v2 = e.GetValue( Form( "FLOW_A2_TREND_COV_C%d", k ), "" ), v3 = e.GetValue( Form( "FLOW_A3_TREND_COV_C%d", k ), "" );
            if ( !v2.empty() ) sscanf( v2.c_str(), "%lf:%lf:%lf", &c.c2[ k ][ 0 ], &c.c2[ k ][ 1 ], &c.c2[ k ][ 2 ] );
            if ( !v3.empty() ) sscanf( v3.c_str(), "%lf:%lf:%lf", &c.c3[ k ][ 0 ], &c.c3[ k ][ 1 ], &c.c3[ k ][ 2 ] );
        }
        return c;
    };
    const Conf nom = read_conf( "binning_AA.config" );
    if ( !nom.ok ) return 1;
    std::vector< Conf > var_conf;
    for ( const auto & v : k_vars ) var_conf.push_back( read_conf( "binning_" + v + "_AA.config" ) );
    std::vector< double > ptb( nom.nb + 1 );
    for ( int i = 0; i <= nom.nb; ++i ) ptb[ i ] = nom.ptmin * std::pow( nom.alpha, i );

    auto shape_int = []( double v2, double v3, double a, double b )
    {
        return ( b - a ) + v2 * ( std::sin( 2 * b ) - std::sin( 2 * a ) ) + 2.0 / 3.0 * v3 * ( std::sin( 3 * b ) - std::sin( 3 * a ) );
    };
    // background of one (pT,1, pT,2) bin; identical to make_bkg of note_comb_dphi.C without the constrained-fit branch
    auto make_bkg = [ & ]( const Conf & cf, int c, int j, TH1D * h, TH1D * g, TH1D * out ) -> bool
    {
        out -> Reset();
        const int b_lo = g -> FindBin( cf.low_fit ), b_hi = g -> FindBin( cf.high_fit );
        const double ncounts = g -> Integral( b_lo, b_hi );
        const double ptc = 0.5 * ( ptb[ j ] + ptb[ j + 1 ] );
        double v2 = 0, v3 = 0;
        if ( ncounts >= b_hi - b_lo )
        {
            if ( cf.a2_on[ c ] ) v2 = std::min( 0.5, std::max( 0.0, cf.a2[ c ][ 0 ] + cf.a2[ c ][ 1 ] * ptc ) );
            if ( cf.a3_on[ c ] ) v3 = std::min( 0.5, std::max( 0.0, cf.a3[ c ][ 0 ] + cf.a3[ c ][ 1 ] * ptc ) );
        }
        const double e2 = std::sqrt( std::max( 0.0, cf.c2[ c ][ 0 ] + 2 * ptc * cf.c2[ c ][ 1 ] + ptc * ptc * cf.c2[ c ][ 2 ] ) );
        const double e3 = std::sqrt( std::max( 0.0, cf.c3[ c ][ 0 ] + 2 * ptc * cf.c3[ c ][ 1 ] + ptc * ptc * cf.c3[ c ][ 2 ] ) );
        if ( std::fabs( cf.err_shift ) > 1e-6 )
        {
            const double v2n = v2, v3n = v3;
            if ( cf.err_which != 3 ) v2 = std::min( 0.5, std::max( 0.0, v2n + cf.err_shift * e2 ) );
            if ( cf.err_which == 0 ) v3 = std::min( 0.5, std::max( 0.0, v3n - cf.err_shift * e3 ) );
            if ( cf.err_which == 3 ) v3 = std::min( 0.5, std::max( 0.0, v3n + cf.err_shift * e3 ) );
        }
        const int s0 = h -> FindBin( k_side_lo ), s1 = h -> FindBin( k_side_hi );
        const double side_sum = h -> Integral( s0, s1 ), side_mean = side_sum / ( s1 - s0 + 1 );
        const double shape_side = shape_int( v2, v3, k_side_lo, k_side_hi ) / ( k_side_hi - k_side_lo );
        if ( !( shape_side > 0 ) ) return false;
        double level = side_mean / shape_side;
        if ( std::fabs( cf.lvl_shift ) > 1e-6 && side_sum > 0 ) level *= 1.0 + cf.lvl_shift / std::sqrt( side_sum );
        const double bw = h -> GetBinWidth( 1 );
        for ( int k = 1; k <= out -> GetNbinsX(); ++k )
        {
            const double a = out -> GetBinLowEdge( k ), b = a + out -> GetBinWidth( k );
            out -> SetBinContent( k, level * shape_int( v2, v3, a, b ) / bw );
        }
        return true;
    };
    auto subtract = [ k_pi ]( TH1D * raw, TH1D * bkg, const char * name, double lo )
    {
        auto * s = static_cast< TH1D * >( raw -> Clone( name ) );
        s -> Add( bkg, -1 );
        for ( int k = 1; k <= s -> GetNbinsX(); ++k )
        {
            if ( s -> GetBinCenter( k ) < lo )
            {
                s -> SetBinContent( k, 0 );
                s -> SetBinError( k, 0 );
            }
        }
        s -> GetXaxis() -> SetRangeUser( lo, k_pi );
        return s;
    };
    auto region = []( TH1D * raw, const char * name, double lo, double hi )
    {
        auto * r = static_cast< TH1D * >( raw -> Clone( name ) );
        for ( int k = 1; k <= r -> GetNbinsX(); ++k )
        {
            const double x = r -> GetBinCenter( k );
            if ( x < lo || x > hi ) r -> SetBinContent( k, 0 );
            r -> SetBinError( k, 0 );
        }
        return r;
    };


    const int k_lead_lo = 7, k_sub_lo = 1;   // pT,1 >= ptb[7] = 25.0 GeV, pT,2 >= ptb[1] = 8.4 GeV, as the old figure
    const char * k_cent_short[ k_ncent ] = { "0-10%", "10-30%", "30-50%", "50-90%" };
    (void) k_cent;

    // canvas geometry: equal frame widths, left margin only on the first pad
    std::vector< int > cls;
    for ( int c = 0; c < k_ncent; ++c ) if ( classes.find( std::to_string( c ) ) != std::string::npos ) cls.push_back( c );
    const int npan = cls.size();
    if ( npan == 0 ) return 1;
    const int k_w = 700, k_h = 1500;
    const double k_l = 0.17, k_r = 0.03, k_b = 0.065, k_t = 0.012;   // pad left / right margins; canvas fractions of the bottom of the last and the top of the first pad
    const double fh = ( 1.0 - k_t - k_b ) / npan;                     // frame height of every pad (canvas fraction)
    const int k_tag = 28, k_txt = 28, k_leg = 28, k_lab = 28, k_tit = 28, k_pl = 28;   // pixel font sizes: one size for every text (sPhenixStyle uses one size for labels and titles)
    // ROOT writes this tall canvas onto its default PDF page with white space at the right and bottom: crop the file afterwards with
    // pdfcrop (TeX Live): pdfcrop --margins 2 dphi_comb_vertical<suffix>.pdf dphi_comb_vertical<suffix>.pdf
    auto * cv = new TCanvas( "c_dphi_comb_vertical", "", k_w, k_h );

    int n_written = 0;
    for ( int ip = 0; ip < npan; ++ip )
    {
        const int c = cls[ ip ];
        const std::string infile = histdir + Form( "/unfolding_hists_preload_AA_cent_%d_r03_nominal.root", c );
        auto * f = TFile::Open( infile.c_str() );
        if ( !f || f -> IsZombie() )
        {
            std::cout << "paper_comb_dphi_aajes_v8 - cannot open " << infile << std::endl;
            return 1;
        }
        TH1D * h_ex = nullptr, * h_gap = nullptr, * h_b = nullptr;
        std::vector< TH1D * > h_bv( k_vars.size(), nullptr );
        for ( int i = k_lead_lo; i < nom.nb; ++i )
        {
            for ( int j = k_sub_lo; j <= i; ++j )
            {
                auto * h = dynamic_cast< TH1D * >( f -> Get( Form( "h_dphi_exclusive_%d_%d", i, j ) ) );
                auto * g = dynamic_cast< TH1D * >( f -> Get( Form( "h_dphi_eta_inclusive_%d_%d", i, j ) ) );
                if ( !h || !g ) continue;
                if ( !h_ex )
                {
                    h_ex = static_cast< TH1D * >( h -> Clone( Form( "h_ex_%d", c ) ) );
                    h_ex -> Reset();
                    h_ex -> SetDirectory( nullptr );
                    h_gap = static_cast< TH1D * >( h_ex -> Clone( Form( "h_gap_%d", c ) ) );
                    h_b = static_cast< TH1D * >( h_ex -> Clone( Form( "h_b_%d", c ) ) );
                    for ( size_t v = 0; v < k_vars.size(); ++v ) h_bv[ v ] = static_cast< TH1D * >( h_ex -> Clone( Form( "h_bv_%d_%zu", c, v ) ) );
                }
                h_ex -> Add( h );
                {
                    // inclusive pairs scaled to the exclusive sideband of this bin, then summed
                    const int b0 = h -> FindBin( k_side_lo ), b1 = h -> FindBin( k_side_hi );
                    if ( g -> Integral( b0, b1 ) > 0 ) h_gap -> Add( g, h -> Integral( b0, b1 ) / g -> Integral( b0, b1 ) );
                }
                auto * tmp = static_cast< TH1D * >( h_ex -> Clone( "tmp_b" ) );
                if ( make_bkg( nom, c, j, h, g, tmp ) ) h_b -> Add( tmp );
                for ( size_t v = 0; v < k_vars.size(); ++v )
                {
                    if ( var_conf[ v ].ok && make_bkg( var_conf[ v ], c, j, h, g, tmp ) ) h_bv[ v ] -> Add( tmp );
                }
                delete tmp;
            }
        }
        f -> Close();
        if ( !h_ex || h_ex -> Integral() <= 0 )
        {
            std::cout << "paper_comb_dphi_aajes_v8 - no exclusive pairs for class " << c << std::endl;
            continue;
        }
        const int s0 = h_ex -> FindBin( k_side_lo ), s1 = h_ex -> FindBin( k_side_hi );
        (void) s0; (void) s1;
        // +-1 sigma band of the background: larger of up / down per source (v22, v33, level), in quadrature
        auto * g_band = new TGraphAsymmErrors();
        for ( int k = 1; k <= h_b -> GetNbinsX(); ++k )
        {
            double v2 = 0;
            for ( size_t v = 0; v + 1 < k_vars.size(); v += 2 )
            {
                const double up = h_bv[ v ] ? h_bv[ v ] -> GetBinContent( k ) - h_b -> GetBinContent( k ) : 0.0;
                const double dn = h_bv[ v + 1 ] ? h_bv[ v + 1 ] -> GetBinContent( k ) - h_b -> GetBinContent( k ) : 0.0;
                v2 += std::pow( std::max( std::fabs( up ), std::fabs( dn ) ), 2 );
            }
            const int n = g_band -> GetN();
            g_band -> SetPoint( n, h_b -> GetBinCenter( k ), h_b -> GetBinContent( k ) );
            g_band -> SetPointError( n, 0.5 * h_b -> GetBinWidth( k ), 0.5 * h_b -> GetBinWidth( k ), std::sqrt( v2 ), std::sqrt( v2 ) );
        }
        g_band -> SetFillColorAlpha( kRed + 1, 0.35 );
        g_band -> SetLineWidth( 0 );

        auto * h_sub = subtract( h_ex, h_b, Form( "h_sub_%d", c ), nom.dcut );
        std::vector< TH1D * > h_subv( k_vars.size(), nullptr );
        for ( size_t v = 0; v < k_vars.size(); ++v ) if ( var_conf[ v ].ok ) h_subv[ v ] = subtract( h_ex, h_bv[ v ], Form( "h_subv_%d_%zu", c, v ), nom.dcut );
        auto * h_norm = region( h_ex, Form( "h_norm_%d", c ), k_side_lo, k_side_hi );
        auto * h_sig = region( h_ex, Form( "h_sig_%d", c ), nom.dcut, k_pi + 1e-6 );

        // styles of v1
        h_norm -> SetFillColorAlpha( kYellow, 0.28 );
        h_norm -> SetLineColor( kOrange + 7 );
        h_norm -> SetLineStyle( 3 );
        h_sig -> SetFillColorAlpha( kGreen + 1, 0.22 );
        h_sig -> SetLineColor( kGreen + 3 );
        h_sig -> SetLineStyle( 3 );
        h_sig -> SetLineWidth( 3 );
        h_norm -> SetLineWidth( 3 );
        h_gap -> SetLineWidth( 3 );
        h_b -> SetLineColor( kGray + 2 );
        h_b -> SetLineWidth( 4 );
        h_b -> SetLineStyle( 7 );
        h_gap -> SetMarkerStyle( 21 );
        h_gap -> SetMarkerSize( 1.3 );
        h_gap -> SetMarkerColor( kCyan + 2 );
        h_gap -> SetLineColor( kCyan + 2 );
        h_ex -> SetMarkerStyle( 20 );
        h_ex -> SetMarkerSize( 1.3 );
        h_ex -> SetMarkerColor( kBlack );
        h_ex -> SetLineColor( kBlack );
        h_ex -> SetLineWidth( 3 );
        h_sub -> SetMarkerStyle( 22 );
        h_sub -> SetMarkerSize( 1.3 );
        h_sub -> SetMarkerColor( kRed + 1 );
        h_sub -> SetLineColor( kRed + 1 );
        h_sub -> SetLineWidth( 3 );
        const int vcol[ 3 ] = { kBlue + 1, kMagenta + 2, kOrange + 7 };
        const int vsty[ 3 ] = { 2, 3, 9 };
        for ( size_t v = 0; v < k_vars.size(); ++v )
        {
            if ( !h_subv[ v ] ) continue;
            h_subv[ v ] -> SetLineColor( vcol[ v / 2 ] );
            h_subv[ v ] -> SetLineStyle( vsty[ v / 2 ] );
            h_subv[ v ] -> SetLineWidth( 4 );
        }

        // label stack (a) and legend (c) take the top part of the frame: data stay below k_dfrac of the y range
        const double k_dfrac = 0.40;
        double ymax = 0;
        for ( int k = 1; k <= h_ex -> GetNbinsX(); ++k ) ymax = std::max( { ymax, h_ex -> GetBinContent( k ) + h_ex -> GetBinError( k ), h_gap -> GetBinContent( k ) + h_gap -> GetBinError( k ), h_b -> GetBinContent( k ) } );
        double ymin = 0;
        for ( size_t v = 0; v < k_vars.size(); ++v ) if ( h_subv[ v ] ) ymin = std::min( ymin, h_subv[ v ] -> GetMinimum() );
        ymin = std::min( ymin, h_sub -> GetMinimum() - h_sub -> GetBinError( h_sub -> GetMinimumBin() ) );
        ymin = ymin < 0 ? 1.15 * ymin : 0.0;
        ymax = ymax / k_dfrac;

        // pad ip
        const double y1 = ip == 0 ? 1.0 : 1.0 - k_t - ip * fh;
        const double y0 = ip == npan - 1 ? 0.0 : 1.0 - k_t - ( ip + 1 ) * fh;
        cv -> cd();
        auto * pad = new TPad( Form( "p_%d", ip ), "", 0.0, y0, 1.0, y1 );
        const double ph = y1 - y0;
        pad -> SetLeftMargin( k_l );
        pad -> SetRightMargin( k_r );
        pad -> SetBottomMargin( ip == npan - 1 ? k_b / ph : 0.0 );
        pad -> SetTopMargin( ip == 0 ? k_t / ph : 0.0 );
        // NDC y of a fraction of the frame height of this pad
        const double pb = pad -> GetBottomMargin(), pt = pad -> GetTopMargin();
        auto fy = [ & ]( const double frac ) { return pb + frac * ( 1.0 - pb - pt ); };
        const double dyf = 1.18 * 28.0 / ( fh * k_h );   // line spacing in frame fractions for the 28 px text
        pad -> SetFillStyle( 4000 );
        pad -> Draw();
        pad -> cd();

        // the x range stops short of pi on inner pads so that the tick label "3" of one pad does not touch the "0" of the next
        auto * fr = pad -> DrawFrame( 0, ymin, k_pi, ymax );
        auto * xa = fr -> GetXaxis();
        auto * ya = fr -> GetYaxis();
        xa -> SetTitle( "#Delta#phi [rad]" );
        ya -> SetTitle( "Counts" );
        for ( auto * a : { xa, ya } )
        {
            a -> SetLabelFont( 43 );
            a -> SetTitleFont( 43 );
            a -> SetLabelSize( k_lab );
            a -> SetTitleSize( k_tit );
        }
        if ( ip != npan - 1 ) { xa -> SetLabelSize( 0 ); xa -> SetTitleSize( 0 ); }
        xa -> SetNdivisions( 505 );
        xa -> SetTitleOffset( 1.15 );
        xa -> SetLabelOffset( 0.012 );
        ya -> SetNdivisions( 505 );
        ya -> SetMaxDigits( 3 );
        ya -> SetTitleOffset( 2.3 );
        ya -> SetLabelOffset( 0.006 );
        ya -> ChangeLabel( 1, -1, 0 );   // no "0" at the corner: it collides with the x label "0"
        h_norm -> Draw( "hist same" );
        h_sig -> Draw( "hist same" );
        g_band -> Draw( "2 same" );
        h_b -> Draw( "hist same ][" );
        h_gap -> Draw( "PE same" );
        for ( size_t v = 0; v < k_vars.size(); ++v ) if ( h_subv[ v ] ) h_subv[ v ] -> Draw( "hist same ][" );
        h_sub -> Draw( "PE same" );
        h_ex -> Draw( "PE same" );

        const double lm = pad -> GetLeftMargin();
        TLatex l;
        l.SetNDC();
        l.SetTextFont( 43 );
        if ( ip == 0 )
        {
            const double lx = lm + 0.035;
            l.SetTextSize( k_tag );
            l.DrawLatex( lx, fy( 0.90 - 1 * dyf ), "#it{#bf{sPHENIX}} Internal" );
            l.SetTextSize( k_txt );
            l.DrawLatex( lx, fy( 0.90 - 2 * dyf ), "Au+Au #sqrt{s_{NN}} = 200 GeV" );
            l.DrawLatex( lx, fy( 0.90 - 3 * dyf ), "anti-k_{t} R = 0.3" );
            l.DrawLatex( lx, fy( 0.90 - 4 * dyf ), Form( "p_{T,1} #geq %.1f GeV", ptb[ k_lead_lo ] ) );
            l.DrawLatex( lx, fy( 0.90 - 5 * dyf ), Form( "p_{T,2} #geq %.1f GeV", ptb[ k_sub_lo ] ) );
        }
        l.SetTextFont( 63 );   // bold, pixel size
        l.SetTextSize( k_pl );
        l.DrawLatex( lm + 0.035, fy( 0.90 ), Form( "%s %s", k_pan[ c ], k_cent_short[ c ] ) );

        // legend split over the last two panels: points and background in (b), variations and regions in (c)
        if ( ip >= npan - 2 )
        {
            const bool first = ( ip == npan - 2 );
            const int nent = first ? 4 : 5;
            auto * lg = new TLegend( lm + 0.03, fy( 0.88 - nent * dyf ), 0.97, fy( 0.88 ) );
            lg -> SetBorderSize( 0 );
            lg -> SetFillStyle( 0 );
            lg -> SetTextFont( 43 );
            lg -> SetTextSize( k_leg );
            lg -> SetMargin( 0.09 );
            if ( first )
            {
                lg -> AddEntry( h_ex, "Raw exclusive pairs", "PE" );
                lg -> AddEntry( h_b, "Background #pm 1#sigma", "L" );
                lg -> AddEntry( h_gap, "Inclusive pairs, |#Delta#eta| > 0.8", "PE" );
                lg -> AddEntry( h_sub, "Subtracted exclusive pairs", "PE" );
            }
            else
            {
                if ( h_subv[ 0 ] ) lg -> AddEntry( h_subv[ 0 ], "v_{2,2} #pm 1#sigma", "L" );
                if ( h_subv[ 2 ] ) lg -> AddEntry( h_subv[ 2 ], "v_{3,3} #pm 1#sigma", "L" );
                if ( h_subv[ 4 ] ) lg -> AddEntry( h_subv[ 4 ], "Level #pm 1#sigma", "L" );
                // fill-only handles: the dotted outlines of the regions are not repeated in the legend boxes
                auto * sig_box = static_cast< TH1 * >( h_sig -> Clone( Form( "h_sig_box_%d", c ) ) );
                auto * norm_box = static_cast< TH1 * >( h_norm -> Clone( Form( "h_norm_box_%d", c ) ) );
                for ( auto * hb : { sig_box, norm_box } ) { hb -> SetLineWidth( 0 ); hb -> SetLineColorAlpha( kWhite, 0.0 ); }
                lg -> AddEntry( sig_box, "Signal region", "F" );
                lg -> AddEntry( norm_box, "Flow normalization region", "F" );
            }
            lg -> Draw();
        }
        pad -> RedrawAxis();

        const int w0 = h_ex -> FindBin( nom.dcut ), wn = h_ex -> GetNbinsX();
        std::cout << "  class " << c << ": window pairs " << h_ex -> Integral( w0, wn ) << ", background " << h_b -> Integral( w0, wn ) << std::endl;
        for ( size_t v = 0; v < k_vars.size(); ++v )
        {
            if ( !h_subv[ v ] ) continue;
            double dmax = 0, dmax_err = 0;
            for ( int k = w0; k <= wn; ++k )
            {
                const double d = std::fabs( h_subv[ v ] -> GetBinContent( k ) - h_sub -> GetBinContent( k ) );
                if ( d > dmax )
                {
                    dmax = d;
                    dmax_err = h_sub -> GetBinError( k );
                }
            }
            std::cout << "    " << k_vars[ v ] << ": max |var - nom| in window " << dmax << " (stat error of that bin " << dmax_err << ")" << std::endl;
        }
        ++n_written;
    }
    if ( n_written == 0 )
    {
        std::cout << "paper_comb_dphi_aajes_v8 - nothing written" << std::endl;
        return 1;
    }
    const std::string out = outdir + Form( "/dphi_comb_vertical%s.pdf", suffix.c_str() );
    cv -> SaveAs( out.c_str() );
    std::cout << "Wrote " << out << std::endl;
    return 0;
}

#endif
