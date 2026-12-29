#ifndef _MBD_EFF_AA_PLOT_V1_C_
#define _MBD_EFF_AA_PLOT_V1_C_
// mbd_eff_aa_plot_v1.C (PPG-14, 2026-12-29): tables and figures of the Au+Au MBD-efficiency study from the merged fills of
// mbd_eff_aa_fill_v1.C (hadd of the 20 jobs; the sample weights are absolute, so adding is valid) and the b edges of mbd_eff_aa_bedges_v1.C.
// b classes: percentiles of the generated minimum-bias HIJING b (TVectorD b_edges: 0, 10, 30, 50, 90, 100 %), plus 90-100 %. The b axis of
//   the fill has 0.05 fm bins; a bin belongs to a class if its center is inside [lo, hi) (edge precision 0.025 fm).
// MBD classes: reco cent (int) with the class cut of the analysis, lo <= cent < hi; "fail" = is_minbias false, "cent < 0", "cent >= 90".
// Pass fraction eps = P / A with the weighted binomial error var = ( (1 - eps)^2 S2_P + eps^2 ( S2_A - S2_P ) ) / A^2.
// Shape ratio: s = unit-area shape over the 7 x_J bins. pass = all - fail with pass and fail independent, so
//   s_pass - s_all = f ( s_pass - s_fail ), f = F / A (weighted); the error of the ratio s_sel / s_all comes from var(s_pass) + var(s_fail),
//   var(s_k) = ( S2_k ( 1 - s_k )^2 + ( S2 - S2_k ) s_k^2 ) / W^2 (weighted multinomial), the error of f is neglected (it multiplies a
//   difference consistent with zero). Same for <x_J> (binned mean, bin centers; var = sum_k S2_k ( c_k - mu )^2 / W^2).
// MBD class vs b class (truth x_J of sel dijets per MBD class / of all dijets per b class): the samples overlap; errors are added as if
//   independent (an overestimate).
// Outputs in outdir: mbd_eff_aa_table_v1.txt and the PDFs listed at the end of the run.
// Run: root -l -b -q 'mbd_eff_aa_plot_v1.C+("fill_all.root","bedges_v1.root","outdir")'

#include <sPhenixStyle.C>

#include <TCanvas.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TVectorD.h>

#include <cmath>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

int mbd_eff_aa_plot_v1( const std::string & infile = "fill_all.root",
                        const std::string & bfile  = "bedges_v1.root",
                        const std::string & outdir = "plots/mbd_eff_aa_v1" )
{
    SetsPhenixStyle();
    gStyle -> SetPaintTextFormat( ".3f" );
    auto * f = TFile::Open( infile.c_str() );
    auto * fb = TFile::Open( bfile.c_str() );
    if ( !f || f -> IsZombie() || !fb || fb -> IsZombie() ) { std::cout << "ERROR: cannot open " << infile << " or " << bfile << std::endl; return 1; }
    auto * bed = (TVectorD *) fb -> Get( "b_edges" );
    if ( !bed || bed -> GetNrows() != 6 ) { std::cout << "ERROR: no b_edges" << std::endl; return 1; }
    gSystem -> Exec( Form( "mkdir -p %s", outdir.c_str() ) );

    const int k_ncl = 5;
    const double b_lo[ k_ncl ] = { 0.0, ( *bed )[ 1 ], ( *bed )[ 2 ], ( *bed )[ 3 ], ( *bed )[ 4 ] };
    const double b_hi[ k_ncl ] = { ( *bed )[ 1 ], ( *bed )[ 2 ], ( *bed )[ 3 ], ( *bed )[ 4 ], 20.0001 };
    const char * cl_name[ k_ncl ] = { "0-10", "10-30", "30-50", "50-90", "90-100" };
    const int c_lo[ 4 ] = { 0, 10, 30, 50 }, c_hi[ 4 ] = { 10, 30, 50, 90 };
    const int k_col[ 6 ] = { kBlack, kAzure + 2, kRed + 1, kGreen + 3, kViolet - 1, kOrange + 7 };
    const int k_mrk[ 5 ] = { 20, 21, 33, 34, 22 };

    auto get1 = [&]( const char * n ) { auto * h = (TH1D *) f -> Get( n ); if ( !h ) std::cout << "ERROR: missing " << n << std::endl; return h; };
    auto get2 = [&]( const char * n ) { auto * h = (TH2D *) f -> Get( n ); if ( !h ) std::cout << "ERROR: missing " << n << std::endl; return h; };
    TH1D * h_b[ 3 ] = { get1( "h_b_all" ), get1( "h_b_pass" ), get1( "h_b_sel" ) };
    TH2D * h_tl[ 3 ] = { get2( "h_tlead_b_all" ), get2( "h_tlead_b_pass" ), get2( "h_tlead_b_sel" ) };
    TH2D * h_xj[ 3 ] = { get2( "h_xj_b_all" ), get2( "h_xj_b_pass" ), get2( "h_xj_b_sel" ) };
    TH2D * h_cb_all = get2( "h_cent_b_all" ), * h_cb_dj = get2( "h_cent_b_dj" ), * h_xjc = get2( "h_xj_cent_sel" );
    auto * h_join = get1( "h_join" );
    for ( int s = 0; s < 3; ++s ) if ( !h_b[ s ] || !h_tl[ s ] || !h_xj[ s ] ) return 1;
    if ( !h_cb_all || !h_cb_dj || !h_xjc || !h_join ) return 1;

    auto bbin = [&]( int c, int & ilo, int & ihi )
    {
        const auto * ax = h_b[ 0 ] -> GetXaxis(); ilo = -1; ihi = -1;
        for ( int i = 1; i <= ax -> GetNbins(); ++i ) { const double x = ax -> GetBinCenter( i ); if ( x >= b_lo[ c ] && x < b_hi[ c ] ) { if ( ilo < 0 ) ilo = i; ihi = i; } }
    };
    auto eff_err = []( double P, double S2P, double A, double S2A ) { if ( !( A > 0 ) ) return 0.0; const double e = P / A; return std::sqrt( std::max( 0.0, ( 1 - e ) * ( 1 - e ) * S2P + e * e * ( S2A - S2P ) ) ) / A; };
    auto neff = []( double W, double S2 ) { return S2 > 0 ? W * W / S2 : 0.0; };
    // weighted sum and sum of w^2 of a 1D histogram range
    auto sums = []( TH1D * h, int a, int b, double & W, double & S2 ) { W = 0; S2 = 0; for ( int i = a; i <= b; ++i ) { W += h -> GetBinContent( i ); S2 += std::pow( h -> GetBinError( i ), 2 ); } };
    // x_J content of a b class: projection on the x_J axis
    auto xjproj = [&]( TH2D * h, int c, const char * nm ) { int a, b; bbin( c, a, b ); auto * p = h -> ProjectionY( nm, a, b, "e" ); p -> SetDirectory( nullptr ); return p; };
    const int nxj = h_xj[ 0 ] -> GetNbinsY();

    // unit-area shape and its multinomial error
    struct Shape { std::vector< double > s, v; double W, S2, mu, vmu; };
    auto shape = [&]( TH1D * h )
    {
        Shape o; o.W = 0; o.S2 = 0;
        for ( int k = 1; k <= nxj; ++k ) { o.W += h -> GetBinContent( k ); o.S2 += std::pow( h -> GetBinError( k ), 2 ); }
        o.mu = 0; o.vmu = 0;
        for ( int k = 1; k <= nxj; ++k )
        {
            const double sk = o.W > 0 ? h -> GetBinContent( k ) / o.W : 0, s2k = std::pow( h -> GetBinError( k ), 2 );
            o.s.push_back( sk ); o.v.push_back( o.W > 0 ? ( s2k * ( 1 - sk ) * ( 1 - sk ) + ( o.S2 - s2k ) * sk * sk ) / ( o.W * o.W ) : 0 );
            o.mu += sk * h -> GetXaxis() -> GetBinCenter( k );
        }
        for ( int k = 1; k <= nxj; ++k ) o.vmu += std::pow( h -> GetBinError( k ), 2 ) * std::pow( h -> GetXaxis() -> GetBinCenter( k ) - o.mu, 2 );
        if ( o.W > 0 ) o.vmu /= o.W * o.W;
        return o;
    };
    auto subtract = []( TH1D * a, TH1D * b, const char * nm )
    {
        auto * d = (TH1D *) a -> Clone( nm ); d -> SetDirectory( nullptr );
        for ( int k = 1; k <= a -> GetNbinsX(); ++k ) { d -> SetBinContent( k, a -> GetBinContent( k ) - b -> GetBinContent( k ) ); d -> SetBinError( k, std::sqrt( std::max( 0.0, std::pow( a -> GetBinError( k ), 2 ) - std::pow( b -> GetBinError( k ), 2 ) ) ) ); }
        return d;
    };
    auto label = []( double x, double y, const std::vector< std::string > & lines, double sz = 0.04 )
    {
        TLatex t; t.SetNDC(); t.SetTextFont( 42 ); t.SetTextSize( sz + 0.005 ); t.DrawLatex( x, y, "#it{#bf{sPHENIX}} Simulation" );
        t.SetTextSize( sz ); for ( size_t i = 0; i < lines.size(); ++i ) t.DrawLatex( x, y - 0.05 * ( i + 1 ) * sz / 0.04, lines[ i ].c_str() );
    };
    const std::string k_sys = "PYTHIA 8 dijet embedded in HIJING Au+Au";

    std::ofstream tab( outdir + "/mbd_eff_aa_table_v1.txt" );
    tab << "# mbd_eff_aa_plot_v1.C: " << infile << "\n# join: entries " << h_join -> GetBinContent( 1 ) << ", segment/event mismatch " << h_join -> GetBinContent( 2 )
        << ", b < 0 " << h_join -> GetBinContent( 3 ) << ", |vtx_z_truth - truth_zvtx| > 0.5 cm " << h_join -> GetBinContent( 4 ) << ", |truth z| < 60 " << h_join -> GetBinContent( 5 )
        << ", in sample window " << h_join -> GetBinContent( 6 ) << "\n";
    tab << "# b edges (generated minimum-bias HIJING percentiles 0 10 30 50 90 100 %): ";
    for ( int i = 0; i < 6; ++i ) tab << Form( "%.3f ", ( *bed )[ i ] );
    tab << "fm\n";

    // ---------------- 1. pass fraction per b class (all events in the window, truth dijets) ----------------
    tab << "\n# 1. is_minbias pass fraction (pass) and pass && |zvrtx| < 60 (sel), |truth z| < 60, per b class; N_eff = (sum w)^2 / sum w^2\n";
    tab << "# class   events: pass +- err   sel +- err   N_eff(all)   | truth dijets: pass +- err   sel +- err   N_eff(all)   fail fraction f\n";
    std::vector< TH1D * > dj_all( k_ncl ), dj_pass( k_ncl ), dj_sel( k_ncl );
    for ( int c = 0; c < k_ncl; ++c )
    {
        int a, b; bbin( c, a, b );
        double WA, SA, WP, SP, WS, SS; sums( h_b[ 0 ], a, b, WA, SA ); sums( h_b[ 1 ], a, b, WP, SP ); sums( h_b[ 2 ], a, b, WS, SS );
        dj_all[ c ] = xjproj( h_xj[ 0 ], c, Form( "dj_all_%d", c ) ); dj_pass[ c ] = xjproj( h_xj[ 1 ], c, Form( "dj_pass_%d", c ) ); dj_sel[ c ] = xjproj( h_xj[ 2 ], c, Form( "dj_sel_%d", c ) );
        double DA = 0, DSA = 0, DP = 0, DSP = 0, DS = 0, DSS = 0;
        sums( dj_all[ c ], 1, nxj, DA, DSA ); sums( dj_pass[ c ], 1, nxj, DP, DSP ); sums( dj_sel[ c ], 1, nxj, DS, DSS );
        tab << Form( "%-7s  %.5f +- %.5f  %.5f +- %.5f  %9.0f   |  %.5f +- %.5f  %.5f +- %.5f  %8.0f   %.4f\n", cl_name[ c ], WP / WA, eff_err( WP, SP, WA, SA ), WS / WA, eff_err( WS, SS, WA, SA ),
                     neff( WA, SA ), DP / DA, eff_err( DP, DSP, DA, DSA ), DS / DA, eff_err( DS, DSS, DA, DSA ), neff( DA, DSA ), 1 - DS / DA );
    }

    // ---------------- 2. truth x_J: sel / all per b class ----------------
    tab << "\n# 2. truth x_J unit-area shape over the 7 bins, sel / all per b class: ratio - 1 [%] +- stat per bin; <x_J> (binned) all, sel, Delta = sel - all\n";
    std::vector< std::vector< double > > rat( k_ncl ), rerr( k_ncl );
    std::vector< double > dmu( k_ncl ), dmue( k_ncl ), mu_all( k_ncl );
    for ( int c = 0; c < k_ncl; ++c )
    {
        auto * fail = subtract( dj_all[ c ], dj_sel[ c ], Form( "dj_fail_%d", c ) );
        const Shape A = shape( dj_all[ c ] ), S = shape( dj_sel[ c ] ), F = shape( fail );
        const double fr = A.W > 0 ? F.W / A.W : 0;
        tab << Form( "%-7s N_eff all %.0f sel %.0f fail %.1f, f = %.4f:", cl_name[ c ], neff( A.W, A.S2 ), neff( S.W, S.S2 ), neff( F.W, F.S2 ), fr );
        double chi2 = 0;
        for ( int k = 0; k < nxj; ++k )
        {
            const double r = A.s[ k ] > 0 ? S.s[ k ] / A.s[ k ] : 1, e = A.s[ k ] > 0 ? fr * std::sqrt( S.v[ k ] + F.v[ k ] ) / A.s[ k ] : 0;
            rat[ c ].push_back( r ); rerr[ c ].push_back( e );
            if ( e > 0 ) chi2 += std::pow( ( r - 1 ) / e, 2 );
            tab << Form( "  %+.2f +- %.2f", 100 * ( r - 1 ), 100 * e );
        }
        dmu[ c ] = S.mu - A.mu; dmue[ c ] = fr * std::sqrt( S.vmu + F.vmu ); mu_all[ c ] = A.mu;
        tab << Form( "   chi2 vs 1 = %.1f / %d;  <x_J> all %.4f sel %.4f Delta %+.5f +- %.5f\n", chi2, nxj, A.mu, S.mu, dmu[ c ], dmue[ c ] );
    }

    // ---------------- 3. migration b class x MBD class ----------------
    const int k_nm = 7;
    const char * m_name[ k_nm ] = { "fail", "cent<0", "0-10", "10-30", "30-50", "50-90", ">=90" };
    auto mbin = [&]( int m, int & a, int & b )
    {
        // cent axis: 103 bins of 1 from -2; bin 1 = fail (-1.5), bin 2 = cent < 0 (-0.5), cent c at bin c + 3
        if ( m == 0 ) { a = 1; b = 1; } else if ( m == 1 ) { a = 2; b = 2; } else if ( m == 6 ) { a = 93; b = 103; }
        else { a = c_lo[ m - 2 ] + 3; b = c_hi[ m - 2 ] + 2; }
    };
    TH2D * h_mig[ 2 ];
    for ( int t = 0; t < 2; ++t )
    {
        TH2D * src = t == 0 ? h_cb_all : h_cb_dj;
        h_mig[ t ] = new TH2D( Form( "h_mig_%d", t ), ";MBD class [%];b class [%]", k_nm, 0, k_nm, k_ncl, 0, k_ncl );
        h_mig[ t ] -> SetDirectory( nullptr );
        tab << "\n# 3" << ( t == 0 ? "a. all events in the window" : "b. truth dijets" ) << ": fraction of each b class (row) in each MBD class (sel not required)\n# b class ";
        for ( int m = 0; m < k_nm; ++m ) tab << Form( "%9s", m_name[ m ] );
        tab << "\n";
        for ( int c = 0; c < k_ncl; ++c )
        {
            int a, b; bbin( c, a, b );
            const double tot = src -> Integral( a, b, 1, src -> GetNbinsY() );
            tab << Form( "%-8s", cl_name[ c ] );
            for ( int m = 0; m < k_nm; ++m ) { int ma, mb; mbin( m, ma, mb ); const double v = tot > 0 ? src -> Integral( a, b, ma, mb ) / tot : 0; h_mig[ t ] -> SetBinContent( m + 1, c + 1, v ); tab << Form( "%9.4f", v ); }
            tab << "\n";
        }
        for ( int m = 0; m < k_nm; ++m ) h_mig[ t ] -> GetXaxis() -> SetBinLabel( m + 1, m_name[ m ] );
        for ( int c = 0; c < k_ncl; ++c ) h_mig[ t ] -> GetYaxis() -> SetBinLabel( c + 1, cl_name[ c ] );
    }
    // column view: composition of each MBD class in b classes (dijets)
    tab << "\n# 3c. truth dijets: composition of each MBD class (column) in b classes\n# b class ";
    for ( int m = 0; m < k_nm; ++m ) tab << Form( "%9s", m_name[ m ] );
    tab << "\n";
    for ( int c = 0; c < k_ncl; ++c )
    {
        int a, b; bbin( c, a, b ); tab << Form( "%-8s", cl_name[ c ] );
        for ( int m = 0; m < k_nm; ++m ) { int ma, mb; mbin( m, ma, mb ); const double col = h_cb_dj -> Integral( 1, h_cb_dj -> GetNbinsX(), ma, mb ); tab << Form( "%9.4f", col > 0 ? h_cb_dj -> Integral( a, b, ma, mb ) / col : 0 ); }
        tab << "\n";
    }

    // ---------------- 4. truth x_J per MBD class (sel) vs per b class (all) ----------------
    tab << "\n# 4. truth x_J shape per MBD class (sel, the response's truth) / per b class (all events, no MBD): ratio - 1 [%] +- stat (errors added as independent)\n";
    std::vector< std::vector< double > > mrat( 4 ), merr( 4 );
    std::vector< double > mdmu( 4 ), mdmue( 4 );
    for ( int c = 0; c < 4; ++c )
    {
        int ma, mb; mbin( c + 2, ma, mb );
        auto * hm = h_xjc -> ProjectionY( Form( "xj_mbd_%d", c ), ma, mb, "e" ); hm -> SetDirectory( nullptr );
        const Shape M = shape( hm ), B = shape( dj_all[ c ] );
        tab << Form( "%-7s N_eff MBD-class %.0f b-class %.0f:", cl_name[ c ], neff( M.W, M.S2 ), neff( B.W, B.S2 ) );
        double chi2 = 0;
        for ( int k = 0; k < nxj; ++k )
        {
            const double r = B.s[ k ] > 0 ? M.s[ k ] / B.s[ k ] : 1, e = B.s[ k ] > 0 ? r * std::sqrt( M.v[ k ] / std::pow( M.s[ k ], 2 ) + B.v[ k ] / std::pow( B.s[ k ], 2 ) ) : 0;
            mrat[ c ].push_back( r ); merr[ c ].push_back( e ); if ( e > 0 ) chi2 += std::pow( ( r - 1 ) / e, 2 );
            tab << Form( "  %+.2f +- %.2f", 100 * ( r - 1 ), 100 * e );
        }
        mdmu[ c ] = M.mu - B.mu; mdmue[ c ] = std::sqrt( M.vmu + B.vmu );
        tab << Form( "   chi2 vs 1 = %.1f / %d;  <x_J> MBD %.4f b %.4f Delta %+.5f +- %.5f\n", chi2, nxj, M.mu, B.mu, mdmu[ c ], mdmue[ c ] );
    }

    // ---------------- 5. pass fraction vs truth leading pT per b class ----------------
    tab << "\n# 5. is_minbias pass fraction vs highest truth jet pT (5 GeV bins, 10-60 GeV), per b class\n# b class";
    const int k_ntl = 10; const double tl_lo = 10, tl_w = 5;
    for ( int i = 0; i < k_ntl; ++i ) tab << Form( "  %2.0f-%2.0f", tl_lo + i * tl_w, tl_lo + ( i + 1 ) * tl_w );
    tab << "\n";
    std::vector< TGraphErrors * > g_tl( k_ncl );
    for ( int c = 0; c < k_ncl; ++c )
    {
        int a, b; bbin( c, a, b );
        auto * pa = h_tl[ 0 ] -> ProjectionY( Form( "tla_%d", c ), a, b, "e" ), * pp = h_tl[ 1 ] -> ProjectionY( Form( "tlp_%d", c ), a, b, "e" );
        g_tl[ c ] = new TGraphErrors(); tab << Form( "%-8s", cl_name[ c ] );
        for ( int i = 0; i < k_ntl; ++i )
        {
            const int ya = pa -> FindBin( tl_lo + i * tl_w + 1e-3 ), yb = pa -> FindBin( tl_lo + ( i + 1 ) * tl_w - 1e-3 );
            double WA, SA, WP, SP; sums( pa, ya, yb, WA, SA ); sums( pp, ya, yb, WP, SP );
            const double e = WA > 0 ? WP / WA : 0, ee = eff_err( WP, SP, WA, SA );
            g_tl[ c ] -> SetPoint( i, tl_lo + ( i + 0.5 ) * tl_w + ( c - 2 ) * 0.4, e ); g_tl[ c ] -> SetPointError( i, 0, ee );
            tab << Form( "  %.4f(%.0f)", e, 1e4 * ee );
        }
        tab << "\n";
    }
    tab << "# (error in units of 1e-4 in parentheses)\n";
    tab.close();

    // ================= figures =================
    std::vector< std::string > written;
    auto save = [&]( TCanvas * cv, const std::string & nm ) { const std::string p = outdir + "/" + nm; cv -> SaveAs( p.c_str() ); written.push_back( p ); };
    auto vlines = [&]( double y0, double y1 ) { TLine l; l.SetLineStyle( 2 ); l.SetLineColor( kGray + 2 ); for ( int i = 1; i <= 4; ++i ) l.DrawLine( ( *bed )[ i ], y0, ( *bed )[ i ], y1 ); };

    // F1: pass fraction vs b (events in the window and truth dijets)
    {
        auto * cv = new TCanvas( "c_pass_vs_b", "", 500, 500 );
        const int rb = 10; // 0.5 fm
        auto mk = [&]( TH1D * num, TH1D * den, const char * nm )
        {
            auto * n = (TH1D *) num -> Clone( Form( "%s_n", nm ) ); auto * d = (TH1D *) den -> Clone( Form( "%s_d", nm ) ); n -> Rebin( rb ); d -> Rebin( rb );
            auto * g = new TGraphErrors();
            for ( int i = 1; i <= d -> GetNbinsX(); ++i ) { if ( !( d -> GetBinContent( i ) > 0 ) ) continue; const int p = g -> GetN();
                g -> SetPoint( p, d -> GetBinCenter( i ), n -> GetBinContent( i ) / d -> GetBinContent( i ) ); g -> SetPointError( p, 0, eff_err( n -> GetBinContent( i ), std::pow( n -> GetBinError( i ), 2 ), d -> GetBinContent( i ), std::pow( d -> GetBinError( i ), 2 ) ) ); }
            return g;
        };
        auto * djA = h_xj[ 0 ] -> ProjectionX( "djA", 1, nxj, "e" ), * djS = h_xj[ 2 ] -> ProjectionX( "djS", 1, nxj, "e" );
        auto * g1 = mk( h_b[ 1 ], h_b[ 0 ], "gp" ), * g2 = mk( h_b[ 2 ], h_b[ 0 ], "gs" ), * g3 = mk( djS, djA, "gd" );
        auto * fr = cv -> DrawFrame( 0, 0.0, 20, 1.12 ); fr -> SetTitle( ";b [fm];pass fraction" );
        vlines( 0.0, 1.0 );
        TLine u; u.SetLineStyle( 2 ); u.SetLineColor( kGray + 2 ); u.DrawLine( 0, 1, 20, 1 );
        g1 -> SetMarkerStyle( 24 ); g1 -> SetMarkerColor( kAzure + 2 ); g1 -> SetLineColor( kAzure + 2 ); g1 -> Draw( "P same" );
        g2 -> SetMarkerStyle( 20 ); g2 -> SetMarkerColor( kBlack ); g2 -> Draw( "P same" );
        g3 -> SetMarkerStyle( 21 ); g3 -> SetMarkerColor( kRed + 1 ); g3 -> SetLineColor( kRed + 1 ); g3 -> SetMarkerSize( 0.8 ); g3 -> Draw( "P same" );
        label( 0.19, 0.66, { k_sys, "|z_{truth}| < 60 cm, sample windows" }, 0.035 );
        auto * lg = new TLegend( 0.19, 0.30, 0.62, 0.48 ); lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextSize( 0.033 );
        lg -> AddEntry( g1, "events: is_minbias", "p" ); lg -> AddEntry( g2, "events: is_minbias, |z_{MBD}| < 60 cm", "p" ); lg -> AddEntry( g3, "truth dijets: is_minbias, |z_{MBD}| < 60 cm", "p" ); lg -> Draw();
        TLatex t; t.SetTextSize( 0.028 ); t.SetTextColor( kGray + 2 ); t.SetTextAlign( 21 );
        double prev = 0; for ( int i = 1; i <= 5; ++i ) { const double x = i < 5 ? ( *bed )[ i ] : 20; t.DrawLatex( 0.5 * ( prev + x ), 1.02, Form( "%s %%", cl_name[ i - 1 ] ) ); prev = x; }
        cv -> RedrawAxis(); save( cv, "pass_fraction_vs_b.pdf" );
    }
    // F2: pass fraction per b class vs truth leading pT
    {
        auto * cv = new TCanvas( "c_pass_vs_tlead", "", 500, 500 );
        auto * fr = cv -> DrawFrame( 10, 0.30, 60, 1.25 ); fr -> SetTitle( ";highest truth jet p_{T} [GeV];is_minbias pass fraction" ); fr -> GetYaxis() -> SetNdivisions( 505 );
        TLine u; u.SetLineStyle( 2 ); u.SetLineColor( kGray + 2 ); u.DrawLine( 10, 1, 60, 1 );
        auto * lg = new TLegend( 0.55, 0.42, 0.93, 0.66 ); lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextSize( 0.030 ); lg -> SetHeader( "b class" );
        for ( int c = 0; c < k_ncl; ++c ) { g_tl[ c ] -> SetMarkerStyle( k_mrk[ c ] ); g_tl[ c ] -> SetMarkerColor( k_col[ c ] ); g_tl[ c ] -> SetLineColor( k_col[ c ] ); g_tl[ c ] -> Draw( "P same" ); lg -> AddEntry( g_tl[ c ], Form( "%s %%", cl_name[ c ] ), "p" ); }
        lg -> Draw(); label( 0.19, 0.88, { k_sys, "|z_{truth}| < 60 cm" }, 0.035 ); cv -> RedrawAxis(); save( cv, "pass_fraction_vs_tlead.pdf" );
    }
    // F3: truth x_J sel / all per b class (2 x 2 + 90-100 on a separate page-free canvas); shapes on top, ratio below
    for ( int c = 0; c < k_ncl; ++c )
    {
        auto * cv = new TCanvas( Form( "c_xj_ratio_%d", c ), "", 500, 700 );
        auto * p1 = new TPad( "p1", "", 0, 0.30, 1, 1 ); p1 -> SetBottomMargin( 0.02 ); p1 -> Draw();
        auto * p2 = new TPad( "p2", "", 0, 0, 1, 0.30 ); p2 -> SetTopMargin( 0.02 ); p2 -> SetBottomMargin( 0.35 ); p2 -> Draw();
        p1 -> cd();
        auto norm = [&]( TH1D * h, const char * nm ) { auto * o = (TH1D *) h -> Clone( nm ); o -> SetDirectory( nullptr ); const double W = o -> Integral( 1, nxj ); for ( int k = 1; k <= nxj; ++k ) { const double bw = o -> GetBinWidth( k ); o -> SetBinContent( k, o -> GetBinContent( k ) / W / bw ); o -> SetBinError( k, o -> GetBinError( k ) / W / bw ); } return o; };
        auto * na = norm( dj_all[ c ], Form( "na_%d", c ) ), * ns = norm( dj_sel[ c ], Form( "ns_%d", c ) );
        const double ymax = 1.6 * std::max( na -> GetMaximum(), ns -> GetMaximum() );
        auto * fr = p1 -> DrawFrame( 0.28, 0, 1.0, ymax ); fr -> SetTitle( ";;1/N dN/dx_{J}" ); fr -> GetXaxis() -> SetLabelSize( 0 );
        na -> SetLineColor( kAzure + 2 ); na -> SetFillColorAlpha( kAzure + 2, 0.35 ); na -> Draw( "hist same" );
        ns -> SetMarkerStyle( 20 ); ns -> SetMarkerColor( kBlack ); ns -> SetLineColor( kBlack ); ns -> Draw( "PE same" );
        label( 0.19, 0.87, { k_sys, Form( "b class %s %% (HIJING b)", cl_name[ c ] ), "truth p_{T,1} 30-43.2 GeV, p_{T,2} > 10.1 GeV" }, 0.036 );
        auto * lg = new TLegend( 0.19, 0.50, 0.62, 0.63 ); lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextSize( 0.036 );
        lg -> AddEntry( na, "all events", "f" ); lg -> AddEntry( ns, "is_minbias, |z_{MBD}| < 60 cm", "p" ); lg -> Draw();
        p1 -> RedrawAxis();
        p2 -> cd();
        auto * fr2 = p2 -> DrawFrame( 0.28, 0.85, 1.0, 1.2 ); fr2 -> SetTitle( ";truth x_{J};sel / all" );
        fr2 -> GetXaxis() -> SetLabelSize( 0.09 ); fr2 -> GetXaxis() -> SetTitleSize( 0.11 ); fr2 -> GetYaxis() -> SetLabelSize( 0.09 ); fr2 -> GetYaxis() -> SetTitleSize( 0.11 );
        fr2 -> GetYaxis() -> SetTitleOffset( 0.6 ); fr2 -> GetXaxis() -> SetTitleOffset( 1.2 ); fr2 -> GetYaxis() -> SetNdivisions( 505 );
        TLine u; u.SetLineStyle( 2 ); u.SetLineColor( kGray + 2 ); u.DrawLine( 0.28, 1, 1.0, 1 );
        auto * g = new TGraphErrors();
        for ( int k = 0; k < nxj; ++k ) { g -> SetPoint( k, na -> GetBinCenter( k + 1 ), rat[ c ][ k ] ); g -> SetPointError( k, 0, rerr[ c ][ k ] ); }
        g -> SetMarkerStyle( 20 ); g -> Draw( "P same" );
        TLatex t; t.SetNDC(); t.SetTextSize( 0.085 ); t.DrawLatex( 0.40, 0.82, Form( "#Delta#LTx_{J}#GT = %+.4f #pm %.4f", dmu[ c ], dmue[ c ] ) );
        p2 -> RedrawAxis();
        save( cv, Form( "xj_sel_over_all_b%s.pdf", c == 4 ? "90-100" : cl_name[ c ] ) );
    }
    // F4: Delta<x_J> summary (sel - all per b class; MBD class - b class)
    {
        auto * cv = new TCanvas( "c_dmean", "", 500, 500 ); cv -> SetLeftMargin( 0.20 );
        auto * fr = cv -> DrawFrame( 0, -0.006, 5, 0.006 ); fr -> SetTitle( ";centrality class [%];#Delta#LTx_{J}#GT (truth)" ); fr -> GetYaxis() -> SetNdivisions( 505 );
        fr -> GetYaxis() -> SetTitleOffset( 1.8 );
        for ( int c = 0; c < k_ncl; ++c ) fr -> GetXaxis() -> SetBinLabel( fr -> GetXaxis() -> FindBin( c + 0.5 ), cl_name[ c ] );
        fr -> GetXaxis() -> LabelsOption( "h" ); fr -> GetXaxis() -> SetLabelSize( 0.045 );
        TLine u; u.SetLineStyle( 2 ); u.SetLineColor( kGray + 2 ); u.DrawLine( 0, 0, 5, 0 );
        auto * g1 = new TGraphErrors(), * g2 = new TGraphErrors();
        for ( int c = 0; c < k_ncl; ++c ) { g1 -> SetPoint( c, c + 0.4, dmu[ c ] ); g1 -> SetPointError( c, 0, dmue[ c ] ); }
        for ( int c = 0; c < 4; ++c ) { g2 -> SetPoint( c, c + 0.6, mdmu[ c ] ); g2 -> SetPointError( c, 0, mdmue[ c ] ); }
        g1 -> SetMarkerStyle( 20 ); g1 -> Draw( "P same" );
        g2 -> SetMarkerStyle( 25 ); g2 -> SetMarkerColor( kRed + 1 ); g2 -> SetLineColor( kRed + 1 ); g2 -> Draw( "P same" );
        label( 0.23, 0.88, { k_sys, "truth p_{T,1} 30-43.2 GeV, p_{T,2} > 10.1 GeV" }, 0.035 );
        auto * lg = new TLegend( 0.23, 0.17, 0.90, 0.30 ); lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextSize( 0.031 );
        lg -> AddEntry( g1, "b class: (is_minbias, |z_{MBD}| < 60) - all", "p" ); lg -> AddEntry( g2, "MBD class (sel) - b class (all)", "p" ); lg -> Draw();
        cv -> RedrawAxis(); save( cv, "delta_mean_xj_per_class.pdf" );
    }
    // F5: migration matrices
    for ( int t = 0; t < 2; ++t )
    {
        auto * cv = new TCanvas( Form( "c_mig_%d", t ), "", 600, 500 ); cv -> SetRightMargin( 0.17 ); cv -> SetLeftMargin( 0.16 );
        h_mig[ t ] -> SetMarkerSize( 2.0 ); h_mig[ t ] -> GetZaxis() -> SetTitle( "fraction of the b class" ); h_mig[ t ] -> GetZaxis() -> SetRangeUser( 0, 1 );
        h_mig[ t ] -> GetXaxis() -> SetLabelSize( 0.045 ); h_mig[ t ] -> GetYaxis() -> SetLabelSize( 0.045 );
        h_mig[ t ] -> SetMaximum( 1.25 ); h_mig[ t ] -> Draw( "COLZ TEXT" ); h_mig[ t ] -> GetZaxis() -> SetRangeUser( 0, 1 );
        TLatex l; l.SetNDC(); l.SetTextSize( 0.035 ); l.DrawLatex( 0.16, 0.965, "#it{#bf{sPHENIX}} Simulation" );
        l.SetTextSize( 0.03 ); l.DrawLatex( 0.47, 0.965, t == 0 ? "embedded events, |z_{truth}| < 60 cm" : "truth dijets, |z_{truth}| < 60 cm" );
        save( cv, t == 0 ? "migration_bclass_mbdclass_events.pdf" : "migration_bclass_mbdclass_dijets.pdf" );
    }
    // F6: truth x_J per MBD class / per b class
    {
        auto * cv = new TCanvas( "c_mbd_vs_b", "", 500, 500 );
        auto * fr = cv -> DrawFrame( 0.28, 0.8, 1.0, 1.3 ); fr -> SetTitle( ";truth x_{J};shape: MBD class (sel) / b class (all)" ); fr -> GetYaxis() -> SetNdivisions( 505 );
        TLine u; u.SetLineStyle( 2 ); u.SetLineColor( kGray + 2 ); u.DrawLine( 0.28, 1, 1.0, 1 );
        auto * lg = new TLegend( 0.60, 0.18, 0.93, 0.40 ); lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextSize( 0.033 );
        for ( int c = 0; c < 4; ++c )
        {
            auto * g = new TGraphErrors();
            for ( int k = 0; k < nxj; ++k ) { g -> SetPoint( k, dj_all[ 0 ] -> GetBinCenter( k + 1 ) + ( c - 1.5 ) * 0.008, mrat[ c ][ k ] ); g -> SetPointError( k, 0, merr[ c ][ k ] ); }
            g -> SetMarkerStyle( k_mrk[ c ] ); g -> SetMarkerColor( k_col[ c ] ); g -> SetLineColor( k_col[ c ] ); g -> Draw( "P same" ); lg -> AddEntry( g, Form( "%s %%", cl_name[ c ] ), "p" );
        }
        lg -> Draw(); label( 0.19, 0.88, { k_sys, "truth p_{T,1} 30-43.2 GeV, p_{T,2} > 10.1 GeV" }, 0.035 ); cv -> RedrawAxis(); save( cv, "xj_mbdclass_over_bclass.pdf" );
    }
    for ( const auto & w : written ) std::cout << "Wrote " << w << std::endl;
    std::cout << "Wrote " << outdir << "/mbd_eff_aa_table_v1.txt" << std::endl;
    return 0;
}

#endif
