#ifndef _SYS_SIGNED_COV_V2_C_
#define _SYS_SIGNED_COV_V2_C_
// sys_signed_cov_v2.C (2026-12-28): sys_signed_cov_v1.C plus the totals of the Au+Au / p+p ratio per bin and of Delta<x_J> with the JES and
// JER correlated and uncorrelated, written as h_ratio_tot_{corr,uncorr}_cent<c> [%] and h_dmean_sys_{corr,uncorr} (bin c + 1), for
// paper_f123_drafts_v3.C. Delta<x_J>: the unsigned parts on <x_J> are read from <meanfile> (results/final/sys/mean_xj.txt). Header of v1: signed shift of every x_J bin for each systematic source of the result "final_v2" (recipe v11),
// the statistical covariance of the toys, and the uncertainty of the Au+Au / p+p ratio and of Delta<x_J> = <x_J>(AuAu) - <x_J>(pp)
// with the JES and JER variations of the two systems taken as correlated (J. Nagle, 12-23, item 7). Tables only; the published
// result is not changed.
// Signed shift = variation / nominal - 1 per bin of the corrected unit-area distribution [%], and variation - nominal on <x_J>.
// Each variation with a finer unfolding carries its own binning correction (as the recipe); B11 (residual Au+Au JES set to one below
// 25 GeV), the iteration points, the closure and INCLUSIVE use the nominal correction of the class.
// Pairing of the JES / JER variations of the two systems for the correlated treatment (argument <jespair>):
//   "opposite" (default): Au+Au posJES (simulated reco pT up) with p+p jesdown (data pT down), negJES with jesup; the p+p JES
//                         variation shifts the data pT, the Au+Au one the simulated reco pT, so the same physical change is opposite in name
//   "same": posJES with jesup, negJES with jesdown.
//   JER: posJER with jerup, negJER with jerdown (both are the upper / lower smearing of the simulation).
// Inputs : <projdir>   .../proj_correction_v3 ({x2,x3,direct}/vars/..._cent<c>_<name>.root with h_xj_nom; pp/ the same for p+p)
//          <v11file>   proj_correction_v11.root (h_corr_<name>_cent<c>, h_corr_<name>_pp, h_rel_<part>_after_<system>)
//          <statdir>   toy files proj_correction_stat_{c<c>,pp}.root (h_cov_after, h_xj_after)
//          <iterdir>, <ppiterdir>  iteration scans (np2/perbin/c<c>.root: h_xj_np<i>_nf<j>)
//          <closdir>   closure_reweighted (c<c>.root: h_cxj_perbindata_perbin_it2, h_ctrue_perbindata)
//          <b11dir>, <nomdir>  unfolding_hists of the B11 "unity" run and of the nominal (h_flat_unfold_pt1pt2_1)
//          <toydir>    var_shift_stat_v1 (INCLUSIVE and nominal: h_xj_proj_nominal)
// Outputs: <outdir>/sys_signed.txt, stat_cov.txt, sys_signed_cov_v2.root (h_signed_<name>_<system> [%], h_cov_<system>, h_corrmat_<system>)
#include "histo_opps.h"

#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TSystem.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

int sys_signed_cov_v2( const std::string & projdir, const std::string & v11file, const std::string & statdir, const std::string & iterdir,
                       const std::string & ppiterdir, const std::string & closdir, const std::string & b11dir, const std::string & nomdir,
                       const std::string & toydir, const std::string & outdir = "plots/sys_signed_cov_v2", const std::string & jespair = "opposite",
                       const std::string & meanfile = "" )
{
    const int k_nx = 7, k_first = 9, k_ns = 5;
    const double xe[ k_nx + 1 ] = { 0.28, 0.336, 0.403, 0.483, 0.579, 0.695, 0.834, 1.0 };
    const char * st[ k_ns ] = { "Au+Au 0-10 %", "Au+Au 10-30 %", "Au+Au 30-50 %", "Au+Au 50-90 %", "p+p" };
    const char * tg[ k_ns ] = { "cent0", "cent1", "cent2", "cent3", "pp" };
    const std::vector< std::string > aa = { "posJES", "negJES", "posJER", "negJER", "COMBLVLUp", "COMBLVLDown", "COMBFIT2Up", "COMBFIT2Dn", "COMBFIT3Up",
                                            "COMBFIT3Dn", "COMBSB20", "COMBSB22", "COMBPT2Up", "COMBPT2Dn", "PRIMER2_nominal" };
    const std::vector< std::string > pp = { "jesup", "jesdown", "jerup", "jerdown" };
    gSystem -> Exec( ( "mkdir -p " + outdir ).c_str() );
    auto * f_v = TFile::Open( v11file.c_str() );
    if ( !f_v || f_v -> IsZombie() )
    {
        std::cout << "sys_signed_cov_v2 - cannot open " << v11file << std::endl;
        return 1;
    }
    auto * f_out = TFile::Open( ( outdir + "/sys_signed_cov_v2.root" ).c_str(), "RECREATE" );
    std::ofstream txt( outdir + "/sys_signed.txt" ), cov( outdir + "/stat_cov.txt" );
    txt << "# sys_signed_cov_v2: signed shifts per x_J bin [% of the bin, corrected unit-area distribution] and on <x_J> (absolute), recipe v11\n";
    txt << "# x_J bins: 0.280-0.336 0.336-0.403 0.403-0.483 0.483-0.579 0.579-0.695 0.695-0.834 0.834-1.000; JES pairing: " << jespair << "\n";
    cov << "# sys_signed_cov_v2: statistical covariance of the corrected unit-area x_J distribution from the toys (" << statdir << ")\n";

    using Vec = std::vector< double >;
    auto norm = [ & ]( Vec v )
    {
        double a = 0;
        for ( int b = 0; b < k_nx; ++b ) a += v[ b ] * ( xe[ b + 1 ] - xe[ b ] );
        for ( auto & x : v ) x /= a;
        return v;
    };
    auto mean = [ & ]( const Vec & v )
    {
        double s = 0, sx = 0;
        for ( int b = 0; b < k_nx; ++b )
        {
            const double w = v[ b ] * ( xe[ b + 1 ] - xe[ b ] );
            s += w;
            sx += w * 0.5 * ( xe[ b ] + xe[ b + 1 ] );
        }
        return sx / s;
    };
    // density of the 7 measurement bins of a 15-bin x_J histogram, times a correction histogram; counts = true for histograms that
    // hold the content per bin (projections), false for those already divided by the bin width (iteration scan, closure)
    auto dens15 = [ & ]( TH1 * h, TH1 * hc, Vec & out, const bool counts = true ) -> bool
    {
        if ( !h || h -> GetNbinsX() < k_first + k_nx - 1 || std::fabs( h -> GetBinLowEdge( k_first ) - xe[ 0 ] ) > 2e-3 ) return false;
        out.assign( k_nx, 0 );
        for ( int b = 0; b < k_nx; ++b ) out[ b ] = h -> GetBinContent( k_first + b ) / ( counts ? xe[ b + 1 ] - xe[ b ] : 1.0 ) * ( hc ? hc -> GetBinContent( b + 1 ) : 1.0 );
        out = norm( out );
        return true;
    };
    auto proj_var = [ & ]( const std::string & base, int c, const std::string & name, TH1 * hc, Vec & out ) -> bool
    {
        auto * f = TFile::Open( Form( "%s/x2/vars/finebin_cent%d_%s.root", base.c_str(), c, name.c_str() ) );
        if ( !f || f -> IsZombie() ) return false;
        const bool ok = dens15( static_cast< TH1 * >( f -> Get( "h_xj_nom" ) ), hc, out );
        f -> Close();
        return ok;
    };
    auto proj_flat = [ & ]( const std::string & dir, int c, TH1 * hc, Vec & out ) -> bool
    {
        const int n = 15;
        const double alpha = std::pow( 30.0 / 7.0, 1.0 / 8 );
        auto * f = TFile::Open( Form( "%s/unfolding_hists_AA_cent_%d_r03_nominal.root", dir.c_str(), c ) );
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
        h2.SetDirectory( nullptr );
        hx.SetDirectory( nullptr );
        for ( int ib = 0; ib < n * n; ++ib ) h2.SetBinContent( ib / n + 1, ib % n + 1, hf -> GetBinContent( ib + 1 ) );
        histo_opps::project_xj( &h2, &hx, n, 8, 10, 2, 13 );
        const bool ok = dens15( &hx, hc, out );
        f -> Close();
        return ok;
    };
    auto rel = [ & ]( const Vec & v, const Vec & n )
    {
        Vec r( k_nx + 1 );
        for ( int b = 0; b < k_nx; ++b ) r[ b ] = 100.0 * ( v[ b ] / n[ b ] - 1.0 );
        r[ k_nx ] = mean( v ) - mean( n );
        return r;
    };
    auto unsigned_part = [ & ]( const char * part, int s )
    {
        Vec r( k_nx, 0.0 );
        auto * h = static_cast< TH1 * >( f_v -> Get( Form( "h_rel_%s_after_%s", part, tg[ s ] ) ) );
        if ( h ) for ( int b = 0; b < k_nx; ++b ) r[ b ] = h -> GetBinContent( b + 1 );
        return r;
    };

    std::map< std::string, Vec > sh[ k_ns ];   // signed shifts: 7 bins [%] and <x_J> (index 7)
    std::vector< std::string > order[ k_ns ];
    Vec nomv[ k_ns ];
    for ( int s = 0; s < k_ns; ++s )
    {
        const bool is_pp = ( s == 4 );
        const std::string base = is_pp ? projdir + "/pp" : projdir;
        const int c = is_pp ? 0 : s;
        auto * hcn = static_cast< TH1 * >( f_v -> Get( Form( "h_corr_nominal_%s", tg[ s ] ) ) );
        if ( !hcn || !proj_var( base, c, "nominal", hcn, nomv[ s ] ) )
        {
            std::cout << "sys_signed_cov_v2 - no nominal for " << st[ s ] << std::endl;
            return 1;
        }
        auto add = [ & ]( const std::string & name, const Vec & v )
        {
            sh[ s ][ name ] = rel( v, nomv[ s ] );
            order[ s ].push_back( name );
        };
        for ( const auto & n : ( is_pp ? pp : aa ) )
        {
            Vec v;
            auto * hc = static_cast< TH1 * >( f_v -> Get( Form( "h_corr_%s_%s", n.c_str(), tg[ s ] ) ) );
            if ( !hc || !proj_var( base, c, n, hc, v ) )
            {
                std::cout << "sys_signed_cov_v2 - missing " << n << " of " << st[ s ] << std::endl;
                return 1;
            }
            add( n, v );
        }
        if ( !is_pp )
        {
            Vec pn, pb;
            if ( !proj_flat( nomdir, c, hcn, pn ) || !proj_flat( b11dir, c, hcn, pb ) )
            {
                std::cout << "sys_signed_cov_v2 - cannot project B11 of " << st[ s ] << std::endl;
                return 1;
            }
            sh[ s ][ "B11_jeslow" ] = rel( pb, pn );
            order[ s ].push_back( "B11_jeslow" );
            auto * f_cl = TFile::Open( Form( "%s/c%d.root", closdir.c_str(), c ) );
            Vec cu, ct;
            if ( !f_cl || !dens15( static_cast< TH1 * >( f_cl -> Get( "h_cxj_perbindata_perbin_it2" ) ), nullptr, cu, false ) || !dens15( static_cast< TH1 * >( f_cl -> Get( "h_ctrue_perbindata" ) ), nullptr, ct, false ) )
            {
                std::cout << "sys_signed_cov_v2 - no closure of " << st[ s ] << std::endl;
                return 1;
            }
            sh[ s ][ "closure" ] = rel( cu, ct );
            order[ s ].push_back( "closure" );
            // inclusive selection: fractions of the toy files, nominal correction; magnitude limited as the recipe (h_rel_inclusive_after)
            Vec fi( k_nx ), fn( k_nx );
            auto * f_i = TFile::Open( Form( "%s/INCLUSIVE/var_shift_stat_c%d.root", toydir.c_str(), c ) );
            auto * f_n = TFile::Open( Form( "%s/nominal/var_shift_stat_c%d.root", toydir.c_str(), c ) );
            auto * h_i = f_i ? static_cast< TH1 * >( f_i -> Get( "h_xj_proj_nominal" ) ) : nullptr;
            auto * h_n = f_n ? static_cast< TH1 * >( f_n -> Get( "h_xj_proj_nominal" ) ) : nullptr;
            if ( !h_i || !h_n )
            {
                std::cout << "sys_signed_cov_v2 - no INCLUSIVE toys of " << st[ s ] << std::endl;
                return 1;
            }
            for ( int b = 0; b < k_nx; ++b )
            {
                fi[ b ] = h_i -> GetBinContent( b + 1 ) * hcn -> GetBinContent( b + 1 ) / ( xe[ b + 1 ] - xe[ b ] );
                fn[ b ] = h_n -> GetBinContent( b + 1 ) * hcn -> GetBinContent( b + 1 ) / ( xe[ b + 1 ] - xe[ b ] );
            }
            Vec ri = rel( norm( fi ), norm( fn ) );
            sh[ s ][ "INCLUSIVE_unlimited" ] = ri;
            order[ s ].push_back( "INCLUSIVE_unlimited" );
            const Vec lim = unsigned_part( "inclusive", s );
            for ( int b = 0; b < k_nx; ++b ) ri[ b ] = ( ri[ b ] < 0 ? -1.0 : 1.0 ) * std::min( std::fabs( ri[ b ] ), lim[ b ] );
            sh[ s ][ "INCLUSIVE_limited" ] = ri;
            order[ s ].push_back( "INCLUSIVE_limited" );
        }
        auto * f_it = TFile::Open( Form( "%s/np2/perbin/c%d.root", ( is_pp ? ppiterdir : iterdir ).c_str(), c ) );
        Vec x2, x1, x3;
        if ( !f_it || !dens15( static_cast< TH1 * >( f_it -> Get( "h_xj_np2_nf2" ) ), hcn, x2, false ) || !dens15( static_cast< TH1 * >( f_it -> Get( "h_xj_np1_nf1" ) ), hcn, x1, false )
             || !dens15( static_cast< TH1 * >( f_it -> Get( "h_xj_np3_nf3" ) ), hcn, x3, false ) )
        {
            std::cout << "sys_signed_cov_v2 - no iteration scan of " << st[ s ] << std::endl;
            return 1;
        }
        sh[ s ][ "iter_1_1" ] = rel( x1, x2 );
        sh[ s ][ "iter_3_3" ] = rel( x3, x2 );
        order[ s ].push_back( "iter_1_1" );
        order[ s ].push_back( "iter_3_3" );

        txt << "\n===== " << st[ s ] << " =====   nominal <x_J> " << Form( "%.4f", mean( nomv[ s ] ) ) << "\n";
        txt << "  nominal (1/N) dN/dx_J      ";
        for ( int b = 0; b < k_nx; ++b ) txt << Form( " %7.3f", nomv[ s ][ b ] );
        txt << "\n  source                      per bin [%]                                               <x_J>\n";
        f_out -> cd();
        for ( const auto & n : order[ s ] )
        {
            const Vec & r = sh[ s ][ n ];
            txt << Form( "  %-26s", n.c_str() );
            auto * h = new TH1D( Form( "h_signed_%s_%s", n.c_str(), tg[ s ] ), ";x_{J};signed shift [%]", k_nx, xe );
            for ( int b = 0; b < k_nx; ++b )
            {
                txt << Form( " %+7.1f", r[ b ] );
                h -> SetBinContent( b + 1, r[ b ] );
            }
            txt << Form( "   %+.4f\n", r[ k_nx ] );
            h -> Write();
        }
        const Vec meth = unsigned_part( "method", s );
        txt << "  method (RMS, unsigned)    ";
        for ( int b = 0; b < k_nx; ++b ) txt << Form( " %7.1f", meth[ b ] );
        txt << "\n";
        // validation against the stored unsigned parts
        auto mx = [ & ]( const std::string & a, const std::string & b, int k ) { return std::max( std::fabs( sh[ s ][ a ][ k ] ), std::fabs( sh[ s ][ b ][ k ] ) ); };
        double dev = 0;
        const Vec sj = unsigned_part( "jes", s ), sr = unsigned_part( "jer", s ), si = unsigned_part( "iterations", s );
        for ( int b = 0; b < k_nx; ++b )
        {
            const double jes = is_pp ? mx( "jesup", "jesdown", b ) : std::hypot( mx( "posJES", "negJES", b ), std::fabs( sh[ s ][ "B11_jeslow" ][ b ] ) );
            const double jer = is_pp ? mx( "jerup", "jerdown", b ) : mx( "posJER", "negJER", b );
            dev = std::max( { dev, std::fabs( jes - sj[ b ] ), std::fabs( jer - sr[ b ] ), std::fabs( mx( "iter_1_1", "iter_3_3", b ) - si[ b ] ) } );
        }
        txt << Form( "  check: largest difference of |JES|, |JER|, |iterations| per bin to the stored recipe parts %.3f points\n", dev );
        std::cout << st[ s ] << ": largest difference to the stored JES / JER / iteration parts " << dev << " points" << std::endl;

        // statistical covariance
        auto * f_st = TFile::Open( Form( "%s/proj_correction_stat_%s.root", statdir.c_str(), is_pp ? "pp" : Form( "c%d", s ) ) );
        auto * h_cov = f_st ? static_cast< TH2 * >( f_st -> Get( "h_cov_after" ) ) : nullptr;
        auto * h_xa = f_st ? static_cast< TH1 * >( f_st -> Get( "h_xj_after" ) ) : nullptr;
        if ( !h_cov || !h_xa )
        {
            std::cout << "sys_signed_cov_v2 - no h_cov_after for " << st[ s ] << std::endl;
            return 1;
        }
        cov << "\n===== " << st[ s ] << " =====\n  x_J (toy file)  ";
        for ( int b = 1; b <= k_nx; ++b ) cov << Form( " %10.4f", h_xa -> GetBinContent( b ) );
        cov << "\n  stat error      ";
        for ( int b = 1; b <= k_nx; ++b ) cov << Form( " %10.4f", std::sqrt( h_cov -> GetBinContent( b, b ) ) );
        cov << "\n  covariance\n";
        f_out -> cd();
        auto * h_c = static_cast< TH2 * >( h_cov -> Clone( Form( "h_cov_%s", tg[ s ] ) ) );
        auto * h_r = static_cast< TH2 * >( h_cov -> Clone( Form( "h_corrmat_%s", tg[ s ] ) ) );
        for ( int a = 1; a <= k_nx; ++a )
        {
            cov << "   ";
            for ( int b = 1; b <= k_nx; ++b )
            {
                cov << Form( " %+.4e", h_cov -> GetBinContent( a, b ) );
                h_r -> SetBinContent( a, b, h_cov -> GetBinContent( a, b ) / std::sqrt( h_cov -> GetBinContent( a, a ) * h_cov -> GetBinContent( b, b ) ) );
            }
            cov << "\n";
        }
        cov << "  correlation\n";
        for ( int a = 1; a <= k_nx; ++a )
        {
            cov << "   ";
            for ( int b = 1; b <= k_nx; ++b ) cov << Form( " %+6.2f", h_r -> GetBinContent( a, b ) );
            cov << "\n";
        }
        h_c -> Write();
        h_r -> Write();
    }

    // ratio Au+Au / p+p and Delta<x_J>: JES and JER correlated between the systems against uncorrelated
    const bool opp = ( jespair == "opposite" );
    txt << "\n===== Au+Au / p+p ratio and Delta<x_J>: JES, JER correlated between the systems (pairing " << jespair << ") against uncorrelated =====\n";
    txt << "# per bin: relative uncertainty of the ratio [%]; <x_J>: absolute uncertainty of Delta<x_J>. Other parts: Au+Au (JES below 25 GeV, comb,\n";
    txt << "# larger of prior update and closure, method, iterations, inclusive) and p+p (method, iterations), uncorrelated in both treatments.\n";
    TH1D * h_dc = nullptr, * h_du = nullptr;
    const Vec ppm = unsigned_part( "method", 4 ), ppi = unsigned_part( "iterations", 4 );
    for ( int s = 0; s < 4; ++s )
    {
        auto & A = sh[ s ];
        auto & P = sh[ 4 ];
        const std::string pj1 = opp ? "jesdown" : "jesup", pj2 = opp ? "jesup" : "jesdown";
        const Vec jl = unsigned_part( "jeslow", s ), cb = unsigned_part( "comb", s ), pu = unsigned_part( "prior_update", s ), cl = unsigned_part( "closure", s );
        const Vec me = unsigned_part( "method", s ), it = unsigned_part( "iterations", s ), in = unsigned_part( "inclusive", s );
        txt << "\n" << st[ s ] << "\n";
        Vec row[ 6 ];
        for ( auto & r : row ) r.assign( k_nx + 1, 0.0 );
        for ( int b = 0; b <= k_nx; ++b )
        {
            const bool m = ( b == k_nx );
            auto comb2 = [ & ]( const std::string & a, const std::string & p ) { return m ? A[ a ][ b ] - P[ p ][ b ] : 100.0 * ( ( 1 + A[ a ][ b ] / 100 ) / ( 1 + P[ p ][ b ] / 100 ) - 1 ); };
            const double jes_c = std::max( std::fabs( comb2( "posJES", pj1 ) ), std::fabs( comb2( "negJES", pj2 ) ) );
            const double jer_c = std::max( std::fabs( comb2( "posJER", "jerup" ) ), std::fabs( comb2( "negJER", "jerdown" ) ) );
            const double jes_u = std::hypot( std::max( std::fabs( A[ "posJES" ][ b ] ), std::fabs( A[ "negJES" ][ b ] ) ), std::max( std::fabs( P[ "jesup" ][ b ] ), std::fabs( P[ "jesdown" ][ b ] ) ) );
            const double jer_u = std::hypot( std::max( std::fabs( A[ "posJER" ][ b ] ), std::fabs( A[ "negJER" ][ b ] ) ), std::max( std::fabs( P[ "jerup" ][ b ] ), std::fabs( P[ "jerdown" ][ b ] ) ) );
            double rest2 = 0;
            if ( !m )
            {
                const double pc = std::max( pu[ b ], cl[ b ] );
                rest2 = jl[ b ] * jl[ b ] + cb[ b ] * cb[ b ] + pc * pc + me[ b ] * me[ b ] + it[ b ] * it[ b ] + in[ b ] * in[ b ] + ppm[ b ] * ppm[ b ] + ppi[ b ] * ppi[ b ];
            }
            row[ 0 ][ b ] = jes_c;
            row[ 1 ][ b ] = jes_u;
            row[ 2 ][ b ] = jer_c;
            row[ 3 ][ b ] = jer_u;
            row[ 4 ][ b ] = std::sqrt( jes_c * jes_c + jer_c * jer_c + rest2 );
            row[ 5 ][ b ] = std::sqrt( jes_u * jes_u + jer_u * jer_u + rest2 );
        }
        // totals for the figures; Delta<x_J> with the parts of the published table
        f_out -> cd();
        auto * h_rc = new TH1D( Form( "h_ratio_tot_corr_%s", tg[ s ] ), ";x_{J};relative uncertainty of the ratio [%]", k_nx, xe );
        auto * h_ru = new TH1D( Form( "h_ratio_tot_uncorr_%s", tg[ s ] ), ";x_{J};relative uncertainty of the ratio [%]", k_nx, xe );
        for ( int b = 0; b < k_nx; ++b )
        {
            h_rc -> SetBinContent( b + 1, row[ 4 ][ b ] );
            h_ru -> SetBinContent( b + 1, row[ 5 ][ b ] );
        }
        h_rc -> Write();
        h_ru -> Write();
        if ( !meanfile.empty() )
        {
            if ( s == 0 )
            {
                h_dc = new TH1D( "h_dmean_sys_corr", ";class;systematic uncertainty of #Delta#LTx_{J}#GT", 4, 0, 4 );
                h_du = new TH1D( "h_dmean_sys_uncorr", ";class;systematic uncertainty of #Delta#LTx_{J}#GT", 4, 0, 4 );
            }
            // columns of mean_xj.txt after "|": JES JER comb prior-update closure method iterations inclusive
            std::ifstream mf( meanfile );
            std::string line;
            double av[ 8 ] {}, pv[ 8 ] {};
            int na = -1;
            while ( std::getline( mf, line ) )
            {
                const size_t bar = line.find( '|' );
                if ( line.empty() || line[ 0 ] == '#' || bar == std::string::npos || line.compare( 0, 5, "class" ) == 0 ) continue;
                const bool is_p = line.compare( 0, 3, "p+p" ) == 0;
                if ( !is_p ) ++na;
                if ( !is_p && na != s ) continue;
                std::stringstream ss( line.substr( bar + 1 ) );
                std::string t;
                for ( int k = 0; k < 8 && ( ss >> t ); ++k ) ( is_p ? pv : av )[ k ] = t == "-" ? 0.0 : std::atof( t.c_str() );
            }
            const double jl = std::fabs( A[ "B11_jeslow" ][ k_nx ] ), pc = std::max( av[ 3 ], av[ 4 ] );
            const double rest2 = jl * jl + av[ 2 ] * av[ 2 ] + pc * pc + av[ 5 ] * av[ 5 ] + av[ 6 ] * av[ 6 ] + av[ 7 ] * av[ 7 ] + pv[ 5 ] * pv[ 5 ] + pv[ 6 ] * pv[ 6 ];
            const double tc = std::sqrt( row[ 0 ][ k_nx ] * row[ 0 ][ k_nx ] + row[ 2 ][ k_nx ] * row[ 2 ][ k_nx ] + rest2 );
            const double tu = std::sqrt( row[ 1 ][ k_nx ] * row[ 1 ][ k_nx ] + row[ 3 ][ k_nx ] * row[ 3 ][ k_nx ] + rest2 );
            h_dc -> SetBinContent( s + 1, tc );
            h_du -> SetBinContent( s + 1, tu );
            txt << Form( "  Delta<x_J> systematic: JES, JER correlated %.4f, uncorrelated %.4f (other parts from %s)\n", tc, tu, meanfile.c_str() );
            if ( s == 3 )
            {
                h_dc -> Write();
                h_du -> Write();
            }
        }
        const char * rn[ 6 ] = { "JES correlated", "JES uncorrelated", "JER correlated", "JER uncorrelated", "total, JES/JER correlated", "total, uncorrelated" };
        for ( int r = 0; r < 6; ++r )
        {
            txt << Form( "  %-26s", rn[ r ] );
            for ( int b = 0; b < k_nx; ++b ) txt << Form( " %7.1f", row[ r ][ b ] );
            if ( r < 4 ) txt << Form( "   %.4f", row[ r ][ k_nx ] );
            txt << "\n";
        }
    }
    txt.close();
    cov.close();
    f_out -> Close();
    std::cout << "Wrote " << outdir << "/sys_signed.txt, stat_cov.txt, sys_signed_cov_v2.root" << std::endl;
    return 0;
}

#endif
