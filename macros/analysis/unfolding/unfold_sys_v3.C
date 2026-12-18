#ifndef _UNFOLD_SYS_V3_C_
#define _UNFOLD_SYS_V3_C_
// unfold_sys_v3.C (full-analysis, 2026-12-17, ppg14 worker 5): the FINAL systematic recipe of the A2W_AAJES_IS nominal. Tanner 12-17:
// "Make a result with the "with or without term" as the prior uncertainty (no JEWEL or mirror)" and, after seeing it, "Great write that
// down and we will do that". Port of desk03 results_a2w_20261216/unfold_sys_v3.C (per-bin part unchanged, includes through
// <dijetana/...>), in the structure of unfold_sys_v2.C (same recipe on <x_J>, final x_J with stat and sys in one file). Supersedes
// unfold_sys_v2.C (JEWEL prior + mirrored response), which is kept as a record.
//   per bin  : total = JES (+) JER (+) comb (+) prior update, symmetric, in %;
//              JES, JER = mean of the per-side envelopes h_rel_{jes,jer}_{up,dn} of <sysfile> (xjSystematics.C on the run, +-2.6 % and
//              posJER / negJER), comb = h_rel_comb of <sysfile> (shape max(NSB, NR20, NR04) (+) level (+) v22 fit (+) v33 fit);
//              prior update = |PRIMER2_nominal / nominal - 1| (the result without the prior update, i.e. the first pass unfolded with
//              the simulation-truth prior, against the nominal with the per-bin prior update).
//   <x_J>    : over x_J 0.28-1 with bin centres (the definition of xjSystematics.C); the same rules on the <x_J> shifts of the
//              variations, recomputed here from the run (JES / JER per-side envelopes, then mean of the two sides; comb as in
//              xjSystematics.C; prior update = |<x_J>_PRIMER2_nominal - <x_J>_nominal|). <x_J> and stat quoted = those of <sysfile>.
//   Not in the total (Tanner 12-17): JEWEL prior, mirrored response, comb non-closure (COMBPT2), iterations, UE term, response model,
//   projection, parton tag. Caveat (desk03 quenched-truth closure, local_tests/l33_closure_tests_v2.C): the prior-update term is a lower
//   bound of the 2+2 bias at the x_J extremes in 0-30 % (the update closes ~15-25 % of the distance to a strongly quenched truth).
// Inputs: the run directory (cwd-independent), x_J projection of h_flat_unfold_pt1pt2_<BAYES_ITERATIONS - 1>, truth pT1 30-43.2 GeV.
// Outputs <outdir>/unfold_sys_v3.txt (per bin, the desk format), unfold_sys_v3_mean.txt (<x_J> table), unfold_sys_v3.root
// (h_rel_{jes,jer,comb,prior_update,tot,stat}_cent<c> in %, h_xj_cent<c>, g_stat_cent<c>, g_sys_cent<c> absolute, TParameter means).
//   root -l -b -q 'unfold_sys_v3.C+("<rundir>","<config>","<sysfile>","<outdir>")'
#include <dijetana/read_binning.h>
#include <dijetana/histo_opps.h>

#include <TFile.h>
#include <TGraphAsymmErrors.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TParameter.h>

#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

int unfold_sys_v3( const std::string & rundir, const std::string & config, const std::string & sysfile, const std::string & outdir )
{
    read_binning rb( config.c_str() );
    const int nbins = rb.get_nbins(), N2 = nbins * nbins, it = rb.get_bayes_iterations() - 1;
    float fpt[ 64 ], fxj[ 64 ]; rb.get_pt_bins( fpt ); rb.get_xj_bins( fxj );
    std::vector< double > ptb( nbins + 1 ), xjb( nbins + 1 );
    for( int i = 0; i <= nbins; ++i ) { ptb[ i ] = fpt[ i ]; xjb[ i ] = fxj[ i ]; }
    auto ei = [ ]( const std::vector< double > & e, double x ) { int b = 0; for( size_t i = 0; i < e.size(); ++i ) if( std::fabs( e[ i ] - x ) < std::fabs( e[ b ] - x ) ) b = i; return b; };
    const int lo = ei( ptb, 30.0 ), hi = ei( ptb, 43.16 ), sub = rb.get_measure_subleading_bin();
    const double xe[ 8 ] = { 0.28, 0.336, 0.403, 0.483, 0.579, 0.695, 0.834, 1.0 };
    // x_J (unit area over 0.28-1, per unit x_J) of variation var of class c in run dir
    auto xj = [ & ]( int c, const char * var, std::vector< double > & v, const std::string & dir = "" ) -> bool
    {
        TFile * f = TFile::Open( Form( "%s/unfolding_hists/unfolding_hists_AA_cent_%d_r03_%s.root", ( dir.empty() ? rundir : dir ).c_str(), c, var ) );
        if( !f || f -> IsZombie() ) return false;
        auto * h = (TH1D *) f -> Get( Form( "h_flat_unfold_pt1pt2_%d", it ) ); if( !h ) return false;
        TH2D h2( "h2", "", nbins, ptb.data(), nbins, ptb.data() ); h2.SetDirectory( 0 );
        for( int k = 0; k < N2; ++k ) h2.SetBinContent( h2.GetBin( k / nbins + 1, k % nbins + 1 ), h -> GetBinContent( k + 1 ) );
        TH1D hx( "hx", "", nbins, xjb.data() ); hx.SetDirectory( 0 ); histo_opps::project_xj( &h2, &hx, nbins, lo, hi, sub, nbins - 2 );
        v.assign( 7, 0 ); double s = 0;
        for( int m = 0; m < 7; ++m ) { const int b = hx.FindBin( 0.5 * ( xe[ m ] + xe[ m + 1 ] ) ); v[ m ] = hx.GetBinContent( b ) / hx.GetBinWidth( b ); s += v[ m ] * hx.GetBinWidth( b ); }
        for( auto & x : v ) x = s > 0 ? x / s : 0;
        f -> Close(); return true;
    };
    auto mean = [ & ]( const std::vector< double > & v ) { double s = 0, sx = 0; for( int m = 0; m < 7; ++m ) { const double w = v[ m ] * ( xe[ m + 1 ] - xe[ m ] ); s += w; sx += w * 0.5 * ( xe[ m ] + xe[ m + 1 ] ); } return s > 0 ? sx / s : -1.0; };
    TFile * fs = TFile::Open( sysfile.c_str() ); if( !fs || fs -> IsZombie() ) { printf( "ERROR: %s\n", sysfile.c_str() ); return 1; }
    FILE * out = fopen( ( outdir + "/unfold_sys_v3.txt" ).c_str(), "w" ), * mout = fopen( ( outdir + "/unfold_sys_v3_mean.txt" ).c_str(), "w" );
    if( !out || !mout ) { printf( "ERROR: cannot write into %s\n", outdir.c_str() ); return 1; }
    fprintf( out, "# unfold_sys_v3: %s; relative uncertainties in %%; x_J bins 0.28-1\n# total = JES (+) JER (+) comb (+) prior update (with / without)\n", rundir.c_str() );
    fprintf( mout, "# unfold_sys_v3: <x_J> over 0.28-1, truth pT1 30-43.2 GeV; run %s\n# total sys = JES (+) JER (+) comb (+) prior update (PRIMER2_nominal vs nominal), symmetric\n", rundir.c_str() );
    fprintf( mout, "class    <x_J>   stat    sys    | JES    JER    comb   prior-update | <x_J> of the 7 bins (shifts)\n" );
    TFile fo( ( outdir + "/unfold_sys_v3.root" ).c_str(), "RECREATE" );
    const char * cl[ 4 ] = { "0-10 %", "10-30 %", "30-50 %", "50-90 %" };
    for( int c = 0; c < 4; ++c )
    {
        std::vector< double > n, j;
        if( !xj( c, "nominal", n ) || !xj( c, "PRIMER2_nominal", j ) ) { fprintf( out, "class %s: missing\n", cl[ c ] ); printf( "ERROR: class %d nominal or PRIMER2_nominal missing\n", c ); return 1; }
        const char * hn[ 6 ] = { "jes", "jer", "comb", "prior_update", "tot", "stat" };
        TH1D * hrel[ 6 ];
        for( int q = 0; q < 6; ++q ) { hrel[ q ] = new TH1D( Form( "h_rel_%s_cent%d", hn[ q ], c ), Form( "%s;x_{J};relative uncertainty [%%]", hn[ q ] ), 7, xe ); hrel[ q ] -> SetDirectory( &fo ); }
        auto g = [ & ]( const char * nm ) { return (TH1D *) fs -> Get( Form( "h_rel_%s_cent%d", nm, c ) ); };
        TH1D * ju = g( "jes_up" ), * jd = g( "jes_dn" ), * ru = g( "jer_up" ), * rd = g( "jer_dn" ), * cb = g( "comb" ), * tst = g( "stat" );
        auto * hx0 = (TH1D *) fs -> Get( Form( "h_xj_cent%d", c ) ); auto * gst0 = (TGraphAsymmErrors *) fs -> Get( Form( "g_stat_cent%d", c ) );
        if( !ju || !jd || !ru || !rd || !cb || !tst || !hx0 || !gst0 ) { printf( "ERROR: class %d: objects missing in %s\n", c, sysfile.c_str() ); return 1; }
        fprintf( out, "\nclass %s\n  x_J   | JES   JER   comb  prior-update | total | stat\n", cl[ c ] );
        auto * hx = new TH1D( Form( "h_xj_cent%d", c ), ";x_{J};1/N_{pair} dN_{pair}/dx_{J}", 7, xe ); hx -> SetDirectory( &fo );
        auto * gst = new TGraphAsymmErrors( 7 ); gst -> SetName( Form( "g_stat_cent%d", c ) );
        auto * gsy = new TGraphAsymmErrors( 7 ); gsy -> SetName( Form( "g_sys_cent%d", c ) );
        for( int m = 0; m < 7; ++m )
        {
            const double x = 0.5 * ( xe[ m ] + xe[ m + 1 ] );
            auto v = [ & ]( TH1D * h ) { return h ? std::fabs( h -> GetBinContent( h -> FindBin( x ) ) ) : 0.0; };
            const double sj = n[ m ] > 0 ? 100 * std::fabs( j[ m ] / n[ m ] - 1 ) : 0;
            const double jes = 0.5 * ( v( ju ) + v( jd ) ), jer = 0.5 * ( v( ru ) + v( rd ) );
            const double tot = std::sqrt( jes * jes + jer * jer + v( cb ) * v( cb ) + sj * sj );
            fprintf( out, "  %.3f | %4.1f  %4.1f  %4.1f  %6.1f       | %5.1f | %4.1f\n", x, jes, jer, v( cb ), sj, tot, v( tst ) );
            const double vals[ 6 ] = { jes, jer, v( cb ), sj, tot, v( tst ) };
            for( int q = 0; q < 6; ++q ) hrel[ q ] -> SetBinContent( m + 1, vals[ q ] );
            // final x_J: value and stat from <sysfile> (xjSystematics.C), sys = total of this recipe
            const double y = hx0 -> GetBinContent( hx0 -> FindBin( x ) ); double st = 0;
            for( int k = 0; k < gst0 -> GetN(); ++k ) if( std::fabs( gst0 -> GetX()[ k ] - x ) < 0.02 ) st = gst0 -> GetEYhigh()[ k ];
            hx -> SetBinContent( m + 1, y ); hx -> SetBinError( m + 1, st );
            gst -> SetPoint( m, x, y ); gst -> SetPointError( m, 0, 0, st, st );
            gsy -> SetPoint( m, x, y ); gsy -> SetPointError( m, x - xe[ m ], xe[ m + 1 ] - x, y * tot / 100, y * tot / 100 );
        }
        // <x_J> with the same recipe
        const double m0 = mean( n );
        auto dm = [ & ]( const char * var ) { std::vector< double > w; return xj( c, var, w ) ? mean( w ) - m0 : 0.0; };
        auto env = [ & ]( const char * a, const char * b ) { const double da = dm( a ), db = dm( b ); const double up = std::max( 0.0, std::max( da, db ) ), dn = std::max( 0.0, std::max( -da, -db ) ); return 0.5 * ( up + dn ); };
        const double mjes = env( "posJES", "negJES" ), mjer = env( "posJER", "negJER" );
        const double mcs = std::max( std::fabs( dm( "COMBNSB" ) ), std::max( std::fabs( dm( "COMBNR20" ) ), std::fabs( dm( "COMBNR04" ) ) ) );
        const double mcl = 0.5 * ( std::fabs( dm( "COMBLVLUp" ) ) + std::fabs( dm( "COMBLVLDown" ) ) );
        const double mc2 = 0.5 * ( std::fabs( dm( "COMBFIT2Up" ) ) + std::fabs( dm( "COMBFIT2Dn" ) ) ), mc3 = 0.5 * ( std::fabs( dm( "COMBFIT3Up" ) ) + std::fabs( dm( "COMBFIT3Dn" ) ) );
        const double mcmb = std::sqrt( mcs * mcs + mcl * mcl + mc2 * mc2 + mc3 * mc3 );
        const double mpu = std::fabs( mean( j ) - m0 );
        const double msys = std::sqrt( mjes * mjes + mjer * mjer + mcmb * mcmb + mpu * mpu );
        auto * pm = (TParameter< double > *) fs -> Get( Form( "mean_cent%d", c ) ); auto * ps = (TParameter< double > *) fs -> Get( Form( "mean_stat_cent%d", c ) );
        const double mst = ps ? ps -> GetVal() : -1;
        const double mq = pm ? pm -> GetVal() : m0;
        fprintf( mout, "%-7s  %.4f  %.4f  %.4f | %.4f %.4f %.4f %.4f       | %.4f\n", cl[ c ], mq, mst, msys, mjes, mjer, mcmb, mpu, m0 );
        fo.cd(); gst -> Write(); gsy -> Write();
        TParameter< double >( Form( "mean_cent%d", c ), mq ).Write(); TParameter< double >( Form( "mean_stat_cent%d", c ), mst ).Write();
        TParameter< double >( Form( "mean_sys_cent%d", c ), msys ).Write();
        const char * pn[ 4 ] = { "jes", "jer", "comb", "prior_update" }; const double pv[ 4 ] = { mjes, mjer, mcmb, mpu };
        for( int q = 0; q < 4; ++q ) TParameter< double >( Form( "mean_%s_cent%d", pn[ q ], c ), pv[ q ] ).Write();
    }
    fo.Write(); fo.Close(); fclose( out ); fclose( mout );
    printf( "Wrote %s/unfold_sys_v3.txt, unfold_sys_v3_mean.txt, unfold_sys_v3.root\n", outdir.c_str() );
    return 0;
}
#endif
