#ifndef _PROJ_CORRECTION_V12_C_
#define _PROJ_CORRECTION_V12_C_
// proj_correction_v12.C (2026-12-29): systematic recipe v12 = recipe v11 with ONE unfolding term (T. Mengel, 2026-12-28: one
// unfolding term; 12-29: "Lets go with this"). The prior update, the closure on the reweighted truth and the number of iterations
// test the same dependence of the result on the prior, so the total takes the largest of the three instead of
// max(prior update, closure) (+) iterations:
//   v11: JES (+) JER (+) comb (+) max(prior update, closure) (+) method (+) iterations (+) inclusive
//   v12: JES (+) JER (+) comb (+) max(prior update, closure, iterations) (+) method (+) inclusive
// per x_J bin of the unit-area distribution and on <x_J>. Central values, statistical uncertainties, every component and p+p (which has
// only the iteration term) are those of v11. Post-processor: reads the two output files of proj_correction_v11.C, copies every object
// and replaces the totals of the four Au+Au classes:
//   unfold_sys_v3_projcorr.root : h_rel_tot_cent<c>, g_sys_cent<c>, mean_sys_cent<c>; new h_rel_unfolding_cent<c>, mean_unfolding_cent<c>
//   proj_correction_v11.root    : h_rel_tot_{before,after}_cent<c>, g_sys_{before,after}_cent<c>, mean_sys_{low,high}_{before,after}_cent<c>;
//                                 new h_rel_unfolding_{before,after}_cent<c>  (written as proj_correction_v12.root)
// The change of a total is new^2 = old^2 - max(pu, cl)^2 - it^2 + max(pu, cl, it)^2 from the stored components. On <x_J> the
// components exist after the correction only (mean_{prior_update,closure,iterations}_cent<c> of the first file); the "before" mean
// totals are changed with the same absolute amounts.
// Inputs : <v11dir> directory with the two v11 files (results/final/sys). Outputs in <outdir> (must not hold a result):
//   unfold_sys_v3_projcorr.root, proj_correction_v12.root, proj_correction_v12.txt, mean_xj_v12.txt
//   root -l -b -q 'proj_correction_v12.C("<v11dir>","<outdir>")'
#include <TFile.h>
#include <TGraphAsymmErrors.h>
#include <TH1.h>
#include <TKey.h>
#include <TParameter.h>
#include <TSystem.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <string>

int proj_correction_v12( const std::string & v11dir, const std::string & outdir )
{
    auto * fs = TFile::Open( ( v11dir + "/unfold_sys_v3_projcorr.root" ).c_str() );
    auto * fp = TFile::Open( ( v11dir + "/proj_correction_v11.root" ).c_str() );
    if ( !fs || fs -> IsZombie() || !fp || fp -> IsZombie() ) { std::cout << "proj_correction_v12 - cannot open the v11 files in " << v11dir << std::endl; return 1; }
    gSystem -> Exec( ( "mkdir -p " + outdir ).c_str() );
    if ( !gSystem -> AccessPathName( ( outdir + "/proj_correction_v12.root" ).c_str() ) ) { std::cout << "proj_correction_v12 - " << outdir << " holds a result already, not overwritten" << std::endl; return 1; }
    auto par = [ & ]( TFile * f, const std::string & n ) { auto * p = dynamic_cast< TParameter< double > * >( f -> Get( n.c_str() ) ); return p ? p -> GetVal() : -1.0; };
    // class and before / after of an object name (as v11)
    auto parse = []( const std::string & n, const std::string & stem, int & c, int & a )
    {
        if ( n.rfind( stem, 0 ) != 0 ) { return false; }
        std::string r = n.substr( stem.size() );
        a = 1;
        if ( r.rfind( "before_", 0 ) == 0 ) { a = 0; r = r.substr( 7 ); }
        else if ( r.rfind( "after_", 0 ) == 0 ) { r = r.substr( 6 ); }
        if ( r.size() != 5 || r.rfind( "cent", 0 ) != 0 ) { return false; }
        c = r[ 4 ] - '0';
        return c >= 0 && c < 4;
    };
    // components per bin [%]: sys file has only "after" (no infix), proj file has before / after
    auto comp = [ & ]( TFile * f, bool projfile, const char * part, int c, int a )
    {
        return dynamic_cast< TH1 * >( f -> Get( projfile ? Form( "h_rel_%s_%s_cent%d", part, a ? "after" : "before", c ) : Form( "h_rel_%s_cent%d", part, c ) ) );
    };
    double dm2[ 4 ], munf[ 4 ];   // change of the squared <x_J> total, and the unfolding term on <x_J>
    for ( int c = 0; c < 4; ++c )
    {
        const double pu = par( fs, Form( "mean_prior_update_cent%d", c ) ), cl = par( fs, Form( "mean_closure_cent%d", c ) ), it = par( fs, Form( "mean_iterations_cent%d", c ) );
        if ( pu < 0 || cl < 0 || it < 0 ) { std::cout << "proj_correction_v12 - missing <x_J> components of class " << c << std::endl; return 1; }
        munf[ c ] = std::max( { pu, cl, it } );
        dm2[ c ] = munf[ c ] * munf[ c ] - std::pow( std::max( pu, cl ), 2 ) - it * it;
    }
    auto copy = [ & ]( TFile * fin, const std::string & outname, bool projfile )
    {
        auto * fo = TFile::Open( outname.c_str(), "CREATE" );
        if ( !fo || fo -> IsZombie() ) { return false; }
        auto d2 = [ & ]( int c, int a, int b )   // change of the squared relative total of bin b [%^2]
        {
            auto * hpu = comp( fin, projfile, "prior_update", c, a ); auto * hcl = comp( fin, projfile, "closure", c, a ); auto * hit = comp( fin, projfile, "iterations", c, a );
            const double pu = hpu -> GetBinContent( b ), cl = hcl -> GetBinContent( b ), it = hit -> GetBinContent( b );
            return std::pow( std::max( { pu, cl, it } ), 2 ) - std::pow( std::max( pu, cl ), 2 ) - it * it;
        };
        for ( auto * ko : *fin -> GetListOfKeys() )
        {
            auto * k = dynamic_cast< TKey * >( ko );
            const std::string n = k -> GetName();
            auto * o = k -> ReadObj();
            int c = -1, a = 1;
            fo -> cd();
            if ( parse( n, "h_rel_tot_", c, a ) )
            {
                auto * h = dynamic_cast< TH1 * >( o );
                for ( int b = 1; b <= h -> GetNbinsX(); ++b ) { h -> SetBinContent( b, std::sqrt( std::max( 0.0, std::pow( h -> GetBinContent( b ), 2 ) + d2( c, a, b ) ) ) ); }
                h -> Write( n.c_str() );
            }
            else if ( parse( n, "g_sys_", c, a ) )
            {
                auto * g = dynamic_cast< TGraphAsymmErrors * >( o );
                auto * hx = comp( fin, projfile, "iterations", c, a );
                for ( int i = 0; i < g -> GetN(); ++i )
                {
                    const int b = hx -> FindBin( g -> GetPointX( i ) );
                    const double de2 = d2( c, a, b ) * std::pow( 0.01 * g -> GetPointY( i ), 2 );
                    g -> SetPointEYlow( i, std::sqrt( std::max( 0.0, std::pow( g -> GetErrorYlow( i ), 2 ) + de2 ) ) );
                    g -> SetPointEYhigh( i, std::sqrt( std::max( 0.0, std::pow( g -> GetErrorYhigh( i ), 2 ) + de2 ) ) );
                }
                g -> Write( n.c_str() );
            }
            else if ( parse( n, "mean_sys_low_", c, a ) || parse( n, "mean_sys_high_", c, a ) || parse( n, "mean_sys_", c, a ) )
            {
                const double v = std::sqrt( std::max( 0.0, std::pow( dynamic_cast< TParameter< double > * >( o ) -> GetVal(), 2 ) + dm2[ c ] ) );
                TParameter< double >( n.c_str(), v ).Write();
            }
            else { o -> Write( n.c_str() ); }
        }
        for ( int c = 0; c < 4; ++c )
        {
            for ( int a = projfile ? 0 : 1; a < 2; ++a )
            {
                auto * hpu = comp( fin, projfile, "prior_update", c, a ); auto * hcl = comp( fin, projfile, "closure", c, a ); auto * hit = comp( fin, projfile, "iterations", c, a );
                const std::string hn = projfile ? Form( "h_rel_unfolding_%s_cent%d", a ? "after" : "before", c ) : Form( "h_rel_unfolding_cent%d", c );
                auto * h = dynamic_cast< TH1 * >( hit -> Clone( hn.c_str() ) );
                h -> SetDirectory( nullptr );
                for ( int b = 1; b <= h -> GetNbinsX(); ++b ) { h -> SetBinContent( b, std::max( { hpu -> GetBinContent( b ), hcl -> GetBinContent( b ), hit -> GetBinContent( b ) } ) ); h -> SetBinError( b, 0 ); }
                h -> Write( hn.c_str() );
            }
            TParameter< double >( Form( "mean_unfolding_cent%d", c ), munf[ c ] ).Write();
        }
        fo -> Close();
        return true;
    };
    if ( !copy( fs, outdir + "/unfold_sys_v3_projcorr.root", false ) || !copy( fp, outdir + "/proj_correction_v12.root", true ) ) { std::cout << "proj_correction_v12 - cannot write into " << outdir << std::endl; return 1; }
    gSystem -> Exec( ( "cp -n " + v11dir + "/pp_final_hists_aajes_projcorr.root " + outdir + "/ 2>/dev/null" ).c_str() );

    const char * cname[ 4 ] = { "0-10 %", "10-30 %", "30-50 %", "50-90 %" };
    auto * fn = TFile::Open( ( outdir + "/unfold_sys_v3_projcorr.root" ).c_str() );
    std::ofstream txt( outdir + "/proj_correction_v12.txt" ), mtx( outdir + "/mean_xj_v12.txt" );
    txt << "# proj_correction_v12.C: recipe v12 = recipe v11 with one unfolding term = max(prior update, closure, iterations); Au+Au only; p+p, central values and stat as v11\n";
    mtx << "# <x_J> over 0.28 < x_J < 1, truth leading jet 30-43.2 GeV, after the binning correction; recipe v12\n"
        << "# sys = JES (+) JER (+) comb (+) unfolding (+) method (+) inclusive; unfolding = max(prior update, closure, iterations)\n"
        << "class     <x_J>   stat    sys    | JES    JER    comb   unfolding (prior-update closure iterations) method inclusive | sys v11\n";
    for ( int c = 0; c < 4; ++c )
    {
        auto * h11 = dynamic_cast< TH1 * >( fs -> Get( Form( "h_rel_tot_cent%d", c ) ) ); auto * h12 = dynamic_cast< TH1 * >( fn -> Get( Form( "h_rel_tot_cent%d", c ) ) );
        auto * hu = dynamic_cast< TH1 * >( fn -> Get( Form( "h_rel_unfolding_cent%d", c ) ) );
        auto * hpu = comp( fs, false, "prior_update", c, 1 ); auto * hcl = comp( fs, false, "closure", c, 1 ); auto * hit = comp( fs, false, "iterations", c, 1 );
        txt << "\nAu+Au " << cname[ c ] << Form( ": <x_J> %.4f +- %.4f (stat) +- %.4f (sys v12) | sys v11 %.4f | unfolding %.4f = max( prior update %.4f, closure %.4f, iterations %.4f )\n",
                                                par( fs, Form( "mean_cent%d", c ) ), par( fs, Form( "mean_stat_cent%d", c ) ), par( fn, Form( "mean_sys_cent%d", c ) ), par( fs, Form( "mean_sys_cent%d", c ) ), munf[ c ],
                                                par( fs, Form( "mean_prior_update_cent%d", c ) ), par( fs, Form( "mean_closure_cent%d", c ) ), par( fs, Form( "mean_iterations_cent%d", c ) ) );
        txt << "  x_J bin        total v11  total v12 | prior update  closure  iterations -> unfolding   [%]\n";
        for ( int b = 1; b <= h11 -> GetNbinsX(); ++b )
        {
            if ( h11 -> GetBinContent( b ) <= 0 ) { continue; }
            txt << Form( "  %.3f-%.3f   %7.1f   %7.1f   |   %7.1f   %7.1f   %7.1f   -> %7.1f\n", h11 -> GetBinLowEdge( b ), h11 -> GetBinLowEdge( b + 1 ), h11 -> GetBinContent( b ), h12 -> GetBinContent( b ),
                         hpu -> GetBinContent( b ), hcl -> GetBinContent( b ), hit -> GetBinContent( b ), hu -> GetBinContent( b ) );
        }
        mtx << Form( "%-9s %.4f  %.4f  %.4f | %.4f %.4f %.4f %.4f    (%.4f       %.4f  %.4f)     %.4f %.4f    | %.4f\n", cname[ c ], par( fs, Form( "mean_cent%d", c ) ), par( fs, Form( "mean_stat_cent%d", c ) ),
                     par( fn, Form( "mean_sys_cent%d", c ) ), par( fs, Form( "mean_jes_cent%d", c ) ), par( fs, Form( "mean_jer_cent%d", c ) ), par( fs, Form( "mean_comb_cent%d", c ) ), munf[ c ],
                     par( fs, Form( "mean_prior_update_cent%d", c ) ), par( fs, Form( "mean_closure_cent%d", c ) ), par( fs, Form( "mean_iterations_cent%d", c ) ), par( fs, Form( "mean_method_cent%d", c ) ),
                     par( fs, Form( "mean_inclusive_cent%d", c ) ), par( fs, Form( "mean_sys_cent%d", c ) ) );
    }
    mtx << "p+p       unchanged from recipe v11 (results/final/sys/mean_xj.txt)\n";
    txt.close(); mtx.close();
    std::cout << "Wrote " << outdir << "/{unfold_sys_v3_projcorr.root,proj_correction_v12.root,proj_correction_v12.txt,mean_xj_v12.txt}" << std::endl;
    return 0;
}
#endif
