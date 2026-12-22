#ifndef _PROJ_CORRECTION_V11_C_
#define _PROJ_CORRECTION_V11_C_
// proj_correction_v11.C (2026-12-22): systematic recipe v11 = recipe v10 with the inclusive term LIMITED by the size of the sub-leading
// efficiency correction (T. Mengel, 2026-12-22: "adopt recipe v11 and republish"). The inclusive selection is assigned as the
// uncertainty of the efficiency correction, and an uncertainty of a correction is not taken larger than the correction itself:
//   term = min( |INCLUSIVE / nominal - 1|, |NOEFF / nominal - 1| ) per x_J bin, min( |d<x_J>(INCLUSIVE)|, |d<x_J>(NOEFF)| ) on <x_J>,
// where NOEFF is the nominal chain with the efficiency set to 1 (final_v2_noeff_v1.sh, <noeffdir>/unfolding_hists_AA_cent_<c>_r03_nominal.root,
// projected and corrected as the nominal). The correction is 0.086 / 0.022 / 0.0004 / 0.0000 on <x_J> (0-10 ... 50-90 %), so the term
// stays in 0-30 % and nearly vanishes in 30-90 %, where the inclusive difference (not significant on <x_J> against its toy spread,
// var_shift_sig_v1.C) is not an effect of the efficiency correction. The unlimited term and the correction are written too:
// h_rel_inclusive_unlimited_*, h_rel_effcorr_*, mean_inclusive_unlimited_cent<c>, mean_effcorr_cent<c>. Output file
// proj_correction_v11.root. Usage adds <noeffdir> as the fourth argument. Header of v10 follows (its term is the unlimited one).
// proj_correction_v10.C (2026-12-22): systematic recipe v10 = recipe v9 plus the inclusive sub-leading selection in the boxes of
// Au+Au (T. Mengel, 2026-12-22: "yes, go ahead with recipe v10 and republish"; review item D5). Central values, statistical
// uncertainties and p+p are those of v9.
// The term: |INCLUSIVE / nominal - 1| per x_J bin of the unit-area distribution (0.28-1) and |<x_J>(INCLUSIVE) - <x_J>(nominal)|,
// added in quadrature to the total as a component of its own ("inclusive"), symmetric. INCLUSIVE is the chain "final_v2" with the
// pair of the leading jet and every sub-leading candidate in place of the sub-leading efficiency correction, with its own prior
// update (final_v2_chain_v1.sh). It has no finer unfoldings of its own, so "after" uses the nominal binning correction of the class
// for both (as final_v2_xchk_run_v1.sh); "before" is the ratio of the uncorrected projections.
// This macro does not redo v9: it reads the two output files of proj_correction_v9.C, copies every object and replaces, for the
// four Au+Au classes, the totals:
//   <v9dir>/unfold_sys_v3_projcorr.root : h_rel_tot_cent<c>, g_sys_cent<c>, mean_sys_cent<c>; new h_rel_inclusive_cent<c>,
//                                          mean_inclusive_cent<c>
//   <v9dir>/proj_correction_v9.root     : h_rel_tot_{before,after}_cent<c>, g_sys_{before,after}_cent<c>,
//                                          mean_sys_{low,high}_{before,after}_cent<c>; new h_rel_inclusive_{before,after}_cent<c>,
//                                          mean_inclusive_cent<c>, mean_inclusive_before_cent<c>
// The nominal projected here is checked against h_xj_{before,after}_cent<c> of v9 (stop above 2e-3).
// Inputs : <config> binning_AA.config of final_v2; <alldir> .../final_v2_20261221/views/all/unfolding_hists; <v9dir>.
// Outputs: <outdir>/unfold_sys_v3_projcorr.root, proj_correction_v11.root (same formats as v9, read by the plot macros unchanged),
//          proj_correction_v11.txt, pp_final_hists_aajes_projcorr.root (copy of v9's)
//   root -l -b -q 'proj_correction_v11.C("<config>","<alldir>","<v9dir>","<outdir>")'
#include <dijetana/read_binning.h>
#include <dijetana/histo_opps.h>

#include <TFile.h>
#include <TGraphAsymmErrors.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TKey.h>
#include <TParameter.h>
#include <TSystem.h>

#include <cmath>
#include <fstream>
#include <iostream>
#include <map>
#include <string>
#include <vector>

int proj_correction_v11( const std::string & config,
                         const std::string & alldir,
                         const std::string & v9dir,
                         const std::string & noeffdir,
                         const std::string & outdir = "plots/proj_correction_v11" )
{
    read_binning rb( config.c_str() );
    const int nbins = rb.get_nbins(), it = rb.get_bayes_iterations() - 1;
    float fpt[64], fxj[64];
    rb.get_pt_bins( fpt );
    rb.get_xj_bins( fxj );
    const int sub_bin = rb.get_measure_subleading_bin(), wlo = rb.get_measure_region( 1 ), whi = rb.get_measure_region( 2 );
    std::vector<double> ptb( nbins + 1 ), xjb( nbins + 1 );
    for ( int i = 0; i <= nbins; ++i ) { ptb[i] = fpt[i]; xjb[i] = fxj[i]; }

    auto * fs = TFile::Open( ( v9dir + "/unfold_sys_v3_projcorr.root" ).c_str() );
    auto * fp = TFile::Open( ( v9dir + "/proj_correction_v9.root" ).c_str() );
    if ( !fs || fs -> IsZombie() || !fp || fp -> IsZombie() ) { std::cout << "proj_correction_v11 - cannot open the v9 files in " << v9dir << std::endl; return 1; }
    gSystem -> Exec( ( "mkdir -p " + outdir ).c_str() );
    if ( !gSystem -> AccessPathName( ( outdir + "/proj_correction_v11.root" ).c_str() ) ) { std::cout << "proj_correction_v11 - " << outdir << " holds a result already, not overwritten" << std::endl; return 1; }

    // the inclusive term per class: [0] before, [1] after the correction; per bin in %, on <x_J> absolute
    std::vector<double> rel[4][2], rel_inc[4][2], rel_eff[4][2];
    double dmean[4][2], mean_incl[4][2], mean_nom[4][2], dmean_inc[4][2], dmean_eff[4][2];
    for ( int c = 0; c < 4; ++c )
    {
        auto * hcorr = (TH1 *) fp -> Get( Form( "h_corr_nominal_cent%d", c ) );
        TH1 * href[2] = { (TH1 *) fp -> Get( Form( "h_xj_before_cent%d", c ) ), (TH1 *) fp -> Get( Form( "h_xj_after_cent%d", c ) ) };
        if ( !hcorr || !href[0] || !href[1] ) { std::cout << "proj_correction_v11 - missing v9 objects of class " << c << std::endl; return 1; }
        const int nx = hcorr -> GetNbinsX();
        auto load = [&]( const std::string & var, bool corrected, const std::string & dir = "" )
        {
            std::vector<double> y;
            auto * f = TFile::Open( Form( "%s/unfolding_hists_AA_cent_%d_r03_%s.root", ( dir.empty() ? alldir : dir ).c_str(), c, var.c_str() ) );
            if ( !f || f -> IsZombie() ) return y;
            auto * hf = (TH1 *) f -> Get( Form( "h_flat_unfold_pt1pt2_%d", it ) );
            if ( !hf ) { f -> Close(); return y; }
            TH2D h2( "h2_tmp", "", nbins, ptb.data(), nbins, ptb.data() );
            h2.SetDirectory( nullptr );
            for ( int ib = 0; ib < nbins * nbins; ++ib ) h2.SetBinContent( h2.GetBin( ib / nbins + 1, ib % nbins + 1 ), hf -> GetBinContent( ib + 1 ) );
            TH1D hx( "hx_tmp", "", nbins, xjb.data() );
            hx.SetDirectory( nullptr );
            histo_opps::project_xj( &h2, &hx, nbins, wlo, whi, sub_bin, nbins - 2 );
            f -> Close();
            y.assign( nx, 0. );
            double sum = 0;
            for ( int b = 1; b <= nbins; ++b )
            {
                const double x = hx.GetBinCenter( b );
                const int bc = hcorr -> FindBin( x );
                if ( x < 0.28 || x > 1.0 || bc < 1 || bc > nx ) continue;
                y[bc - 1] = hx.GetBinContent( b ) * ( corrected ? hcorr -> GetBinContent( bc ) : 1. );
                sum += y[bc - 1];
            }
            if ( sum <= 0 ) { y.clear(); return y; }
            for ( auto & v : y ) v /= sum;
            return y;
        };
        for ( int a = 0; a < 2; ++a )
        {
            const auto yn = load( "nominal", a == 1 ), yi = load( "INCLUSIVE", a == 1 ), ye = load( "nominal", a == 1, noeffdir );
            if ( yn.empty() || yi.empty() || ye.empty() ) { std::cout << "proj_correction_v11 - cannot read nominal / INCLUSIVE / NOEFF of class " << c << std::endl; return 1; }
            double dmax = 0, mn = 0, mi = 0, me = 0;
            rel[c][a].assign( nx, 0. ); rel_inc[c][a].assign( nx, 0. ); rel_eff[c][a].assign( nx, 0. );
            for ( int b = 0; b < nx; ++b )
            {
                dmax = std::max( dmax, std::fabs( yn[b] / hcorr -> GetBinWidth( b + 1 ) / href[a] -> GetBinContent( b + 1 ) - 1 ) );
                rel_inc[c][a][b] = 100. * std::fabs( yi[b] / yn[b] - 1 ); rel_eff[c][a][b] = 100. * std::fabs( ye[b] / yn[b] - 1 );
                rel[c][a][b] = std::min( rel_inc[c][a][b], rel_eff[c][a][b] );
                mn += yn[b] * hcorr -> GetBinCenter( b + 1 ); mi += yi[b] * hcorr -> GetBinCenter( b + 1 ); me += ye[b] * hcorr -> GetBinCenter( b + 1 );
            }
            std::cout << "class " << c << ( a ? " after" : " before" ) << ": nominal vs v9, largest relative difference " << dmax << std::endl;
            if ( dmax > 2e-3 ) { std::cout << "proj_correction_v11 - the nominal does not reproduce v9" << std::endl; return 1; }
            dmean_inc[c][a] = std::fabs( mi - mn ); dmean_eff[c][a] = std::fabs( me - mn ); dmean[c][a] = std::min( dmean_inc[c][a], dmean_eff[c][a] ); mean_incl[c][a] = mi; mean_nom[c][a] = mn;
        }
    }

    auto q = []( double a, double b ) { return std::sqrt( a * a + b * b ); };
    // class and before / after of an object name; -1 if it is not an Au+Au total
    auto parse = []( const std::string & n, const std::string & stem, int & c, int & a )
    {
        if ( n.rfind( stem, 0 ) != 0 ) return false;
        std::string r = n.substr( stem.size() );
        a = 1;
        if ( r.rfind( "before_", 0 ) == 0 ) { a = 0; r = r.substr( 7 ); }
        else if ( r.rfind( "after_", 0 ) == 0 ) { r = r.substr( 6 ); }
        if ( r.size() != 5 || r.rfind( "cent", 0 ) != 0 ) return false;
        c = r[4] - '0';
        return c >= 0 && c < 4;
    };
    std::map<std::string, double> newsys;
    auto copy = [&]( TFile * fin, const std::string & outname, bool projfile )
    {
        auto * fo = TFile::Open( outname.c_str(), "CREATE" );
        if ( !fo || fo -> IsZombie() ) return false;
        for ( auto * ko : *fin -> GetListOfKeys() )
        {
            auto * k = (TKey *) ko;
            const std::string n = k -> GetName();
            auto * o = k -> ReadObj();
            int c = -1, a = 1;
            fo -> cd();
            if ( parse( n, "h_rel_tot_", c, a ) )
            {
                auto * h = (TH1 *) o;
                for ( int b = 1; b <= h -> GetNbinsX(); ++b ) h -> SetBinContent( b, q( h -> GetBinContent( b ), rel[c][a][b - 1] ) );
                h -> Write( n.c_str() );
            }
            else if ( parse( n, "g_sys_", c, a ) )
            {
                auto * g = (TGraphAsymmErrors *) o;
                for ( int i = 0; i < g -> GetN(); ++i )
                {
                    const double e = 0.01 * rel[c][a][i] * g -> GetPointY( i );
                    g -> SetPointEYlow( i, q( g -> GetErrorYlow( i ), e ) ); g -> SetPointEYhigh( i, q( g -> GetErrorYhigh( i ), e ) );
                }
                g -> Write( n.c_str() );
            }
            else if ( parse( n, "mean_sys_low_", c, a ) || parse( n, "mean_sys_high_", c, a ) || parse( n, "mean_sys_", c, a ) )
            {
                const double v = q( ( (TParameter<double> *) o ) -> GetVal(), dmean[c][a] );
                TParameter<double>( n.c_str(), v ).Write();
                newsys[ ( projfile ? "proj:" : "sys:" ) + n ] = v;
            }
            else o -> Write( n.c_str() );
        }
        for ( int c = 0; c < 4; ++c )
        {
            for ( int a = projfile ? 0 : 1; a < 2; ++a )
            {
                const std::string hn = projfile ? Form( "h_rel_inclusive_%s_cent%d", a ? "after" : "before", c ) : Form( "h_rel_inclusive_cent%d", c );
                auto * hc = (TH1 *) fp -> Get( Form( "h_rel_tot_after_cent%d", c ) );
                auto * h = (TH1 *) hc -> Clone( hn.c_str() );
                h -> SetDirectory( nullptr );
                for ( int b = 1; b <= h -> GetNbinsX(); ++b ) { h -> SetBinContent( b, rel[c][a][b - 1] ); h -> SetBinError( b, 0 ); }
                h -> Write( hn.c_str() );
            }
            for ( int a = projfile ? 0 : 1; a < 2; ++a )
            {
                for ( int w = 0; w < 2; ++w )
                {
                    const std::string hn = Form( "h_rel_%s_%scent%d", w ? "effcorr" : "inclusive_unlimited", projfile ? ( a ? "after_" : "before_" ) : "", c );
                    auto * h = (TH1 *) ( (TH1 *) fp -> Get( Form( "h_rel_tot_after_cent%d", c ) ) ) -> Clone( hn.c_str() );
                    h -> SetDirectory( nullptr );
                    for ( int b = 1; b <= h -> GetNbinsX(); ++b ) { h -> SetBinContent( b, ( w ? rel_eff : rel_inc )[c][a][b - 1] ); h -> SetBinError( b, 0 ); }
                    h -> Write( hn.c_str() );
                }
            }
            TParameter<double>( Form( "mean_inclusive_unlimited_cent%d", c ), dmean_inc[c][1] ).Write(); TParameter<double>( Form( "mean_effcorr_cent%d", c ), dmean_eff[c][1] ).Write();
            TParameter<double>( Form( "mean_inclusive_cent%d", c ), dmean[c][1] ).Write();
            if ( projfile ) TParameter<double>( Form( "mean_inclusive_before_cent%d", c ), dmean[c][0] ).Write();
        }
        fo -> Close();
        return true;
    };
    if ( !copy( fs, outdir + "/unfold_sys_v3_projcorr.root", false ) || !copy( fp, outdir + "/proj_correction_v11.root", true ) ) { std::cout << "proj_correction_v11 - cannot write into " << outdir << std::endl; return 1; }
    gSystem -> Exec( ( "cp -n " + v9dir + "/pp_final_hists_aajes_projcorr.root " + outdir + "/" ).c_str() );

    const char * cname[4] = { "0-10 %", "10-30 %", "30-50 %", "50-90 %" };
    std::ofstream txt( outdir + "/proj_correction_v11.txt" );
    txt << "# proj_correction_v11.C: recipe v11 = recipe v9 (+) inclusive term limited by the size of the efficiency correction, Au+Au only; p+p, central values and stat as v9\n"
        << "# v9 files: " << v9dir << "; runs: " << alldir << "\n"
        << "# term = min( |INCLUSIVE / nominal - 1|, |NOEFF / nominal - 1| ) per x_J bin [%] (nominal binning correction), same on <x_J>; NOEFF: " << noeffdir << "\n";
    for ( int c = 0; c < 4; ++c )
    {
        auto * pm = (TParameter<double> *) fp -> Get( Form( "mean_after_cent%d", c ) );
        auto * ps9 = (TParameter<double> *) fp -> Get( Form( "mean_sys_high_after_cent%d", c ) );
        auto * pst = (TParameter<double> *) fp -> Get( Form( "mean_stat_after_cent%d", c ) );
        auto * h9 = (TH1 *) fp -> Get( Form( "h_rel_tot_after_cent%d", c ) );
        txt << "\nAu+Au " << cname[c] << Form( ": <x_J> %.4f +- %.4f (stat) +- %.4f (sys v11) | sys v9 %.4f | term %.4f = min( inclusive %.4f, efficiency correction %.4f )",
                                              pm -> GetVal(), pst -> GetVal(), q( ps9 -> GetVal(), dmean[c][1] ), ps9 -> GetVal(), dmean[c][1], dmean_inc[c][1], dmean_eff[c][1] ) << "\n";
        txt << "  x_J bin        total v9  term  total v11   (inclusive unlimited, efficiency correction)\n";
        for ( int b = 1; b <= h9 -> GetNbinsX(); ++b )
            txt << Form( "  %.3f-%.3f   %7.1f   %7.1f   %7.1f     %7.1f  %7.1f\n", h9 -> GetBinLowEdge( b ), h9 -> GetBinLowEdge( b + 1 ), h9 -> GetBinContent( b ), rel[c][1][b - 1],
                         q( h9 -> GetBinContent( b ), rel[c][1][b - 1] ), rel_inc[c][1][b - 1], rel_eff[c][1][b - 1] );
    }
    txt.close();
    for ( const auto & kv : newsys ) std::cout << kv.first << " " << kv.second << std::endl;
    std::cout << "Wrote " << outdir << "/{unfold_sys_v3_projcorr.root,proj_correction_v11.root,proj_correction_v11.txt}" << std::endl;
    return 0;
}
#endif
