#ifndef _PROJ_CORRECTION_V13_C_
#define _PROJ_CORRECTION_V13_C_
// proj_correction_v13.C (2026-12-29): systematic recipe v13 = recipe v12 (one unfolding term) with the non-closure part of the
// combinatoric term taken from PYTHIA jets embedded into minimum-bias Au+Au DATA instead of HIJING (T. Mengel, 2026-12-29: "We should
// use the embedded PYTHIA into min bias data for the non-closure combinatoric term"; "Yes put it in final when it's done").
// The variation: subtracted yield x (1 +- delta), delta = max(|1 - S/MM|, its statistical error) of overlay_closure_ana_v3.C in two
// groups of sub-leading bins (below 14.5 GeV; 14.5 GeV and above) and two leading ranges, run through the whole chain
// (configs/unfolding_ncorr_v1/{OVLUP,OVLDN}, condor/analysis/final_v2_ncorr_v4.job). The term is max(|OVLUP|, |OVLDN|) relative to the
// nominal, per x_J bin of the unit-area distribution and on <x_J>. The variation runs have no finer unfoldings of their own, so
// "after" uses the nominal binning correction of the class for both (as the cross checks of the note); "before" is the ratio of the
// uncorrected projections. It REPLACES the HIJING non-closure (h_rel_combnc_*, max(|COMBPT2Up|, |COMBPT2Dn|)) inside the combinatoric
// component: comb^2 -> comb^2 - nc_old^2 + nc_new^2, and the total likewise. Everything else is copied from the v12 files.
// Inputs : <config> binning_AA.config of final_v2; <nomdir> unfolding_hists directory of the nominal run; <updir>, <dndir> the
//          unfolding_hists directories of OVLUP and OVLDN (files unfolding_hists_AA_cent_<c>_r03_nominal.root); <v12dir> with
//          unfold_sys_v3_projcorr.root and proj_correction_v12.root.
// Outputs: <outdir>/unfold_sys_v3_projcorr.root, proj_correction_v13.root, proj_correction_v13.txt, mean_xj.txt
//   root -l -b -q 'proj_correction_v13.C("<config>","<nomdir>","<updir>","<dndir>","<v12dir>","<outdir>")'
#include <dijetana/read_binning.h>
#include <dijetana/histo_opps.h>

#include <TFile.h>
#include <TGraphAsymmErrors.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TKey.h>
#include <TParameter.h>
#include <TSystem.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

int proj_correction_v13( const std::string & config
                       , const std::string & nomdir
                       , const std::string & updir
                       , const std::string & dndir
                       , const std::string & v12dir
                       , const std::string & outdir = "plots/proj_correction_v13" )
{
    read_binning rb( config.c_str() );
    const int nbins = rb.get_nbins(), it = rb.get_bayes_iterations() - 1;
    float fpt[ 64 ], fxj[ 64 ];
    rb.get_pt_bins( fpt );
    rb.get_xj_bins( fxj );
    const int sub_bin = rb.get_measure_subleading_bin(), wlo = rb.get_measure_region( 1 ), whi = rb.get_measure_region( 2 );
    std::vector< double > ptb( nbins + 1 ), xjb( nbins + 1 );
    for ( int i = 0; i <= nbins; ++i ) { ptb[ i ] = fpt[ i ]; xjb[ i ] = fxj[ i ]; }

    auto * fs = TFile::Open( ( v12dir + "/unfold_sys_v3_projcorr.root" ).c_str() );
    auto * fp = TFile::Open( ( v12dir + "/proj_correction_v12.root" ).c_str() );
    if ( !fs || fs -> IsZombie() || !fp || fp -> IsZombie() ) { std::cout << "proj_correction_v13 - cannot open the v12 files in " << v12dir << std::endl; return 1; }
    gSystem -> Exec( ( "mkdir -p " + outdir ).c_str() );
    if ( !gSystem -> AccessPathName( ( outdir + "/proj_correction_v13.root" ).c_str() ) ) { std::cout << "proj_correction_v13 - " << outdir << " holds a result already, not overwritten" << std::endl; return 1; }
    auto par = [ & ]( TFile * f, const std::string & n ) { auto * p = dynamic_cast< TParameter< double > * >( f -> Get( n.c_str() ) ); return p ? p -> GetVal() : -1.0; };

    // new and old non-closure term per class: [0] before, [1] after the correction; per bin in %, on <x_J> absolute
    std::vector< double > rnew[ 4 ][ 2 ], rold[ 4 ][ 2 ];
    double mnew[ 4 ], mold[ 4 ], msh[ 4 ][ 2 ];
    for ( int c = 0; c < 4; ++c )
    {
        auto * hcorr = dynamic_cast< TH1 * >( fp -> Get( Form( "h_corr_nominal_cent%d", c ) ) );
        TH1 * href[ 2 ] = { dynamic_cast< TH1 * >( fp -> Get( Form( "h_xj_before_cent%d", c ) ) ), dynamic_cast< TH1 * >( fp -> Get( Form( "h_xj_after_cent%d", c ) ) ) };
        TH1 * hold[ 2 ] = { dynamic_cast< TH1 * >( fp -> Get( Form( "h_rel_combnc_before_cent%d", c ) ) ), dynamic_cast< TH1 * >( fp -> Get( Form( "h_rel_combnc_after_cent%d", c ) ) ) };
        mold[ c ] = par( fp, Form( "mean_combnc_cent%d", c ) );
        if ( !hcorr || !href[ 0 ] || !href[ 1 ] || !hold[ 0 ] || !hold[ 1 ] || mold[ c ] < 0 ) { std::cout << "proj_correction_v13 - missing v12 objects of class " << c << std::endl; return 1; }
        const int nx = hcorr -> GetNbinsX();
        auto load = [ & ]( const std::string & dir, bool corrected )
        {
            std::vector< double > y;
            auto * f = TFile::Open( Form( "%s/unfolding_hists_AA_cent_%d_r03_nominal.root", dir.c_str(), c ) );
            if ( !f || f -> IsZombie() ) { return y; }
            auto * hf = dynamic_cast< TH1 * >( f -> Get( Form( "h_flat_unfold_pt1pt2_%d", it ) ) );
            if ( !hf ) { f -> Close(); return y; }
            TH2D h2( "h2_tmp", "", nbins, ptb.data(), nbins, ptb.data() );
            h2.SetDirectory( nullptr );
            for ( int ib = 0; ib < nbins * nbins; ++ib ) { h2.SetBinContent( h2.GetBin( ib / nbins + 1, ib % nbins + 1 ), hf -> GetBinContent( ib + 1 ) ); }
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
                if ( x < 0.28 || x > 1.0 || bc < 1 || bc > nx ) { continue; }
                y[ bc - 1 ] = hx.GetBinContent( b ) * ( corrected ? hcorr -> GetBinContent( bc ) : 1. );
                sum += y[ bc - 1 ];
            }
            if ( sum <= 0 ) { y.clear(); return y; }
            for ( auto & v : y ) { v /= sum; }
            return y;
        };
        for ( int a = 0; a < 2; ++a )
        {
            const auto yn = load( nomdir, a == 1 ), yu = load( updir, a == 1 ), yd = load( dndir, a == 1 );
            if ( yn.empty() || yu.empty() || yd.empty() ) { std::cout << "proj_correction_v13 - cannot read nominal / OVLUP / OVLDN of class " << c << std::endl; return 1; }
            double dmax = 0, mn = 0, mu = 0, md = 0;
            rnew[ c ][ a ].assign( nx, 0. ); rold[ c ][ a ].assign( nx, 0. );
            for ( int b = 0; b < nx; ++b )
            {
                dmax = std::max( dmax, std::fabs( yn[ b ] / hcorr -> GetBinWidth( b + 1 ) / href[ a ] -> GetBinContent( b + 1 ) - 1 ) );
                rnew[ c ][ a ][ b ] = 100. * std::max( std::fabs( yu[ b ] / yn[ b ] - 1 ), std::fabs( yd[ b ] / yn[ b ] - 1 ) );
                rold[ c ][ a ][ b ] = hold[ a ] -> GetBinContent( b + 1 );
                mn += yn[ b ] * hcorr -> GetBinCenter( b + 1 ); mu += yu[ b ] * hcorr -> GetBinCenter( b + 1 ); md += yd[ b ] * hcorr -> GetBinCenter( b + 1 );
            }
            std::cout << "class " << c << ( a ? " after" : " before" ) << ": nominal vs stored, largest relative difference " << dmax << std::endl;
            if ( dmax > 2e-3 ) { std::cout << "proj_correction_v13 - the nominal does not reproduce the stored result" << std::endl; return 1; }
            if ( a == 1 ) { mnew[ c ] = std::max( std::fabs( mu - mn ), std::fabs( md - mn ) ); msh[ c ][ 0 ] = mu - mn; msh[ c ][ 1 ] = md - mn; }
        }
    }
    auto swap = []( double old_tot, double nc_old, double nc_new ) { return std::sqrt( std::max( 0.0, old_tot * old_tot - nc_old * nc_old + nc_new * nc_new ) ); };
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
    auto copy = [ & ]( TFile * fin, const std::string & outname )
    {
        auto * fo = TFile::Open( outname.c_str(), "CREATE" );
        if ( !fo || fo -> IsZombie() ) { return false; }
        for ( auto * ko : *fin -> GetListOfKeys() )
        {
            auto * k = dynamic_cast< TKey * >( ko );
            const std::string n = k -> GetName();
            auto * o = k -> ReadObj();
            int c = -1, a = 1;
            fo -> cd();
            if ( parse( n, "h_rel_tot_", c, a ) || parse( n, "h_rel_comb_", c, a ) )
            {
                auto * h = dynamic_cast< TH1 * >( o );
                for ( int b = 1; b <= h -> GetNbinsX() && b <= static_cast< int >( rnew[ c ][ a ].size() ); ++b ) { h -> SetBinContent( b, swap( h -> GetBinContent( b ), rold[ c ][ a ][ b - 1 ], rnew[ c ][ a ][ b - 1 ] ) ); }
                h -> Write( n.c_str() );
            }
            else if ( parse( n, "h_rel_combnc_", c, a ) )
            {
                auto * h = dynamic_cast< TH1 * >( o );
                for ( int b = 1; b <= h -> GetNbinsX(); ++b ) { h -> SetBinContent( b, rnew[ c ][ a ][ b - 1 ] ); }
                h -> Write( n.c_str() );
            }
            else if ( parse( n, "g_sys_", c, a ) )
            {
                auto * g = dynamic_cast< TGraphAsymmErrors * >( o );
                for ( int i = 0; i < g -> GetN(); ++i )
                {
                    const double s = 0.01 * g -> GetPointY( i );
                    g -> SetPointEYlow( i, swap( g -> GetErrorYlow( i ), s * rold[ c ][ a ][ i ], s * rnew[ c ][ a ][ i ] ) );
                    g -> SetPointEYhigh( i, swap( g -> GetErrorYhigh( i ), s * rold[ c ][ a ][ i ], s * rnew[ c ][ a ][ i ] ) );
                }
                g -> Write( n.c_str() );
            }
            else if ( parse( n, "mean_sys_low_", c, a ) || parse( n, "mean_sys_high_", c, a ) || parse( n, "mean_sys_", c, a ) || parse( n, "mean_comb_", c, a ) )
            {
                TParameter< double >( n.c_str(), swap( dynamic_cast< TParameter< double > * >( o ) -> GetVal(), mold[ c ], mnew[ c ] ) ).Write();
            }
            else if ( parse( n, "mean_combnc_", c, a ) ) { TParameter< double >( n.c_str(), mnew[ c ] ).Write(); }
            else { o -> Write( n.c_str() ); }
        }
        fo -> Close();
        return true;
    };
    if ( !copy( fs, outdir + "/unfold_sys_v3_projcorr.root" ) || !copy( fp, outdir + "/proj_correction_v13.root" ) ) { std::cout << "proj_correction_v13 - cannot write into " << outdir << std::endl; return 1; }
    gSystem -> Exec( ( "cp -n " + v12dir + "/pp_final_hists_aajes_projcorr.root " + outdir + "/ 2>/dev/null" ).c_str() );

    const char * cname[ 4 ] = { "0-10 %", "10-30 %", "30-50 %", "50-90 %" };
    auto * fn = TFile::Open( ( outdir + "/unfold_sys_v3_projcorr.root" ).c_str() );
    // the objects read from the v12 file were changed in memory by the copy above: read the v12 values for the table from a second handle
    auto * fs2 = TFile::Open( ( v12dir + "/unfold_sys_v3_projcorr.root" ).c_str(), "READ" );
    std::ofstream txt( outdir + "/proj_correction_v13.txt" ), mtx( outdir + "/mean_xj.txt" );
    txt << "# proj_correction_v13.C: recipe v13 = recipe v12 with the comb non-closure from PYTHIA embedded into minimum-bias data (OVLUP / OVLDN) in place of the HIJING non-closure\n"
        << "# runs: " << updir << " , " << dndir << "\n";
    mtx << "# <x_J> over 0.28 < x_J < 1, truth leading jet 30-43.2 GeV, after the binning correction; recipe v13\n"
        << "# stat = toy spread (200 data toys with the prior per toy, 100 response toys per method; p+p prior fixed)\n"
        << "# sys = JES (+) JER (+) comb (+) unfolding (+) method (+) inclusive\n"
        << "#   unfolding = max(prior update, closure, iterations); comb = level, v22, v33, sideband range (+) non-closure on PYTHIA embedded into minimum-bias data\n"
        << "#   JES = larger of the +-2.6 % shifts (+) residual Au+Au correction set to unity below 25 GeV; inclusive limited by the size of the efficiency correction\n"
        << "class     <x_J>   stat    sys    | JES    JER    comb   (non-closure) unfolding (prior-update closure iterations) method inclusive\n";
    for ( int c = 0; c < 4; ++c )
    {
        auto * h12 = dynamic_cast< TH1 * >( fs2 -> Get( Form( "h_rel_tot_cent%d", c ) ) ); auto * h13 = dynamic_cast< TH1 * >( fn -> Get( Form( "h_rel_tot_cent%d", c ) ) );
        auto * hc12 = dynamic_cast< TH1 * >( fs2 -> Get( Form( "h_rel_comb_cent%d", c ) ) ); auto * hc13 = dynamic_cast< TH1 * >( fn -> Get( Form( "h_rel_comb_cent%d", c ) ) );
        txt << "\nAu+Au " << cname[ c ] << Form( ": <x_J> %.4f +- %.4f (stat) +- %.4f (sys v13) | sys v12 %.4f | non-closure on <x_J>: embedded data %.4f (up %+.4f, down %+.4f), HIJING %.4f | comb %.4f -> %.4f\n",
                                                par( fs, Form( "mean_cent%d", c ) ), par( fs, Form( "mean_stat_cent%d", c ) ), par( fn, Form( "mean_sys_cent%d", c ) ), par( fs, Form( "mean_sys_cent%d", c ) ),
                                                mnew[ c ], msh[ c ][ 0 ], msh[ c ][ 1 ], mold[ c ], par( fs, Form( "mean_comb_cent%d", c ) ), par( fn, Form( "mean_comb_cent%d", c ) ) );
        txt << "  x_J bin        non-closure HIJING -> embedded | comb v12 -> v13 | total v12 -> v13   [%]\n";
        for ( int b = 1; b <= h12 -> GetNbinsX(); ++b )
        {
            if ( h12 -> GetBinContent( b ) <= 0 ) { continue; }
            txt << Form( "  %.3f-%.3f      %6.1f -> %6.1f          | %6.1f -> %6.1f | %6.1f -> %6.1f\n", h12 -> GetBinLowEdge( b ), h12 -> GetBinLowEdge( b + 1 ), rold[ c ][ 1 ][ b - 1 ], rnew[ c ][ 1 ][ b - 1 ],
                         hc12 -> GetBinContent( b ), hc13 -> GetBinContent( b ), h12 -> GetBinContent( b ), h13 -> GetBinContent( b ) );
        }
        mtx << Form( "%-9s %.4f  %.4f  %.4f | %.4f %.4f %.4f (%.4f)      %.4f    (%.4f       %.4f  %.4f)     %.4f %.4f\n", cname[ c ], par( fs, Form( "mean_cent%d", c ) ), par( fs, Form( "mean_stat_cent%d", c ) ),
                     par( fn, Form( "mean_sys_cent%d", c ) ), par( fs, Form( "mean_jes_cent%d", c ) ), par( fs, Form( "mean_jer_cent%d", c ) ), par( fn, Form( "mean_comb_cent%d", c ) ), mnew[ c ], par( fs, Form( "mean_unfolding_cent%d", c ) ),
                     par( fs, Form( "mean_prior_update_cent%d", c ) ), par( fs, Form( "mean_closure_cent%d", c ) ), par( fs, Form( "mean_iterations_cent%d", c ) ), par( fs, Form( "mean_method_cent%d", c ) ),
                     par( fs, Form( "mean_inclusive_cent%d", c ) ) );
    }
    mtx << "p+p       0.7747  0.0013  +0.0078 -0.0090 | JES 0.0038, JER 0.0050, method 0.0022, iterations 0.0061 (unchanged)\n";
    txt.close(); mtx.close();
    std::cout << "Wrote " << outdir << "/{unfold_sys_v3_projcorr.root,proj_correction_v13.root,proj_correction_v13.txt,mean_xj.txt}" << std::endl;
    return 0;
}
#endif
