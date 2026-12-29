#ifndef _PROJ_CORRECTION_V14_C_
#define _PROJ_CORRECTION_V14_C_
// proj_correction_v14.C (2026-12-29): systematic recipe v14 = recipe v13 with two terms replaced (T. Mengel, 2026-12-29):
//   (1) comb non-closure: the closure on PYTHIA embedded into minimum-bias data remade with separate jet scales for PYTHIA-matched jets
//       (1.37) and background jets (1.55) (overlay_closure_fill_v2.C; runs OVLMIXUP / OVLMIXDN) in place of the single-scale closure
//       (OVLUP / OVLDN of v13); term = max(|up|, |down|) against the nominal, as in v13;
//   (2) sub-leading efficiency: a DIRECT term in place of the inclusive selection. The ratio kappa of the true efficiency measured with
//       PYTHIA dijets embedded into minimum-bias data to the Poisson efficiency of the analysis is taken out of the corrected yield where
//       kappa > 1, with the full chain rerun, in two evaluations (EFFK: Poisson efficiency of the analysis; EFFKOWN: Poisson efficiency
//       from the background jets of the embedded events); term = the larger of the two |changes| against the nominal, symmetric.
//       The inclusive selection becomes a cross check. The term is stored under the old names h_rel_inclusive_* / mean_inclusive_* (read
//       by the plot macros) and also as h_rel_efficiency_* / mean_efficiency_*.
// The variation runs use the nominal binning correction of the class ("after"); "before" is the ratio of the uncorrected projections.
// Totals: tot^2 -> tot^2 - nc_old^2 + nc_new^2 - incl_old^2 + eff_new^2 (and comb^2 -> comb^2 - nc_old^2 + nc_new^2), per x_J bin and
// on <x_J>. Everything else is copied from the v13 files. p+p is not touched here (its MBD efficiency correction: pp_mbd_apply_v1.C).
// Inputs : <config> binning_AA.config of final_v2; <nomdir>, <updir>, <dndir>, <eff1dir>, <eff2dir> unfolding_hists directories
//          (files unfolding_hists_AA_cent_<c>_r03_nominal.root); <v13dir> with unfold_sys_v3_projcorr.root and proj_correction_v13.root.
// Outputs: <outdir>/unfold_sys_v3_projcorr.root, proj_correction_v14.root, proj_correction_v14.txt, mean_xj.txt
//   root -l -b -q 'proj_correction_v14.C("<config>","<nomdir>","<updir>","<dndir>","<eff1dir>","<eff2dir>","<v13dir>","<outdir>")'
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

int proj_correction_v14( const std::string & config
                       , const std::string & nomdir
                       , const std::string & updir
                       , const std::string & dndir
                       , const std::string & eff1dir
                       , const std::string & eff2dir
                       , const std::string & v13dir
                       , const std::string & outdir = "plots/proj_correction_v14" )
{
    read_binning rb( config.c_str() );
    const int nbins = rb.get_nbins(), it = rb.get_bayes_iterations() - 1;
    float fpt[ 64 ], fxj[ 64 ];
    rb.get_pt_bins( fpt );
    rb.get_xj_bins( fxj );
    const int sub_bin = rb.get_measure_subleading_bin(), wlo = rb.get_measure_region( 1 ), whi = rb.get_measure_region( 2 );
    std::vector< double > ptb( nbins + 1 ), xjb( nbins + 1 );
    for ( int i = 0; i <= nbins; ++i ) { ptb[ i ] = fpt[ i ]; xjb[ i ] = fxj[ i ]; }

    auto * fs = TFile::Open( ( v13dir + "/unfold_sys_v3_projcorr.root" ).c_str() );
    auto * fp = TFile::Open( ( v13dir + "/proj_correction_v13.root" ).c_str() );
    if ( !fs || fs -> IsZombie() || !fp || fp -> IsZombie() ) { std::cout << "proj_correction_v14 - cannot open the v12 files in " << v13dir << std::endl; return 1; }
    gSystem -> Exec( ( "mkdir -p " + outdir ).c_str() );
    if ( !gSystem -> AccessPathName( ( outdir + "/proj_correction_v14.root" ).c_str() ) ) { std::cout << "proj_correction_v14 - " << outdir << " holds a result already, not overwritten" << std::endl; return 1; }
    auto par = [ & ]( TFile * f, const std::string & n ) { auto * p = dynamic_cast< TParameter< double > * >( f -> Get( n.c_str() ) ); return p ? p -> GetVal() : -1.0; };

    // new and old non-closure term per class: [0] before, [1] after the correction; per bin in %, on <x_J> absolute
    std::vector< double > rnew[ 4 ][ 2 ], rold[ 4 ][ 2 ];
    double mnew[ 4 ], mold[ 4 ], msh[ 4 ][ 2 ];
    std::vector< double > enew[ 4 ][ 2 ], eold[ 4 ][ 2 ];   // efficiency term (new) and inclusive term (old)
    double menew[ 4 ], meold[ 4 ], mesh[ 4 ][ 2 ];
    for ( int c = 0; c < 4; ++c )
    {
        auto * hcorr = dynamic_cast< TH1 * >( fp -> Get( Form( "h_corr_nominal_cent%d", c ) ) );
        TH1 * href[ 2 ] = { dynamic_cast< TH1 * >( fp -> Get( Form( "h_xj_before_cent%d", c ) ) ), dynamic_cast< TH1 * >( fp -> Get( Form( "h_xj_after_cent%d", c ) ) ) };
        TH1 * hold[ 2 ] = { dynamic_cast< TH1 * >( fp -> Get( Form( "h_rel_combnc_before_cent%d", c ) ) ), dynamic_cast< TH1 * >( fp -> Get( Form( "h_rel_combnc_after_cent%d", c ) ) ) };
        mold[ c ] = par( fp, Form( "mean_combnc_cent%d", c ) );
        TH1 * hiold[ 2 ] = { dynamic_cast< TH1 * >( fp -> Get( Form( "h_rel_inclusive_before_cent%d", c ) ) ), dynamic_cast< TH1 * >( fp -> Get( Form( "h_rel_inclusive_after_cent%d", c ) ) ) };
        meold[ c ] = par( fp, Form( "mean_inclusive_cent%d", c ) );
        if ( !hiold[ 0 ] || !hiold[ 1 ] || meold[ c ] < 0 ) { std::cout << "proj_correction_v14 - missing inclusive objects of class " << c << std::endl; return 1; }
        if ( !hcorr || !href[ 0 ] || !href[ 1 ] || !hold[ 0 ] || !hold[ 1 ] || mold[ c ] < 0 ) { std::cout << "proj_correction_v14 - missing v12 objects of class " << c << std::endl; return 1; }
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
            const auto y1 = load( eff1dir, a == 1 ), y2 = load( eff2dir, a == 1 );
            if ( y1.empty() || y2.empty() ) { std::cout << "proj_correction_v14 - cannot read the efficiency runs of class " << c << std::endl; return 1; }
            double m1 = 0, m2 = 0;
            enew[ c ][ a ].assign( nx, 0. ); eold[ c ][ a ].assign( nx, 0. );
            if ( yn.empty() || yu.empty() || yd.empty() ) { std::cout << "proj_correction_v14 - cannot read nominal / OVLUP / OVLDN of class " << c << std::endl; return 1; }
            double dmax = 0, mn = 0, mu = 0, md = 0;
            rnew[ c ][ a ].assign( nx, 0. ); rold[ c ][ a ].assign( nx, 0. );
            for ( int b = 0; b < nx; ++b )
            {
                dmax = std::max( dmax, std::fabs( yn[ b ] / hcorr -> GetBinWidth( b + 1 ) / href[ a ] -> GetBinContent( b + 1 ) - 1 ) );
                rnew[ c ][ a ][ b ] = 100. * std::max( std::fabs( yu[ b ] / yn[ b ] - 1 ), std::fabs( yd[ b ] / yn[ b ] - 1 ) );
                rold[ c ][ a ][ b ] = hold[ a ] -> GetBinContent( b + 1 );
                enew[ c ][ a ][ b ] = 100. * std::max( std::fabs( y1[ b ] / yn[ b ] - 1 ), std::fabs( y2[ b ] / yn[ b ] - 1 ) );
                eold[ c ][ a ][ b ] = hiold[ a ] -> GetBinContent( b + 1 );
                m1 += y1[ b ] * hcorr -> GetBinCenter( b + 1 ); m2 += y2[ b ] * hcorr -> GetBinCenter( b + 1 );
                mn += yn[ b ] * hcorr -> GetBinCenter( b + 1 ); mu += yu[ b ] * hcorr -> GetBinCenter( b + 1 ); md += yd[ b ] * hcorr -> GetBinCenter( b + 1 );
            }
            std::cout << "class " << c << ( a ? " after" : " before" ) << ": nominal vs stored, largest relative difference " << dmax << std::endl;
            if ( dmax > 2e-3 ) { std::cout << "proj_correction_v14 - the nominal does not reproduce the stored result" << std::endl; return 1; }
            if ( a == 1 ) { mnew[ c ] = std::max( std::fabs( mu - mn ), std::fabs( md - mn ) ); msh[ c ][ 0 ] = mu - mn; msh[ c ][ 1 ] = md - mn; }
            if ( a == 1 ) { menew[ c ] = std::max( std::fabs( m1 - mn ), std::fabs( m2 - mn ) ); mesh[ c ][ 0 ] = m1 - mn; mesh[ c ][ 1 ] = m2 - mn; }
        }
    }
    auto swap = []( double old_tot, double nc_old, double nc_new ) { return std::sqrt( std::max( 0.0, old_tot * old_tot - nc_old * nc_old + nc_new * nc_new ) ); };
    auto swap2 = [ & ]( double old_tot, double nc_old, double nc_new, double i_old, double e_new ) { return std::sqrt( std::max( 0.0, old_tot * old_tot - nc_old * nc_old + nc_new * nc_new - i_old * i_old + e_new * e_new ) ); };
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
            if ( parse( n, "h_rel_tot_", c, a ) )
            {
                auto * h = dynamic_cast< TH1 * >( o );
                for ( int b = 1; b <= h -> GetNbinsX() && b <= static_cast< int >( rnew[ c ][ a ].size() ); ++b ) { h -> SetBinContent( b, swap2( h -> GetBinContent( b ), rold[ c ][ a ][ b - 1 ], rnew[ c ][ a ][ b - 1 ], eold[ c ][ a ][ b - 1 ], enew[ c ][ a ][ b - 1 ] ) ); }
                h -> Write( n.c_str() );
            }
            else if ( parse( n, "h_rel_comb_", c, a ) )
            {
                auto * h = dynamic_cast< TH1 * >( o );
                for ( int b = 1; b <= h -> GetNbinsX() && b <= static_cast< int >( rnew[ c ][ a ].size() ); ++b ) { h -> SetBinContent( b, swap( h -> GetBinContent( b ), rold[ c ][ a ][ b - 1 ], rnew[ c ][ a ][ b - 1 ] ) ); }
                h -> Write( n.c_str() );
            }
            else if ( parse( n, "h_rel_inclusive_", c, a ) )
            {
                auto * h = dynamic_cast< TH1 * >( o );
                for ( int b = 1; b <= h -> GetNbinsX(); ++b ) { h -> SetBinContent( b, enew[ c ][ a ][ b - 1 ] ); }
                h -> Write( n.c_str() );
                std::string ne = n; ne.replace( ne.find( "inclusive" ), 9, "efficiency" );
                h -> Write( ne.c_str() );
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
                    g -> SetPointEYlow( i, swap2( g -> GetErrorYlow( i ), s * rold[ c ][ a ][ i ], s * rnew[ c ][ a ][ i ], s * eold[ c ][ a ][ i ], s * enew[ c ][ a ][ i ] ) );
                    g -> SetPointEYhigh( i, swap2( g -> GetErrorYhigh( i ), s * rold[ c ][ a ][ i ], s * rnew[ c ][ a ][ i ], s * eold[ c ][ a ][ i ], s * enew[ c ][ a ][ i ] ) );
                }
                g -> Write( n.c_str() );
            }
            else if ( parse( n, "mean_sys_low_", c, a ) || parse( n, "mean_sys_high_", c, a ) || parse( n, "mean_sys_", c, a ) )
            {
                TParameter< double >( n.c_str(), swap2( dynamic_cast< TParameter< double > * >( o ) -> GetVal(), mold[ c ], mnew[ c ], meold[ c ], menew[ c ] ) ).Write();
            }
            else if ( parse( n, "mean_comb_", c, a ) )
            {
                TParameter< double >( n.c_str(), swap( dynamic_cast< TParameter< double > * >( o ) -> GetVal(), mold[ c ], mnew[ c ] ) ).Write();
            }
            else if ( parse( n, "mean_inclusive_", c, a ) )
            {
                TParameter< double >( n.c_str(), menew[ c ] ).Write(); TParameter< double >( Form( "mean_efficiency_cent%d", c ), menew[ c ] ).Write();
            }
            else if ( parse( n, "mean_combnc_", c, a ) ) { TParameter< double >( n.c_str(), mnew[ c ] ).Write(); }
            else { o -> Write( n.c_str() ); }
        }
        fo -> Close();
        return true;
    };
    if ( !copy( fs, outdir + "/unfold_sys_v3_projcorr.root" ) || !copy( fp, outdir + "/proj_correction_v14.root" ) ) { std::cout << "proj_correction_v14 - cannot write into " << outdir << std::endl; return 1; }

    const char * cname[ 4 ] = { "0-10 %", "10-30 %", "30-50 %", "50-90 %" };
    auto * fn = TFile::Open( ( outdir + "/unfold_sys_v3_projcorr.root" ).c_str() );
    auto * fs2 = TFile::Open( ( v13dir + "/unfold_sys_v3_projcorr.root" ).c_str(), "READ" );   // unmodified v13 values for the table
    std::ofstream txt( outdir + "/proj_correction_v14.txt" ), mtx( outdir + "/mean_xj.txt" );
    txt << "# proj_correction_v14.C: recipe v14 = v13 with the comb non-closure from the mixed-scale embedded-data closure (OVLMIXUP / OVLMIXDN) and the\n"
        << "# direct sub-leading efficiency term (larger of EFFK, EFFKOWN) in place of the inclusive selection\n"
        << "# runs: " << updir << " , " << dndir << " , " << eff1dir << " , " << eff2dir << "\n";
    mtx << "# <x_J> over 0.28 < x_J < 1, truth leading jet 30-43.2 GeV, after the binning correction; recipe v14\n"
        << "# stat = toy spread (200 data toys with the prior per toy, 100 response toys per method)\n"
        << "# sys = JES (+) JER (+) comb (+) unfolding (+) method (+) efficiency\n"
        << "#   unfolding = max(prior update, closure, iterations); comb = level, v22, v33, sideband range (+) non-closure on PYTHIA embedded into minimum-bias data (separate jet scales)\n"
        << "#   JES = larger of the +-2.6 % shifts (+) residual Au+Au correction set to unity below 25 GeV; efficiency = direct term (true / Poisson efficiency from embedded data, larger of two evaluations)\n"
        << "class     <x_J>   stat    sys    | JES    JER    comb   (non-closure) unfolding (prior-update closure iterations) method efficiency | sys v13\n";
    for ( int c = 0; c < 4; ++c )
    {
        auto * h13 = dynamic_cast< TH1 * >( fs2 -> Get( Form( "h_rel_tot_cent%d", c ) ) ); auto * h14 = dynamic_cast< TH1 * >( fn -> Get( Form( "h_rel_tot_cent%d", c ) ) );
        txt << "\nAu+Au " << cname[ c ] << Form( ": <x_J> %.4f +- %.4f (stat) +- %.4f (sys v14) | sys v13 %.4f | non-closure %.4f -> %.4f (up %+.4f, down %+.4f) | inclusive %.4f -> efficiency %.4f (EFFK %+.4f, EFFKOWN %+.4f)\n",
                                                par( fs2, Form( "mean_cent%d", c ) ), par( fs2, Form( "mean_stat_cent%d", c ) ), par( fn, Form( "mean_sys_cent%d", c ) ), par( fs2, Form( "mean_sys_cent%d", c ) ),
                                                mold[ c ], mnew[ c ], msh[ c ][ 0 ], msh[ c ][ 1 ], meold[ c ], menew[ c ], mesh[ c ][ 0 ], mesh[ c ][ 1 ] );
        txt << "  x_J bin        non-closure v13 -> v14 | inclusive -> efficiency | total v13 -> v14   [%]\n";
        for ( int b = 1; b <= h13 -> GetNbinsX(); ++b )
        {
            if ( h13 -> GetBinContent( b ) <= 0 ) { continue; }
            txt << Form( "  %.3f-%.3f      %6.1f -> %6.1f     |   %6.1f -> %6.1f      | %6.1f -> %6.1f\n", h13 -> GetBinLowEdge( b ), h13 -> GetBinLowEdge( b + 1 ), rold[ c ][ 1 ][ b - 1 ], rnew[ c ][ 1 ][ b - 1 ],
                         eold[ c ][ 1 ][ b - 1 ], enew[ c ][ 1 ][ b - 1 ], h13 -> GetBinContent( b ), h14 -> GetBinContent( b ) );
        }
        mtx << Form( "%-9s %.4f  %.4f  %.4f | %.4f %.4f %.4f (%.4f)      %.4f    (%.4f       %.4f  %.4f)     %.4f %.4f     | %.4f\n", cname[ c ], par( fs2, Form( "mean_cent%d", c ) ), par( fs2, Form( "mean_stat_cent%d", c ) ),
                     par( fn, Form( "mean_sys_cent%d", c ) ), par( fs2, Form( "mean_jes_cent%d", c ) ), par( fs2, Form( "mean_jer_cent%d", c ) ), par( fn, Form( "mean_comb_cent%d", c ) ), mnew[ c ], par( fs2, Form( "mean_unfolding_cent%d", c ) ),
                     par( fs2, Form( "mean_prior_update_cent%d", c ) ), par( fs2, Form( "mean_closure_cent%d", c ) ), par( fs2, Form( "mean_iterations_cent%d", c ) ), par( fs2, Form( "mean_method_cent%d", c ) ), menew[ c ],
                     par( fs2, Form( "mean_sys_cent%d", c ) ) );
    }
    mtx << "p+p       see pp/ (MBD efficiency correction applied by pp_mbd_apply_v1.C; systematic terms as before: JES 0.0038, JER 0.0050, method 0.0022, iterations 0.0061)\n";
    txt.close(); mtx.close();
    std::cout << "Wrote " << outdir << "/{unfold_sys_v3_projcorr.root,proj_correction_v14.root,proj_correction_v14.txt,mean_xj.txt}" << std::endl;
    return 0;
}
#endif
