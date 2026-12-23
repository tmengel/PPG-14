#ifndef _FORWARD_FIT_V1_C_
#define _FORWARD_FIT_V1_C_

// forward_fit_v1.C (2026-12-22): regularization-free cross check of the unfolded x_J, a FORWARD-FOLD FIT. Derived from forward_fold_v1.C
//          (response rebuilt from the PRIMER2 pieces, hypothesis weights by pT-bin separation, projections); the Bayes chain, the
//          iteration scan, the toys of the unfolding and the model comparison are dropped.
//
// Purpose: a parameterized truth is folded with the response and fitted to the reconstructed data, so neither a number of iterations
//          nor a prior update enters. One centrality class per call.
// Model  : the fold is linear in truth weights that depend only on the truth (pT1, pT2) bin. Templates A[l][d] = the fold
//          (build_resp(...).r, matched fills + fakes with a truth pair in the binning) of the simulation truth with weight 1 on the
//          truth cells of leading bin l and pT-bin separation d (x_J = 1.19951^-d) and 0 elsewhere; c = the fakes whose pair is outside
//          the binning (weight independent). reco = sum_{l,d} coeff(l, d) A[l][d] + n_fakeout c. Linearity is checked numerically
//          (FFIT LINEARITY: the fold of full hypothesis weight vectors against the sum of templates times weights).
//          Separations d = 0..7 feed the 7 x_J bins 0.28-1 of the measurement window (truth leading 30-43.2 GeV, sub-leading > 10.1
//          GeV): "inside the window". Parameters u_d0..u_d7 (inside), u_out (all d >= 8), n_fakeout (c), s_l<l> (one per truth leading
//          bin of the window), phi_fake (V1f only). coeff(l, d) = (d <= 7 ? u_d : u_out) x (l in the window ? s_l : 1). Values are
//          relative to the simulation as it is (all 1 = the simulation truth at the simulation normalization).
//   V1 : u_d0..u_d7 free; u_out = n_fakeout tied (one parameter = the overall normalization; the separations outside the window keep
//        the simulation's weight relative to it), s = 1. Fakes as in forward_fold_v1 for a hypothesis: fakes with a truth pair in the
//        binning carry their pair's weight, fakes outside the binning the overall normalization.
//   V2 : V1 with u_out free (separate from n_fakeout, which then normalizes only the fakes outside the binning).
//   V3 : V2 with s_l free for the truth leading bins of the window (pT1 marginal free; bilinear, Gauss-Newton). Dropped with a message
//        if the condition number of the normalized curvature matrix exceeds 1e6 or the fit does not converge.
//   V1f: V1 with the fakes as ONE template of fixed shape (the simulation's fakes, unweighted, inside and outside the binning) with a
//        free normalization phi_fake; the matched part on the templates as V1, u_out free as the normalization of the matched d >= 8.
//        The pT1 marginal of the simulation is NOT kept in V1, V2, V1f (forward_fold_v1 keeps it with a per-row factor, which is not
//        linear); the hypotheses of the closure test therefore lie in the model space of V3 only approximately and of V1 / V2 not.
// Spaces : (a) "pt1pt2" = the reco (pT1, pT2) half plane, every skim bin with pT2 bin <= pT1 bin and a data error > 0 (the bins of
//          forward_fold_v1's CPSEUDO chi2), diagonal data errors; the main result (overdetermined).
//          (b) "rxj" = the 7 reconstructed x_J yields of the window (the projection of h_rxj before the normalization). An off-diagonal
//          reco cell feeds two adjacent x_J bins, so the 7 yields are correlated: the chi2 uses their full statistical covariance
//          (linear propagation of the independent cell errors). 7 data against 9+ parameters is underdetermined, so in (b) only
//          u_d0..u_d6 are free and all other parameters are FIXED at the (a) fit of the same variant: exactly determined (ndf 0), a
//          reference. Its covariance ignores the fixed parameters; the toys refit (a) first and so include them.
// Truth  : x_J of the window (7 bins over 0.28-1, unit area over them, per unit x_J; truth leading 30-43.2 GeV, sub-leading > 10.1
//          GeV), the projection of the simulation truth (h_truth_flat_to_response) times the fitted weights, i.e. the projection BEFORE
//          the binning correction; covariance by linear propagation of the parameter covariance (not scaled by chi2/ndf). <x_J> from
//          bin centres as forward_fold_v1 (mean_of). Negative fitted weights are allowed and listed (FFIT NEGATIVE).
// Toys   : ntoys Gaussian fluctuations of the data cells (half plane), each refitted (a, then b), spread of <x_J> and of each bin.
// Closure: pseudo-data = fold of a known hypothesis, scaled to the data integral, NOT fluctuated, data errors: simtruth (weight 1),
//          modelspace (u_d = the pp separation weights, u_out = n_fakeout = u_d7, no row factor: exactly inside V1-V3, the code test),
//          pp and hybrid_tc145_wake built as forward_fold_v1 builds them (shape weights with the pT1 marginal kept).
//          FFIT CLOSURE: largest |fit / true - 1| over the 7 bins and the difference in <x_J>.
// Inputs : current directory = a run view of the chain (response_matrices/ PRIMER2 pieces, unfolding_hists/ data); ref_file = stored
//          unfolded result of the view (h_flat_unfold_pt1pt2_1 = 2 iterations, projected the same way: h_xj_unfolded_it2);
//          model_file (models_nagle_20261218.root) and pp_file (pp_final_hists_aajes.root) for the closure hypotheses.
// Outputs: <out>.root: h_fit_xj_<V>_<space> (truth x_J, covariance errors), h_fit_cov_*, h_fit_pull_*, h_fit_w_* (all parameters,
//          errors for the free ones), h_fit_rxj_* (fitted reco x_J yields), h_fit_xjtoy_* (toy mean and rms), h_rxj_data_yield,
//          h_tmpl_d<d> (templates summed over leading bins), h_xj_unfolded_it2, h_clos_*; TParameter<double> mean_*, mean_err_cov_*,
//          mean_err_toy_*, chi2_*, ndf_*, cond_*. <out>.txt: one block per variant (FFIT lines) next to the unfolded result.
// Usage  : cd <run view> && root -l -b -q '<copy>/forward_fit_v1.C+("<config>",<cent>,"<out>","<ref file>",200,20261222,"<models>","<pp>")'
//          ROOT_INCLUDE_PATH="${OFFLINE_MAIN}/rootmacros:${DIJET_ANA}/src/dijetana:${DIJET_ANA}/macros/analysis/crosschecks:${DIJET_ANA}/macros/analysis/unfolding:..."
//          (this order). Wrapper: condor/analysis/forward_fit_v1.sh.

#include "read_binning.h"
#include "histo_opps.h"

#include <TDecompChol.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TMatrixD.h>
#include <TMatrixDSym.h>
#include <TMatrixDSymEigen.h>
#include <TParameter.h>
#include <TRandom3.h>
#include <TSystem.h>
#include <TVectorD.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

int forward_fit_v1( const std::string & config     = "binning_AA.config"
                  , const int cent                 = 0
                  , const std::string & outfile    = "forward_fit"
                  , const std::string & ref_file   = ""
                  , const int ntoys                = 200
                  , const unsigned seed            = 20261222
                  , const std::string & model_file = ""
                  , const std::string & pp_file    = "" )
{
    read_binning rb( config.c_str() );
    const int nbins = rb.get_nbins();
    const int nb2 = nbins * nbins;
    const int mbins = rb.get_measure_bins();
    float ipt[ 64 ];
    float ixj[ 64 ];
    rb.get_pt_bins( ipt );
    rb.get_xj_bins( ixj );
    const int sub_bin = rb.get_measure_subleading_bin();
    std::vector< double > ptb( nbins + 1 );
    std::vector< double > xjb( nbins + 1 );
    for ( int i = 0; i <= nbins; ++i ) { ptb[ i ] = ipt[ i ]; xjb[ i ] = ixj[ i ]; }
    std::vector< int > mreg( mbins + 1 );
    for ( int r = 0; r <= mbins; ++r ) { mreg[ r ] = rb.get_measure_region( r ); }
    const int k_range = 1;   // measurement range 1: leading 30.0-43.2 GeV
    const int wlo = mreg[ k_range ];
    const int whi = mreg[ k_range + 1 ];
    if ( wlo < 0 || whi > nbins || whi <= wlo ) { std::cout << "bad window " << wlo << " " << whi << std::endl; return 1; }
    const std::string tag = Form( "AA_cent_%d_r03", cent );
    const int nx = 7;   // x_J bins of the result, 0.28-1: bins nbins - 7 .. nbins - 1 of the x_J axis; separations 0..7 feed them
    const double k_cond_max = 1e6;

    // ---- stored PRIMER2 pieces (as forward_fold_v1)
    auto * fr = TFile::Open( Form( "response_matrices/response_matrix_%s_PRIMER2_nominal.root", tag.c_str() ) );
    if ( !fr || fr -> IsZombie() ) { std::cout << "no PRIMER2 response in " << gSystem -> pwd() << std::endl; return 1; }
    auto * R     = dynamic_cast< TH2D * >( fr -> Get( "h_flat_response_pt1pt2" ) );
    auto * F     = dynamic_cast< TH2D * >( fr -> Get( "h_flat_fake_by_truth_pt1pt2" ) );
    auto * T     = dynamic_cast< TH1D * >( fr -> Get( "h_truth_flat_to_response_pt1pt2" ) );
    auto * Rr    = dynamic_cast< TH1D * >( fr -> Get( "h_reco_flat_to_response_pt1pt2" ) );
    auto * tmap  = dynamic_cast< TH1D * >( fr -> Get( "h_flat_truth_mapping" ) );
    auto * rmap  = dynamic_cast< TH1D * >( fr -> Get( "h_flat_reco_mapping" ) );
    if ( !R || !F || !T || !Rr || !tmap || !rmap ) { std::cout << "PRIMER2 file lacks the pieces" << std::endl; return 1; }
    for ( TH1 * h : std::vector< TH1 * >{ R, F, T, Rr, tmap, rmap } ) { h -> SetDirectory( nullptr ); }
    fr -> Close();
    int nreco = 0;
    int ntruth = 0;
    for ( int i = 1; i <= nb2; ++i )
    {
        nreco = std::max( nreco, static_cast< int >( rmap -> GetBinContent( i ) ) );
        ntruth = std::max( ntruth, static_cast< int >( tmap -> GetBinContent( i ) ) );
    }
    {
        double sref = 0;
        double sfill = 0;
        double sfake = 0;
        for ( int r = 0; r < nb2; ++r )
        {
            sref += Rr -> GetBinContent( r + 1 );
            for ( int j = 0; j < nb2; ++j ) { sfill += R -> GetBinContent( r + 1, j + 1 ); }
            for ( int k = 0; k <= nb2; ++k ) { sfake += F -> GetBinContent( r + 1, k + 1 ); }
        }
        const double ratio = ( sfake > 0 ? ( sref - sfill ) / sfake : 1.0 );
        if ( std::fabs( ratio - 0.5 ) < 0.01 ) { F -> Scale( 0.5 ); std::cout << "fake piece scaled by 0.5 (written before the fix)" << std::endl; }
    }
    std::vector< int > t_of( nb2, -1 );
    std::vector< int > r_of( nb2, -1 );
    std::vector< int > flat_r( nreco, -1 );
    for ( int k = 0; k < nb2; ++k )
    {
        const int bt = static_cast< int >( tmap -> GetBinContent( k + 1 ) );
        const int br = static_cast< int >( rmap -> GetBinContent( k + 1 ) );
        if ( bt > 0 ) { t_of[ k ] = bt - 1; }
        if ( br > 0 ) { r_of[ k ] = br - 1; flat_r[ br - 1 ] = k; }
    }

    // ---- data (skim)
    auto * fd = TFile::Open( Form( "unfolding_hists/unfolding_hists_%s_nominal.root", tag.c_str() ) );
    if ( !fd || fd -> IsZombie() ) { std::cout << "no data file" << std::endl; return 1; }
    auto * hdata = dynamic_cast< TH1D * >( fd -> Get( "h_data_flat_pt1pt2" ) );
    if ( !hdata ) { std::cout << "no h_data_flat_pt1pt2" << std::endl; return 1; }
    hdata -> SetDirectory( nullptr );
    fd -> Close();
    std::vector< double > data( nreco, 0.0 );
    std::vector< double > derr( nreco, 0.0 );
    for ( int k = 0; k < nb2; ++k )
    {
        if ( r_of[ k ] < 0 ) { continue; }
        data[ r_of[ k ] ] = hdata -> GetBinContent( k + 1 );
        derr[ r_of[ k ] ] = hdata -> GetBinError( k + 1 );
    }
    double dsum = 0;
    for ( int j = 0; j < nreco; ++j ) { dsum += data[ j ]; }

    // ---- reco vector of the fold with flat truth weights w (forward_fold_v1's build_resp, only the reco part)
    auto fold_r = [ & ]( const std::vector< double > & w )
    {
        std::vector< double > out( nreco, 0.0 );
        for ( int r = 0; r < nb2; ++r )
        {
            const int jr = r_of[ r ];
            if ( jr < 0 ) { continue; }
            double reco = 0;
            for ( int k = 0; k < nb2; ++k )
            {
                reco += R -> GetBinContent( r + 1, k + 1 ) * w[ k ];
                reco += F -> GetBinContent( r + 1, k + 1 ) * w[ k ];
            }
            reco += F -> GetBinContent( r + 1, nb2 + 1 );
            out[ jr ] = reco;
        }
        return out;
    };
    // raw (not normalized) x_J projection of a flat (pT1, pT2) vector over the window, as histo_opps::project_xj
    auto xj_raw = [ & ]( const std::vector< double > & v )
    {
        TH2D h2( "h2_ffit", "", nbins, ptb.data(), nbins, ptb.data() );
        h2.SetDirectory( nullptr );
        for ( int ib = 0; ib < nb2; ++ib ) { h2.SetBinContent( h2.GetBin( ib / nbins + 1, ib % nbins + 1 ), v[ ib ] ); }
        TH1D hx( "hx_ffit", "", nbins, xjb.data() );
        hx.SetDirectory( nullptr );
        histo_opps::project_xj( &h2, &hx, nbins, wlo, whi, sub_bin, nbins - 2 );
        std::vector< double > x( nx, 0.0 );
        for ( int m = 0; m < nx; ++m ) { x[ m ] = hx.GetBinContent( nbins - nx + m + 1 ); }
        return x;
    };
    std::vector< double > xw( nx, 0.0 );
    std::vector< double > xc( nx, 0.0 );
    for ( int m = 0; m < nx; ++m ) { xw[ m ] = xjb[ nbins - nx + m + 1 ] - xjb[ nbins - nx + m ]; xc[ m ] = 0.5 * ( xjb[ nbins - nx + m + 1 ] + xjb[ nbins - nx + m ] ); }
    // unit-area density over the 7 bins and <x_J> from raw yields
    auto shape_of = [ & ]( const std::vector< double > & y )
    {
        double s = 0;
        for ( int m = 0; m < nx; ++m ) { s += y[ m ]; }
        std::vector< double > x( nx, 0.0 );
        for ( int m = 0; m < nx; ++m ) { x[ m ] = ( s != 0 ? y[ m ] / ( s * xw[ m ] ) : 0.0 ); }
        return x;
    };
    auto mean_raw = [ & ]( const std::vector< double > & y )
    {
        double s = 0;
        double sx = 0;
        for ( int m = 0; m < nx; ++m ) { s += y[ m ]; sx += y[ m ] * xc[ m ]; }
        return ( s != 0 ? sx / s : 0.0 );
    };

    std::ofstream txt( outfile + ".txt" );
    auto both = [ & ]( const std::string & line ) { std::cout << "FFIT " << line << std::endl; txt << "FFIT " << line << std::endl; };
    const int ce[ 5 ] = { 0, 10, 30, 50, 90 };
    both( Form( "forward_fit_v1  %s  class %d (%d-%d %%)  run directory %s", tag.c_str(), cent, ce[ cent ], ce[ cent + 1 ], gSystem -> pwd() ) );
    both( Form( "WINDOW truth leading bins %d-%d = %.1f-%.1f GeV, sub-leading > %.1f GeV; x_J bins %.3f-%.3f", wlo, whi, ptb[ wlo ], ptb[ whi ], ptb[ sub_bin ], xjb[ nbins - nx ], xjb[ nbins ] ) );

    // ---- templates per (leading bin l, separation d), L = l * nbins + d, d <= l
    auto lead_of = [ & ]( const int k ) { return std::max( k / nbins, k % nbins ); };
    auto sep_of = [ & ]( const int k ) { return std::abs( k / nbins - k % nbins ); };
    const std::vector< double > zeros( nb2, 0.0 );
    const auto c_out = fold_r( zeros );   // fakes outside the binning
    std::vector< std::vector< double > > A( nb2 );
    std::vector< std::vector< double > > Rp( nb2 );
    std::vector< std::vector< double > > Fp( nb2 );
    std::vector< std::vector< double > > Gt( nb2 );
    std::vector< char > used( nb2, 0 );
    double tmpl_diff = 0;
    for ( int l = 0; l < nbins; ++l )
    {
        for ( int d = 0; d <= l; ++d )
        {
            const int L = l * nbins + d;
            used[ L ] = 1;
            std::vector< double > ind( nb2, 0.0 );
            std::vector< double > tv( nb2, 0.0 );
            for ( int k = 0; k < nb2; ++k ) { if ( lead_of( k ) == l && sep_of( k ) == d ) { ind[ k ] = 1.0; tv[ k ] = T -> GetBinContent( k + 1 ); } }
            const auto r1 = fold_r( ind );
            A[ L ].assign( nreco, 0.0 );
            Rp[ L ].assign( nreco, 0.0 );
            Fp[ L ].assign( nreco, 0.0 );
            for ( int j = 0; j < nreco; ++j ) { A[ L ][ j ] = r1[ j ] - c_out[ j ]; }
            for ( int r = 0; r < nb2; ++r )
            {
                const int jr = r_of[ r ];
                if ( jr < 0 ) { continue; }
                for ( int k = 0; k < nb2; ++k )
                {
                    if ( ind[ k ] == 0 ) { continue; }
                    Rp[ L ][ jr ] += R -> GetBinContent( r + 1, k + 1 );
                    Fp[ L ][ jr ] += F -> GetBinContent( r + 1, k + 1 );
                }
            }
            for ( int j = 0; j < nreco; ++j ) { tmpl_diff = std::max( tmpl_diff, std::fabs( A[ L ][ j ] - Rp[ L ][ j ] - Fp[ L ][ j ] ) / std::max( 1e-300, std::fabs( A[ L ][ j ] ) + 1e-12 ) ); }
            Gt[ L ] = xj_raw( tv );
        }
    }
    std::vector< double > ftot = c_out;
    for ( int L = 0; L < nb2; ++L ) { if ( used[ L ] ) { for ( int j = 0; j < nreco; ++j ) { ftot[ j ] += Fp[ L ][ j ]; } } }
    {
        double sm = 0;
        double sf = 0;
        double sc = 0;
        for ( int L = 0; L < nb2; ++L ) { if ( used[ L ] ) { for ( int j = 0; j < nreco; ++j ) { sm += Rp[ L ][ j ]; sf += Fp[ L ][ j ]; } } }
        for ( int j = 0; j < nreco; ++j ) { sc += c_out[ j ]; }
        both( Form( "TEMPLATES %d (leading bin x separation); reco skim bins %d; simulation reco integral: matched %.4g, fakes with a truth pair in the binning %.4g, fakes outside %.4g; data integral %.4g; template = matched + fakes to %.1e",
                    nbins * ( nbins + 1 ) / 2, nreco, sm, sf, sc, dsum, tmpl_diff ) );
    }

    // ---- parameters and variants
    const int nwin = whi - wlo;
    const int p_uout = nx + 1;
    const int p_nc = nx + 2;
    const int p_s0 = nx + 3;
    const int p_phi = nx + 3 + nwin;
    const int npar = p_phi + 1;
    std::vector< std::string > pname( npar );
    for ( int d = 0; d <= nx; ++d ) { pname[ d ] = Form( "u_d%d", d ); }
    pname[ p_uout ] = "u_out";
    pname[ p_nc ] = "n_fakeout";
    for ( int i = 0; i < nwin; ++i ) { pname[ p_s0 + i ] = Form( "s_l%d", wlo + i ); }
    pname[ p_phi ] = "phi_fake";
    auto coeff = [ & ]( const int l, const int d, const std::vector< double > & th )
    {
        const double u = ( d <= nx ? th[ d ] : th[ p_uout ] );
        return ( l >= wlo && l < whi ) ? u * th[ p_s0 + l - wlo ] : u;
    };
    struct Variant
    {
        std::string name;
        int tied_fakes;                          // 1: fakes with the pair's weight (forward_fold_v1); 0: one fake template, phi_fake
        std::vector< std::vector< int > > free;  // groups of parameters that share one value
        bool dropped;
    };
    std::vector< Variant > vars;
    {
        std::vector< std::vector< int > > g;
        for ( int d = 0; d <= nx; ++d ) { g.push_back( { d } ); }
        auto g1 = g;
        g1.push_back( { p_uout, p_nc } );
        vars.push_back( { "V1", 1, g1, false } );
        auto g2 = g;
        g2.push_back( { p_uout } );
        g2.push_back( { p_nc } );
        vars.push_back( { "V2", 1, g2, false } );
        auto g3 = g2;
        for ( int i = 0; i < nwin; ++i ) { g3.push_back( { p_s0 + i } ); }
        vars.push_back( { "V3", 1, g3, false } );
        auto gf = g;
        gf.push_back( { p_uout } );
        gf.push_back( { p_phi } );
        vars.push_back( { "V1f", 0, gf, false } );
    }
    std::vector< std::vector< int > > free_b;   // space (b): u_d0..u_d6 free, the rest fixed at the (a) fit
    for ( int d = 0; d < nx; ++d ) { free_b.push_back( { d } ); }

    // templates summed per parameter slot (separation slot 0..7 or out, row slot none or window leading bin), matched + fakes or matched only
    const int nus = nx + 2;
    const int nss = nwin + 1;
    std::vector< std::vector< std::vector< std::vector< double > > > > B( 2, std::vector< std::vector< std::vector< double > > >( nus, std::vector< std::vector< double > >( nss, std::vector< double >( nreco, 0.0 ) ) ) );
    for ( int l = 0; l < nbins; ++l )
    {
        for ( int d = 0; d <= l; ++d )
        {
            const int us = ( d <= nx ? d : nx + 1 );
            const int ss = ( l >= wlo && l < whi ? l - wlo + 1 : 0 );
            for ( int j = 0; j < nreco; ++j )
            {
                B[ 1 ][ us ][ ss ][ j ] += A[ l * nbins + d ][ j ];
                B[ 0 ][ us ][ ss ][ j ] += Rp[ l * nbins + d ][ j ];
            }
        }
    }
    auto reco_of = [ & ]( const Variant & v, const std::vector< double > & th )
    {
        std::vector< double > r( nreco, 0.0 );
        const int tf = v.tied_fakes ? 1 : 0;
        for ( int us = 0; us < nus; ++us )
        {
            const double u = ( us <= nx ? th[ us ] : th[ p_uout ] );
            for ( int ss = 0; ss < nss; ++ss )
            {
                const double cf = ( ss == 0 ? u : u * th[ p_s0 + ss - 1 ] );
                if ( cf == 0 ) { continue; }
                const auto & t = B[ tf ][ us ][ ss ];
                for ( int j = 0; j < nreco; ++j ) { r[ j ] += cf * t[ j ]; }
            }
        }
        if ( v.tied_fakes ) { for ( int j = 0; j < nreco; ++j ) { r[ j ] += th[ p_nc ] * c_out[ j ]; } }
        else                { for ( int j = 0; j < nreco; ++j ) { r[ j ] += th[ p_phi ] * ftot[ j ]; } }
        return r;
    };
    auto truth_raw = [ & ]( const std::vector< double > & th )
    {
        std::vector< double > y( nx, 0.0 );
        for ( int l = wlo; l < whi; ++l )
        {
            for ( int d = 0; d <= l; ++d )
            {
                const double cf = coeff( l, d, th );
                for ( int m = 0; m < nx; ++m ) { y[ m ] += cf * Gt[ l * nbins + d ][ m ]; }
            }
        }
        return y;
    };

    // ---- spaces: (a) half-plane cells, (b) 7 reco x_J yields (projection matrix P on the skim reco vector)
    std::vector< int > ja;
    for ( int j = 0; j < nreco; ++j )
    {
        const int ix = flat_r[ j ] / nbins;
        const int iy = flat_r[ j ] % nbins;
        if ( iy > ix || derr[ j ] <= 0 ) { continue; }
        ja.push_back( j );
    }
    std::vector< std::vector< double > > P( nx, std::vector< double >( nreco, 0.0 ) );
    for ( int j = 0; j < nreco; ++j )
    {
        std::vector< double > e( nb2, 0.0 );
        e[ flat_r[ j ] ] = 1.0;
        const auto p = xj_raw( e );
        for ( int m = 0; m < nx; ++m ) { P[ m ][ j ] = p[ m ]; }
    }
    auto rxj_of = [ & ]( const std::vector< double > & r )
    {
        std::vector< double > z( nx, 0.0 );
        for ( int m = 0; m < nx; ++m ) { for ( int j = 0; j < nreco; ++j ) { z[ m ] += P[ m ][ j ] * r[ j ]; } }
        return z;
    };
    auto obs_of = [ & ]( const int space, const std::vector< double > & r )
    {
        if ( space == 1 ) { return rxj_of( r ); }
        std::vector< double > o( ja.size(), 0.0 );
        for ( size_t i = 0; i < ja.size(); ++i ) { o[ i ] = r[ ja[ i ] ]; }
        return o;
    };
    // whitening matrices: (a) diagonal 1 / err, (b) inverse of the transposed Cholesky factor of the yield covariance
    TMatrixD wa( ja.size(), ja.size() );
    for ( size_t i = 0; i < ja.size(); ++i ) { wa( i, i ) = 1.0 / derr[ ja[ i ] ]; }
    TMatrixDSym vz( nx );
    for ( int m = 0; m < nx; ++m ) { for ( int n = 0; n < nx; ++n ) { double s = 0; for ( int j = 0; j < nreco; ++j ) { s += P[ m ][ j ] * P[ n ][ j ] * derr[ j ] * derr[ j ]; } vz( m, n ) = s; } }
    TMatrixD wb( nx, nx );
    {
        TDecompChol ch( vz );
        if ( ch.Decompose() )
        {
            TMatrixD ut( TMatrixD::kTransposed, ch.GetU() );
            wb = ut.Invert();
        }
        else
        {
            both( "WARNING covariance of the reco x_J yields not positive definite, diagonal errors used in (b)" );
            for ( int m = 0; m < nx; ++m ) { wb( m, m ) = 1.0 / std::sqrt( vz( m, m ) ); }
        }
    }
    const char * spname[ 2 ] = { "pt1pt2", "rxj" };
    both( Form( "SPACES (a) pt1pt2: %d half-plane reco cells; (b) rxj: %d reco x_J yields, full covariance, free u_d0..u_d%d, rest fixed at (a)", static_cast< int >( ja.size() ), nx, nx - 1 ) );

    // ---- Gauss-Newton weighted least squares (exact in one step for the linear variants)
    struct FitRes
    {
        std::vector< double > th;
        std::vector< double > obs;
        std::vector< double > pull;
        std::vector< std::vector< double > > cov;   // nested vectors: TMatrixDSym refuses assignment between different shapes
        double chi2 { 0 };
        int ndf { 0 };
        double cond { 0 };
        bool ok { false };
        std::vector< double > x;
        std::vector< double > xerr;
        std::vector< std::vector< double > > covx;
        double mean { 0 };
        double merr { 0 };
    };
    auto fit = [ & ]( const Variant & v, const int space, const std::vector< double > & y_reco, const std::vector< double > & th_init,
                      const std::vector< std::vector< int > > & groups )
    {
        FitRes res;
        const int nf = groups.size();
        const auto y = obs_of( space, y_reco );
        const int no = y.size();
        const TMatrixD & W = ( space == 1 ? wb : wa );
        std::vector< double > th = th_init;
        for ( const auto & g : groups ) { for ( const int i : g ) { th[ i ] = th_init[ g[ 0 ] ]; } }
        auto whiten = [ & ]( const std::vector< double > & r )
        {
            TVectorD rv( no );
            for ( int i = 0; i < no; ++i ) { rv( i ) = r[ i ]; }
            if ( space == 1 ) { return TVectorD( W * rv ); }
            for ( int i = 0; i < no; ++i ) { rv( i ) *= W( i, i ); }
            return rv;
        };
        auto resid = [ & ]( const std::vector< double > & t )
        {
            const auto o = obs_of( space, reco_of( v, t ) );
            std::vector< double > r( no );
            for ( int i = 0; i < no; ++i ) { r[ i ] = y[ i ] - o[ i ]; }
            return whiten( r );
        };
        auto jac = [ & ]( const std::vector< double > & t )
        {
            TMatrixD J( no, nf );
            const auto o0 = obs_of( space, reco_of( v, t ) );
            for ( int p = 0; p < nf; ++p )
            {
                const double h = 1e-3 * std::max( std::fabs( t[ groups[ p ][ 0 ] ] ), 1e-3 );
                auto t2 = t;
                for ( const int i : groups[ p ] ) { t2[ i ] += h; }
                const auto o1 = obs_of( space, reco_of( v, t2 ) );
                std::vector< double > dcol( no );
                for ( int i = 0; i < no; ++i ) { dcol[ i ] = ( o1[ i ] - o0[ i ] ) / h; }
                const auto wcol = whiten( dcol );
                for ( int i = 0; i < no; ++i ) { J( i, p ) = wcol( i ); }
            }
            return J;
        };
        auto rv = resid( th );
        double chi2 = rv.Norm2Sqr();
        res.ok = false;
        for ( int it = 0; it < 100; ++it )
        {
            const TMatrixD J = jac( th );
            TMatrixDSym H( TMatrixDSym::kAtA, J );
            const TVectorD g = TMatrixD( TMatrixD::kTransposed, J ) * rv;
            double det = 0;
            TMatrixDSym Hi( H );
            Hi.Invert( &det );
            if ( det == 0 ) { break; }
            const TVectorD step = Hi * g;
            double a = 1.0;
            double chi2n = chi2;
            std::vector< double > thn = th;
            for ( int ls = 0; ls < 30; ++ls )
            {
                thn = th;
                for ( int p = 0; p < nf; ++p ) { for ( const int i : groups[ p ] ) { thn[ i ] = th[ groups[ p ][ 0 ] ] + a * step( p ); } }
                chi2n = resid( thn ).Norm2Sqr();
                if ( chi2n <= chi2 * ( 1 + 1e-12 ) + 1e-12 ) { break; }
                a *= 0.5;
            }
            const double dchi = chi2 - chi2n;
            if ( chi2n <= chi2 * ( 1 + 1e-12 ) + 1e-12 ) { th = thn; rv = resid( th ); chi2 = rv.Norm2Sqr(); }
            if ( std::fabs( dchi ) < 1e-9 * std::max( 1.0, chi2 ) && it > 0 ) { res.ok = true; break; }
        }
        const TMatrixD J = jac( th );
        TMatrixDSym H( TMatrixDSym::kAtA, J );
        {
            TMatrixDSym Hn( nf );
            for ( int p = 0; p < nf; ++p ) { for ( int q = 0; q < nf; ++q ) { Hn( p, q ) = H( p, q ) / std::sqrt( H( p, p ) * H( q, q ) ); } }
            TMatrixDSymEigen eg( Hn );
            const TVectorD ev = eg.GetEigenValues();
            double emin = 1e300;
            double emax = 0;
            for ( int p = 0; p < nf; ++p ) { emin = std::min( emin, ev( p ) ); emax = std::max( emax, ev( p ) ); }
            res.cond = ( emin > 0 ? emax / emin : 1e300 );
        }
        TMatrixDSym cvm( H );
        double det = 0;
        cvm.Invert( &det );
        if ( det == 0 ) { res.ok = false; }
        res.cov.assign( nf, std::vector< double >( nf, 0.0 ) );
        for ( int p = 0; p < nf; ++p ) { for ( int q = 0; q < nf; ++q ) { res.cov[ p ][ q ] = cvm( p, q ); } }
        res.th = th;
        res.chi2 = chi2;
        res.ndf = no - nf;
        res.obs = obs_of( space, reco_of( v, th ) );
        res.pull.assign( no, 0.0 );
        for ( int i = 0; i < no; ++i )
        {
            const double e = ( space == 1 ? std::sqrt( vz( i, i ) ) : derr[ ja[ i ] ] );
            res.pull[ i ] = ( e > 0 ? ( y[ i ] - res.obs[ i ] ) / e : 0.0 );
        }
        // truth x_J of the window and <x_J>, covariance by linear propagation
        const auto yt = truth_raw( th );
        res.x = shape_of( yt );
        res.mean = mean_raw( yt );
        TMatrixD Jx( nx + 1, nf );
        for ( int p = 0; p < nf; ++p )
        {
            const double h = 1e-4 * std::max( std::fabs( th[ groups[ p ][ 0 ] ] ), 1e-3 );
            auto t2 = th;
            for ( const int i : groups[ p ] ) { t2[ i ] += h; }
            const auto y2 = truth_raw( t2 );
            const auto x2 = shape_of( y2 );
            for ( int m = 0; m < nx; ++m ) { Jx( m, p ) = ( x2[ m ] - res.x[ m ] ) / h; }
            Jx( nx, p ) = ( mean_raw( y2 ) - res.mean ) / h;
        }
        TMatrixDSym cx( cvm );
        cx.Similarity( Jx );
        res.covx.assign( nx, std::vector< double >( nx, 0.0 ) );
        for ( int m = 0; m < nx; ++m ) { for ( int n = 0; n < nx; ++n ) { res.covx[ m ][ n ] = cx( m, n ); } }
        res.xerr.assign( nx, 0.0 );
        for ( int m = 0; m < nx; ++m ) { res.xerr[ m ] = std::sqrt( std::max( 0.0, cx( m, m ) ) ); }
        res.merr = std::sqrt( std::max( 0.0, cx( nx, nx ) ) );
        return res;
    };
    std::vector< double > th_one( npar, 1.0 );

    // ---- linearity: the fold of full weight vectors against the sum of templates x weights
    // weights by bin separation with the pT1 marginal kept, matched to a target x_J (forward_fold_v1's shape_weights)
    auto shape_weights = [ & ]( const std::string & name, const std::vector< double > & target, std::vector< double > & f_out )
    {
        std::vector< double > f( nbins, 1.0 );
        std::vector< double > w( nb2, 1.0 );
        std::vector< double > tn( nx, 0.0 );
        double ts = 0;
        for ( int m = 0; m < nx; ++m ) { ts += target[ m ] * xw[ m ]; }
        for ( int m = 0; m < nx; ++m ) { tn[ m ] = target[ m ] / ts; }
        double res = 0;
        for ( int iter = 0; iter <= 60; ++iter )
        {
            for ( int i = 0; i < nbins; ++i )
            {
                double st = 0;
                double sw = 0;
                for ( int j = 0; j <= i; ++j )
                {
                    const double c = ( i == j ? 0.5 : 1.0 ) * T -> GetBinContent( i + nbins * j + 1 );
                    st += c;
                    sw += c * f[ i - j ];
                }
                const double sc = ( sw > 0 ? st / sw : 1.0 );
                for ( int j = 0; j <= i; ++j )
                {
                    w[ i + nbins * j ] = f[ i - j ] * sc;
                    w[ j + nbins * i ] = f[ i - j ] * sc;
                }
            }
            std::vector< double > tflat( nb2, 0.0 );
            for ( int k = 0; k < nb2; ++k ) { tflat[ k ] = T -> GetBinContent( k + 1 ) * w[ k ]; }
            const auto x = shape_of( xj_raw( tflat ) );
            std::vector< double > r( nbins, 1.0 );
            res = 0;
            for ( int m = 0; m < nx; ++m )
            {
                r[ nbins - nx + m ] = ( x[ m ] > 0 ? tn[ m ] / x[ m ] : 1.0 );
                res = std::max( res, std::fabs( r[ nbins - nx + m ] - 1.0 ) );
            }
            if ( iter == 60 ) { break; }
            for ( int d = 0; d <= nx; ++d )
            {
                const double ra = ( d >= 1 ? r[ nbins - d ] : r[ nbins - 1 ] );
                const double rbb = ( d < nx ? r[ nbins - 1 - d ] : r[ nbins - nx ] );
                f[ d ] *= std::sqrt( ra * rbb );
            }
            for ( int d = nx + 1; d < nbins; ++d ) { f[ d ] = f[ nx ]; }
        }
        std::string line = Form( "HYPOTHESIS %s: largest |target / truth - 1| %.4f; weight by separation 0..7:", name.c_str(), res );
        for ( int d = 0; d <= nx; ++d ) { line += Form( " %.3f", f[ d ] / f[ 0 ] ); }
        both( line );
        f_out = f;
        return w;
    };
    struct Hyp { std::string name; std::vector< double > w; std::vector< double > f; };
    std::vector< Hyp > hyps;
    hyps.push_back( { "simtruth", std::vector< double >( nb2, 1.0 ), std::vector< double >( nbins, 1.0 ) } );
    const char * cls[ 4 ] = { "0_10", "10_30", "30_50", "50_90" };
    auto add_target = [ & ]( const std::string & name, TFile * f, const std::string & hname )
    {
        auto * h = ( f ? dynamic_cast< TH1 * >( f -> Get( hname.c_str() ) ) : nullptr );
        if ( !h || h -> GetNbinsX() != nx ) { both( "HYPOTHESIS " + name + ": no histogram " + hname + ", skipped" ); return; }
        std::vector< double > t( nx, 0.0 );
        for ( int m = 0; m < nx; ++m ) { t[ m ] = h -> GetBinContent( m + 1 ); }
        std::vector< double > fo;
        const auto w = shape_weights( name, t, fo );
        hyps.push_back( { name, w, fo } );
    };
    if ( !pp_file.empty() )
    {
        auto * fp = TFile::Open( pp_file.c_str() );
        add_target( "pp", fp, "h_final_xj_pp_unfold_range_1_iter_1" );
        if ( fp ) { fp -> Close(); }
    }
    if ( !model_file.empty() )
    {
        auto * fm = TFile::Open( model_file.c_str() );
        add_target( "hybrid_tc145_wake", fm, Form( "h_hybridc_tc145_wake_%s_proj", cls[ cent ] ) );
        if ( fm ) { fm -> Close(); }
    }
    {
        double worst = 0;
        for ( const auto & h : hyps )
        {
            const auto rf = fold_r( h.w );
            std::vector< double > rs = c_out;
            for ( int l = 0; l < nbins; ++l )
            {
                for ( int d = 0; d <= l; ++d )
                {
                    // the weight of cell (l, d): lower-half cell (l, l - d)
                    const double wl = h.w[ l * nbins + ( l - d ) ];
                    for ( int j = 0; j < nreco; ++j ) { rs[ j ] += wl * A[ l * nbins + d ][ j ]; }
                }
            }
            double wh = 0;
            for ( int j = 0; j < nreco; ++j ) { if ( rf[ j ] != 0 ) { wh = std::max( wh, std::fabs( rs[ j ] / rf[ j ] - 1 ) ); } }
            both( Form( "LINEARITY %s: largest |sum of templates x weights / fold - 1| over the reco bins %.2e", h.name.c_str(), wh ) );
            worst = std::max( worst, wh );
        }
        // the same through the parameterization (V1 at th = 1 is the simulation)
        const auto rv1 = reco_of( vars[ 0 ], th_one );
        const auto rf1 = fold_r( std::vector< double >( nb2, 1.0 ) );
        double wv = 0;
        for ( int j = 0; j < nreco; ++j ) { if ( rf1[ j ] != 0 ) { wv = std::max( wv, std::fabs( rv1[ j ] / rf1[ j ] - 1 ) ); } }
        both( Form( "LINEARITY parameterization at all parameters 1 against the fold of the simulation: %.2e; V1f at 1: %.2e", wv,
                    [ & ]() { const auto r2 = reco_of( vars[ 3 ], th_one ); double m = 0; for ( int j = 0; j < nreco; ++j ) { if ( rf1[ j ] != 0 ) { m = std::max( m, std::fabs( r2[ j ] / rf1[ j ] - 1 ) ); } } return m; }() ) );
    }

    // ---- unfolded result (2 iterations), same projection
    std::vector< double > xu( nx, 0.0 );
    double mu = 0;
    bool have_unf = false;
    if ( !ref_file.empty() )
    {
        auto * ff = TFile::Open( ref_file.c_str() );
        auto * h = ( ff && !ff -> IsZombie() ) ? dynamic_cast< TH1D * >( ff -> Get( "h_flat_unfold_pt1pt2_1" ) ) : nullptr;
        if ( h )
        {
            std::vector< double > v( nb2, 0.0 );
            for ( int k = 0; k < nb2; ++k ) { v[ k ] = h -> GetBinContent( k + 1 ); }
            const auto y = xj_raw( v );
            xu = shape_of( y );
            mu = mean_raw( y );
            have_unf = true;
            both( Form( "UNFOLDED 2 iterations (%s): <x_J> %.4f", ref_file.c_str(), mu ) );
        }
        else
        {
            both( "UNFOLDED reference not readable" );
        }
        if ( ff ) { ff -> Close(); }
    }

    // ---- fits to the data
    auto * fo = TFile::Open( ( outfile + ".root" ).c_str(), "RECREATE" );
    if ( !fo || fo -> IsZombie() ) { std::cout << "cannot write " << outfile << ".root" << std::endl; return 1; }
    std::vector< std::vector< FitRes > > fres( vars.size(), std::vector< FitRes >( 2 ) );
    for ( size_t iv = 0; iv < vars.size(); ++iv )
    {
        auto & v = vars[ iv ];
        const auto & init = ( v.name == "V3" ? fres[ 1 ][ 0 ].th : th_one );
        fres[ iv ][ 0 ] = fit( v, 0, data, init, v.free );
        if ( v.name == "V3" && ( !fres[ iv ][ 0 ].ok || fres[ iv ][ 0 ].cond > k_cond_max ) )
        {
            both( Form( "V3 DROPPED: condition number %.3g (limit %.0e), converged %d", fres[ iv ][ 0 ].cond, k_cond_max, fres[ iv ][ 0 ].ok ? 1 : 0 ) );
            v.dropped = true;
            continue;
        }
        fres[ iv ][ 1 ] = fit( v, 1, data, fres[ iv ][ 0 ].th, free_b );
    }

    // ---- statistical toys
    TRandom3 rnd( seed + 17 * cent );
    std::vector< std::vector< std::vector< double > > > s1( vars.size(), std::vector< std::vector< double > >( 2, std::vector< double >( nx + 1, 0.0 ) ) );
    auto s2 = s1;
    for ( int t = 0; t < ntoys; ++t )
    {
        std::vector< double > toy = data;
        for ( int j = 0; j < nreco; ++j )
        {
            const int ix = flat_r[ j ] / nbins;
            const int iy = flat_r[ j ] % nbins;
            if ( iy > ix || derr[ j ] <= 0 ) { continue; }
            toy[ j ] = data[ j ] + rnd.Gaus() * derr[ j ];
            const int jm = r_of[ iy * nbins + ix ];
            if ( jm >= 0 ) { toy[ jm ] = toy[ j ]; }
        }
        for ( size_t iv = 0; iv < vars.size(); ++iv )
        {
            if ( vars[ iv ].dropped ) { continue; }
            const auto ra = fit( vars[ iv ], 0, toy, fres[ iv ][ 0 ].th, vars[ iv ].free );
            const auto rb2 = fit( vars[ iv ], 1, toy, ra.th, free_b );
            const FitRes * rr[ 2 ] = { &ra, &rb2 };
            for ( int sp = 0; sp < 2; ++sp )
            {
                for ( int m = 0; m < nx; ++m ) { s1[ iv ][ sp ][ m ] += rr[ sp ] -> x[ m ]; s2[ iv ][ sp ][ m ] += rr[ sp ] -> x[ m ] * rr[ sp ] -> x[ m ]; }
                s1[ iv ][ sp ][ nx ] += rr[ sp ] -> mean;
                s2[ iv ][ sp ][ nx ] += rr[ sp ] -> mean * rr[ sp ] -> mean;
            }
        }
        if ( t % 50 == 0 ) { std::cout << "toy " << t << std::endl; }
    }
    auto tmean = [ & ]( const double a ) { return ntoys > 0 ? a / ntoys : 0.0; };
    auto trms = [ & ]( const double a, const double b ) { if ( ntoys <= 1 ) { return 0.0; } const double m = a / ntoys; return std::sqrt( std::max( 0.0, b / ntoys - m * m ) ); };

    // ---- output of the data fits
    fo -> cd();
    {
        TH1D hz( "h_rxj_data_yield", ";x_{J}^{reco};reco pairs (window, raw projection)", nbins, xjb.data() );
        const auto z = rxj_of( data );
        for ( int m = 0; m < nx; ++m ) { hz.SetBinContent( nbins - nx + m + 1, z[ m ] ); hz.SetBinError( nbins - nx + m + 1, std::sqrt( vz( m, m ) ) ); }
        hz.Write();
        for ( int d = 0; d < nbins; ++d )
        {
            TH1D ht( Form( "h_tmpl_d%d", d ), ";flat reco bin;fold of the simulation truth at separation d (matched + fakes)", nb2, 0, nb2 );
            for ( int l = d; l < nbins; ++l ) { for ( int j = 0; j < nreco; ++j ) { ht.AddBinContent( flat_r[ j ] + 1, A[ l * nbins + d ][ j ] ); } }
            ht.Write();
        }
        TH1D hc( "h_tmpl_fakeout", ";flat reco bin;fakes outside the binning", nb2, 0, nb2 );
        for ( int j = 0; j < nreco; ++j ) { hc.SetBinContent( flat_r[ j ] + 1, c_out[ j ] ); }
        hc.Write();
        TH1D hu( "h_xj_unfolded_it2", ";x_{J};1/N dN/dx_{J}", nbins, xjb.data() );
        for ( int m = 0; m < nx; ++m ) { hu.SetBinContent( nbins - nx + m + 1, xu[ m ] ); }
        hu.Write();
        TParameter< double > pm( "mean_unfolded_it2", mu );
        pm.Write();
    }
    auto par = [ & ]( const std::string & n, const double v ) { TParameter< double > p( n.c_str(), v ); p.Write(); };
    for ( size_t iv = 0; iv < vars.size(); ++iv )
    {
        const auto & v = vars[ iv ];
        both( "" );
        both( Form( "==== %s (%s; free: %d parameters)", v.name.c_str(), v.tied_fakes ? "fakes with the pair's weight, fakes outside the binning x n_fakeout" : "one fake template x phi_fake", static_cast< int >( v.free.size() ) ) );
        if ( v.dropped ) { both( Form( "%s dropped (see above)", v.name.c_str() ) ); continue; }
        for ( int sp = 0; sp < 2; ++sp )
        {
            const auto & r = fres[ iv ][ sp ];
            const auto & groups = ( sp == 0 ? v.free : free_b );
            const std::string sfx = v.name + "_" + spname[ sp ];
            const double mtoy = tmean( s1[ iv ][ sp ][ nx ] );
            const double etoy = trms( s1[ iv ][ sp ][ nx ], s2[ iv ][ sp ][ nx ] );
            both( Form( "%s %s: chi2/ndf %.2f / %d, condition number %.3g, converged %d", v.name.c_str(), spname[ sp ], r.chi2, r.ndf, r.cond, r.ok ? 1 : 0 ) );
            std::string lw = Form( "%s %s weights:", v.name.c_str(), spname[ sp ] );
            std::string lneg;
            for ( int p = 0; p < npar; ++p )
            {
                if ( !v.tied_fakes && p == p_nc ) { continue; }
                if ( v.tied_fakes && p == p_phi ) { continue; }
                int ig = -1;
                for ( size_t g = 0; g < groups.size(); ++g ) { for ( const int i : groups[ g ] ) { if ( i == p ) { ig = g; } } }
                if ( ig >= 0 ) { lw += Form( " %s %.4g(%.2g)", pname[ p ].c_str(), r.th[ p ], std::sqrt( r.cov[ ig ][ ig ] ) ); }
                else           { lw += Form( " %s %.4g[fixed]", pname[ p ].c_str(), r.th[ p ] ); }
                if ( ig >= 0 && r.th[ p ] < 0 ) { lneg += " " + pname[ p ]; }
            }
            both( lw );
            if ( !lneg.empty() ) { both( Form( "NEGATIVE %s %s:%s", v.name.c_str(), spname[ sp ], lneg.c_str() ) ); }
            both( Form( "%s %s x_J bin: low-high  fit +- cov  [toy rms]  unfolded it2", v.name.c_str(), spname[ sp ] ) );
            for ( int m = 0; m < nx; ++m )
            {
                both( Form( "%s %s   %.3f-%.3f  %.4f +- %.4f  [%.4f]  %.4f", v.name.c_str(), spname[ sp ], xjb[ nbins - nx + m ], xjb[ nbins - nx + m + 1 ], r.x[ m ], r.xerr[ m ],
                            trms( s1[ iv ][ sp ][ m ], s2[ iv ][ sp ][ m ] ), xu[ m ] ) );
            }
            both( Form( "%s %s <x_J> %.4f +- %.4f (cov) +- %.4f (toys, toy mean %.4f, %d toys); unfolded it2 %.4f%s", v.name.c_str(), spname[ sp ], r.mean, r.merr, etoy, mtoy, ntoys, mu, have_unf ? "" : " (not read)" ) );
            // histograms
            TH1D hx( Form( "h_fit_xj_%s", sfx.c_str() ), ";x_{J};1/N dN/dx_{J}", nbins, xjb.data() );
            TH1D ht( Form( "h_fit_xjtoy_%s", sfx.c_str() ), ";x_{J};toy mean, error = toy rms", nbins, xjb.data() );
            TH2D hcv( Form( "h_fit_cov_%s", sfx.c_str() ), ";x_{J} bin;x_{J} bin;covariance", nx, 0, nx, nx, 0, nx );
            for ( int m = 0; m < nx; ++m )
            {
                hx.SetBinContent( nbins - nx + m + 1, r.x[ m ] );
                hx.SetBinError( nbins - nx + m + 1, r.xerr[ m ] );
                ht.SetBinContent( nbins - nx + m + 1, tmean( s1[ iv ][ sp ][ m ] ) );
                ht.SetBinError( nbins - nx + m + 1, trms( s1[ iv ][ sp ][ m ], s2[ iv ][ sp ][ m ] ) );
                for ( int n = 0; n < nx; ++n ) { hcv.SetBinContent( m + 1, n + 1, r.covx[ m ][ n ] ); }
            }
            hx.Write();
            ht.Write();
            hcv.Write();
            TH1D hw( Form( "h_fit_w_%s", sfx.c_str() ), ";parameter;value", npar, 0, npar );
            for ( int p = 0; p < npar; ++p )
            {
                hw.GetXaxis() -> SetBinLabel( p + 1, pname[ p ].c_str() );
                hw.SetBinContent( p + 1, r.th[ p ] );
                for ( size_t g = 0; g < groups.size(); ++g ) { for ( const int i : groups[ g ] ) { if ( i == p ) { hw.SetBinError( p + 1, std::sqrt( r.cov[ g ][ g ] ) ); } } }
            }
            hw.Write();
            if ( sp == 0 )
            {
                TH1D hp( Form( "h_fit_pull_%s", sfx.c_str() ), ";flat reco bin;(data - fit) / #sigma", nb2, 0, nb2 );
                for ( size_t i = 0; i < ja.size(); ++i ) { hp.SetBinContent( flat_r[ ja[ i ] ] + 1, r.pull[ i ] ); }
                hp.Write();
            }
            else
            {
                TH1D hp( Form( "h_fit_pull_%s", sfx.c_str() ), ";x_{J}^{reco};(data - fit) / #sigma", nbins, xjb.data() );
                for ( int m = 0; m < nx; ++m ) { hp.SetBinContent( nbins - nx + m + 1, r.pull[ m ] ); }
                hp.Write();
            }
            {
                const auto z = rxj_of( reco_of( v, r.th ) );
                TH1D hz( Form( "h_fit_rxj_%s", sfx.c_str() ), ";x_{J}^{reco};reco pairs (window, raw projection)", nbins, xjb.data() );
                for ( int m = 0; m < nx; ++m ) { hz.SetBinContent( nbins - nx + m + 1, z[ m ] ); }
                hz.Write();
            }
            par( "mean_" + sfx, r.mean );
            par( "mean_err_cov_" + sfx, r.merr );
            par( "mean_err_toy_" + sfx, etoy );
            par( "chi2_" + sfx, r.chi2 );
            par( "ndf_" + sfx, r.ndf );
            par( "cond_" + sfx, r.cond );
        }
    }

    // ---- closure tests
    both( "" );
    both( "==== CLOSURE (pseudo-data = fold of a hypothesis scaled to the data integral, not fluctuated, data errors)" );
    {
        // modelspace: inside V1-V3 exactly (pp separation weights without the row factor)
        Hyp ms { "modelspace", std::vector< double >( nb2, 1.0 ), std::vector< double >( nbins, 1.0 ) };
        for ( const auto & h : hyps ) { if ( h.name == "pp" ) { ms.f = h.f; } }
        for ( int k = 0; k < nb2; ++k ) { const int d = sep_of( k ); ms.w[ k ] = ms.f[ std::min( d, nx ) ] / ms.f[ 0 ]; }
        std::vector< Hyp > ch;
        ch.push_back( hyps[ 0 ] );
        ch.push_back( ms );
        for ( size_t i = 1; i < hyps.size(); ++i ) { ch.push_back( hyps[ i ] ); }
        for ( const auto & h : ch )
        {
            // modelspace: the fakes outside the binning scale with the out-of-window weight (n_fakeout = u_out, inside V1)
            std::vector< double > pd = fold_r( h.w );
            if ( h.name == "modelspace" ) { const double wo = h.w[ nx + 1 ]; for ( int j = 0; j < nreco; ++j ) { pd[ j ] += ( wo - 1.0 ) * c_out[ j ]; } }
            double ps = 0;
            for ( int j = 0; j < nreco; ++j ) { ps += pd[ j ]; }
            for ( int j = 0; j < nreco; ++j ) { pd[ j ] *= dsum / ps; }
            std::vector< double > tflat( nb2, 0.0 );
            for ( int k = 0; k < nb2; ++k ) { tflat[ k ] = T -> GetBinContent( k + 1 ) * h.w[ k ]; }
            const auto yt = xj_raw( tflat );
            const auto xt = shape_of( yt );
            const double mt = mean_raw( yt );
            fo -> cd();
            TH1D htr( Form( "h_clos_true_%s", h.name.c_str() ), ";x_{J};1/N dN/dx_{J}", nbins, xjb.data() );
            for ( int m = 0; m < nx; ++m ) { htr.SetBinContent( nbins - nx + m + 1, xt[ m ] ); }
            htr.Write();
            for ( size_t iv = 0; iv < vars.size(); ++iv )
            {
                const auto & v = vars[ iv ];
                if ( v.dropped ) { continue; }
                const auto & init = ( v.name == "V3" ? fres[ 1 ][ 0 ].th : th_one );
                FitRes rr[ 2 ];
                rr[ 0 ] = fit( v, 0, pd, init, v.free );
                rr[ 1 ] = fit( v, 1, pd, rr[ 0 ].th, free_b );
                for ( int sp = 0; sp < 2; ++sp )
                {
                    double dev = 0;
                    for ( int m = 0; m < nx; ++m ) { if ( xt[ m ] > 0 ) { dev = std::max( dev, std::fabs( rr[ sp ].x[ m ] / xt[ m ] - 1 ) ); } }
                    std::string lb;
                    for ( int m = 0; m < nx; ++m ) { lb += Form( " %.3f", xt[ m ] > 0 ? rr[ sp ].x[ m ] / xt[ m ] : 0.0 ); }
                    both( Form( "CLOSURE %s %s %s: largest |fit / true - 1| %.4f, <x_J> fit - true %+.4f (true %.4f, stat %.4f), chi2/ndf %.2f / %d; fit / true per bin:%s",
                                h.name.c_str(), v.name.c_str(), spname[ sp ], dev, rr[ sp ].mean - mt, mt, rr[ sp ].merr, rr[ sp ].chi2, rr[ sp ].ndf, lb.c_str() ) );
                    TH1D hf( Form( "h_clos_fit_%s_%s_%s", h.name.c_str(), v.name.c_str(), spname[ sp ] ), ";x_{J};1/N dN/dx_{J}", nbins, xjb.data() );
                    for ( int m = 0; m < nx; ++m ) { hf.SetBinContent( nbins - nx + m + 1, rr[ sp ].x[ m ] ); hf.SetBinError( nbins - nx + m + 1, rr[ sp ].xerr[ m ] ); }
                    hf.Write();
                    par( Form( "clos_maxdev_%s_%s_%s", h.name.c_str(), v.name.c_str(), spname[ sp ] ), dev );
                    par( Form( "clos_dmean_%s_%s_%s", h.name.c_str(), v.name.c_str(), spname[ sp ] ), rr[ sp ].mean - mt );
                }
            }
        }
    }
    // ---- summary
    both( "" );
    std::string ls = Form( "SUMMARY class %d <x_J>: unfolded it2 %.4f;", cent, mu );
    for ( size_t iv = 0; iv < vars.size(); ++iv )
    {
        if ( vars[ iv ].dropped ) { ls += " " + vars[ iv ].name + " dropped;"; continue; }
        for ( int sp = 0; sp < 2; ++sp )
        {
            ls += Form( " %s/%s %.4f+-%.4f (chi2/ndf %.1f/%d);", vars[ iv ].name.c_str(), spname[ sp ], fres[ iv ][ sp ].mean, fres[ iv ][ sp ].merr, fres[ iv ][ sp ].chi2, fres[ iv ][ sp ].ndf );
        }
    }
    both( ls );
    fo -> Close();
    txt.close();
    std::cout << "Wrote " << outfile << ".root and .txt" << std::endl;
    return 0;
}

#endif
