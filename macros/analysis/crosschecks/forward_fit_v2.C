#ifndef _FORWARD_FIT_V2_C_
#define _FORWARD_FIT_V2_C_

// forward_fit_v2.C (2026-12-22): forward-fold fit of the truth x_J with SMOOTH truth models. forward_fit_v1.C plus models S1-S3;
//          v1's linear variants V1 and V2 are kept for reference (pt1pt2 space only); V3, V1f and the "rxj" space are dropped.
//
// Purpose: v1's free weight per pT-bin separation is ill-conditioned. Here the weight per separation d is a smooth function of x_J with
//          few parameters, multiplying the simulation truth: the simulation's own x_J shape is the baseline (all weights 1) and the fit
//          measures a smooth modification of it. One centrality class per call.
// Model  : templates as v1 (fold of the simulation truth with weight 1 on the truth cells of leading bin l and separation d, matched
//          fills + fakes with a truth pair in the binning; c = fakes whose pair is outside the binning). Summed over l: Bsep[d]. The fold
//          is reco = sum_d w_d Bsep[d] + n_fakeout c; the truth x_J of the window = sum_d w_d G[d] (G = projection of the simulation
//          truth cells of separation d with leading bin in the window). x_d = 1.19951^-d (the pT-bin ratio; the x_J of the separation),
//          x0 = 0.6. No per-row (pT1 marginal) factor in any model, as v1's V1 / V2.
//   S1 : w_d = N exp( a (x_d - x0) )                         for all d; n_fakeout = N              (2 parameters)
//   S2 : w_d = N exp( a (x_d - x0) + b (x_d - x0)^2 )        for all d; n_fakeout = N              (3 parameters)
//   S3 : w_d = S2 for d <= 7 (inside the window), w_d = u_out for d >= 8; n_fakeout = u_out      (4 parameters)
//   V1 : w_d = u_d for d <= 7, u_out for d >= 8; n_fakeout = u_out (v1's V1)                     (9 parameters, linear)
//   V2 : V1 with n_fakeout free (v1's V2)                                                         (10 parameters, linear)
//   Fakes as v1's V1: fakes with a truth pair in the binning carry their pair's weight w_d (inside the templates); fakes whose pair is
//   outside the binning are scaled by the overall normalization (N in S1 / S2, u_out in S3 / V1 as v1 ties it, free in V2).
// Fit    : chi2 over the reco (pT1, pT2) half plane ("pt1pt2": skim bins with pT2 bin <= pT1 bin and a data error > 0), diagonal
//          statistical data errors. S models: Minuit2 Migrad + HESSE, start a = b = 0, N (and u_out) = data integral / simulation fold
//          integral. V models: exact linear least squares (normal equations), covariance = inverse curvature.
// Truth  : x_J of the window (7 bins over 0.28-1, unit area, per unit x_J; truth leading 30-43.2 GeV, sub-leading > 10.1 GeV), the same
//          projection as v1 (before the binning correction). <x_J> from bin centers. Statistical uncertainty of <x_J> and of each bin:
//          (i) "samp": 500 parameter sets sampled from the HESSE covariance (Gaussian), rms; (ii) "toy": ntoys Gaussian fluctuations of
//          the data cells (half plane, mirrored as v1), each refitted, rms; also "lin": linear propagation (v1's estimate).
// Closure: pseudo-data = fold of a known hypothesis scaled to the data integral, NOT fluctuated, data errors. simtruth (weight 1; inside
//          S1-S3), pp and hybrid_tc145_wake built as v1 builds them (shape weights with the pT1 marginal kept: NOT inside the smooth
//          model space, so the closure measures the model dependence of the ansatz), smoothS2 / smoothS3 (S2 / S3 at fixed parameters
//          N = N_start, a = -2, b = 3, S3 u_out = 1.2 N_start: inside the model space, must be exact; not the data fits, which can be
//          spikes with empty x_J bins). Diagnostic FFIT2 SCAN: profiled chi2 of S2 on an (a, b) grid. FFIT2 CLOSURE: largest |fit / true - 1| over the 7 bins and the difference in <x_J>.
// Inputs : current directory = a run view of the chain (response_matrices/ PRIMER2 pieces, unfolding_hists/ data); ref_file = file with
//          h_flat_unfold_pt1pt2_1 (2 iterations; the wrapper passes the view's data file as v1 does: see FFIT2 UNFOLDED); model_file
//          (models_nagle_20261218.root) and pp_file (pp_final_hists_aajes.root) for the closure hypotheses.
// Outputs: <out>.root per model <S> in V1 V2 S1 S2 S3: h_fit_xj_<S> (errors = samp rms), h_fit_xjtoy_<S> (toy mean, rms), h_fit_par_<S>
//          (values, HESSE errors), h_fit_parcov_<S>, h_fit_parcor_<S>, h_fit_w_<S> (weight per separation), h_fit_pull_<S>, h_fit_rxj_<S>;
//          h_xj_unfolded_it2, h_rxj_data_yield, h_clos_true_<hyp>, h_clos_fit_<hyp>_<S>; TParameter<double> mean_<S>, mean_err_{samp,toy,lin}_<S>,
//          chi2_<S>, ndf_<S>, status_<S>, clos_maxdev_<hyp>_<S>, clos_dmean_<hyp>_<S>. <out>.txt: the lines starting "FFIT2 ".
// Usage  : cd <run view> && root -l -b -q '<copy>/forward_fit_v2.C+("<config>",<cent>,"<out>","<ref file>",200,20261222,"<models>","<pp>")'
//          ROOT_INCLUDE_PATH="${OFFLINE_MAIN}/rootmacros:${DIJET_ANA}/src/dijetana:${DIJET_ANA}/macros/analysis/crosschecks:${DIJET_ANA}/macros/analysis/unfolding:..."
//          (this order). Wrapper: condor/analysis/forward_fit_v2.sh.

#include "read_binning.h"
#include "histo_opps.h"

#include <Math/Factory.h>
#include <Math/Functor.h>
#include <Math/Minimizer.h>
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
#include <functional>
#include <iostream>
#include <string>
#include <vector>

int forward_fit_v2( const std::string & config     = "binning_AA.config"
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
    const int nx = 7;                  // x_J bins of the result, 0.28-1; separations 0..7 feed them
    const double k_alpha = 1.19951;    // pT-bin ratio: x_J of separation d = k_alpha^-d
    const double k_x0 = 0.6;
    const int k_nsamp = 500;
    const double k_gen_a = -2.0;      // smooth closure generators (a, b, u_out / N_start)
    const double k_gen_b = 3.0;
    const double k_gen_uout = 1.2;

    // ---- stored PRIMER2 pieces (as v1)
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
    for ( int i = 1; i <= nb2; ++i ) { nreco = std::max( nreco, static_cast< int >( rmap -> GetBinContent( i ) ) ); }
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
    std::vector< int > r_of( nb2, -1 );
    std::vector< int > flat_r( nreco, -1 );
    for ( int k = 0; k < nb2; ++k )
    {
        const int br = static_cast< int >( rmap -> GetBinContent( k + 1 ) );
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

    // ---- helpers (as v1)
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
    auto both = [ & ]( const std::string & line ) { std::cout << "FFIT2 " << line << std::endl; txt << "FFIT2 " << line << std::endl; };
    const int ce[ 5 ] = { 0, 10, 30, 50, 90 };
    both( Form( "forward_fit_v2  %s  class %d (%d-%d %%)  run directory %s", tag.c_str(), cent, ce[ cent ], ce[ cent + 1 ], gSystem -> pwd() ) );
    both( Form( "WINDOW truth leading bins %d-%d = %.1f-%.1f GeV, sub-leading > %.1f GeV; x_J bins %.3f-%.3f; x_d = %.5f^-d, x0 = %.2f", wlo, whi, ptb[ wlo ], ptb[ whi ], ptb[ sub_bin ], xjb[ nbins - nx ], xjb[ nbins ], k_alpha, k_x0 ) );

    // ---- templates per (leading bin l, separation d) as v1, then summed over l per separation
    auto lead_of = [ & ]( const int k ) { return std::max( k / nbins, k % nbins ); };
    auto sep_of = [ & ]( const int k ) { return std::abs( k / nbins - k % nbins ); };
    const auto c_out = fold_r( std::vector< double >( nb2, 0.0 ) );   // fakes outside the binning
    std::vector< std::vector< double > > A( nb2 );
    std::vector< std::vector< double > > Gt( nb2 );
    std::vector< std::vector< double > > Bsep( nbins, std::vector< double >( nreco, 0.0 ) );
    std::vector< std::vector< double > > G( nbins, std::vector< double >( nx, 0.0 ) );
    for ( int l = 0; l < nbins; ++l )
    {
        for ( int d = 0; d <= l; ++d )
        {
            const int L = l * nbins + d;
            std::vector< double > ind( nb2, 0.0 );
            std::vector< double > tv( nb2, 0.0 );
            for ( int k = 0; k < nb2; ++k ) { if ( lead_of( k ) == l && sep_of( k ) == d ) { ind[ k ] = 1.0; tv[ k ] = T -> GetBinContent( k + 1 ); } }
            const auto r1 = fold_r( ind );
            A[ L ].assign( nreco, 0.0 );
            for ( int j = 0; j < nreco; ++j ) { A[ L ][ j ] = r1[ j ] - c_out[ j ]; Bsep[ d ][ j ] += A[ L ][ j ]; }
            Gt[ L ] = xj_raw( tv );
            if ( l >= wlo && l < whi ) { for ( int m = 0; m < nx; ++m ) { G[ d ][ m ] += Gt[ L ][ m ]; } }
        }
    }
    std::vector< double > xd( nbins, 0.0 );
    for ( int d = 0; d < nbins; ++d ) { xd[ d ] = std::pow( k_alpha, -d ); }
    {
        double sm = 0;
        double sc = 0;
        for ( int d = 0; d < nbins; ++d ) { for ( int j = 0; j < nreco; ++j ) { sm += Bsep[ d ][ j ]; } }
        for ( int j = 0; j < nreco; ++j ) { sc += c_out[ j ]; }
        both( Form( "TEMPLATES %d separations; reco skim bins %d; simulation reco integral: matched + fakes with a pair in the binning %.4g, fakes outside %.4g; data integral %.4g",
                    nbins, nreco, sm, sc, dsum ) );
    }

    // ---- models: parameters -> weight per separation w_d and n_fakeout
    struct Model
    {
        std::string name;
        std::vector< std::string > pn;
        bool linear;
        std::function< void( const std::vector< double > &, std::vector< double > &, double & ) > map;
    };
    std::vector< Model > models;
    {
        std::vector< std::string > pv;
        for ( int d = 0; d <= nx; ++d ) { pv.push_back( Form( "u_d%d", d ) ); }
        auto p1 = pv;
        p1.push_back( "u_out" );
        models.push_back( { "V1", p1, true, [ = ]( const std::vector< double > & p, std::vector< double > & w, double & nf )
            { for ( int d = 0; d < nbins; ++d ) { w[ d ] = ( d <= nx ? p[ d ] : p[ nx + 1 ] ); } nf = p[ nx + 1 ]; } } );
        auto p2 = p1;
        p2.push_back( "n_fakeout" );
        models.push_back( { "V2", p2, true, [ = ]( const std::vector< double > & p, std::vector< double > & w, double & nf )
            { for ( int d = 0; d < nbins; ++d ) { w[ d ] = ( d <= nx ? p[ d ] : p[ nx + 1 ] ); } nf = p[ nx + 2 ]; } } );
        models.push_back( { "S1", { "N", "a" }, false, [ = ]( const std::vector< double > & p, std::vector< double > & w, double & nf )
            { for ( int d = 0; d < nbins; ++d ) { w[ d ] = p[ 0 ] * std::exp( p[ 1 ] * ( xd[ d ] - k_x0 ) ); } nf = p[ 0 ]; } } );
        models.push_back( { "S2", { "N", "a", "b" }, false, [ = ]( const std::vector< double > & p, std::vector< double > & w, double & nf )
            { for ( int d = 0; d < nbins; ++d ) { const double u = xd[ d ] - k_x0; w[ d ] = p[ 0 ] * std::exp( p[ 1 ] * u + p[ 2 ] * u * u ); } nf = p[ 0 ]; } } );
        models.push_back( { "S3", { "N", "a", "b", "u_out" }, false, [ = ]( const std::vector< double > & p, std::vector< double > & w, double & nf )
            { for ( int d = 0; d < nbins; ++d ) { const double u = xd[ d ] - k_x0; w[ d ] = ( d <= nx ? p[ 0 ] * std::exp( p[ 1 ] * u + p[ 2 ] * u * u ) : p[ 3 ] ); } nf = p[ 3 ]; } } );
    }
    const int nmod = models.size();
    auto reco_p = [ & ]( const Model & md, const std::vector< double > & p )
    {
        std::vector< double > w( nbins, 0.0 );
        double nf = 0;
        md.map( p, w, nf );
        std::vector< double > r( nreco, 0.0 );
        for ( int d = 0; d < nbins; ++d ) { if ( w[ d ] != 0 ) { for ( int j = 0; j < nreco; ++j ) { r[ j ] += w[ d ] * Bsep[ d ][ j ]; } } }
        for ( int j = 0; j < nreco; ++j ) { r[ j ] += nf * c_out[ j ]; }
        return r;
    };
    auto truth_p = [ & ]( const Model & md, const std::vector< double > & p )
    {
        std::vector< double > w( nbins, 0.0 );
        double nf = 0;
        md.map( p, w, nf );
        std::vector< double > y( nx, 0.0 );
        for ( int d = 0; d < nbins; ++d ) { for ( int m = 0; m < nx; ++m ) { y[ m ] += w[ d ] * G[ d ][ m ]; } }
        return y;
    };
    // half plane of the fit
    std::vector< int > ja;
    for ( int j = 0; j < nreco; ++j )
    {
        const int ix = flat_r[ j ] / nbins;
        const int iy = flat_r[ j ] % nbins;
        if ( iy > ix || derr[ j ] <= 0 ) { continue; }
        ja.push_back( j );
    }
    const int nobs = ja.size();
    both( Form( "SPACE pt1pt2: %d half-plane reco cells, diagonal statistical errors", nobs ) );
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
    auto chi2_of = [ & ]( const std::vector< double > & y, const std::vector< double > & r )
    {
        double c = 0;
        for ( const int j : ja ) { const double q = ( y[ j ] - r[ j ] ) / derr[ j ]; c += q * q; }
        return c;
    };
    double n0 = 1.0;
    {
        const auto r1 = reco_p( models[ 2 ], { 1.0, 0.0 } );
        double s = 0;
        for ( int j = 0; j < nreco; ++j ) { s += r1[ j ]; }
        n0 = ( s > 0 ? dsum / s : 1.0 );
        both( Form( "START N = u_out = data integral / simulation fold integral = %.5g, a = b = 0", n0 ) );
    }

    // ---- fit
    struct FitRes
    {
        std::vector< double > p;
        std::vector< std::vector< double > > cov;
        double chi2 { 0 };
        int ndf { 0 };
        int status { -1 };      // Migrad status (0 = ok); linear: 0 if the curvature is invertible
        int hstatus { -1 };     // HESSE status
        int covstatus { -1 };   // Minuit covariance status (3 = full accurate); linear: 3
        double edm { 0 };
        double cond { 0 };
        std::vector< double > x;
        double mean { 0 };
        double merr_lin { 0 };
        std::vector< double > xerr_lin;
    };
    auto post = [ & ]( const Model & md, FitRes & res )
    {
        const int np = md.pn.size();
        const auto yt = truth_p( md, res.p );
        res.x = shape_of( yt );
        res.mean = mean_raw( yt );
        TMatrixD Jx( nx + 1, np );
        for ( int q = 0; q < np; ++q )
        {
            const double s = std::sqrt( std::max( 0.0, res.cov[ q ][ q ] ) );
            const double h = ( s > 0 ? 1e-3 * s : 1e-6 );
            auto p2 = res.p;
            p2[ q ] += h;
            const auto y2 = truth_p( md, p2 );
            const auto x2 = shape_of( y2 );
            for ( int m = 0; m < nx; ++m ) { Jx( m, q ) = ( x2[ m ] - res.x[ m ] ) / h; }
            Jx( nx, q ) = ( mean_raw( y2 ) - res.mean ) / h;
        }
        TMatrixDSym cv( np );
        for ( int q = 0; q < np; ++q ) { for ( int s = 0; s < np; ++s ) { cv( q, s ) = res.cov[ q ][ s ]; } }
        cv.Similarity( Jx );
        res.xerr_lin.assign( nx, 0.0 );
        for ( int m = 0; m < nx; ++m ) { res.xerr_lin[ m ] = std::sqrt( std::max( 0.0, cv( m, m ) ) ); }
        res.merr_lin = std::sqrt( std::max( 0.0, cv( nx, nx ) ) );
    };
    auto fit = [ & ]( const Model & md, const std::vector< double > & y, const std::vector< double > & p_init )
    {
        FitRes res;
        const int np = md.pn.size();
        res.ndf = nobs - np;
        res.cov.assign( np, std::vector< double >( np, 0.0 ) );
        if ( md.linear )
        {
            // exact weighted linear least squares: columns = fold of the unit parameter vectors (the maps are linear and homogeneous)
            TMatrixD J( nobs, np );
            TVectorD yw( nobs );
            for ( int i = 0; i < nobs; ++i ) { yw( i ) = y[ ja[ i ] ] / derr[ ja[ i ] ]; }
            for ( int q = 0; q < np; ++q )
            {
                std::vector< double > e( np, 0.0 );
                e[ q ] = 1.0;
                const auto col = reco_p( md, e );
                for ( int i = 0; i < nobs; ++i ) { J( i, q ) = col[ ja[ i ] ] / derr[ ja[ i ] ]; }
            }
            TMatrixDSym H( TMatrixDSym::kAtA, J );
            {
                TMatrixDSym Hn( np );
                for ( int q = 0; q < np; ++q ) { for ( int s = 0; s < np; ++s ) { Hn( q, s ) = H( q, s ) / std::sqrt( H( q, q ) * H( s, s ) ); } }
                TMatrixDSymEigen eg( Hn );
                const TVectorD ev = eg.GetEigenValues();
                double emin = 1e300;
                double emax = 0;
                for ( int q = 0; q < np; ++q ) { emin = std::min( emin, ev( q ) ); emax = std::max( emax, ev( q ) ); }
                res.cond = ( emin > 0 ? emax / emin : 1e300 );
            }
            TMatrixDSym Hi( H );
            double det = 0;
            Hi.Invert( &det );
            const TVectorD g = TMatrixD( TMatrixD::kTransposed, J ) * yw;
            const TVectorD sol = Hi * g;
            res.p.assign( np, 0.0 );
            for ( int q = 0; q < np; ++q ) { res.p[ q ] = sol( q ); for ( int s = 0; s < np; ++s ) { res.cov[ q ][ s ] = Hi( q, s ); } }
            res.status = ( det != 0 ? 0 : 1 );
            res.hstatus = res.status;
            res.covstatus = ( det != 0 ? 3 : 0 );
        }
        else
        {
            auto * mn = ROOT::Math::Factory::CreateMinimizer( "Minuit2", "Migrad" );
            if ( !mn ) { std::cout << "no Minuit2" << std::endl; return res; }
            auto fcn = [ & ]( const double * q )
            {
                std::vector< double > pp( q, q + np );
                return chi2_of( y, reco_p( md, pp ) );
            };
            ROOT::Math::Functor f( fcn, np );
            mn -> SetFunction( f );
            for ( int q = 0; q < np; ++q )
            {
                const bool norm = ( md.pn[ q ] == "N" || md.pn[ q ] == "u_out" );
                mn -> SetVariable( q, md.pn[ q ], p_init[ q ], norm ? 0.01 * std::fabs( p_init[ q ] ) + 1e-12 : 0.1 );
            }
            mn -> SetErrorDef( 1.0 );
            mn -> SetStrategy( 1 );
            mn -> SetTolerance( 1e-5 );
            mn -> SetMaxFunctionCalls( 200000 );
            mn -> SetPrintLevel( 0 );
            mn -> Minimize();
            res.status = mn -> Status();
            res.edm = mn -> Edm();
            mn -> Hesse();
            res.hstatus = mn -> Status();
            res.covstatus = mn -> CovMatrixStatus();
            const double * xs = mn -> X();
            res.p.assign( xs, xs + np );
            for ( int q = 0; q < np; ++q ) { for ( int s = 0; s < np; ++s ) { res.cov[ q ][ s ] = mn -> CovMatrix( q, s ); } }
            delete mn;
        }
        res.chi2 = chi2_of( y, reco_p( md, res.p ) );
        post( md, res );
        return res;
    };
    auto p_start = [ & ]( const Model & md )
    {
        std::vector< double > p( md.pn.size(), 0.0 );
        for ( size_t q = 0; q < md.pn.size(); ++q ) { if ( md.pn[ q ] == "N" || md.pn[ q ] == "u_out" ) { p[ q ] = n0; } }
        return p;
    };
    // (i) parameter sampling from the covariance
    TRandom3 rsamp( seed + 1000 + 31 * cent );
    auto sample = [ & ]( const Model & md, const FitRes & res, std::vector< double > & xrms, double & mrms )
    {
        const int np = md.pn.size();
        TMatrixDSym cv( np );
        for ( int q = 0; q < np; ++q ) { for ( int s = 0; s < np; ++s ) { cv( q, s ) = res.cov[ q ][ s ]; } }
        // square root via the eigen decomposition (negative eigenvalues set to 0)
        TMatrixDSymEigen eg( cv );
        const TVectorD ev = eg.GetEigenValues();
        const TMatrixD evec = eg.GetEigenVectors();
        TMatrixD L( np, np );
        for ( int q = 0; q < np; ++q ) { for ( int s = 0; s < np; ++s ) { L( q, s ) = evec( q, s ) * std::sqrt( std::max( 0.0, ev( s ) ) ); } }
        std::vector< double > s1( nx + 1, 0.0 );
        std::vector< double > s2( nx + 1, 0.0 );
        for ( int t = 0; t < k_nsamp; ++t )
        {
            std::vector< double > z( np );
            for ( int q = 0; q < np; ++q ) { z[ q ] = rsamp.Gaus(); }
            auto p = res.p;
            for ( int q = 0; q < np; ++q ) { for ( int s = 0; s < np; ++s ) { p[ q ] += L( q, s ) * z[ s ]; } }
            const auto y = truth_p( md, p );
            const auto x = shape_of( y );
            const double m = mean_raw( y );
            for ( int k = 0; k < nx; ++k ) { s1[ k ] += x[ k ]; s2[ k ] += x[ k ] * x[ k ]; }
            s1[ nx ] += m;
            s2[ nx ] += m * m;
        }
        xrms.assign( nx, 0.0 );
        for ( int k = 0; k <= nx; ++k )
        {
            const double mu = s1[ k ] / k_nsamp;
            const double r = std::sqrt( std::max( 0.0, s2[ k ] / k_nsamp - mu * mu ) );
            if ( k < nx ) { xrms[ k ] = r; } else { mrms = r; }
        }
    };

    // ---- closure hypotheses of v1 (shape weights with the pT1 marginal kept, forward_fold_v1's shape_weights)
    auto shape_weights = [ & ]( const std::string & name, const std::vector< double > & target )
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
        return w;
    };
    struct Hyp { std::string name; std::vector< double > w; };
    std::vector< Hyp > hyps;
    hyps.push_back( { "simtruth", std::vector< double >( nb2, 1.0 ) } );
    const char * cls[ 4 ] = { "0_10", "10_30", "30_50", "50_90" };
    auto add_target = [ & ]( const std::string & name, TFile * f, const std::string & hname )
    {
        auto * h = ( f ? dynamic_cast< TH1 * >( f -> Get( hname.c_str() ) ) : nullptr );
        if ( !h || h -> GetNbinsX() != nx ) { both( "HYPOTHESIS " + name + ": no histogram " + hname + ", skipped" ); return; }
        std::vector< double > t( nx, 0.0 );
        for ( int m = 0; m < nx; ++m ) { t[ m ] = h -> GetBinContent( m + 1 ); }
        hyps.push_back( { name, shape_weights( name, t ) } );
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
    // linearity: sum of templates x weights against the fold of the full weight vectors; the parameterization at the simulation
    {
        for ( const auto & h : hyps )
        {
            const auto rf = fold_r( h.w );
            std::vector< double > rs = c_out;
            for ( int l = 0; l < nbins; ++l ) { for ( int d = 0; d <= l; ++d ) { const double wl = h.w[ l * nbins + ( l - d ) ]; for ( int j = 0; j < nreco; ++j ) { rs[ j ] += wl * A[ l * nbins + d ][ j ]; } } }
            double wh = 0;
            for ( int j = 0; j < nreco; ++j ) { if ( rf[ j ] != 0 ) { wh = std::max( wh, std::fabs( rs[ j ] / rf[ j ] - 1 ) ); } }
            both( Form( "LINEARITY %s: largest |sum of templates x weights / fold - 1| %.2e", h.name.c_str(), wh ) );
        }
        const auto rf1 = fold_r( std::vector< double >( nb2, 1.0 ) );
        std::string l = "LINEARITY models at the simulation (all weights 1) against the fold of the simulation:";
        for ( const auto & md : models )
        {
            std::vector< double > p( md.pn.size(), 0.0 );
            for ( size_t q = 0; q < md.pn.size(); ++q ) { if ( md.linear || md.pn[ q ] == "N" || md.pn[ q ] == "u_out" ) { p[ q ] = 1.0; } }
            const auto r = reco_p( md, p );
            double m = 0;
            for ( int j = 0; j < nreco; ++j ) { if ( rf1[ j ] != 0 ) { m = std::max( m, std::fabs( r[ j ] / rf1[ j ] - 1 ) ); } }
            l += Form( " %s %.2e", md.name.c_str(), m );
        }
        both( l );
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
    std::vector< FitRes > fres( nmod );
    for ( int im = 0; im < nmod; ++im )
    {
        const auto & md = models[ im ];
        std::vector< double > init = p_start( md );
        if ( md.name == "S3" ) { init = { fres[ 3 ].p[ 0 ], fres[ 3 ].p[ 1 ], fres[ 3 ].p[ 2 ], fres[ 3 ].p[ 0 ] }; }   // from the S2 fit
        fres[ im ] = fit( md, data, init );
    }
    // diagnostic: profiled chi2 of S2 on an (a, b) grid (N profiled analytically: S1 / S2 are proportional to N), to see whether the
    // Minuit minimum is the global one and what the best smooth point (|a|, |b| <= 10) gives
    {
        double best = 1e300;
        double ba = 0;
        double bb = 0;
        double bests = 1e300;
        double sa = 0;
        double sb = 0;
        for ( int ia = 0; ia <= 160; ++ia )
        {
            for ( int ib = 0; ib <= 320; ++ib )
            {
                const double a = -40.0 + ia;
                const double b = -1500.0 + 5.0 * ib;
                const auto r = reco_p( models[ 3 ], { 1.0, a, b } );
                double syr = 0;
                double srr = 0;
                for ( const int j : ja ) { syr += data[ j ] * r[ j ] / ( derr[ j ] * derr[ j ] ); srr += r[ j ] * r[ j ] / ( derr[ j ] * derr[ j ] ); }
                const double nn = ( srr > 0 ? syr / srr : 0.0 );
                double c = 0;
                for ( const int j : ja ) { const double q = ( data[ j ] - nn * r[ j ] ) / derr[ j ]; c += q * q; }
                if ( c < best ) { best = c; ba = a; bb = b; }
                if ( std::fabs( a ) <= 10 && std::fabs( b ) <= 10 && c < bests ) { bests = c; sa = a; sb = b; }
            }
        }
        both( Form( "SCAN S2 profiled chi2 on the grid a -40..120 (step 1), b -1500..100 (step 5): minimum %.2f at a %.0f b %.0f; within |a|, |b| <= 10: %.2f at a %.0f b %.0f; Minuit S2 %.2f at a %.3g b %.4g",
                    best, ba, bb, bests, sa, sb, fres[ 3 ].chi2, fres[ 3 ].p[ 1 ], fres[ 3 ].p[ 2 ] ) );
    }
    std::vector< std::vector< double > > xsamp( nmod );
    std::vector< double > msamp( nmod, 0.0 );
    for ( int im = 0; im < nmod; ++im ) { sample( models[ im ], fres[ im ], xsamp[ im ], msamp[ im ] ); }

    // ---- (ii) statistical toys (generation as v1)
    TRandom3 rnd( seed + 17 * cent );
    std::vector< std::vector< double > > t1( nmod, std::vector< double >( nx + 1, 0.0 ) );
    auto t2 = t1;
    std::vector< int > tbad( nmod, 0 );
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
        for ( int im = 0; im < nmod; ++im )
        {
            const auto r = fit( models[ im ], toy, fres[ im ].p );
            if ( r.status != 0 ) { ++tbad[ im ]; }
            for ( int m = 0; m < nx; ++m ) { t1[ im ][ m ] += r.x[ m ]; t2[ im ][ m ] += r.x[ m ] * r.x[ m ]; }
            t1[ im ][ nx ] += r.mean;
            t2[ im ][ nx ] += r.mean * r.mean;
        }
        if ( t % 50 == 0 ) { std::cout << "toy " << t << std::endl; }
    }
    auto tmean = [ & ]( const double a ) { return ntoys > 0 ? a / ntoys : 0.0; };
    auto trms = [ & ]( const double a, const double b ) { if ( ntoys <= 1 ) { return 0.0; } const double m = a / ntoys; return std::sqrt( std::max( 0.0, b / ntoys - m * m ) ); };

    // ---- output of the data fits
    auto * fo = TFile::Open( ( outfile + ".root" ).c_str(), "RECREATE" );
    if ( !fo || fo -> IsZombie() ) { std::cout << "cannot write " << outfile << ".root" << std::endl; return 1; }
    fo -> cd();
    auto par = [ & ]( const std::string & n, const double v ) { TParameter< double > p( n.c_str(), v ); p.Write(); };
    {
        TH1D hz( "h_rxj_data_yield", ";x_{J}^{reco};reco pairs (window, raw projection)", nbins, xjb.data() );
        const auto z = rxj_of( data );
        for ( int m = 0; m < nx; ++m ) { hz.SetBinContent( nbins - nx + m + 1, z[ m ] ); }
        hz.Write();
        TH1D hu( "h_xj_unfolded_it2", ";x_{J};1/N dN/dx_{J}", nbins, xjb.data() );
        for ( int m = 0; m < nx; ++m ) { hu.SetBinContent( nbins - nx + m + 1, xu[ m ] ); }
        hu.Write();
        par( "mean_unfolded_it2", mu );
    }
    for ( int im = 0; im < nmod; ++im )
    {
        const auto & md = models[ im ];
        const auto & r = fres[ im ];
        const int np = md.pn.size();
        const double etoy = trms( t1[ im ][ nx ], t2[ im ][ nx ] );
        both( "" );
        both( Form( "==== %s (%d parameters, %s)", md.name.c_str(), np, md.linear ? "linear least squares" : "Minuit2 Migrad + HESSE" ) );
        both( Form( "%s chi2/ndf %.2f / %d = %.3f; status migrad %d hesse %d covariance %d edm %.2e%s; toys with status != 0: %d / %d",
                    md.name.c_str(), r.chi2, r.ndf, r.ndf > 0 ? r.chi2 / r.ndf : 0.0, r.status, r.hstatus, r.covstatus, r.edm,
                    md.linear ? Form( " condition number %.3g", r.cond ) : "", tbad[ im ], ntoys ) );
        std::string lp = Form( "%s parameters:", md.name.c_str() );
        for ( int q = 0; q < np; ++q ) { lp += Form( " %s %.5g +- %.3g", md.pn[ q ].c_str(), r.p[ q ], std::sqrt( std::max( 0.0, r.cov[ q ][ q ] ) ) ); }
        for ( int q = 0; q < np; ++q ) { if ( md.pn[ q ] == "N" || md.pn[ q ] == "u_out" ) { lp += Form( " [%s / N_start %.4f]", md.pn[ q ].c_str(), r.p[ q ] / n0 ); } }
        both( lp );
        if ( !md.linear )
        {
            for ( int q = 0; q < np; ++q )
            {
                std::string lc = Form( "%s correlation %-6s", md.name.c_str(), md.pn[ q ].c_str() );
                for ( int s = 0; s < np; ++s ) { lc += Form( " %+.3f", r.cov[ q ][ s ] / std::sqrt( std::max( 1e-300, r.cov[ q ][ q ] * r.cov[ s ][ s ] ) ) ); }
                both( lc );
            }
        }
        {
            std::vector< double > w( nbins, 0.0 );
            double nf = 0;
            md.map( r.p, w, nf );
            std::string lw = Form( "%s weight per separation / N_start (d = 0..%d):", md.name.c_str(), nbins - 1 );
            for ( int d = 0; d < nbins; ++d ) { lw += Form( " %.3f", w[ d ] / n0 ); }
            lw += Form( "; n_fakeout / N_start %.3f", nf / n0 );
            both( lw );
        }
        both( Form( "%s x_J bin: low-high  fit +- samp  [toy rms]  (lin)  unfolded it2", md.name.c_str() ) );
        for ( int m = 0; m < nx; ++m )
        {
            both( Form( "%s   %.3f-%.3f  %.4f +- %.4f  [%.4f]  (%.4f)  %.4f", md.name.c_str(), xjb[ nbins - nx + m ], xjb[ nbins - nx + m + 1 ], r.x[ m ], xsamp[ im ][ m ],
                        trms( t1[ im ][ m ], t2[ im ][ m ] ), r.xerr_lin[ m ], xu[ m ] ) );
        }
        both( Form( "%s <x_J> %.4f +- %.4f (samp, %d sets) +- %.4f (toys, toy mean %.4f, %d toys) [lin %.4f]; unfolded it2 %.4f%s", md.name.c_str(), r.mean, msamp[ im ], k_nsamp,
                    etoy, tmean( t1[ im ][ nx ] ), ntoys, r.merr_lin, mu, have_unf ? "" : " (not read)" ) );
        // histograms
        const std::string sfx = md.name;
        TH1D hx( Form( "h_fit_xj_%s", sfx.c_str() ), ";x_{J};1/N dN/dx_{J}", nbins, xjb.data() );
        TH1D ht( Form( "h_fit_xjtoy_%s", sfx.c_str() ), ";x_{J};toy mean, error = toy rms", nbins, xjb.data() );
        for ( int m = 0; m < nx; ++m )
        {
            hx.SetBinContent( nbins - nx + m + 1, r.x[ m ] );
            hx.SetBinError( nbins - nx + m + 1, xsamp[ im ][ m ] );
            ht.SetBinContent( nbins - nx + m + 1, tmean( t1[ im ][ m ] ) );
            ht.SetBinError( nbins - nx + m + 1, trms( t1[ im ][ m ], t2[ im ][ m ] ) );
        }
        hx.Write();
        ht.Write();
        TH1D hp( Form( "h_fit_par_%s", sfx.c_str() ), ";parameter;value", np, 0, np );
        TH2D hcv( Form( "h_fit_parcov_%s", sfx.c_str() ), ";parameter;parameter;covariance", np, 0, np, np, 0, np );
        TH2D hcr( Form( "h_fit_parcor_%s", sfx.c_str() ), ";parameter;parameter;correlation", np, 0, np, np, 0, np );
        for ( int q = 0; q < np; ++q )
        {
            hp.GetXaxis() -> SetBinLabel( q + 1, md.pn[ q ].c_str() );
            hcv.GetXaxis() -> SetBinLabel( q + 1, md.pn[ q ].c_str() );
            hcv.GetYaxis() -> SetBinLabel( q + 1, md.pn[ q ].c_str() );
            hcr.GetXaxis() -> SetBinLabel( q + 1, md.pn[ q ].c_str() );
            hcr.GetYaxis() -> SetBinLabel( q + 1, md.pn[ q ].c_str() );
            hp.SetBinContent( q + 1, r.p[ q ] );
            hp.SetBinError( q + 1, std::sqrt( std::max( 0.0, r.cov[ q ][ q ] ) ) );
            for ( int s = 0; s < np; ++s )
            {
                hcv.SetBinContent( q + 1, s + 1, r.cov[ q ][ s ] );
                hcr.SetBinContent( q + 1, s + 1, r.cov[ q ][ s ] / std::sqrt( std::max( 1e-300, r.cov[ q ][ q ] * r.cov[ s ][ s ] ) ) );
            }
        }
        hp.Write();
        hcv.Write();
        hcr.Write();
        {
            std::vector< double > w( nbins, 0.0 );
            double nf = 0;
            md.map( r.p, w, nf );
            TH1D hw( Form( "h_fit_w_%s", sfx.c_str() ), ";pT-bin separation d;weight / N_{start}", nbins + 1, 0, nbins + 1 );
            for ( int d = 0; d < nbins; ++d ) { hw.SetBinContent( d + 1, w[ d ] / n0 ); }
            hw.SetBinContent( nbins + 1, nf / n0 );
            hw.GetXaxis() -> SetBinLabel( nbins + 1, "n_fakeout" );
            hw.Write();
        }
        const auto rfit = reco_p( md, r.p );
        {
            TH1D hpl( Form( "h_fit_pull_%s", sfx.c_str() ), ";flat reco bin;(data - fit) / #sigma", nb2, 0, nb2 );
            for ( const int j : ja ) { hpl.SetBinContent( flat_r[ j ] + 1, ( data[ j ] - rfit[ j ] ) / derr[ j ] ); }
            hpl.Write();
            const auto z = rxj_of( rfit );
            TH1D hz( Form( "h_fit_rxj_%s", sfx.c_str() ), ";x_{J}^{reco};reco pairs (window, raw projection)", nbins, xjb.data() );
            for ( int m = 0; m < nx; ++m ) { hz.SetBinContent( nbins - nx + m + 1, z[ m ] ); }
            hz.Write();
        }
        par( "mean_" + sfx, r.mean );
        par( "mean_err_samp_" + sfx, msamp[ im ] );
        par( "mean_err_toy_" + sfx, etoy );
        par( "mean_err_lin_" + sfx, r.merr_lin );
        par( "chi2_" + sfx, r.chi2 );
        par( "ndf_" + sfx, r.ndf );
        par( "status_" + sfx, r.status );
    }

    // ---- closure tests
    both( "" );
    both( "==== CLOSURE (pseudo-data = fold of a hypothesis scaled to the data integral, not fluctuated, data errors)" );
    {
        struct Pseudo { std::string name; std::vector< double > pd; std::vector< double > yt; };
        std::vector< Pseudo > ps;
        for ( const auto & h : hyps )
        {
            std::vector< double > tflat( nb2, 0.0 );
            for ( int k = 0; k < nb2; ++k ) { tflat[ k ] = T -> GetBinContent( k + 1 ) * h.w[ k ]; }
            ps.push_back( { h.name, fold_r( h.w ), xj_raw( tflat ) } );
        }
        // smooth generators at fixed parameters (the data fits of S2 / S3 can be spikes with empty x_J bins, where fit / true is undefined)
        const std::vector< double > g2 = { n0, k_gen_a, k_gen_b };
        const std::vector< double > g3 = { n0, k_gen_a, k_gen_b, k_gen_uout * n0 };
        both( Form( "CLOSURE generators smoothS2: N = N_start, a = %.2f, b = %.2f; smoothS3: the same with u_out = %.2f N_start", k_gen_a, k_gen_b, k_gen_uout ) );
        ps.push_back( { "smoothS2", reco_p( models[ 3 ], g2 ), truth_p( models[ 3 ], g2 ) } );
        ps.push_back( { "smoothS3", reco_p( models[ 4 ], g3 ), truth_p( models[ 4 ], g3 ) } );
        for ( auto & q : ps )
        {
            double s = 0;
            for ( int j = 0; j < nreco; ++j ) { s += q.pd[ j ]; }
            for ( int j = 0; j < nreco; ++j ) { q.pd[ j ] *= dsum / s; }
            const auto xt = shape_of( q.yt );
            const double mt = mean_raw( q.yt );
            fo -> cd();
            TH1D htr( Form( "h_clos_true_%s", q.name.c_str() ), ";x_{J};1/N dN/dx_{J}", nbins, xjb.data() );
            for ( int m = 0; m < nx; ++m ) { htr.SetBinContent( nbins - nx + m + 1, xt[ m ] ); }
            htr.Write();
            for ( int im = 0; im < nmod; ++im )
            {
                const auto & md = models[ im ];
                std::vector< double > init = p_start( md );
                if ( md.name == "S3" ) { init = { n0, 0.0, 0.0, n0 }; }
                const auto rr = fit( md, q.pd, init );
                double dev = 0;
                std::string lb;
                for ( int m = 0; m < nx; ++m )
                {
                    if ( xt[ m ] > 0 ) { dev = std::max( dev, std::fabs( rr.x[ m ] / xt[ m ] - 1 ) ); }
                    lb += Form( " %.4f", xt[ m ] > 0 ? rr.x[ m ] / xt[ m ] : 0.0 );
                }
                both( Form( "CLOSURE %s %s: largest |fit / true - 1| %.2e, <x_J> fit - true %+.5f (true %.4f), chi2/ndf %.3g / %d, status %d; fit / true per bin:%s",
                            q.name.c_str(), md.name.c_str(), dev, rr.mean - mt, mt, rr.chi2, rr.ndf, rr.status, lb.c_str() ) );
                TH1D hf( Form( "h_clos_fit_%s_%s", q.name.c_str(), md.name.c_str() ), ";x_{J};1/N dN/dx_{J}", nbins, xjb.data() );
                for ( int m = 0; m < nx; ++m ) { hf.SetBinContent( nbins - nx + m + 1, rr.x[ m ] ); }
                hf.Write();
                par( Form( "clos_maxdev_%s_%s", q.name.c_str(), md.name.c_str() ), dev );
                par( Form( "clos_dmean_%s_%s", q.name.c_str(), md.name.c_str() ), rr.mean - mt );
            }
        }
    }
    // ---- summary
    both( "" );
    std::string ls = Form( "SUMMARY class %d <x_J>: unfolded it2 %.4f;", cent, mu );
    for ( int im = 0; im < nmod; ++im )
    {
        ls += Form( " %s %.4f +-%.4f(samp) +-%.4f(toy) chi2/ndf %.1f/%d;", models[ im ].name.c_str(), fres[ im ].mean, msamp[ im ], trms( t1[ im ][ nx ], t2[ im ][ nx ] ), fres[ im ].chi2, fres[ im ].ndf );
    }
    both( ls );
    fo -> Close();
    txt.close();
    std::cout << "Wrote " << outfile << ".root and .txt" << std::endl;
    return 0;
}

#endif
