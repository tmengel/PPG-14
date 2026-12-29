#ifndef _RESPONSE_DIAG_V2_C_
#define _RESPONSE_DIAG_V2_C_

// response_diag_v2.C (2026-12-23): exact refold comparison and simulation-statistics errors of the refolded prediction.
//   Part A (exact refold). response_diag_v1.C rebuilt the response from the PRIMER2 pieces and clamped each reco bin's fake
//          content at zero (f = max( 0, r - fill )). RooUnfold keeps negative fake bins; the mirrored response (negative sideband
//          weights) has them in 0-30 %, so v1 did not reproduce the stored MIRROR result there. This macro does not rebuild anything:
//          it takes the stored final response (h_flat_reco_skim, h_flat_truth_skim, h_flat_response_skim of the final response file,
//          the inputs of RooUnfoldResponse response_noempty) and the stored data skim, reruns RooUnfoldBayes( N_f, no smoothing,
//          handleFakes ) and checks the result against the stored h_flat_unfold_pt1pt2_<N_f - 1>. The refold is
//          r_j = sum_i M_ji / T_i u_i + u_fake F_j / sum F, F_j = meas_j - sum_i M_ji (signed), i.e. the matrix RooUnfold itself uses
//          (checked against its internal _Nji / _nCi x _nbarCi). chi2 definitions as v1: half plane iy <= ix with the errors of
//          h_data_flat_pt1pt2; 7 reco x_J bins with diagonal data errors from 300 Gaussian toys of the half plane (same seed).
//   Part B (simulation statistics). Toys of the final response: every independent piece is moved by a Gaussian with its sum-w^2
//          variance (the prior weights are event weights of the final response, so its sum-w^2 carries them): matched cells, fakes
//          per reco bin (var = var(meas) - sum var(matched)), misses per truth bin (var = var(truth) - sum var(matched)). Every pair is
//          filled twice (pT1 <-> pT2 mirror): a cell and its mirror move together, and a cell that is its own mirror has variance
//          2 x the stored sum-w^2 (filled twice with the same weight). measured' = sum matched' + fakes', truth' = sum matched' + misses'.
//          (i) forward: the stored unfolded truth (incl. the fake cause) folded with each toy response;
//          (ii) full: the data unfolded with each toy response (RooUnfoldBayes, same settings) and refolded with the same toy.
//          sigma_sim per reco cell = toy RMS; x_J sim error = toy RMS of the reco x_J of the refold. chi2 with
//          sigma^2 = sigma_data^2 + sigma_sim^2 (diagonal), and on the half plane also with the full toy covariance of the prediction.
//          The prior weights are held fixed (not re-derived per toy): the stat of PRIMER1 / PRIMER2 that sets them is not propagated.
// Inputs : run directory (response_matrices/ final response file, unfolding_hists/ data and stored result)
// Outputs: <outdir>/<label>.txt, <outdir>/<label>_c<c>.root (maps of data, refold, sigma_data, sigma_sim, pulls, N_eff)
//   root -l -b -q 'response_diag_v2.C+("<config>","<rundir>","<label>","<outdir>",2,500)'
// Needs ROOT_INCLUDE_PATH with src/dijetana (read_binning.h, histo_opps.h); RooUnfold from the ROOT of the release.

#include "read_binning.h"
#include "histo_opps.h"

#include <RooUnfoldBayes.h>
#include <RooUnfoldResponse.h>

#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TMatrixD.h>
#include <TMatrixDSym.h>
#include <TRandom3.h>
#include <TSystem.h>
#include <TVectorD.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>

// access to the internal cause vector and mapping of RooUnfoldBayes (protected members)
class BayesPeek : public RooUnfoldBayes
{
 public:
    BayesPeek( const RooUnfoldResponse * r, const TH1 * m, const int n ) : RooUnfoldBayes( r, m, n, false, true ) { SetVerbose( 0 ); }
    const TVectorD & nbar() const { return _nbarCi; }
    const TMatrixD & nji() const { return _Nji; }
    const TVectorD & nci() const { return _nCi; }
};

int response_diag_v2( const std::string & config = "binning_AA.config"
                    , const std::string & rundir = "."
                    , const std::string & label  = "nominal"
                    , const std::string & outdir = "."
                    , const int nfin             = 2
                    , const int ntoy             = 500
                    , const int dofull           = 1 )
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
    const int wlo = mreg[ 1 ];
    const int whi = mreg[ 2 ];
    const unsigned seed = 20261212;
    const int nx = 7;

    TH1::AddDirectory( kFALSE );
    gSystem -> mkdir( outdir.c_str(), true );
    FILE * txt = fopen( ( outdir + "/" + label + ".txt" ).c_str(), "w" );
    auto both = [ & ]( const std::string & line ) { std::cout << line << std::endl; if ( txt ) { fprintf( txt, "%s\n", line.c_str() ); fflush( txt ); } };
    both( Form( "response_diag_v2  label %s  run directory %s  N_f %d  toys %d  full %d", label.c_str(), rundir.c_str(), nfin, ntoy, dofull ) );

    const int ce[ 5 ] = { 0, 10, 30, 50, 90 };
    for ( int cent = 0; cent < 4; ++cent )
    {
        const std::string tag = Form( "AA_cent_%d_r03", cent );
        auto * fr = TFile::Open( Form( "%s/response_matrices/response_matrix_%s_nominal.root", rundir.c_str(), tag.c_str() ) );
        if ( !fr || fr -> IsZombie() ) { both( Form( "class %d: no final response", cent ) ); continue; }
        auto * Hm   = dynamic_cast< TH1D * >( fr -> Get( "h_flat_reco_skim" ) );
        auto * Ht   = dynamic_cast< TH1D * >( fr -> Get( "h_flat_truth_skim" ) );
        auto * Hr   = dynamic_cast< TH2D * >( fr -> Get( "h_flat_response_skim" ) );
        auto * tmap = dynamic_cast< TH1D * >( fr -> Get( "h_flat_truth_mapping" ) );
        auto * rmap = dynamic_cast< TH1D * >( fr -> Get( "h_flat_reco_mapping" ) );
        auto * Rst  = dynamic_cast< RooUnfoldResponse * >( fr -> Get( "response_noempty" ) );
        if ( !Hm || !Ht || !Hr || !tmap || !rmap || !Rst ) { both( Form( "class %d: final response file lacks the pieces", cent ) ); fr -> Close(); continue; }
        for ( TH1 * h : std::vector< TH1 * >{ Hm, Ht, Hr, tmap, rmap } ) { h -> SetDirectory( nullptr ); }
        fr -> Close();
        const int nreco = Hm -> GetNbinsX();
        const int ntruth = Ht -> GetNbinsX();
        std::vector< int > t_of( nb2, -1 ), r_of( nb2, -1 ), flat_t( ntruth, -1 ), flat_r( nreco, -1 );
        for ( int k = 0; k < nb2; ++k )
        {
            const int bt = static_cast< int >( tmap -> GetBinContent( k + 1 ) );
            const int br = static_cast< int >( rmap -> GetBinContent( k + 1 ) );
            if ( bt > 0 && bt <= ntruth ) { t_of[ k ] = bt - 1; flat_t[ bt - 1 ] = k; }
            if ( br > 0 && br <= nreco ) { r_of[ k ] = br - 1; flat_r[ br - 1 ] = k; }
        }
        // mirror partner of each skim bin (pT1 <-> pT2)
        std::vector< int > rmir( nreco, -1 ), tmir( ntruth, -1 );
        for ( int j = 0; j < nreco; ++j ) { const int k = flat_r[ j ]; rmir[ j ] = r_of[ ( k % nbins ) * nbins + k / nbins ]; }
        for ( int i = 0; i < ntruth; ++i ) { const int k = flat_t[ i ]; tmir[ i ] = t_of[ ( k % nbins ) * nbins + k / nbins ]; }

        auto * fd = TFile::Open( Form( "%s/unfolding_hists/unfolding_hists_%s_nominal.root", rundir.c_str(), tag.c_str() ) );
        if ( !fd || fd -> IsZombie() ) { both( Form( "class %d: no data file", cent ) ); continue; }
        auto * hdata = dynamic_cast< TH1D * >( fd -> Get( "h_data_flat_pt1pt2" ) );
        auto * hskim = dynamic_cast< TH1D * >( fd -> Get( "h_flat_data_skim" ) );
        auto * hstored = dynamic_cast< TH1D * >( fd -> Get( Form( "h_flat_unfold_pt1pt2_%d", nfin - 1 ) ) );
        if ( !hdata || !hskim || !hstored ) { both( Form( "class %d: data file lacks the pieces", cent ) ); fd -> Close(); continue; }
        for ( TH1 * h : std::vector< TH1 * >{ hdata, hskim, hstored } ) { h -> SetDirectory( nullptr ); }
        fd -> Close();
        std::vector< double > data( nreco, 0.0 ), derr( nreco, 0.0 );
        double dskimdiff = 0;
        for ( int j = 0; j < nreco; ++j )
        {
            data[ j ] = hdata -> GetBinContent( flat_r[ j ] + 1 );
            derr[ j ] = hdata -> GetBinError( flat_r[ j ] + 1 );
            dskimdiff = std::max( dskimdiff, std::fabs( data[ j ] - hskim -> GetBinContent( j + 1 ) ) / std::max( 1e-30, std::fabs( data[ j ] ) ) );
        }

        // ---- response pieces
        std::vector< std::vector< double > > M( nreco, std::vector< double >( ntruth, 0.0 ) ), M2( nreco, std::vector< double >( ntruth, 0.0 ) );
        std::vector< double > meas( nreco ), meas2( nreco ), tru( ntruth ), tru2( ntruth );
        for ( int j = 0; j < nreco; ++j ) { meas[ j ] = Hm -> GetBinContent( j + 1 ); meas2[ j ] = std::pow( Hm -> GetBinError( j + 1 ), 2 ); }
        for ( int i = 0; i < ntruth; ++i ) { tru[ i ] = Ht -> GetBinContent( i + 1 ); tru2[ i ] = std::pow( Ht -> GetBinError( i + 1 ), 2 ); }
        for ( int j = 0; j < nreco; ++j )
        {
            for ( int i = 0; i < ntruth; ++i ) { M[ j ][ i ] = Hr -> GetBinContent( j + 1, i + 1 ); M2[ j ][ i ] = std::pow( Hr -> GetBinError( j + 1, i + 1 ), 2 ); }
        }

        auto fold = [ & ]( const std::vector< std::vector< double > > & m, const std::vector< double > & ms, const std::vector< double > & t,
                           const std::vector< double > & u, const double ufake )
        {
            std::vector< double > f( nreco, 0.0 );
            double ftot = 0;
            for ( int j = 0; j < nreco; ++j ) { double s = 0; for ( int i = 0; i < ntruth; ++i ) { s += m[ j ][ i ]; } f[ j ] = ms[ j ] - s; ftot += f[ j ]; }
            std::vector< double > r( nreco, 0.0 );
            for ( int j = 0; j < nreco; ++j )
            {
                double s = 0;
                for ( int i = 0; i < ntruth; ++i ) { if ( t[ i ] > 0 ) { s += m[ j ][ i ] / t[ i ] * u[ i ]; } }
                r[ j ] = s + ( ftot > 0 ? ufake * f[ j ] / ftot : 0.0 );
            }
            return r;
        };
        auto * hds = dynamic_cast< TH1D * >( hskim -> Clone( "h_v2_dskim" ) );
        hds -> SetDirectory( nullptr );
        for ( int j = 0; j < nreco; ++j ) { hds -> SetBinContent( j + 1, data[ j ] ); hds -> SetBinError( j + 1, derr[ j ] ); }
        // unfold with a response; returns u (truth bins) and u_fake, and RooUnfold's own refold for the check
        auto unfold = [ & ]( const RooUnfoldResponse * resp, std::vector< double > & u, double & ufake, std::vector< double > * rint )
        {
            BayesPeek bp( resp, hds, nfin );
            auto * hu = bp.Hunfold( RooUnfolding::kNoError );
            u.assign( ntruth, 0.0 );
            for ( int i = 0; i < ntruth; ++i ) { u[ i ] = hu -> GetBinContent( i + 1 ); }
            const TVectorD & nb = bp.nbar();
            ufake = ( nb.GetNrows() > ntruth ? nb[ ntruth ] : 0.0 );
            if ( rint )
            {
                // _Nji (effects x causes) holds the simulated counts of the mapping (fake column = fakes per reco bin) and _nCi the
                // simulated truth per cause (fake cause = total fakes): P( E_j | C_i ) = _Nji / _nCi
                const TMatrixD & P = bp.nji();
                const TVectorD & nc = bp.nci();
                rint -> assign( nreco, 0.0 );
                for ( int j = 0; j < std::min( nreco, P.GetNrows() ); ++j )
                {
                    for ( int i = 0; i < std::min( P.GetNcols(), nb.GetNrows() ); ++i ) { if ( nc[ i ] > 0 ) { ( *rint )[ j ] += P( j, i ) / nc[ i ] * nb[ i ]; } }
                }
            }
            delete hu;
        };

        both( "" );
        both( Form( "==== %s class %d (%d-%d %%): reco bins %d, truth bins %d; data h_data_flat_pt1pt2 vs h_flat_data_skim max rel diff %.1e", label.c_str(), cent, ce[ cent ], ce[ cent + 1 ], nreco, ntruth, dskimdiff ) );
        {
            int nnegf = 0, nnegc = 0;
            double snegf = 0, ftot = 0;
            for ( int j = 0; j < nreco; ++j )
            {
                double s = 0;
                for ( int i = 0; i < ntruth; ++i ) { s += M[ j ][ i ]; if ( M[ j ][ i ] < 0 ) { ++nnegc; } }
                const double f = meas[ j ] - s;
                ftot += f;
                if ( f < 0 ) { ++nnegf; snegf += f; }
            }
            both( Form( "NEG %s c%d: fakes sum %.6g, negative fake bins %d (sum %.4g), negative matrix cells %d", label.c_str(), cent, ftot, nnegf, snegf, nnegc ) );
        }

        // ---- Part A: exact rerun on the stored response object and on the response rebuilt from its histograms
        std::vector< double > u, ri;
        double ufake = 0;
        unfold( Rst, u, ufake, &ri );
        double num = 0, den = 0;
        for ( int i = 0; i < ntruth; ++i ) { const double s = hstored -> GetBinContent( flat_t[ i ] + 1 ); num += std::fabs( u[ i ] - s ); den += std::fabs( s ); }
        double num_out = 0;   // stored content outside the kept truth bins
        for ( int k = 0; k < nb2; ++k ) { if ( t_of[ k ] < 0 ) { num_out += std::fabs( hstored -> GetBinContent( k + 1 ) ); } }
        both( Form( "CHECK %s c%d: RooUnfoldBayes(%d) on stored response_noempty vs stored h_flat_unfold_pt1pt2_%d: sum|diff|/sum = %.3e (stored content outside kept bins %.3g)",
                    label.c_str(), cent, nfin, nfin - 1, den > 0 ? num / den : 1.0, num_out ) );
        {
            RooUnfoldResponse rh( Hm, Ht, Hr, "rh_check", "" );
            std::vector< double > u2;
            double uf2 = 0;
            unfold( &rh, u2, uf2, nullptr );
            double n2 = 0;
            for ( int i = 0; i < ntruth; ++i ) { n2 += std::fabs( u2[ i ] - u[ i ] ); }
            both( Form( "CHECK %s c%d: response rebuilt from h_flat_{reco,truth,response}_skim vs stored object: sum|diff|/sum = %.3e (fake cause %.6g vs %.6g)",
                        label.c_str(), cent, den > 0 ? n2 / den : 1.0, uf2, ufake ) );
        }
        const std::vector< double > rf = fold( M, meas, tru, u, ufake );
        {
            double mx = 0;
            for ( int j = 0; j < nreco; ++j ) { mx = std::max( mx, std::fabs( rf[ j ] - ri[ j ] ) / std::max( 1e-9, std::fabs( rf[ j ] ) ) ); }
            both( Form( "CHECK %s c%d: refold M/T u + u_fake F/sumF vs RooUnfold _Nji / _nCi x _nbarCi: max rel diff %.3e", label.c_str(), cent, mx ) );
        }

        // chi2 definitions of v1
        auto xj_of = [ & ]( const std::vector< double > & v )
        {
            TH2D h2( "h2_diag", "", nbins, ptb.data(), nbins, ptb.data() );
            h2.SetDirectory( nullptr );
            for ( int ib = 0; ib < nb2; ++ib ) { h2.SetBinContent( h2.GetBin( ib / nbins + 1, ib % nbins + 1 ), v[ ib ] ); }
            TH1D hx( "hx_diag", "", nbins, xjb.data() );
            hx.SetDirectory( nullptr );
            histo_opps::project_xj( &h2, &hx, nbins, wlo, whi, sub_bin, nbins - 2 );
            double s = 0;
            for ( int b = 1; b <= nbins; ++b ) { s += hx.GetBinContent( b ); }
            std::vector< double > x( nbins, 0.0 );
            for ( int b = 1; b <= nbins; ++b ) { x[ b - 1 ] = ( s > 0 ? hx.GetBinContent( b ) / ( s * hx.GetBinWidth( b ) ) : 0.0 ); }
            return x;
        };
        auto rxj_of = [ & ]( const std::vector< double > & r )
        {
            std::vector< double > v( nb2, 0.0 );
            for ( int j = 0; j < nreco; ++j ) { v[ flat_r[ j ] ] = r[ j ]; }
            return xj_of( v );
        };
        std::vector< int > hp;   // half-plane cells with data errors
        for ( int j = 0; j < nreco; ++j )
        {
            const int ix = flat_r[ j ] / nbins;
            const int iy = flat_r[ j ] % nbins;
            if ( iy <= ix && derr[ j ] > 0 ) { hp.push_back( j ); }
        }
        const int nhp = hp.size();
        const auto xd = rxj_of( data );
        std::vector< double > xde( nbins, 0.0 );
        {
            TRandom3 rt( seed + 991 + cent );
            const int ntoy_r = 300;
            std::vector< double > s2( nbins, 0.0 );
            for ( int t = 0; t < ntoy_r; ++t )
            {
                std::vector< double > dt = data;
                for ( int j = 0; j < nreco; ++j )
                {
                    const int ix = flat_r[ j ] / nbins;
                    const int iy = flat_r[ j ] % nbins;
                    if ( iy > ix ) { continue; }
                    const double v = rt.Gaus( data[ j ], derr[ j ] );
                    dt[ j ] = v;
                    const int jm = r_of[ iy * nbins + ix ];
                    if ( jm >= 0 ) { dt[ jm ] = v; }
                }
                const auto xt = rxj_of( dt );
                for ( int b = 0; b < nbins; ++b ) { s2[ b ] += ( xt[ b ] - xd[ b ] ) * ( xt[ b ] - xd[ b ] ); }
            }
            for ( int b = 0; b < nbins; ++b ) { xde[ b ] = std::sqrt( s2[ b ] / ntoy_r ); }
        }
        auto chi2_hp = [ & ]( const std::vector< double > & pred, const std::vector< double > & s2sim )
        {
            double c = 0;
            for ( const int j : hp ) { const double d = data[ j ] - pred[ j ]; c += d * d / ( derr[ j ] * derr[ j ] + s2sim[ j ] ); }
            return c;
        };
        auto chi2_xj = [ & ]( const std::vector< double > & pred, const std::vector< double > & s2sim )
        {
            const auto x = rxj_of( pred );
            double c = 0;
            for ( int b = nbins - nx; b < nbins; ++b ) { const double s2 = xde[ b ] * xde[ b ] + s2sim[ b ]; if ( s2 > 0 ) { c += ( x[ b ] - xd[ b ] ) * ( x[ b ] - xd[ b ] ) / s2; } }
            return c;
        };
        const std::vector< double > zr( nreco, 0.0 ), zx( nbins, 0.0 );
        const double c0 = chi2_hp( rf, zr );
        const double cx0 = chi2_xj( rf, zx );
        both( Form( "EXACT %s c%d: refold it%d half plane chi2 %.1f / %d = %.2f, x_J chi2 %.1f (7 bins), data errors only", label.c_str(), cent, nfin, c0, nhp, c0 / nhp, cx0 ) );

        // ---- Part B: response toys
        // effective number of simulated events of the simulated reco yield per cell (diagonal cells: variance 2 x stored)
        std::vector< double > vmeas( nreco ), neff( nreco );
        for ( int j = 0; j < nreco; ++j ) { vmeas[ j ] = meas2[ j ] * ( rmir[ j ] == j ? 2.0 : 1.0 ); neff[ j ] = ( vmeas[ j ] > 0 ? meas[ j ] * meas[ j ] / vmeas[ j ] : 0.0 ); }
        // fake and miss variances
        std::vector< double > vfake( nreco, 0.0 ), vmiss( ntruth, 0.0 ), fk( nreco, 0.0 ), ms( ntruth, 0.0 );
        int nclipf = 0, nclipm = 0;
        for ( int j = 0; j < nreco; ++j )
        {
            double s = 0, s2 = 0;
            for ( int i = 0; i < ntruth; ++i ) { s += M[ j ][ i ]; s2 += M2[ j ][ i ]; }
            fk[ j ] = meas[ j ] - s;
            vfake[ j ] = meas2[ j ] - s2;
            if ( vfake[ j ] < 0 ) { ++nclipf; vfake[ j ] = 0; }
            if ( rmir[ j ] == j ) { vfake[ j ] *= 2.0; }
        }
        for ( int i = 0; i < ntruth; ++i )
        {
            double s = 0, s2 = 0;
            for ( int j = 0; j < nreco; ++j ) { s += M[ j ][ i ]; s2 += M2[ j ][ i ]; }
            ms[ i ] = tru[ i ] - s;
            vmiss[ i ] = tru2[ i ] - s2;
            if ( vmiss[ i ] < 0 ) { ++nclipm; vmiss[ i ] = 0; }
            if ( tmir[ i ] == i ) { vmiss[ i ] *= 2.0; }
        }
        {
            double asym = 0;
            for ( int j = 0; j < nreco; ++j ) { for ( int i = 0; i < ntruth; ++i ) { if ( rmir[ j ] >= 0 && tmir[ i ] >= 0 ) { asym = std::max( asym, std::fabs( M[ j ][ i ] - M[ rmir[ j ] ][ tmir[ i ] ] ) / std::max( 1e-30, std::fabs( M[ j ][ i ] ) + 1e-30 ) ); } } }
            both( Form( "TOYS %s c%d: mirror symmetry of the matrix max rel diff %.1e; fake variances clipped at 0: %d, miss variances clipped: %d", label.c_str(), cent, asym, nclipf, nclipm ) );
        }
        TRandom3 rnd( seed + 5000 + 100 * cent );
        std::vector< std::vector< double > > tf( ntoy, std::vector< double >( nreco ) ), tu( ntoy, std::vector< double >( nreco ) );
        std::vector< std::vector< double > > xf( ntoy ), xu( ntoy );
        auto * hm2 = dynamic_cast< TH1D * >( Hm -> Clone( "h_v2_m" ) );
        auto * ht2 = dynamic_cast< TH1D * >( Ht -> Clone( "h_v2_t" ) );
        auto * hr2 = dynamic_cast< TH2D * >( Hr -> Clone( "h_v2_r" ) );
        for ( TH1 * h : std::vector< TH1 * >{ hm2, ht2, hr2 } ) { h -> SetDirectory( nullptr ); }
        std::vector< std::vector< double > > Mt( nreco, std::vector< double >( ntruth, 0.0 ) );
        std::vector< double > mt( nreco ), tt( ntruth ), ft( nreco ), mst( ntruth );
        int nfail = 0;
        for ( int t = 0; t < ntoy; ++t )
        {
            for ( int j = 0; j < nreco; ++j ) { for ( int i = 0; i < ntruth; ++i ) { Mt[ j ][ i ] = std::nan( "" ); } }
            for ( int j = 0; j < nreco; ++j )
            {
                for ( int i = 0; i < ntruth; ++i )
                {
                    if ( !std::isnan( Mt[ j ][ i ] ) ) { continue; }
                    const int jm = rmir[ j ];
                    const int im = tmir[ i ];
                    if ( M2[ j ][ i ] <= 0 ) { Mt[ j ][ i ] = M[ j ][ i ]; if ( jm >= 0 && im >= 0 ) { Mt[ jm ][ im ] = M[ jm ][ im ]; } continue; }
                    const bool self = ( jm == j && im == i );
                    const double d = rnd.Gaus( 0.0, std::sqrt( M2[ j ][ i ] * ( self ? 2.0 : 1.0 ) ) );
                    Mt[ j ][ i ] = M[ j ][ i ] + d;
                    if ( jm >= 0 && im >= 0 && !self ) { Mt[ jm ][ im ] = M[ jm ][ im ] + d; }
                }
            }
            std::fill( ft.begin(), ft.end(), std::nan( "" ) );
            for ( int j = 0; j < nreco; ++j )
            {
                if ( !std::isnan( ft[ j ] ) ) { continue; }
                const double d = rnd.Gaus( 0.0, std::sqrt( vfake[ j ] ) );
                ft[ j ] = fk[ j ] + d;
                if ( rmir[ j ] >= 0 && rmir[ j ] != j ) { ft[ rmir[ j ] ] = fk[ rmir[ j ] ] + d; }
            }
            std::fill( mst.begin(), mst.end(), std::nan( "" ) );
            for ( int i = 0; i < ntruth; ++i )
            {
                if ( !std::isnan( mst[ i ] ) ) { continue; }
                const double d = rnd.Gaus( 0.0, std::sqrt( vmiss[ i ] ) );
                mst[ i ] = ms[ i ] + d;
                if ( tmir[ i ] >= 0 && tmir[ i ] != i ) { mst[ tmir[ i ] ] = ms[ tmir[ i ] ] + d; }
            }
            for ( int j = 0; j < nreco; ++j ) { double s = 0; for ( int i = 0; i < ntruth; ++i ) { s += Mt[ j ][ i ]; } mt[ j ] = s + ft[ j ]; }
            for ( int i = 0; i < ntruth; ++i ) { double s = 0; for ( int j = 0; j < nreco; ++j ) { s += Mt[ j ][ i ]; } tt[ i ] = s + mst[ i ]; }
            // (i) forward: stored unfolded truth and fake cause folded with the toy response
            tf[ t ] = fold( Mt, mt, tt, u, ufake );
            xf[ t ] = rxj_of( tf[ t ] );
            // (ii) full: data unfolded with the toy response and refolded with it
            if ( dofull )
            {
                for ( int j = 0; j < nreco; ++j ) { hm2 -> SetBinContent( j + 1, mt[ j ] ); hm2 -> SetBinError( j + 1, std::sqrt( vmeas[ j ] ) ); }
                for ( int i = 0; i < ntruth; ++i ) { ht2 -> SetBinContent( i + 1, tt[ i ] ); }
                for ( int j = 0; j < nreco; ++j ) { for ( int i = 0; i < ntruth; ++i ) { hr2 -> SetBinContent( j + 1, i + 1, Mt[ j ][ i ] ); } }
                RooUnfoldResponse rt( hm2, ht2, hr2, "rh_toy", "" );
                std::vector< double > ut;
                double uft = 0;
                unfold( &rt, ut, uft, nullptr );
                tu[ t ] = fold( Mt, mt, tt, ut, uft );
                bool bad = false;
                for ( const double v : tu[ t ] ) { if ( !std::isfinite( v ) ) { bad = true; } }
                if ( bad ) { ++nfail; tu[ t ] = rf; }
                xu[ t ] = rxj_of( tu[ t ] );
            }
            else
            {
                tu[ t ] = rf;
                xu[ t ] = rxj_of( rf );
            }
        }
        delete hm2; delete ht2; delete hr2;
        // toy moments
        auto moments = [ & ]( const std::vector< std::vector< double > > & v, const int n, std::vector< double > & mean, std::vector< double > & var )
        {
            mean.assign( n, 0.0 );
            var.assign( n, 0.0 );
            for ( int t = 0; t < ntoy; ++t ) { for ( int k = 0; k < n; ++k ) { mean[ k ] += v[ t ][ k ] / ntoy; } }
            for ( int t = 0; t < ntoy; ++t ) { for ( int k = 0; k < n; ++k ) { var[ k ] += std::pow( v[ t ][ k ] - mean[ k ], 2 ) / ( ntoy - 1 ); } }
        };
        std::vector< double > mf, vf, mu, vu, mxf, vxf, mxu, vxu;
        moments( tf, nreco, mf, vf );
        moments( tu, nreco, mu, vu );
        moments( xf, nbins, mxf, vxf );
        moments( xu, nbins, mxu, vxu );
        // full covariance chi2 on the half plane: C = diag( sigma_data^2 ) + Cov_sim
        auto chi2_cov = [ & ]( const std::vector< std::vector< double > > & v, const std::vector< double > & mean )
        {
            TMatrixDSym C( nhp );
            for ( int a = 0; a < nhp; ++a )
            {
                for ( int b = 0; b <= a; ++b )
                {
                    double s = 0;
                    for ( int t = 0; t < ntoy; ++t ) { s += ( v[ t ][ hp[ a ] ] - mean[ hp[ a ] ] ) * ( v[ t ][ hp[ b ] ] - mean[ hp[ b ] ] ); }
                    C( a, b ) = s / ( ntoy - 1 );
                    C( b, a ) = C( a, b );
                }
                C( a, a ) += derr[ hp[ a ] ] * derr[ hp[ a ] ];
            }
            double det = 0;
            C.Invert( &det );
            TVectorD r( nhp );
            for ( int a = 0; a < nhp; ++a ) { r[ a ] = data[ hp[ a ] ] - rf[ hp[ a ] ]; }
            return r * ( C * r );
        };
        const double c_f = chi2_hp( rf, vf );
        const double cx_f = chi2_xj( rf, vxf );
        const double cc_f = chi2_cov( tf, mf );
        const double c_u = chi2_hp( rf, vu );
        const double cx_u = chi2_xj( rf, vxu );
        const double cc_u = chi2_cov( tu, mu );
        both( Form( "SIMSTAT %s c%d (%d toys): forward: half plane %.1f / %d (cov %.1f), x_J %.1f; full: half plane %.1f / %d (cov %.1f), x_J %.1f; data only %.1f / %d, x_J %.1f%s",
                    label.c_str(), cent, ntoy, c_f, nhp, cc_f, cx_f, c_u, nhp, cc_u, cx_u, c0, nhp, cx0, dofull ? "" : " (full not run)" ) );
        if ( nfail > 0 ) { both( Form( "WARN %s c%d: %d full toys gave non-finite refolds (replaced by the nominal refold)", label.c_str(), cent, nfail ) ); }
        {
            double bf = 0, bu = 0;
            for ( const int j : hp ) { bf = std::max( bf, std::fabs( mf[ j ] - rf[ j ] ) / std::sqrt( std::max( 1e-30, vf[ j ] ) ) ); bu = std::max( bu, std::fabs( mu[ j ] - rf[ j ] ) / std::sqrt( std::max( 1e-30, vu[ j ] ) ) ); }
            both( Form( "TOYBIAS %s c%d: max |toy mean - refold| / toy RMS over the half plane: forward %.2f, full %.2f", label.c_str(), cent, bf, bu ) );
        }
        both( Form( "XJ %s c%d: bin  x_J  data +- sigma_data  refold  sigma_sim(forward)  sigma_sim(full)", label.c_str(), cent ) );
        {
            const auto xr = rxj_of( rf );
            for ( int b = nbins - nx; b < nbins; ++b )
            {
                both( Form( "  %2d %.3f-%.3f  %.4f +- %.4f  %.4f  %.4f  %.4f", b, xjb[ b ], xjb[ b + 1 ], xd[ b ], xde[ b ], xr[ b ], std::sqrt( vxf[ b ] ), std::sqrt( vxu[ b ] ) ) );
            }
        }
        // dominant cells
        std::vector< int > order = hp;
        std::sort( order.begin(), order.end(), [ & ]( const int a, const int b ) { return std::pow( data[ a ] - rf[ a ], 2 ) / ( derr[ a ] * derr[ a ] ) > std::pow( data[ b ] - rf[ b ], 2 ) / ( derr[ b ] * derr[ b ] ); } );
        both( Form( "CELLS %s c%d (8 largest data-only contributions): row col pT1 pT2 | data sigma_d refold | sigma_sim fwd full | chi2 data-only / +fwd / +full | N_eff(sim reco yield) N_eff(fwd refold)", label.c_str(), cent ) );
        for ( int q = 0; q < std::min( 8, nhp ); ++q )
        {
            const int j = order[ q ];
            const int ix = flat_r[ j ] / nbins;
            const int iy = flat_r[ j ] % nbins;
            const double d2 = std::pow( data[ j ] - rf[ j ], 2 );
            both( Form( "  %2d %2d %5.1f-%5.1f %5.1f-%5.1f | %10.4g %9.3g %10.4g | %9.3g %9.3g | %8.1f %7.1f %7.1f | %8.1f %8.1f", ix, iy, ptb[ ix ], ptb[ ix + 1 ], ptb[ iy ], ptb[ iy + 1 ],
                        data[ j ], derr[ j ], rf[ j ], std::sqrt( vf[ j ] ), std::sqrt( vu[ j ] ), d2 / ( derr[ j ] * derr[ j ] ), d2 / ( derr[ j ] * derr[ j ] + vf[ j ] ), d2 / ( derr[ j ] * derr[ j ] + vu[ j ] ),
                        neff[ j ], vf[ j ] > 0 ? rf[ j ] * rf[ j ] / vf[ j ] : 0.0 ) );
        }
        {
            std::vector< int > of = hp;
            std::sort( of.begin(), of.end(), [ & ]( const int a, const int b ) { return std::pow( data[ a ] - rf[ a ], 2 ) / ( derr[ a ] * derr[ a ] + vf[ a ] ) > std::pow( data[ b ] - rf[ b ], 2 ) / ( derr[ b ] * derr[ b ] + vf[ b ] ); } );
            std::string s = Form( "TOPFWD %s c%d (5 largest with forward sim errors):", label.c_str(), cent );
            for ( int q = 0; q < std::min( 5, nhp ); ++q )
            {
                const int j = of[ q ];
                s += Form( " (%d,%d) %.1f [N_eff %.0f];", flat_r[ j ] / nbins, flat_r[ j ] % nbins, std::pow( data[ j ] - rf[ j ], 2 ) / ( derr[ j ] * derr[ j ] + vf[ j ] ), neff[ j ] );
            }
            both( s );
        }

        // maps
        auto * fo = TFile::Open( Form( "%s/%s_c%d.root", outdir.c_str(), label.c_str(), cent ), "RECREATE" );
        std::vector< TH2D * > owned;
        auto h2 = [ & ]( const char * name, const char * title )
        {
            auto * h = new TH2D( name, title, nbins, ptb.data(), nbins, ptb.data() );
            h -> SetDirectory( nullptr );
            owned.push_back( h );
            return h;
        };
        auto * h_data = h2( "h_data", ";p_{T,1}^{reco} [GeV];p_{T,2}^{reco} [GeV];data" );
        auto * h_ref = h2( "h_refold", ";p_{T,1}^{reco} [GeV];p_{T,2}^{reco} [GeV];refold" );
        auto * h_sd = h2( "h_sigma_data", ";p_{T,1}^{reco} [GeV];p_{T,2}^{reco} [GeV];#sigma_{data}" );
        auto * h_sf = h2( "h_sigma_sim_fwd", ";p_{T,1}^{reco} [GeV];p_{T,2}^{reco} [GeV];#sigma_{sim} (forward)" );
        auto * h_su = h2( "h_sigma_sim_full", ";p_{T,1}^{reco} [GeV];p_{T,2}^{reco} [GeV];#sigma_{sim} (full)" );
        auto * h_p0 = h2( "h_pull_data", ";p_{T,1}^{reco} [GeV];p_{T,2}^{reco} [GeV];(data - refold) / #sigma_{data}" );
        auto * h_pf = h2( "h_pull_fwd", ";p_{T,1}^{reco} [GeV];p_{T,2}^{reco} [GeV];(data - refold) / #sqrt{#sigma_{data}^{2} + #sigma_{sim}^{2}}" );
        auto * h_pu = h2( "h_pull_full", ";p_{T,1}^{reco} [GeV];p_{T,2}^{reco} [GeV];(data - refold) / #sqrt{#sigma_{data}^{2} + #sigma_{sim,full}^{2}}" );
        auto * h_ne = h2( "h_neff", ";p_{T,1}^{reco} [GeV];p_{T,2}^{reco} [GeV];N_{eff} of the simulated reco yield" );
        for ( const int j : hp )
        {
            const int b = h_data -> GetBin( flat_r[ j ] / nbins + 1, flat_r[ j ] % nbins + 1 );
            const double d = data[ j ] - rf[ j ];
            h_data -> SetBinContent( b, data[ j ] );
            h_ref -> SetBinContent( b, rf[ j ] );
            h_sd -> SetBinContent( b, derr[ j ] );
            h_sf -> SetBinContent( b, std::sqrt( vf[ j ] ) );
            h_su -> SetBinContent( b, std::sqrt( vu[ j ] ) );
            h_p0 -> SetBinContent( b, d / derr[ j ] );
            h_pf -> SetBinContent( b, d / std::sqrt( derr[ j ] * derr[ j ] + vf[ j ] ) );
            h_pu -> SetBinContent( b, d / std::sqrt( derr[ j ] * derr[ j ] + vu[ j ] ) );
            h_ne -> SetBinContent( b, neff[ j ] );
        }
        TH1D hx_d( "h_xj_data", ";x_{J}^{reco};1/N dN/dx_{J}", nbins, xjb.data() );
        TH1D hx_r( "h_xj_refold", ";x_{J}^{reco};1/N dN/dx_{J}", nbins, xjb.data() );
        TH1D hx_f( "h_xj_refold_fwd", ";x_{J}^{reco};1/N dN/dx_{J}", nbins, xjb.data() );
        TH1D hx_u( "h_xj_refold_full", ";x_{J}^{reco};1/N dN/dx_{J}", nbins, xjb.data() );
        {
            const auto xr = rxj_of( rf );
            for ( int b = 0; b < nbins; ++b )
            {
                hx_d.SetBinContent( b + 1, xd[ b ] ); hx_d.SetBinError( b + 1, xde[ b ] );
                hx_r.SetBinContent( b + 1, xr[ b ] );
                hx_f.SetBinContent( b + 1, xr[ b ] ); hx_f.SetBinError( b + 1, std::sqrt( vxf[ b ] ) );
                hx_u.SetBinContent( b + 1, xr[ b ] ); hx_u.SetBinError( b + 1, std::sqrt( vxu[ b ] ) );
            }
        }
        TH1D hsum( "h_summary", "chi2 data, ndf, xj data, chi2 fwd, xj fwd, cov fwd, chi2 full, xj full, cov full, reproduction", 10, 0, 10 );
        const double sv[ 10 ] = { c0, static_cast< double >( nhp ), cx0, c_f, cx_f, cc_f, c_u, cx_u, cc_u, den > 0 ? num / den : 1.0 };
        for ( int q = 0; q < 10; ++q ) { hsum.SetBinContent( q + 1, sv[ q ] ); }
        fo -> cd();
        for ( auto * h : owned ) { h -> Write(); }
        hx_d.Write(); hx_r.Write(); hx_f.Write(); hx_u.Write(); hsum.Write();
        fo -> Close();
        for ( auto * h : owned ) { delete h; }
        for ( TH1 * h : std::vector< TH1 * >{ Hm, Ht, Hr, tmap, rmap, hdata, hskim, hstored, hds } ) { delete h; }
        delete Rst;
    }
    if ( txt ) { fclose( txt ); }
    std::cout << "Wrote " << outdir << "/" << label << ".txt" << std::endl;
    return 0;
}

#endif
