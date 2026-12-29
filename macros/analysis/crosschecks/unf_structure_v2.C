#ifndef _UNF_STRUCTURE_V2_C_
#define _UNF_STRUCTURE_V2_C_

// unf_structure_v2.C (2026-12-28): = unf_structure_v1.C plus section (6), the response of the chain to a truth tilted in x_J
// (TILT lines; slope of unfolded against true window <x_J>). Otherwise identical to v1.
// v1 header: structure of the 0-30 % unfolding of final_v2 (why it does not close or plateau).
//
// Purpose: on the stored PRIMER2 pieces of a run directory, the one-update chain of the analysis (primer pass 2 iterations ->
//          per-bin prior weights -> final pass) rebuilt as in prior_scheme_scan_v6.C (checked against the stored results), then
//   (1) iteration grid 1 ... 1000 of the primer pass alone and of the final pass: refold chi2 (half plane, data errors; data (+)
//       simulation errors by the delta method), <x_J> of the window, the unfolded truth yield per truth leading row and per bin
//       separation over the whole truth plane, the fake amplitude;
//   (2) best description: NNLS of the half-plane data with the response columns (symmetric truth parameters + one fake amplitude);
//       penalized NNLS toward several priors (degeneracy: same chi2, different <x_J>); SVD of the error-weighted matrix with the
//       columns scaled by the nominal solution; reach of the reco image of each in-window truth column by feed-up columns;
//   (3) refold per reco cell split by truth origin (in window, feed-up = truth leading below the window, above the window,
//       window leading with sub-leading below 10.1 GeV, fakes) at the prior, at 2 iterations and at 1000;
//   (4) pseudo-data: (rw) truth reweighted to the unfolded data (per-bin weights of the 2-iteration result), folded with the SAME
//       pieces, data-like Gaussian fluctuations; (mc) the same truth folded with independently fluctuated response pieces
//       (emulates the statistical mismatch of an independent simulation sample of the same size), data-like fluctuations;
//   (5) configurations at the matrix level: reco masks (no underflow row, sub-leading from 10.1 GeV), truth floors (truth leading
//       below the floor moved to the fake cause), coarser truth (merged groups below the window, or 2x2), fakes subtracted from
//       the data, penalized least squares (Tikhonov toward the prior) instead of Bayes.
// Inputs : current directory = run directory of the chain (response_matrices/*PRIMER2_nominal.root, unfolding_hists/).
// Outputs: <out>.root (graphs and histograms per configuration and sample), <out>.txt (tables).
// Method notes: Bayes as RooUnfoldBayes with handleFakes (fake cause with the response fake template, efficiency from the active
//          reco cells). Masked reco cells are excluded from the data and from the efficiency, i.e. the pairs there become misses
//          (an approximation of a chain rerun: minentries skims and the stored prior are not re-derived).
//   cd <rundir> && root -l -b -q 'unf_structure_v1.C+("<config>",<cent>,"<out>",<nrep>,<seed>)'

#include "read_binning.h"
#include "histo_opps.h"
#include "priorReweightQA.h"

#include <TDecompSVD.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TMatrixD.h>
#include <TParameter.h>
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

// file-scope structs (ACLiC dictionaries need types with linkage)
struct UsPieces { TH2D * R; TH2D * F; TH1D * T; };
struct UsResp
{
    std::vector< std::vector< double > > m;    // m[j][i]
    std::vector< std::vector< double > > m2;   // variance of m (mirror coherence: x2 for self-mirror cells)
    std::vector< double > t;
    std::vector< double > vt;
    std::vector< double > r;
    std::vector< double > f;
    std::vector< double > vf;
};
struct UsCfg
{
    std::string name;
    std::vector< bool > ractive;   // reco skim j used
    std::vector< int > group;      // truth skim i -> cause index (-1 = moved to the fake cause)
    int ngroup = 0;
    bool fakesub = false;
    int method = 0;                // 0 Bayes, 1 penalized least squares toward the prior (lambda grid instead of iterations)
};
struct UsProb
{
    std::vector< std::vector< double > > m;
    std::vector< std::vector< double > > m2;
    std::vector< double > t;
    std::vector< double > vt;
    std::vector< double > f;
    std::vector< double > vf;
    std::vector< double > r;
    std::vector< double > ffrac;   // fake fraction of the reco cell (for the fake subtraction)
};
struct UsChainOut
{
    std::vector< std::vector< double > > uflat;   // per iteration of the grid, flat truth
    std::vector< std::vector< double > > ug;      // grouped estimate incl. fake
    std::vector< double > mean, chi2, chi2s, chi2w, fakey;
    int ndf = 0;
    std::vector< double > w;                      // final prior weights
};

int unf_structure_v2( const std::string & config  = "binning_AA.config"
                    , const int cent              = 0
                    , const std::string & outfile = "unf_structure"
                    , const int nrep              = 10
                    , const unsigned seed         = 20261228 )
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
    const std::string tag = Form( "AA_cent_%d_r03", cent );
    const std::vector< int > niters = { 1, 2, 3, 5, 10, 20, 50, 100, 300, 1000 };
    const int nmaxit = niters.back();
    const int nprim = 2;
    const int i_n2 = 1;   // index of 2 iterations in niters

    // ---- stored PRIMER2 pieces
    auto * fr = TFile::Open( Form( "response_matrices/response_matrix_%s_PRIMER2_nominal.root", tag.c_str() ) );
    if ( !fr || fr -> IsZombie() ) { std::cout << "no PRIMER2 response in " << gSystem -> pwd() << std::endl; return 1; }
    auto * R     = dynamic_cast< TH2D * >( fr -> Get( "h_flat_response_pt1pt2" ) );
    auto * F     = dynamic_cast< TH2D * >( fr -> Get( "h_flat_fake_by_truth_pt1pt2" ) );
    auto * T     = dynamic_cast< TH1D * >( fr -> Get( "h_truth_flat_to_response_pt1pt2" ) );
    auto * Ttest = dynamic_cast< TH1D * >( fr -> Get( "h_truth_flat_pt1pt2" ) );
    auto * Rr    = dynamic_cast< TH1D * >( fr -> Get( "h_reco_flat_to_response_pt1pt2" ) );
    auto * tmap  = dynamic_cast< TH1D * >( fr -> Get( "h_flat_truth_mapping" ) );
    auto * rmap  = dynamic_cast< TH1D * >( fr -> Get( "h_flat_reco_mapping" ) );
    if ( !R || !F || !T || !Ttest || !Rr || !tmap || !rmap ) { std::cout << "PRIMER2 file lacks the pieces" << std::endl; return 1; }
    for ( TH1 * h : std::vector< TH1 * >{ R, F, T, Ttest, Rr, tmap, rmap } ) { h -> SetDirectory( nullptr ); }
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
    std::vector< int > flat_t( ntruth, -1 );
    std::vector< int > flat_r( nreco, -1 );
    for ( int k = 0; k < nb2; ++k )
    {
        const int bt = static_cast< int >( tmap -> GetBinContent( k + 1 ) );
        const int br = static_cast< int >( rmap -> GetBinContent( k + 1 ) );
        if ( bt > 0 ) { t_of[ k ] = bt - 1; flat_t[ bt - 1 ] = k; }
        if ( br > 0 ) { r_of[ k ] = br - 1; flat_r[ br - 1 ] = k; }
    }
    auto mirror = [ & ]( const int k ) { return ( k % nbins ) * nbins + k / nbins; };
    auto lead_of = [ & ]( const int k ) { return std::max( k / nbins, k % nbins ); };
    auto subl_of = [ & ]( const int k ) { return std::min( k / nbins, k % nbins ); };
    // truth category: 0 window, 1 feed-up (leading below the window), 2 above, 3 window leading with sub-leading below the measured floor
    auto tcat = [ & ]( const int k )
    {
        const int l = lead_of( k );
        if ( l < wlo ) { return 1; }
        if ( l >= whi ) { return 2; }
        return ( subl_of( k ) >= sub_bin ? 0 : 3 );
    };
    const char * catname[ 5 ] = { "window", "feedup", "above", "lowsub", "fake" };

    // ---- data
    auto * fd = TFile::Open( Form( "unfolding_hists/unfolding_hists_%s_nominal.root", tag.c_str() ) );
    if ( !fd || fd -> IsZombie() ) { std::cout << "no data file" << std::endl; return 1; }
    auto * hdata = dynamic_cast< TH1D * >( fd -> Get( "h_data_flat_pt1pt2" ) );
    auto * hstored = dynamic_cast< TH1D * >( fd -> Get( Form( "h_flat_unfold_pt1pt2_%d", rb.get_bayes_iterations( cent ) - 1 ) ) );
    hdata -> SetDirectory( nullptr );
    if ( hstored ) { hstored -> SetDirectory( nullptr ); }
    fd -> Close();
    std::vector< double > data( nreco, 0.0 );
    std::vector< double > derr( nreco, 0.0 );
    for ( int k = 0; k < nb2; ++k )
    {
        if ( r_of[ k ] < 0 ) { continue; }
        data[ r_of[ k ] ] = hdata -> GetBinContent( k + 1 );
        derr[ r_of[ k ] ] = hdata -> GetBinError( k + 1 );
    }

    // ---- pieces (possibly fluctuated) and the response rebuilt with flat truth weights

    const UsPieces nom { R, F, T };

    auto build_resp = [ & ]( const UsPieces & pc, const std::vector< double > & w )
    {
        UsResp rp;
        rp.m.assign( nreco, std::vector< double >( ntruth, 0.0 ) );
        rp.m2.assign( nreco, std::vector< double >( ntruth, 0.0 ) );
        rp.t.assign( ntruth, 0.0 );
        rp.vt.assign( ntruth, 0.0 );
        rp.r.assign( nreco, 0.0 );
        rp.f.assign( nreco, 0.0 );
        rp.vf.assign( nreco, 0.0 );
        for ( int k = 0; k < nb2; ++k )
        {
            if ( t_of[ k ] < 0 ) { continue; }
            rp.t[ t_of[ k ] ] = pc.T -> GetBinContent( k + 1 ) * w[ k ];
            const double e = pc.T -> GetBinError( k + 1 ) * w[ k ];
            rp.vt[ t_of[ k ] ] = e * e * ( mirror( k ) == k ? 2.0 : 1.0 );
        }
        for ( int r = 0; r < nb2; ++r )
        {
            const int jr = r_of[ r ];
            if ( jr < 0 ) { continue; }
            double reco = 0;
            double fill = 0;
            double vfill = 0;
            double vfake = 0;
            for ( int k = 0; k < nb2; ++k )
            {
                const double v = pc.R -> GetBinContent( r + 1, k + 1 );
                const double self = ( mirror( r ) == r && mirror( k ) == k ) ? 2.0 : 1.0;
                if ( v != 0 )
                {
                    const double vw = v * w[ k ];
                    reco += vw;
                    if ( t_of[ k ] >= 0 )
                    {
                        rp.m[ jr ][ t_of[ k ] ] = vw;
                        const double e = pc.R -> GetBinError( r + 1, k + 1 ) * w[ k ];
                        rp.m2[ jr ][ t_of[ k ] ] = e * e * self;
                        fill += vw;
                    }
                    else
                    {
                        const double e = pc.R -> GetBinError( r + 1, k + 1 ) * w[ k ];
                        vfake += e * e * self;
                    }
                }
                const double fv = pc.F -> GetBinContent( r + 1, k + 1 ) * w[ k ];
                if ( fv != 0 )
                {
                    reco += fv;
                    const double e = pc.F -> GetBinError( r + 1, k + 1 ) * w[ k ];
                    vfake += e * e * self;
                }
            }
            reco += pc.F -> GetBinContent( r + 1, nb2 + 1 );
            const double eo = pc.F -> GetBinError( r + 1, nb2 + 1 );
            vfake += eo * eo * ( mirror( r ) == r ? 2.0 : 1.0 );
            rp.r[ jr ] = reco;
            rp.f[ jr ] = std::max( 0.0, reco - fill );
            rp.vf[ jr ] = vfake;
            ( void ) vfill;
        }
        return rp;
    };

    // ---- a configuration at the matrix level

    auto make_cfg = [ & ]( const std::string & name, const int rmin_lead, const int rmin_sub, const int tfloor, const int coarse,
                           const bool fakesub, const int method )
    {
        UsCfg c;
        c.name = name;
        c.fakesub = fakesub;
        c.method = method;
        c.ractive.assign( nreco, true );
        for ( int j = 0; j < nreco; ++j )
        {
            const int k = flat_r[ j ];
            if ( lead_of( k ) < rmin_lead || subl_of( k ) < rmin_sub ) { c.ractive[ j ] = false; }
        }
        // groups: key (leading group, sub-leading group, orientation)
        auto gl = [ & ]( const int l )
        {
            if ( coarse == 1 ) { return l < wlo - 1 ? ( l - 1 ) / 2 : 100 + l; }                  // rows below 25 GeV merged in pairs
            if ( coarse == 2 ) { return l < wlo ? l / 2 : ( l < whi ? 100 + l : 200 + ( l - whi ) / 2 ); }
            return l;
        };
        auto gs = [ & ]( const int s )
        {
            if ( coarse == 2 ) { return s / 2; }
            return s;
        };
        std::vector< long > keys;
        c.group.assign( ntruth, -1 );
        for ( int i = 0; i < ntruth; ++i )
        {
            const int k = flat_t[ i ];
            if ( lead_of( k ) < tfloor ) { continue; }
            const int ix = k / nbins;
            const int iy = k % nbins;
            const int orient = ( ix > iy ? 0 : ( ix == iy ? 1 : 2 ) );
            int s = gs( subl_of( k ) );
            int l = gl( lead_of( k ) );
            const long key = ( static_cast< long >( l ) * 1000 + s ) * 10 + ( orient == 1 && coarse == 2 && gs( ix ) != gs( iy ) ? 0 : orient );
            auto it = std::find( keys.begin(), keys.end(), key );
            if ( it == keys.end() ) { keys.push_back( key ); c.group[ i ] = static_cast< int >( keys.size() ) - 1; }
            else { c.group[ i ] = static_cast< int >( it - keys.begin() ); }
        }
        c.ngroup = static_cast< int >( keys.size() );
        return c;
    };

    // the grouped problem of a configuration: P[j][g] (active reco), t[g], fake template f[j]

    auto make_prob = [ & ]( const UsCfg & c, const UsResp & rp )
    {
        UsProb p;
        const int ng = c.ngroup;
        p.m.assign( nreco, std::vector< double >( ng, 0.0 ) );
        p.m2.assign( nreco, std::vector< double >( ng, 0.0 ) );
        p.t.assign( ng, 0.0 );
        p.vt.assign( ng, 0.0 );
        p.f = rp.f;
        p.vf = rp.vf;
        p.r = rp.r;
        p.ffrac.assign( nreco, 0.0 );
        for ( int i = 0; i < ntruth; ++i )
        {
            const int g = c.group[ i ];
            if ( g >= 0 ) { p.t[ g ] += rp.t[ i ]; p.vt[ g ] += rp.vt[ i ]; }
            for ( int j = 0; j < nreco; ++j )
            {
                if ( g >= 0 ) { p.m[ j ][ g ] += rp.m[ j ][ i ]; p.m2[ j ][ g ] += rp.m2[ j ][ i ]; }
                else { p.f[ j ] += rp.m[ j ][ i ]; p.vf[ j ] += rp.m2[ j ][ i ]; }
            }
        }
        for ( int j = 0; j < nreco; ++j )
        {
            if ( !c.ractive[ j ] ) { p.f[ j ] = 0; p.vf[ j ] = 0; for ( int g = 0; g < ng; ++g ) { p.m[ j ][ g ] = 0; p.m2[ j ][ g ] = 0; } }
            p.ffrac[ j ] = ( p.r[ j ] > 0 ? std::min( 1.0, p.f[ j ] / p.r[ j ] ) : 0.0 );
        }
        if ( c.fakesub ) { for ( int j = 0; j < nreco; ++j ) { p.f[ j ] = 0; p.vf[ j ] = 0; } }
        return p;
    };
    auto data_of = [ & ]( const UsCfg & c, const UsProb & p, const std::vector< double > & d, const std::vector< double > & e,
                          std::vector< double > & dout, std::vector< double > & eout )
    {
        dout.assign( nreco, 0.0 );
        eout.assign( nreco, 0.0 );
        for ( int j = 0; j < nreco; ++j )
        {
            if ( !c.ractive[ j ] ) { continue; }
            const double s = ( c.fakesub ? 1.0 - p.ffrac[ j ] : 1.0 );
            dout[ j ] = d[ j ] * s;
            eout[ j ] = e[ j ] * s;
        }
    };

    // D'Agostini with a fake cause; returns the estimate (ng + 1, fake last) at the requested iteration counts
    auto bayes = [ & ]( const UsProb & p, const std::vector< double > & d, const std::vector< int > & want )
    {
        const int ng = static_cast< int >( p.t.size() );
        const int nc = ng + 1;
        double ftot = 0;
        for ( int j = 0; j < nreco; ++j ) { ftot += p.f[ j ]; }
        std::vector< std::vector< double > > pec( nreco, std::vector< double >( nc, 0.0 ) );
        std::vector< double > eff( nc, 0.0 );
        for ( int g = 0; g < ng; ++g )
        {
            for ( int j = 0; j < nreco; ++j )
            {
                pec[ j ][ g ] = ( p.t[ g ] > 0 ? p.m[ j ][ g ] / p.t[ g ] : 0.0 );
                eff[ g ] += pec[ j ][ g ];
            }
        }
        for ( int j = 0; j < nreco; ++j ) { pec[ j ][ ng ] = ( ftot > 0 ? p.f[ j ] / ftot : 0.0 ); eff[ ng ] += pec[ j ][ ng ]; }
        double n0 = ftot;
        for ( int g = 0; g < ng; ++g ) { n0 += p.t[ g ]; }
        std::vector< double > pr( nc, 0.0 );
        for ( int g = 0; g < ng; ++g ) { pr[ g ] = p.t[ g ] / n0; }
        pr[ ng ] = ftot / n0;
        std::vector< std::vector< double > > out;
        const int nmax = *std::max_element( want.begin(), want.end() );
        size_t iw = 0;
        for ( int it = 1; it <= nmax; ++it )
        {
            std::vector< double > nbar( nc, 0.0 );
            for ( int j = 0; j < nreco; ++j )
            {
                if ( d[ j ] == 0 ) { continue; }
                double den = 0;
                for ( int i = 0; i < nc; ++i ) { den += pec[ j ][ i ] * pr[ i ]; }
                if ( den <= 0 ) { continue; }
                const double dj = d[ j ] / den;
                for ( int i = 0; i < nc; ++i ) { if ( eff[ i ] > 0 && pec[ j ][ i ] > 0 ) { nbar[ i ] += pec[ j ][ i ] * pr[ i ] / eff[ i ] * dj; } }
            }
            double ntot = 0;
            for ( int i = 0; i < nc; ++i ) { ntot += nbar[ i ]; }
            for ( int i = 0; i < nc; ++i ) { pr[ i ] = ( ntot > 0 ? nbar[ i ] / ntot : 0.0 ); }
            while ( iw < want.size() && want[ iw ] == it ) { out.push_back( nbar ); ++iw; }
        }
        return out;
    };
    // fold a grouped estimate; optionally the refold per truth category
    auto fold = [ & ]( const UsCfg & c, const UsProb & p, const std::vector< double > & u, std::vector< std::vector< double > > * bycat )
    {
        const int ng = static_cast< int >( p.t.size() );
        double ftot = 0;
        for ( int j = 0; j < nreco; ++j ) { ftot += p.f[ j ]; }
        const double fs = ( ftot > 0 ? u[ ng ] / ftot : 0.0 );
        std::vector< int > gcat( ng, 0 );
        for ( int i = 0; i < ntruth; ++i ) { if ( c.group[ i ] >= 0 ) { gcat[ c.group[ i ] ] = tcat( flat_t[ i ] ); } }
        std::vector< double > rf( nreco, 0.0 );
        if ( bycat ) { bycat -> assign( nreco, std::vector< double >( 5, 0.0 ) ); }
        for ( int j = 0; j < nreco; ++j )
        {
            double s = 0;
            for ( int g = 0; g < ng; ++g )
            {
                if ( p.t[ g ] <= 0 ) { continue; }
                const double v = p.m[ j ][ g ] / p.t[ g ] * u[ g ];
                s += v;
                if ( bycat ) { ( *bycat )[ j ][ gcat[ g ] ] += v; }
            }
            rf[ j ] = s + fs * p.f[ j ];
            if ( bycat ) { ( *bycat )[ j ][ 4 ] += fs * p.f[ j ]; }
        }
        return rf;
    };
    // variance of the refold from the simulation statistics (delta method on P = m / t, and on the fake template)
    auto fold_var = [ & ]( const UsProb & p, const std::vector< double > & u )
    {
        const int ng = static_cast< int >( p.t.size() );
        double ftot = 0;
        for ( int j = 0; j < nreco; ++j ) { ftot += p.f[ j ]; }
        std::vector< double > v( nreco, 0.0 );
        for ( int j = 0; j < nreco; ++j )
        {
            double s = 0;
            for ( int g = 0; g < ng; ++g )
            {
                if ( p.t[ g ] <= 0 || p.m[ j ][ g ] <= 0 ) { continue; }
                const double P = p.m[ j ][ g ] / p.t[ g ];
                const double vrest = std::max( 0.0, p.vt[ g ] - p.m2[ j ][ g ] );
                const double vP = ( p.m2[ j ][ g ] * ( 1 - P ) * ( 1 - P ) + P * P * vrest ) / ( p.t[ g ] * p.t[ g ] );
                s += u[ g ] * u[ g ] * vP;
            }
            if ( ftot > 0 ) { s += ( u[ ng ] / ftot ) * ( u[ ng ] / ftot ) * p.vf[ j ]; }
            if ( mirror( flat_r[ j ] ) == flat_r[ j ] ) { s *= 2.0; }
            v[ j ] = s;
        }
        return v;
    };
    // grouped estimate -> flat truth (nb2), shares inside a group from the response truth
    auto expand = [ & ]( const UsCfg & c, const UsProb & p, const UsResp & rp, const std::vector< double > & u )
    {
        std::vector< double > v( nb2, 0.0 );
        for ( int i = 0; i < ntruth; ++i )
        {
            const int g = c.group[ i ];
            if ( g < 0 || flat_t[ i ] < 0 || p.t[ g ] <= 0 ) { continue; }
            v[ flat_t[ i ] ] = u[ g ] * rp.t[ i ] / p.t[ g ];
        }
        return v;
    };
    auto flat_hist = [ & ]( const std::vector< double > & v, const char * name )
    {
        auto * h = dynamic_cast< TH1D * >( Ttest -> Clone( name ) );
        h -> SetDirectory( nullptr );
        h -> Reset();
        for ( int k = 0; k < nb2; ++k ) { h -> SetBinContent( k + 1, v[ k ] ); }
        return h;
    };
    auto xj_of = [ & ]( const std::vector< double > & v )
    {
        TH2D h2( "h2_us", "", nbins, ptb.data(), nbins, ptb.data() );
        h2.SetDirectory( nullptr );
        for ( int ib = 0; ib < nb2; ++ib ) { h2.SetBinContent( h2.GetBin( ib / nbins + 1, ib % nbins + 1 ), v[ ib ] ); }
        TH1D hx( "hx_us", "", nbins, xjb.data() );
        hx.SetDirectory( nullptr );
        histo_opps::project_xj( &h2, &hx, nbins, wlo, whi, sub_bin, nbins - 2 );
        double s = 0;
        for ( int b = 1; b <= nbins; ++b ) { s += hx.GetBinContent( b ); }
        std::vector< double > x( nbins, 0.0 );
        for ( int b = 1; b <= nbins; ++b ) { x[ b - 1 ] = ( s > 0 ? hx.GetBinContent( b ) / ( s * hx.GetBinWidth( b ) ) : 0.0 ); }
        return x;
    };
    auto mean_of = [ & ]( const std::vector< double > & x )
    {
        double s = 0;
        double sx = 0;
        for ( int b = 0; b < nbins; ++b )
        {
            const double c = 0.5 * ( xjb[ b ] + xjb[ b + 1 ] );
            if ( c < 0.281 ) { continue; }
            const double n = x[ b ] * ( xjb[ b + 1 ] - xjb[ b ] );
            s += n;
            sx += n * c;
        }
        return ( s > 0 ? sx / s : 0.0 );
    };
    auto weights = [ & ]( const std::vector< double > & u_flat )
    {
        auto * hu = flat_hist( u_flat, "h_us_target" );
        prior_qa::weights pw = prior_qa::build( Ttest, hu, 1.0, nbins );
        std::vector< double > w( nb2, 1.0 );
        for ( int k = 0; k < nb2; ++k ) { w[ k ] = pw.weight -> GetBinContent( k + 1 ); }
        delete pw.truth;
        delete pw.unfold;
        delete pw.target;
        delete pw.weight;
        delete hu;
        return w;
    };
    // chi2 over the half plane of active cells with error > 0; optional simulation variance
    auto chi2_of = [ & ]( const UsCfg & c, const std::vector< double > & d, const std::vector< double > & e, const std::vector< double > & rf,
                          const std::vector< double > * vs, int & ndf, double * cwin )
    {
        double s = 0;
        ndf = 0;
        if ( cwin ) { *cwin = 0; }
        for ( int j = 0; j < nreco; ++j )
        {
            const int ix = flat_r[ j ] / nbins;
            const int iy = flat_r[ j ] % nbins;
            if ( iy > ix || !c.ractive[ j ] || e[ j ] <= 0 ) { continue; }
            const double v = e[ j ] * e[ j ] + ( vs ? ( *vs )[ j ] : 0.0 );
            const double q = ( d[ j ] - rf[ j ] ) * ( d[ j ] - rf[ j ] ) / v;
            s += q;
            ++ndf;
            if ( cwin && ix >= wlo && ix < whi ) { *cwin += q; }
        }
        return s;
    };

    // penalized nonnegative least squares (Lawson-Hanson) on rows A x = b
    auto nnls = [ & ]( const TMatrixD & A, const TVectorD & b )
    {
        const int m = A.GetNrows();
        const int n = A.GetNcols();
        TVectorD x( n );
        std::vector< bool > P( n, false );
        auto grad = [ & ]( const TVectorD & xx )
        {
            TVectorD r = b;
            r -= A * xx;
            TMatrixD At( TMatrixD::kTransposed, A );
            return TVectorD( At * r );
        };
        auto lsq_on = [ & ]( const std::vector< bool > & pass )
        {
            std::vector< int > idx;
            for ( int i = 0; i < n; ++i ) { if ( pass[ i ] ) { idx.push_back( i ); } }
            TVectorD z( n );
            if ( idx.empty() ) { return z; }
            TMatrixD Ap( m, static_cast< int >( idx.size() ) );
            for ( int r = 0; r < m; ++r ) { for ( size_t q = 0; q < idx.size(); ++q ) { Ap( r, q ) = A( r, idx[ q ] ); } }
            TDecompSVD svd( Ap );
            Bool_t ok = kTRUE;
            TVectorD zz = svd.Solve( b, ok );
            for ( size_t q = 0; q < idx.size(); ++q ) { z[ idx[ q ] ] = zz[ q ]; }
            return z;
        };
        const double tol = 1e-10;
        for ( int outer = 0; outer < 3 * n; ++outer )
        {
            TVectorD w = grad( x );
            int jmax = -1;
            double wmax = tol;
            for ( int i = 0; i < n; ++i ) { if ( !P[ i ] && w[ i ] > wmax ) { wmax = w[ i ]; jmax = i; } }
            if ( jmax < 0 ) { break; }
            P[ jmax ] = true;
            for ( int inner = 0; inner < 3 * n; ++inner )
            {
                TVectorD z = lsq_on( P );
                bool allpos = true;
                for ( int i = 0; i < n; ++i ) { if ( P[ i ] && z[ i ] <= 0 ) { allpos = false; } }
                if ( allpos ) { x = z; break; }
                double alpha = 1e300;
                for ( int i = 0; i < n; ++i )
                {
                    if ( P[ i ] && z[ i ] <= 0 ) { alpha = std::min( alpha, x[ i ] / ( x[ i ] - z[ i ] ) ); }
                }
                for ( int i = 0; i < n; ++i ) { x[ i ] += alpha * ( z[ i ] - x[ i ] ); }
                for ( int i = 0; i < n; ++i ) { if ( P[ i ] && x[ i ] <= tol * std::max( 1.0, std::fabs( x[ i ] ) ) ) { P[ i ] = false; x[ i ] = 0; } }
            }
        }
        return x;
    };

    FILE * txt = fopen( ( outfile + ".txt" ).c_str(), "w" );
    auto both = [ & ]( const std::string & line ) { std::cout << line << std::endl; if ( txt ) { fprintf( txt, "%s\n", line.c_str() ); } };
    const int ce[ 5 ] = { 0, 10, 30, 50, 90 };
    both( Form( "unf_structure_v1  %s  class %d (%d-%d %%)  run directory %s", tag.c_str(), cent, ce[ cent ], ce[ cent + 1 ], gSystem -> pwd() ) );
    both( Form( "WINDOW truth leading bins %d-%d = %.1f-%.1f GeV, sub-leading > %.1f GeV; reco cells %d, truth cells %d", wlo, whi, ptb[ wlo ], ptb[ whi ], ptb[ sub_bin ], nreco, ntruth ) );

    auto * fo = TFile::Open( ( outfile + ".root" ).c_str(), "RECREATE" );
    const std::vector< double > ones( nb2, 1.0 );
    const UsResp pr2 = build_resp( nom, ones );

    // ---- one chain: primer (nprim iterations, prior response) -> weights -> final response -> final pass at the iteration grid

    auto run_chain = [ & ]( const UsCfg & c, const UsPieces & pc, const std::vector< double > & d0, const std::vector< double > & e0,
                            const std::vector< int > & want, const bool primer_only, UsResp * rp_out, UsProb * pb_out )
    {
        UsChainOut o;
        const UsResp rpp = ( pc.R == nom.R ? pr2 : build_resp( pc, ones ) );
        const UsProb pp = make_prob( c, rpp );
        std::vector< double > d;
        std::vector< double > e;
        data_of( c, pp, d0, e0, d, e );
        UsResp rpf;
        UsProb pf;
        if ( primer_only ) { rpf = rpp; pf = pp; o.w = ones; }
        else
        {
            const auto up = bayes( pp, d, { nprim } );
            o.w = weights( expand( c, pp, rpp, up[ 0 ] ) );
            rpf = build_resp( pc, o.w );
            pf = make_prob( c, rpf );
            data_of( c, pf, d0, e0, d, e );
        }
        std::vector< std::vector< double > > uf;
        if ( c.method == 0 ) { uf = bayes( pf, d, want ); }
        else
        {
            // penalized least squares toward the prior (truth of the final response scaled to the data): lambda = 10^(want/2 - 3)
            const int ng = c.ngroup;
            double sd = 0;
            double sr = 0;
            for ( int j = 0; j < nreco; ++j ) { if ( c.ractive[ j ] ) { sd += d[ j ]; sr += pf.r[ j ]; } }
            const double sc = ( sr > 0 ? sd / sr : 1.0 );
            double ftot = 0;
            for ( int j = 0; j < nreco; ++j ) { ftot += pf.f[ j ]; }
            std::vector< int > rows;
            for ( int j = 0; j < nreco; ++j )
            {
                const int ix = flat_r[ j ] / nbins;
                const int iy = flat_r[ j ] % nbins;
                if ( iy <= ix && c.ractive[ j ] && e[ j ] > 0 ) { rows.push_back( j ); }
            }
            // symmetric parameters: one per unordered group pair
            std::vector< int > gpar( ng, -1 );
            std::vector< int > par_of;
            for ( int i = 0; i < ntruth; ++i )
            {
                const int g = c.group[ i ];
                if ( g < 0 || gpar[ g ] >= 0 ) { continue; }
                const int im = t_of[ mirror( flat_t[ i ] ) ];
                const int gm = ( im >= 0 ? c.group[ im ] : -1 );
                const int q = static_cast< int >( par_of.size() );
                par_of.push_back( g );
                gpar[ g ] = q;
                if ( gm >= 0 ) { gpar[ gm ] = q; }
            }
            const int npar = static_cast< int >( par_of.size() ) + 1;
            for ( const int wv : want )
            {
                const double lam = std::pow( 10.0, 0.5 * wv - 3.0 );
                TMatrixD A( static_cast< int >( rows.size() ) + npar, npar );
                TVectorD b( static_cast< int >( rows.size() ) + npar );
                std::vector< double > prior( npar, 0.0 );
                for ( int g = 0; g < ng; ++g ) { prior[ gpar[ g ] ] += pf.t[ g ] * sc; }
                prior[ npar - 1 ] = ftot * sc;
                for ( size_t q = 0; q < rows.size(); ++q )
                {
                    const int j = rows[ q ];
                    for ( int g = 0; g < ng; ++g )
                    {
                        if ( pf.t[ g ] <= 0 ) { continue; }
                        const double share = pf.t[ g ] * sc / prior[ gpar[ g ] ];
                        A( q, gpar[ g ] ) += pf.m[ j ][ g ] / pf.t[ g ] * share / e[ j ];
                    }
                    A( q, npar - 1 ) = ( ftot > 0 ? pf.f[ j ] / ftot / e[ j ] : 0.0 );
                    b[ q ] = d[ j ] / e[ j ];
                }
                for ( int a = 0; a < npar; ++a )
                {
                    const int q = static_cast< int >( rows.size() ) + a;
                    if ( prior[ a ] > 0 ) { A( q, a ) = std::sqrt( lam ) / prior[ a ]; b[ q ] = std::sqrt( lam ); }
                }
                const TVectorD x = nnls( A, b );
                std::vector< double > u( ng + 1, 0.0 );
                for ( int g = 0; g < ng; ++g ) { if ( prior[ gpar[ g ] ] > 0 ) { u[ g ] = x[ gpar[ g ] ] * pf.t[ g ] * sc / prior[ gpar[ g ] ]; } }
                u[ ng ] = x[ npar - 1 ];
                uf.push_back( u );
            }
        }
        for ( size_t a = 0; a < uf.size(); ++a )
        {
            const auto rf = fold( c, pf, uf[ a ], nullptr );
            const auto vs = fold_var( pf, uf[ a ] );
            int ndf = 0;
            double cw = 0;
            const double c0 = chi2_of( c, d, e, rf, nullptr, ndf, &cw );
            const double c1 = chi2_of( c, d, e, rf, &vs, ndf, nullptr );
            const auto ufl = expand( c, pf, rpf, uf[ a ] );
            o.uflat.push_back( ufl );
            o.ug.push_back( uf[ a ] );
            o.mean.push_back( mean_of( xj_of( ufl ) ) );
            o.chi2.push_back( c0 );
            o.chi2s.push_back( c1 );
            o.chi2w.push_back( cw );
            o.fakey.push_back( uf[ a ].back() );
            o.ndf = ndf;
        }
        if ( rp_out ) { *rp_out = rpf; }
        if ( pb_out ) { *pb_out = pf; }
        return o;
    };

    // ---- configurations
    const int rlead0 = wlo - 1;   // nominal reco leading floor (25 GeV) is the first active row anyway
    std::vector< UsCfg > cfgs;
    cfgs.push_back( make_cfg( "nominal", 0, 0, 0, 0, false, 0 ) );
    cfgs.push_back( make_cfg( "NOUF", wlo, 0, 0, 0, false, 0 ) );
    cfgs.push_back( make_cfg( "SUB10", 0, sub_bin, 0, 0, false, 0 ) );
    cfgs.push_back( make_cfg( "NOUF_SUB10", wlo, sub_bin, 0, 0, false, 0 ) );
    cfgs.push_back( make_cfg( "TFLOOR14", 0, 0, 4, 0, false, 0 ) );
    cfgs.push_back( make_cfg( "TFLOOR21", 0, 0, 6, 0, false, 0 ) );
    cfgs.push_back( make_cfg( "TFLOOR25", 0, 0, 7, 0, false, 0 ) );
    cfgs.push_back( make_cfg( "COARSE_LOW", 0, 0, 0, 1, false, 0 ) );
    cfgs.push_back( make_cfg( "COARSE_2X2", 0, 0, 0, 2, false, 0 ) );
    cfgs.push_back( make_cfg( "FAKESUB", 0, 0, 0, 0, true, 0 ) );
    cfgs.push_back( make_cfg( "NOUF_TFLOOR21", wlo, 0, 6, 0, false, 0 ) );
    cfgs.push_back( make_cfg( "NOUF_COARSE_LOW", wlo, 0, 0, 1, false, 0 ) );
    cfgs.push_back( make_cfg( "TIKHONOV", 0, 0, 0, 0, false, 1 ) );
    cfgs.push_back( make_cfg( "NOUF_TIKHONOV", wlo, 0, 0, 0, false, 1 ) );
    ( void ) rlead0;
    const std::vector< int > lamgrid = { 0, 2, 4, 6, 8, 10, 12 };   // lambda = 1e-3 ... 1e3

    // ---- checks against the stored results
    {
        const UsCfg & c0 = cfgs[ 0 ];
        std::vector< int > w10;
        for ( int i = 1; i <= 10; ++i ) { w10.push_back( i ); }
        const auto op = run_chain( c0, nom, data, derr, w10, true, nullptr, nullptr );
        auto * fp = TFile::Open( Form( "unfolding_hists/unfolding_hists_%s_PRIMER2_nominal.root", tag.c_str() ) );
        double worst = 0;
        for ( int it = 0; fp && it < 10; ++it )
        {
            auto * h = dynamic_cast< TH1D * >( fp -> Get( Form( "h_flat_unfold_pt1pt2_%d", it ) ) );
            if ( !h ) { continue; }
            double num = 0;
            double den = 0;
            for ( int k = 0; k < nb2; ++k ) { num += std::fabs( op.uflat[ it ][ k ] - h -> GetBinContent( k + 1 ) ); den += std::fabs( h -> GetBinContent( k + 1 ) ); }
            worst = std::max( worst, den > 0 ? num / den : 1.0 );
        }
        if ( fp ) { fp -> Close(); }
        both( Form( "CHECK primer pass vs stored PRIMER2 (iterations 1-10): worst sum|diff|/sum = %.2e", worst ) );
        const auto oc = run_chain( c0, nom, data, derr, { rb.get_bayes_iterations( cent ) }, false, nullptr, nullptr );
        if ( hstored )
        {
            double num = 0;
            double den = 0;
            std::vector< double > vs( nb2, 0.0 );
            for ( int k = 0; k < nb2; ++k ) { vs[ k ] = hstored -> GetBinContent( k + 1 ); num += std::fabs( oc.uflat[ 0 ][ k ] - vs[ k ] ); den += std::fabs( vs[ k ] ); }
            both( Form( "CHECK chain (2, %d) vs stored final: sum|diff|/sum = %.2e; <x_J> own %.4f stored %.4f; chi2 data %.1f / %d, data+sim %.1f",
                        rb.get_bayes_iterations( cent ), den > 0 ? num / den : 1.0, oc.mean[ 0 ], mean_of( xj_of( vs ) ), oc.chi2[ 0 ], oc.ndf, oc.chi2s[ 0 ] ) );
        }
    }

    // ---- (1) iteration grid on the data, all configurations; primer pass alone for the nominal
    auto row_fracs = [ & ]( const std::vector< double > & v, std::vector< double > & rows, std::vector< double > & seps )
    {
        rows.assign( nbins, 0.0 );
        seps.assign( nbins, 0.0 );
        double s = 0;
        for ( int k = 0; k < nb2; ++k ) { s += v[ k ]; }
        for ( int k = 0; k < nb2; ++k )
        {
            rows[ lead_of( k ) ] += v[ k ] / s;
            seps[ lead_of( k ) - subl_of( k ) ] += v[ k ] / s;
        }
    };
    auto write_graph = [ & ]( const std::string & name, const std::vector< int > & xs, const std::vector< double > & ys, const std::vector< double > * es )
    {
        auto * g = new TGraphErrors( static_cast< int >( xs.size() ) );
        g -> SetName( name.c_str() );
        for ( size_t a = 0; a < xs.size(); ++a ) { g -> SetPoint( a, xs[ a ], ys[ a ] ); g -> SetPointError( a, 0, es ? ( *es )[ a ] : 0.0 ); }
        fo -> cd();
        g -> Write();
        delete g;
    };
    std::vector< UsChainOut > dout( cfgs.size() );
    for ( size_t ic = 0; ic < cfgs.size(); ++ic )
    {
        const UsCfg & c = cfgs[ ic ];
        const auto & grid = ( c.method == 0 ? niters : lamgrid );
        dout[ ic ] = run_chain( c, nom, data, derr, grid, false, nullptr, nullptr );
        std::string l1 = Form( "DATA %-16s ndf %2d | <x_J>:", c.name.c_str(), dout[ ic ].ndf );
        std::string l2 = Form( "DATA %-16s chi2 data:", c.name.c_str() );
        std::string l3 = Form( "DATA %-16s chi2 d+sim:", c.name.c_str() );
        std::string l4 = Form( "DATA %-16s chi2 window rows (data err):", c.name.c_str() );
        for ( size_t a = 0; a < grid.size(); ++a )
        {
            l1 += Form( " %.4f", dout[ ic ].mean[ a ] );
            l2 += Form( " %.1f", dout[ ic ].chi2[ a ] );
            l3 += Form( " %.1f", dout[ ic ].chi2s[ a ] );
            l4 += Form( " %.1f", dout[ ic ].chi2w[ a ] );
        }
        both( l1 + ( c.method == 0 ? "   (iterations 1 2 3 5 10 20 50 100 300 1000)" : "   (lambda 1e-3 1e-2 1e-1 1 1e1 1e2 1e3)" ) );
        both( l2 );
        both( l3 );
        both( l4 );
        write_graph( "g_mean_data_" + c.name, grid, dout[ ic ].mean, nullptr );
        write_graph( "g_chi2_data_" + c.name, grid, dout[ ic ].chi2, nullptr );
        write_graph( "g_chi2s_data_" + c.name, grid, dout[ ic ].chi2s, nullptr );
        fo -> cd();
        TParameter< int >( ( "ndf_" + c.name ).c_str(), dout[ ic ].ndf ).Write();
    }
    // where the truth goes (nominal final pass and primer pass alone)
    {
        const auto opr = run_chain( cfgs[ 0 ], nom, data, derr, niters, true, nullptr, nullptr );
        std::string l1 = "DATA primer-only    <x_J>:";
        std::string l2 = "DATA primer-only    chi2 data:";
        std::string l3 = "DATA primer-only    chi2 d+sim:";
        for ( size_t a = 0; a < niters.size(); ++a ) { l1 += Form( " %.4f", opr.mean[ a ] ); l2 += Form( " %.1f", opr.chi2[ a ] ); l3 += Form( " %.1f", opr.chi2s[ a ] ); }
        both( l1 );
        both( l2 );
        both( l3 );
        write_graph( "g_mean_data_primeronly", niters, opr.mean, nullptr );
        write_graph( "g_chi2_data_primeronly", niters, opr.chi2, nullptr );
        write_graph( "g_chi2s_data_primeronly", niters, opr.chi2s, nullptr );
        for ( int pass = 0; pass < 2; ++pass )
        {
            const UsChainOut & o = ( pass == 0 ? dout[ 0 ] : opr );
            const char * pn = ( pass == 0 ? "final" : "primer" );
            // the prior of the pass (truth of its response) as iteration 0
            std::vector< double > pri( nb2, 0.0 );
            {
                const auto rpw = build_resp( nom, pass == 0 ? dout[ 0 ].w : ones );
                for ( int k = 0; k < nb2; ++k ) { if ( t_of[ k ] >= 0 ) { pri[ k ] = rpw.t[ t_of[ k ] ]; } }
            }
            for ( int a = -1; a < static_cast< int >( niters.size() ); ++a )
            {
                std::vector< double > rows;
                std::vector< double > seps;
                row_fracs( a < 0 ? pri : o.uflat[ a ], rows, seps );
                std::string lr = Form( "ROWS %s it %4d truth-leading-row fraction (rows 0..%d):", pn, a < 0 ? 0 : niters[ a ], nbins - 1 );
                std::string ls = Form( "SEPS %s it %4d bin-separation fraction (0..%d), whole plane:", pn, a < 0 ? 0 : niters[ a ], nbins - 1 );
                for ( int b = 0; b < nbins - 2; ++b ) { lr += Form( " %.4f", rows[ b ] ); ls += Form( " %.4f", seps[ b ] ); }
                both( lr );
                both( ls );
                auto * hr = new TH1D( Form( "h_rows_%s_it%d", pn, a < 0 ? 0 : niters[ a ] ), ";truth leading p_{T} [GeV];fraction of the unfolded truth", nbins, ptb.data() );
                auto * hs = new TH1D( Form( "h_seps_%s_it%d", pn, a < 0 ? 0 : niters[ a ] ), ";bin separation (leading - sub-leading);fraction", nbins, -0.5, nbins - 0.5 );
                for ( int b = 0; b < nbins; ++b ) { hr -> SetBinContent( b + 1, rows[ b ] ); hs -> SetBinContent( b + 1, seps[ b ] ); }
                fo -> cd();
                hr -> Write();
                hs -> Write();
                delete hr;
                delete hs;
            }
            std::string lf = Form( "FAKE %s fake-cause yield / data integral vs iteration:", pn );
            double sd = 0;
            for ( int j = 0; j < nreco; ++j ) { sd += data[ j ]; }
            for ( size_t a = 0; a < niters.size(); ++a ) { lf += Form( " %.4f", o.fakey[ a ] / sd ); }
            both( lf );
        }
        // unfolded window x_J shapes at 2 / 10 / 1000 iterations (nominal final pass)
        for ( const int a : { 1, 4, 9 } )
        {
            const auto x = xj_of( dout[ 0 ].uflat[ a ] );
            auto * h = new TH1D( Form( "h_xj_data_nominal_it%d", niters[ a ] ), ";x_{J};1/N dN/dx_{J}", nbins, xjb.data() );
            for ( int b = 0; b < nbins; ++b ) { h -> SetBinContent( b + 1, x[ b ] ); }
            fo -> cd();
            h -> Write();
            delete h;
        }
    }

    // ---- (3) refold per reco cell by truth origin (nominal final pass): prior, 2, 1000 iterations
    {
        UsResp rpf;
        UsProb pf;
        const auto o = run_chain( cfgs[ 0 ], nom, data, derr, niters, false, &rpf, &pf );
        double sd = 0;
        double sr = 0;
        for ( int j = 0; j < nreco; ++j ) { sd += data[ j ]; sr += pf.r[ j ]; }
        std::vector< double > upri( cfgs[ 0 ].ngroup + 1, 0.0 );
        for ( int g = 0; g < cfgs[ 0 ].ngroup; ++g ) { upri[ g ] = pf.t[ g ] * sd / sr; }
        double ftot = 0;
        for ( int j = 0; j < nreco; ++j ) { ftot += pf.f[ j ]; }
        upri.back() = ftot * sd / sr;
        const auto vs2 = fold_var( pf, o.ug[ i_n2 ] );
        // effective simulated events of the reco cell
        both( "DECOMP reco cell (lead x sub GeV) | data +- err | N_eff(sim) | stage: refold  [window feedup above lowsub fake] fractions | pull(data err)" );
        const std::vector< std::pair< std::string, std::vector< double > > > stages = { { "prior", upri }, { "it2", o.ug[ i_n2 ] }, { "it1000", o.ug.back() } };
        auto * hdec = new TH2D( "h_decomp_it2", ";reco cell (half plane);truth origin", nreco, -0.5, nreco - 0.5, 5, -0.5, 4.5 );
        auto * hdat = new TH1D( "h_decomp_data", ";reco cell (half plane);yield", nreco, -0.5, nreco - 0.5 );
        int col = 0;
        for ( int j = 0; j < nreco; ++j )
        {
            const int k = flat_r[ j ];
            const int ix = k / nbins;
            const int iy = k % nbins;
            if ( iy > ix || derr[ j ] <= 0 ) { continue; }
            double vr = 0;
            for ( int g = 0; g < cfgs[ 0 ].ngroup; ++g ) { vr += pf.m2[ j ][ g ]; }
            vr += pf.vf[ j ];
            const double neff = ( vr > 0 ? pf.r[ j ] * pf.r[ j ] / vr : 0.0 );
            std::string line = Form( "DECOMP %5.1f-%5.1f x %5.1f-%5.1f | %8.1f +- %6.1f | %7.1f |", ptb[ ix ], ptb[ ix + 1 ], ptb[ iy ], ptb[ iy + 1 ], data[ j ], derr[ j ], neff );
            for ( const auto & st : stages )
            {
                std::vector< std::vector< double > > bc;
                const auto rf = fold( cfgs[ 0 ], pf, st.second, &bc );
                line += Form( " %s %8.1f [", st.first.c_str(), rf[ j ] );
                for ( int q = 0; q < 5; ++q ) { line += Form( "%s%.2f", q ? " " : "", rf[ j ] > 0 ? bc[ j ][ q ] / rf[ j ] : 0.0 ); }
                line += Form( "] %+6.1f |", ( data[ j ] - rf[ j ] ) / derr[ j ] );
                if ( st.first == "it2" )
                {
                    for ( int q = 0; q < 5; ++q ) { hdec -> SetBinContent( col + 1, q + 1, bc[ j ][ q ] ); }
                    hdat -> SetBinContent( col + 1, data[ j ] );
                    hdat -> SetBinError( col + 1, derr[ j ] );
                    hdat -> GetXaxis() -> SetBinLabel( col + 1, Form( "%.0f|%.0f", ptb[ ix ], ptb[ iy ] ) );
                }
            }
            line += Form( " sim sd of refold(it2) %.1f", std::sqrt( vs2[ j ] ) );
            both( line );
            ++col;
        }
        hdec -> GetXaxis() -> SetRange( 1, col );
        fo -> cd();
        hdec -> Write();
        hdat -> Write();
        TParameter< int >( "decomp_ncells", col ).Write();
    }

    // ---- (2) best description: NNLS, penalized NNLS toward several priors, SVD, reach of in-window columns by feed-up columns
    {
        UsResp rpf;
        UsProb pf;
        const UsCfg & c = cfgs[ 0 ];
        run_chain( c, nom, data, derr, { 2 }, false, &rpf, &pf );
        std::vector< int > rows;
        for ( int j = 0; j < nreco; ++j )
        {
            const int ix = flat_r[ j ] / nbins;
            const int iy = flat_r[ j ] % nbins;
            if ( iy <= ix && derr[ j ] > 0 ) { rows.push_back( j ); }
        }
        // symmetric parameters
        std::vector< int > par_of;     // representative truth skim i (iy <= ix)
        std::vector< int > ipar( ntruth, -1 );
        for ( int i = 0; i < ntruth; ++i )
        {
            const int k = flat_t[ i ];
            if ( k % nbins > k / nbins ) { continue; }
            ipar[ i ] = static_cast< int >( par_of.size() );
            const int im = t_of[ mirror( k ) ];
            if ( im >= 0 ) { ipar[ im ] = ipar[ i ]; }
            par_of.push_back( i );
        }
        const int np = static_cast< int >( par_of.size() ) + 1;
        const int nr = static_cast< int >( rows.size() );
        double ftot = 0;
        for ( int j = 0; j < nreco; ++j ) { ftot += pf.f[ j ]; }
        // A(q, p) = refold of cell rows[q] per unit total yield of the unordered truth pair p (split by the response truth)
        TMatrixD A( nr, np );
        TVectorD b( nr );
        std::vector< double > ptot( np, 0.0 );
        for ( int i = 0; i < ntruth; ++i ) { if ( ipar[ i ] >= 0 ) { ptot[ ipar[ i ] ] += pf.t[ i ]; } }
        for ( int q = 0; q < nr; ++q )
        {
            const int j = rows[ q ];
            for ( int i = 0; i < ntruth; ++i )
            {
                if ( ipar[ i ] < 0 || pf.t[ i ] <= 0 ) { continue; }
                A( q, ipar[ i ] ) += pf.m[ j ][ i ] / pf.t[ i ] * ( pf.t[ i ] / ptot[ ipar[ i ] ] ) / derr[ j ];
            }
            A( q, np - 1 ) = pf.f[ j ] / ftot / derr[ j ];
            b[ q ] = data[ j ] / derr[ j ];
        }
        auto par_to_flat = [ & ]( const TVectorD & x )
        {
            std::vector< double > v( nb2, 0.0 );
            for ( int i = 0; i < ntruth; ++i ) { if ( ipar[ i ] >= 0 && ptot[ ipar[ i ] ] > 0 ) { v[ flat_t[ i ] ] = x[ ipar[ i ] ] * pf.t[ i ] / ptot[ ipar[ i ] ]; } }
            return v;
        };
        auto chi2_x = [ & ]( const TVectorD & x ) { TVectorD r = b; r -= A * x; return r.Norm2Sqr(); };
        both( Form( "NNLS parameters %d (symmetric truth pairs %d + fake), half-plane cells %d", np, np - 1, nr ) );
        const TVectorD x0 = nnls( A, b );
        int nact = 0;
        for ( int a = 0; a < np; ++a ) { if ( x0[ a ] > 0 ) { ++nact; } }
        const double c0 = chi2_x( x0 );
        both( Form( "NNLS minimum chi2 %.1f over %d cells, %d active parameters (ndf >= %d); <x_J> of the NNLS solution %.4f; fake amplitude / data integral %.3f",
                    c0, nr, nact, nr - nact, mean_of( xj_of( par_to_flat( x0 ) ) ), x0[ np - 1 ] / std::accumulate( data.begin(), data.end(), 0.0 ) ) );
        {
            TVectorD r = b;
            r -= A * x0;
            std::string l = "NNLS residual pulls per cell (lead|sub):";
            for ( int q = 0; q < nr; ++q )
            {
                const int k = flat_r[ rows[ q ] ];
                l += Form( " %.0f|%.0f:%+.1f", ptb[ k / nbins ], ptb[ k % nbins ], r[ q ] );
            }
            both( l );
            std::vector< double > rows_f;
            std::vector< double > seps_f;
            row_fracs( par_to_flat( x0 ), rows_f, seps_f );
            std::string l2 = "NNLS truth-leading-row fractions:";
            for ( int bb = 0; bb < nbins - 2; ++bb ) { l2 += Form( " %.4f", rows_f[ bb ] ); }
            both( l2 );
            auto * hn = flat_hist( par_to_flat( x0 ), "h_nnls_truth_flat" );
            fo -> cd();
            hn -> Write();
            delete hn;
        }
        // penalized toward priors: MC truth (PRIMER2), nominal prior (final response truth), quenched (x_J^-2 per bin separation), tilt up
        {
            std::vector< std::pair< std::string, std::vector< double > > > priors;
            double sd = std::accumulate( data.begin(), data.end(), 0.0 );
            double sr = std::accumulate( pf.r.begin(), pf.r.end(), 0.0 );
            auto par_prior = [ & ]( const std::vector< double > & tw )
            {
                std::vector< double > pp( np, 0.0 );
                for ( int i = 0; i < ntruth; ++i ) { if ( ipar[ i ] >= 0 ) { pp[ ipar[ i ] ] += tw[ i ]; } }
                double s = 0;
                for ( int a = 0; a < np - 1; ++a ) { s += pp[ a ]; }
                for ( int a = 0; a < np - 1; ++a ) { pp[ a ] *= ( sd - x0[ np - 1 ] ) / s; }
                pp[ np - 1 ] = ftot * sd / sr;
                return pp;
            };
            std::vector< double > tmc( ntruth, 0.0 );
            std::vector< double > tnom( ntruth, 0.0 );
            std::vector< double > tq( ntruth, 0.0 );
            std::vector< double > tb( ntruth, 0.0 );
            for ( int i = 0; i < ntruth; ++i )
            {
                const int k = flat_t[ i ];
                const double sep = lead_of( k ) - subl_of( k );
                tmc[ i ] = pr2.t[ i ];
                tnom[ i ] = pf.t[ i ];
                tq[ i ] = pf.t[ i ] * std::pow( 1.19951, 2.0 * sep );
                tb[ i ] = pf.t[ i ] * std::pow( 1.19951, -2.0 * sep );
            }
            priors.push_back( { "mc", par_prior( tmc ) } );
            priors.push_back( { "nominalprior", par_prior( tnom ) } );
            priors.push_back( { "quenched", par_prior( tq ) } );
            priors.push_back( { "balanced", par_prior( tb ) } );
            for ( const auto & pr : priors )
            {
                std::string l = Form( "PNNLS prior %-12s lambda: chi2 / <x_J> :", pr.first.c_str() );
                std::vector< int > xs;
                std::vector< double > ym;
                std::vector< double > yc;
                for ( int e10 = -4; e10 <= 3; ++e10 )
                {
                    const double lam = std::pow( 10.0, e10 );
                    TMatrixD Aa( nr + np, np );
                    TVectorD ba( nr + np );
                    for ( int q = 0; q < nr; ++q ) { for ( int a = 0; a < np; ++a ) { Aa( q, a ) = A( q, a ); } ba[ q ] = b[ q ]; }
                    for ( int a = 0; a < np; ++a ) { if ( pr.second[ a ] > 0 ) { Aa( nr + a, a ) = std::sqrt( lam ) / pr.second[ a ]; ba[ nr + a ] = std::sqrt( lam ); } }
                    const TVectorD x = nnls( Aa, ba );
                    const double cc = chi2_x( x );
                    const double mm = mean_of( xj_of( par_to_flat( x ) ) );
                    l += Form( " 1e%d: %.1f / %.4f;", e10, cc, mm );
                    xs.push_back( e10 );
                    ym.push_back( mm );
                    yc.push_back( cc );
                }
                both( l );
                write_graph( "g_pnnls_mean_" + pr.first, xs, ym, nullptr );
                write_graph( "g_pnnls_chi2_" + pr.first, xs, yc, nullptr );
            }
        }
        // SVD of the weighted matrix with columns scaled by the NNLS-free nominal solution (2 iterations), relative units
        {
            std::vector< double > xs( np, 0.0 );
            for ( int i = 0; i < ntruth; ++i ) { if ( ipar[ i ] >= 0 ) { xs[ ipar[ i ] ] += dout[ 0 ].ug[ i_n2 ][ i ]; } }
            xs[ np - 1 ] = dout[ 0 ].ug[ i_n2 ].back();
            std::vector< int > keep;
            for ( int a = 0; a < np; ++a ) { if ( xs[ a ] > 1e-9 ) { keep.push_back( a ); } }
            const int nk = static_cast< int >( keep.size() );
            TMatrixD B( std::max( nr, nk ), nk );
            for ( int q = 0; q < nr; ++q ) { for ( int a = 0; a < nk; ++a ) { B( q, a ) = A( q, keep[ a ] ) * xs[ keep[ a ] ]; } }
            TDecompSVD svd( B );
            const TVectorD sv = svd.GetSig();
            const TMatrixD V = svd.GetV();
            std::string l = Form( "SVD parameters with yield %d, cells %d; singular values:", nk, nr );
            int rank = 0;
            for ( int a = 0; a < sv.GetNrows(); ++a ) { l += Form( " %.3g", sv[ a ] ); if ( sv[ a ] > 1e-9 * sv[ 0 ] ) { ++rank; } }
            both( l );
            both( Form( "SVD rank %d, condition number (largest / smallest nonzero) %.3g, null-space dimension %d", rank, sv[ 0 ] / sv[ rank - 1 ], nk - rank ) );
            auto * hsv = new TH1D( "h_singular_values", ";index;singular value (relative units)", sv.GetNrows(), -0.5, sv.GetNrows() - 0.5 );
            for ( int a = 0; a < sv.GetNrows(); ++a ) { hsv -> SetBinContent( a + 1, sv[ a ] ); }
            fo -> cd();
            hsv -> Write();
            delete hsv;
            // composition of the weakest directions: weight of each truth category in the squared components
            auto cat_of_par = [ & ]( const int a ) { return a == np - 1 ? 4 : tcat( flat_t[ par_of[ a ] ] ); };
            auto describe = [ & ]( const int col, const std::string & lab )
            {
                double cw[ 5 ] = { 0, 0, 0, 0, 0 };
                double sgn[ 5 ] = { 0, 0, 0, 0, 0 };
                for ( int a = 0; a < nk; ++a ) { const int ct = cat_of_par( keep[ a ] ); cw[ ct ] += V( a, col ) * V( a, col ); sgn[ ct ] += V( a, col ) * xs[ keep[ a ] ]; }
                both( Form( "SVD %s: squared weight window %.2f feedup %.2f above %.2f lowsub %.2f fake %.2f; yield change by category (relative units) %+.3g %+.3g %+.3g %+.3g %+.3g",
                            lab.c_str(), cw[ 0 ], cw[ 1 ], cw[ 2 ], cw[ 3 ], cw[ 4 ], sgn[ 0 ], sgn[ 1 ], sgn[ 2 ], sgn[ 3 ], sgn[ 4 ] ) );
            };
            for ( int a = 0; a < std::min( 3, rank ); ++a ) { describe( a, Form( "direction %d (sv %.3g)", a, sv[ a ] ) ); }
            for ( int a = std::max( 0, rank - 5 ); a < rank; ++a ) { describe( a, Form( "direction %d (sv %.3g)", a, sv[ a ] ) ); }
            for ( int a = rank; a < std::min( nk, rank + 5 ); ++a ) { describe( a, Form( "null direction %d", a ) ); }
            // null space: total squared weight per category over all null directions
            {
                double cw[ 5 ] = { 0, 0, 0, 0, 0 };
                for ( int col = rank; col < nk; ++col ) { for ( int a = 0; a < nk; ++a ) { cw[ cat_of_par( keep[ a ] ) ] += V( a, col ) * V( a, col ); } }
                int ncat[ 5 ] = { 0, 0, 0, 0, 0 };
                for ( int a = 0; a < nk; ++a ) { ++ncat[ cat_of_par( keep[ a ] ) ]; }
                both( Form( "SVD null space (dim %d) summed squared weight: window %.2f (of %d params) feedup %.2f (%d) above %.2f (%d) lowsub %.2f (%d) fake %.2f (%d)",
                            nk - rank, cw[ 0 ], ncat[ 0 ], cw[ 1 ], ncat[ 1 ], cw[ 2 ], ncat[ 2 ], cw[ 3 ], ncat[ 3 ], cw[ 4 ], ncat[ 4 ] ) );
            }
        }
        // reach: reco image of each in-window column fitted by the feed-up columns (+ fake), NNLS; fraction of the image not reproduced
        {
            std::vector< int > feed;
            for ( int a = 0; a < np - 1; ++a ) { if ( tcat( flat_t[ par_of[ a ] ] ) == 1 ) { feed.push_back( a ); } }
            feed.push_back( np - 1 );
            TMatrixD Af( nr, static_cast< int >( feed.size() ) );
            for ( int q = 0; q < nr; ++q ) { for ( size_t a = 0; a < feed.size(); ++a ) { Af( q, a ) = A( q, feed[ a ] ); } }
            both( "REACH in-window truth pair (lead|sub GeV): unexplained fraction of its weighted reco image when fitted by feed-up columns + fake (NNLS); share of its image in the 25-30 row" );
            for ( int a = 0; a < np - 1; ++a )
            {
                const int k = flat_t[ par_of[ a ] ];
                if ( tcat( k ) != 0 ) { continue; }
                TVectorD col( nr );
                double row7 = 0;
                double tot = 0;
                for ( int q = 0; q < nr; ++q )
                {
                    col[ q ] = A( q, a );
                    tot += A( q, a ) * derr[ rows[ q ] ];
                    if ( lead_of( flat_r[ rows[ q ] ] ) == wlo - 1 ) { row7 += A( q, a ) * derr[ rows[ q ] ]; }
                }
                if ( col.Norm2Sqr() <= 0 ) { continue; }
                const TVectorD xf = nnls( Af, col );
                TVectorD res = col;
                res -= Af * xf;
                both( Form( "REACH %4.1f|%4.1f  unexplained %.3f  efficiency in reco region %.3f  row-25 share %.3f", ptb[ lead_of( k ) ], ptb[ subl_of( k ) ],
                            res.Norm2Sqr() / col.Norm2Sqr(), tot, tot > 0 ? row7 / tot : 0.0 ) );
            }
        }
    }

    // ---- (4) pseudo-data and (5) configurations on pseudo-data
    {
        TRandom3 rnd( seed + 101 * cent );
        const auto wg = weights( dout[ 0 ].uflat[ i_n2 ] );   // truth reweighted to the unfolded data (2 iterations)
        // fluctuated pieces (independent simulation sample of the same size), mirror-coherent
        auto fluct = [ & ]()
        {
            UsPieces p;
            p.R = dynamic_cast< TH2D * >( R -> Clone( "R_fl" ) );
            p.F = dynamic_cast< TH2D * >( F -> Clone( "F_fl" ) );
            p.T = dynamic_cast< TH1D * >( T -> Clone( "T_fl" ) );
            p.R -> SetDirectory( nullptr );
            p.F -> SetDirectory( nullptr );
            p.T -> SetDirectory( nullptr );
            std::vector< double > dT( nb2, 0.0 );
            for ( int r = 0; r < nb2; ++r )
            {
                const int mr = mirror( r );
                for ( int k = 0; k < nb2; ++k )
                {
                    const int mk = mirror( k );
                    if ( mr * nb2 + mk < r * nb2 + k ) { continue; }
                    const double self = ( mr == r && mk == k ) ? std::sqrt( 2.0 ) : 1.0;
                    const double z = rnd.Gaus();
                    for ( int pass = 0; pass < 2; ++pass )
                    {
                        const double v = R -> GetBinContent( r + 1, k + 1 );
                        if ( v > 0 )
                        {
                            const double nv = std::max( 0.0, v + z * self * R -> GetBinError( r + 1, k + 1 ) );
                            p.R -> SetBinContent( r + 1, k + 1, nv );
                            dT[ k ] += nv - v;
                            if ( !( mr == r && mk == k ) )
                            {
                                const double v2 = R -> GetBinContent( mr + 1, mk + 1 );
                                const double nv2 = std::max( 0.0, v2 + z * R -> GetBinError( mr + 1, mk + 1 ) );
                                p.R -> SetBinContent( mr + 1, mk + 1, nv2 );
                                dT[ mk ] += nv2 - v2;
                            }
                        }
                        const double f = F -> GetBinContent( r + 1, k + 1 );
                        if ( f > 0 )
                        {
                            const double zf = rnd.Gaus();
                            p.F -> SetBinContent( r + 1, k + 1, std::max( 0.0, f + zf * self * F -> GetBinError( r + 1, k + 1 ) ) );
                            if ( !( mr == r && mk == k ) ) { p.F -> SetBinContent( mr + 1, mk + 1, std::max( 0.0, F -> GetBinContent( mr + 1, mk + 1 ) + zf * F -> GetBinError( mr + 1, mk + 1 ) ) ); }
                        }
                        break;
                    }
                }
                if ( mr >= r )
                {
                    const double fo2 = F -> GetBinContent( r + 1, nb2 + 1 );
                    if ( fo2 > 0 )
                    {
                        const double z = rnd.Gaus();
                        const double self = ( mr == r ? std::sqrt( 2.0 ) : 1.0 );
                        p.F -> SetBinContent( r + 1, nb2 + 1, std::max( 0.0, fo2 + z * self * F -> GetBinError( r + 1, nb2 + 1 ) ) );
                        if ( mr != r ) { p.F -> SetBinContent( mr + 1, nb2 + 1, std::max( 0.0, F -> GetBinContent( mr + 1, nb2 + 1 ) + z * F -> GetBinError( mr + 1, nb2 + 1 ) ) ); }
                    }
                }
            }
            // misses: T - sum R, fluctuated with the remaining variance, mirror-coherent
            for ( int k = 0; k < nb2; ++k )
            {
                const int mk = mirror( k );
                if ( mk < k ) { continue; }
                double vR = 0;
                for ( int r = 0; r < nb2; ++r ) { const double e = R -> GetBinError( r + 1, k + 1 ); vR += e * e; }
                const double vm = std::max( 0.0, T -> GetBinError( k + 1 ) * T -> GetBinError( k + 1 ) - vR );
                const double z = rnd.Gaus();
                const double self = ( mk == k ? std::sqrt( 2.0 ) : 1.0 );
                p.T -> SetBinContent( k + 1, std::max( 0.0, T -> GetBinContent( k + 1 ) + dT[ k ] + z * self * std::sqrt( vm ) ) );
                if ( mk != k ) { p.T -> SetBinContent( mk + 1, std::max( 0.0, T -> GetBinContent( mk + 1 ) + dT[ mk ] + z * std::sqrt( vm ) ) ); }
            }
            return p;
        };
        auto pseudo_w = [ & ]( const UsPieces & pc, const bool fluctuate_data, std::vector< double > & pd, std::vector< double > & pe, double & truemean, const std::vector< double > & wv )
        {
            const UsResp rg = build_resp( pc, wv );
            double sd = 0;
            double sr = 0;
            for ( int j = 0; j < nreco; ++j ) { sd += data[ j ]; sr += rg.r[ j ]; }
            pd.assign( nreco, 0.0 );
            pe.assign( nreco, 0.0 );
            for ( int j = 0; j < nreco; ++j )
            {
                const double mu = rg.r[ j ] * sd / sr;
                double sc = ( data[ j ] > 0 ? std::sqrt( std::max( mu, 0.0 ) / data[ j ] ) : 1.0 );
                sc = std::min( 2.0, std::max( 0.5, sc ) );
                pe[ j ] = derr[ j ] * sc;
                pd[ j ] = mu;
            }
            // mirror-coherent data fluctuation
            if ( fluctuate_data )
            {
                for ( int j = 0; j < nreco; ++j )
                {
                    const int k = flat_r[ j ];
                    const int mj = r_of[ mirror( k ) ];
                    if ( mj >= 0 && mj < j ) { continue; }
                    const double z = rnd.Gaus();
                    const double self = ( mj == j ? std::sqrt( 2.0 ) : 1.0 );
                    pd[ j ] += z * self * pe[ j ] * ( mj == j ? 1.0 / std::sqrt( 2.0 ) : 1.0 );
                    if ( mj >= 0 && mj != j ) { pd[ mj ] += z * pe[ mj ]; }
                }
            }
            std::vector< double > tv( nb2, 0.0 );
            for ( int k = 0; k < nb2; ++k ) { tv[ k ] = pc.T -> GetBinContent( k + 1 ) * wv[ k ]; }
            truemean = mean_of( xj_of( tv ) );
        };
        auto pseudo = [ & ]( const UsPieces & pc, const bool fluctuate_data, std::vector< double > & pd, std::vector< double > & pe, double & truemean )
        { pseudo_w( pc, fluctuate_data, pd, pe, truemean, wg ); };
        // which configurations on pseudo-data
        for ( int mode = 0; mode < 3; ++mode )   // 0 rw unfluctuated, 1 rw fluctuated, 2 mc + fluctuated
        {
            const int nr = ( mode == 0 ? 1 : nrep );
            const char * mn = ( mode == 0 ? "rw0" : mode == 1 ? "rw" : "mc" );
            std::vector< std::vector< std::vector< double > > > bias( cfgs.size() );
            std::vector< std::vector< std::vector< double > > > chis( cfgs.size() );
            std::vector< std::vector< std::vector< double > > > chiss( cfgs.size() );
            std::vector< double > truth_means;
            for ( int irep = 0; irep < nr; ++irep )
            {
                UsPieces pc = nom;
                const bool fl = ( mode == 2 );
                if ( fl ) { pc = fluct(); }
                std::vector< double > pd;
                std::vector< double > pe;
                double tm = 0;
                pseudo( pc, mode >= 1, pd, pe, tm );
                truth_means.push_back( tm );
                for ( size_t ic = 0; ic < cfgs.size(); ++ic )
                {
                    const auto & grid = ( cfgs[ ic ].method == 0 ? niters : lamgrid );
                    const auto o = run_chain( cfgs[ ic ], nom, pd, pe, grid, false, nullptr, nullptr );
                    std::vector< double > bb;
                    for ( const double m : o.mean ) { bb.push_back( m - tm ); }
                    bias[ ic ].push_back( bb );
                    chis[ ic ].push_back( o.chi2 );
                    chiss[ ic ].push_back( o.chi2s );
                }
                if ( fl ) { delete pc.R; delete pc.F; delete pc.T; }
            }
            double tmm = 0;
            for ( const double t : truth_means ) { tmm += t / truth_means.size(); }
            both( Form( "PSEUDO %s replicas %d, true <x_J> %.4f (mean over replicas)", mn, nr, tmm ) );
            for ( size_t ic = 0; ic < cfgs.size(); ++ic )
            {
                const auto & grid = ( cfgs[ ic ].method == 0 ? niters : lamgrid );
                const int ng = static_cast< int >( grid.size() );
                std::vector< double > mb( ng, 0.0 );
                std::vector< double > sb( ng, 0.0 );
                std::vector< double > mc2( ng, 0.0 );
                std::vector< double > mcs( ng, 0.0 );
                for ( int a = 0; a < ng; ++a )
                {
                    for ( int irep = 0; irep < nr; ++irep ) { mb[ a ] += bias[ ic ][ irep ][ a ] / nr; mc2[ a ] += chis[ ic ][ irep ][ a ] / nr; mcs[ a ] += chiss[ ic ][ irep ][ a ] / nr; }
                    for ( int irep = 0; irep < nr; ++irep ) { sb[ a ] += std::pow( bias[ ic ][ irep ][ a ] - mb[ a ], 2 ) / std::max( 1, nr - 1 ); }
                    sb[ a ] = std::sqrt( sb[ a ] );
                }
                std::string l1 = Form( "PSEUDO %-3s %-16s bias <x_J> (mean, rms):", mn, cfgs[ ic ].name.c_str() );
                std::string l2 = Form( "PSEUDO %-3s %-16s chi2 data-like err:", mn, cfgs[ ic ].name.c_str() );
                std::string l3 = Form( "PSEUDO %-3s %-16s chi2 d+sim:", mn, cfgs[ ic ].name.c_str() );
                for ( int a = 0; a < ng; ++a ) { l1 += Form( " %+.4f(%.4f)", mb[ a ], sb[ a ] ); l2 += Form( " %.1f", mc2[ a ] ); l3 += Form( " %.1f", mcs[ a ] ); }
                both( l1 + Form( "  ndf %d", dout[ ic ].ndf ) );
                both( l2 );
                both( l3 );
                write_graph( Form( "g_bias_%s_%s", mn, cfgs[ ic ].name.c_str() ), grid, mb, &sb );
                write_graph( Form( "g_chi2_%s_%s", mn, cfgs[ ic ].name.c_str() ), grid, mc2, nullptr );
                write_graph( Form( "g_chi2s_%s_%s", mn, cfgs[ ic ].name.c_str() ), grid, mcs, nullptr );
            }
        }
        // (6) sensitivity (v2): truth tilted in x_J, w_k -> w_k (1 + a (r_k - 0.6)), r_k = p_T,2 / p_T,1 of the bin centres (geometric),
        // either on every truth pair ("all") or on the window rows only ("win"); unfluctuated pseudo-data, full chain; slope of the
        // unfolded window <x_J> against the true one per iteration count (1 = unbiased response to the truth, 0 = prior only).
        {
            const std::vector< double > tilts = { -1.5, -0.75, 0.0, 0.75, 1.5 };
            const std::vector< std::string > tcf = { "nominal", "NOUF", "NOUF_SUB10", "FAKESUB", "NOUF_TIKHONOV" };
            for ( const int scope : { 0, 1 } )
            {
                const char * sn = ( scope == 0 ? "all" : "win" );
                for ( const auto & cn : tcf )
                {
                    size_t ic = cfgs.size();
                    for ( size_t q = 0; q < cfgs.size(); ++q ) { if ( cfgs[ q ].name == cn ) { ic = q; } }
                    if ( ic == cfgs.size() ) { continue; }
                    const auto & grid = ( cfgs[ ic ].method == 0 ? niters : lamgrid );
                    std::vector< double > tms;
                    std::vector< std::vector< double > > ums;
                    std::vector< std::vector< double > > c2s;
                    for ( const double a : tilts )
                    {
                        std::vector< double > wv = wg;
                        for ( int k = 0; k < nb2; ++k )
                        {
                            const int ix = k / nbins;
                            const int iy = k % nbins;
                            const int hi = std::max( ix, iy );
                            const int lo = std::min( ix, iy );
                            if ( scope == 1 && ( hi < wlo || hi >= whi ) ) { continue; }
                            const double r = std::sqrt( ptb[ lo ] * ptb[ lo + 1 ] ) / std::sqrt( ptb[ hi ] * ptb[ hi + 1 ] );
                            wv[ k ] *= std::max( 0.05, 1.0 + a * ( r - 0.6 ) );
                        }
                        std::vector< double > pd;
                        std::vector< double > pe;
                        double tm = 0;
                        pseudo_w( nom, false, pd, pe, tm, wv );
                        const auto o = run_chain( cfgs[ ic ], nom, pd, pe, grid, false, nullptr, nullptr );
                        tms.push_back( tm );
                        ums.push_back( o.mean );
                        c2s.push_back( o.chi2s );
                    }
                    std::string l1 = Form( "TILT %s %-14s true <x_J>:", sn, cn.c_str() );
                    for ( const double t : tms ) { l1 += Form( " %.4f", t ); }
                    both( l1 );
                    for ( size_t a = 0; a < grid.size(); ++a )
                    {
                        std::string l2 = Form( "TILT %s %-14s grid %4d unfolded:", sn, cn.c_str(), grid[ a ] );
                        double sx = 0, sy = 0, sxx = 0, sxy = 0;
                        const int n = static_cast< int >( tms.size() );
                        for ( int t = 0; t < n; ++t )
                        {
                            l2 += Form( " %.4f", ums[ t ][ a ] );
                            sx += tms[ t ]; sy += ums[ t ][ a ]; sxx += tms[ t ] * tms[ t ]; sxy += tms[ t ] * ums[ t ][ a ];
                        }
                        const double slope = ( n * sxy - sx * sy ) / std::max( 1e-12, n * sxx - sx * sx );
                        l2 += Form( "  slope %.3f  chi2s(d+sim) at tilt 0: %.1f", slope, c2s[ n / 2 ][ a ] );
                        both( l2 );
                    }
                }
            }
        }
    }

    fo -> Close();
    if ( txt ) { fclose( txt ); }
    return 0;
}

#endif
