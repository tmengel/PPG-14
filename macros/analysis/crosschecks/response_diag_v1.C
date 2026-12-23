#ifndef _RESPONSE_DIAG_V1_C_
#define _RESPONSE_DIAG_V1_C_

// response_diag_v1.C (2026-12-22): read-only diagnosis of where in the reconstructed (pT1, pT2) half plane the simulated response fails
//          to describe the data. Built on forward_fold_v1.C: same response rebuild from the PRIMER2 pieces (fills x w, truth x w,
//          reco = fills x w + fakes x w(truth bin of their pair) + fakes outside the binning), same D'Agostini with a fake cause, same
//          nominal chain (per-bin prior from the 2-iteration primer pass, update once, final 2 iterations), same fold and same chi2
//          definitions (half plane iy <= ix, data errors; 7 reco x_J bins with diagonal errors from 300 Gaussian toys of the half plane,
//          identical seed), so the numbers of a run directory reproduce forward_fold_v1's DCHI2 / FFXJ result_it2 lines.
//          Per class it writes:
//            pulls (data - fold) / sigma_data per reco cell for (i) the result refolded at nfin iterations and (ii) the simulation truth
//            folded (pseudo-data of the unweighted PRIMER2 response scaled to the data integral, = forward_fold_v1's CPSEUDO simtruth);
//            chi2 summed per reco leading row and per reco sub-leading column;
//            composition of the reco yield per cell for the final (prior-weighted) response and for the unweighted PRIMER2 response:
//            matched pairs with a kept truth bin, matched pairs whose truth bin is not kept (these enter the fake term of the unfolding),
//            fakes whose truth pair is inside the binning, fakes outside the binning;
//            and the same split of the refolded prediction (fake term = u_fake / F_tot x f_j);
//            scans on the refold of the stored-chain result (no re-unfolding): (a) whole fake term x f, (b) only the fakes outside the
//            binning x f, f = 0.50 ... 2.00 in steps of 0.01, each with and without the reco underflow row (25-30 GeV); (c) chi2 without
//            the underflow row.
// Inputs : run directory (response_matrices/ with the PRIMER2 pieces, unfolding_hists/ with h_data_flat_pt1pt2 and the stored result)
// Outputs: <outdir>/<label>_c<c>.root and <outdir>/<label>.txt (all classes)
//   root -l -b -q 'response_diag_v1.C+("<config>","<rundir>","<label>","<outdir>",2,2)'
// Needs ROOT_INCLUDE_PATH with src/dijetana and macros/analysis/unfolding (read_binning.h, histo_opps.h, priorReweightQA.h).

#include "read_binning.h"
#include "histo_opps.h"
#include "priorReweightQA.h"

#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TRandom3.h>
#include <TSystem.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <iostream>
#include <string>
#include <vector>

int response_diag_v1( const std::string & config = "binning_AA.config"
                    , const std::string & rundir = "."
                    , const std::string & label  = "nominal"
                    , const std::string & outdir = "."
                    , const int nprim            = 2
                    , const int nfin             = 2 )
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
    int iunder = -1;   // reco leading underflow row: the bin whose upper edge is 30 GeV
    for ( int i = 0; i < nbins; ++i ) { if ( std::fabs( ptb[ i + 1 ] - 30.0 ) < 0.01 ) { iunder = i; } }
    const unsigned seed = 20261212;
    const int nx = 7;

    TH1::AddDirectory( kFALSE );
    gSystem -> mkdir( outdir.c_str(), true );
    FILE * txt = fopen( ( outdir + "/" + label + ".txt" ).c_str(), "w" );
    auto both = [ & ]( const std::string & line ) { std::cout << line << std::endl; if ( txt ) { fprintf( txt, "%s\n", line.c_str() ); } };
    both( Form( "response_diag_v1  label %s  run directory %s  N_p %d  N_f %d", label.c_str(), rundir.c_str(), nprim, nfin ) );
    both( Form( "WINDOW truth leading bins %d-%d = %.1f-%.1f GeV, sub-leading > %.1f GeV; reco underflow row %d = %.1f-%.1f GeV",
                wlo, whi, ptb[ wlo ], ptb[ whi ], ptb[ sub_bin ], iunder, ptb[ iunder ], ptb[ iunder + 1 ] ) );

    const int ce[ 5 ] = { 0, 10, 30, 50, 90 };
    for ( int cent = 0; cent < 4; ++cent )
    {
        const std::string tag = Form( "AA_cent_%d_r03", cent );
        auto * fr = TFile::Open( Form( "%s/response_matrices/response_matrix_%s_PRIMER2_nominal.root", rundir.c_str(), tag.c_str() ) );
        if ( !fr || fr -> IsZombie() ) { both( Form( "class %d: no PRIMER2 response", cent ) ); continue; }
        auto * R     = dynamic_cast< TH2D * >( fr -> Get( "h_flat_response_pt1pt2" ) );
        auto * F     = dynamic_cast< TH2D * >( fr -> Get( "h_flat_fake_by_truth_pt1pt2" ) );
        auto * T     = dynamic_cast< TH1D * >( fr -> Get( "h_truth_flat_to_response_pt1pt2" ) );
        auto * Ttest = dynamic_cast< TH1D * >( fr -> Get( "h_truth_flat_pt1pt2" ) );
        auto * Rr    = dynamic_cast< TH1D * >( fr -> Get( "h_reco_flat_to_response_pt1pt2" ) );
        auto * tmap  = dynamic_cast< TH1D * >( fr -> Get( "h_flat_truth_mapping" ) );
        auto * rmap  = dynamic_cast< TH1D * >( fr -> Get( "h_flat_reco_mapping" ) );
        if ( !R || !F || !T || !Ttest || !Rr || !tmap || !rmap ) { both( Form( "class %d: PRIMER2 file lacks the pieces", cent ) ); fr -> Close(); continue; }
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
            double sref = 0, sfill = 0, sfake = 0;
            for ( int r = 0; r < nb2; ++r )
            {
                sref += Rr -> GetBinContent( r + 1 );
                for ( int j = 0; j < nb2; ++j ) { sfill += R -> GetBinContent( r + 1, j + 1 ); }
                for ( int k = 0; k <= nb2; ++k ) { sfake += F -> GetBinContent( r + 1, k + 1 ); }
            }
            const double ratio = ( sfake > 0 ? ( sref - sfill ) / sfake : 1.0 );
            if ( std::fabs( ratio - 0.5 ) < 0.01 ) { F -> Scale( 0.5 ); both( "fake piece scaled by 0.5 (written before the fix)" ); }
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
        auto * fd = TFile::Open( Form( "%s/unfolding_hists/unfolding_hists_%s_nominal.root", rundir.c_str(), tag.c_str() ) );
        if ( !fd || fd -> IsZombie() ) { both( Form( "class %d: no data file", cent ) ); continue; }
        auto * hdata = dynamic_cast< TH1D * >( fd -> Get( "h_data_flat_pt1pt2" ) );
        auto * hstored = dynamic_cast< TH1D * >( fd -> Get( Form( "h_flat_unfold_pt1pt2_%d", nfin - 1 ) ) );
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

        // response with flat truth weights w; the fake vector f is split into its four sources
        struct Resp
        {
            std::vector< std::vector< double > > m;
            std::vector< double > t, r, f, fill, mnk, fin, fout;
        };
        auto build_resp = [ & ]( const std::vector< double > & w )
        {
            Resp rp;
            rp.m.assign( nreco, std::vector< double >( ntruth, 0.0 ) );
            rp.t.assign( ntruth, 0.0 );
            for ( auto * v : { &rp.r, &rp.f, &rp.fill, &rp.mnk, &rp.fin, &rp.fout } ) { v -> assign( nreco, 0.0 ); }
            for ( int k = 0; k < nb2; ++k ) { if ( t_of[ k ] >= 0 ) { rp.t[ t_of[ k ] ] = T -> GetBinContent( k + 1 ) * w[ k ]; } }
            for ( int r = 0; r < nb2; ++r )
            {
                const int jr = r_of[ r ];
                if ( jr < 0 ) { continue; }
                double fill = 0, mnk = 0, fin = 0;
                for ( int k = 0; k < nb2; ++k )
                {
                    const double v = R -> GetBinContent( r + 1, k + 1 );
                    if ( v != 0 )
                    {
                        const double vw = v * w[ k ];
                        if ( t_of[ k ] >= 0 ) { rp.m[ jr ][ t_of[ k ] ] = vw; fill += vw; }
                        else { mnk += vw; }
                    }
                    fin += F -> GetBinContent( r + 1, k + 1 ) * w[ k ];
                }
                const double fout = F -> GetBinContent( r + 1, nb2 + 1 );
                rp.fill[ jr ] = fill;
                rp.mnk[ jr ] = mnk;
                rp.fin[ jr ] = fin;
                rp.fout[ jr ] = fout;
                rp.r[ jr ] = fill + mnk + fin + fout;
                rp.f[ jr ] = std::max( 0.0, rp.r[ jr ] - fill );
            }
            return rp;
        };
        auto bayes = [ & ]( const Resp & rp, const std::vector< double > & d, const int niter )
        {
            const int nc = ntruth + 1;
            std::vector< double > eff( nc, 0.0 );
            std::vector< double > p( nc, 0.0 );
            double ftot = 0;
            for ( int j = 0; j < nreco; ++j ) { ftot += rp.f[ j ]; }
            std::vector< std::vector< double > > pec( nreco, std::vector< double >( nc, 0.0 ) );
            for ( int i = 0; i < ntruth; ++i )
            {
                for ( int j = 0; j < nreco; ++j )
                {
                    pec[ j ][ i ] = ( rp.t[ i ] > 0 ? rp.m[ j ][ i ] / rp.t[ i ] : 0.0 );
                    eff[ i ] += pec[ j ][ i ];
                }
            }
            for ( int j = 0; j < nreco; ++j ) { pec[ j ][ ntruth ] = ( ftot > 0 ? rp.f[ j ] / ftot : 0.0 ); eff[ ntruth ] += pec[ j ][ ntruth ]; }
            double n0 = ftot;
            for ( int i = 0; i < ntruth; ++i ) { n0 += rp.t[ i ]; }
            for ( int i = 0; i < ntruth; ++i ) { p[ i ] = rp.t[ i ] / n0; }
            p[ ntruth ] = ftot / n0;
            std::vector< std::vector< double > > out;
            for ( int it = 0; it < niter; ++it )
            {
                std::vector< double > nbar( nc, 0.0 );
                for ( int j = 0; j < nreco; ++j )
                {
                    double den = 0;
                    for ( int i = 0; i < nc; ++i ) { den += pec[ j ][ i ] * p[ i ]; }
                    if ( den <= 0 ) { continue; }
                    const double dj = d[ j ] / den;
                    for ( int i = 0; i < nc; ++i ) { if ( eff[ i ] > 0 ) { nbar[ i ] += pec[ j ][ i ] * p[ i ] / eff[ i ] * dj; } }
                }
                double ntot = 0;
                for ( int i = 0; i < nc; ++i ) { ntot += nbar[ i ]; }
                for ( int i = 0; i < nc; ++i ) { p[ i ] = ( ntot > 0 ? nbar[ i ] / ntot : 0.0 ); }
                out.push_back( nbar );
            }
            return out;
        };
        auto to_flat = [ & ]( const std::vector< double > & u )
        {
            std::vector< double > v( nb2, 0.0 );
            for ( int i = 0; i < ntruth; ++i ) { if ( flat_t[ i ] >= 0 ) { v[ flat_t[ i ] ] = u[ i ]; } }
            return v;
        };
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
        auto weights = [ & ]( const std::vector< double > & u_flat )
        {
            auto * hu = dynamic_cast< TH1D * >( Ttest -> Clone( "h_diag_target" ) );
            hu -> SetDirectory( nullptr );
            hu -> Reset();
            for ( int k = 0; k < nb2; ++k ) { hu -> SetBinContent( k + 1, u_flat[ k ] ); }
            prior_qa::weights pw = prior_qa::build( Ttest, hu, 1.0, nbins );
            std::vector< double > w( nb2, 1.0 );
            for ( int k = 0; k < nb2; ++k ) { w[ k ] = pw.weight -> GetBinContent( k + 1 ); }
            delete pw.truth; delete pw.unfold; delete pw.target; delete pw.weight; delete hu;
            return w;
        };

        const std::vector< double > ones( nb2, 1.0 );
        const Resp pr2 = build_resp( ones );
        const auto up = bayes( pr2, data, std::max( nprim, nfin ) );
        const std::vector< double > wfin = weights( to_flat( up[ nprim - 1 ] ) );
        const Resp rp = build_resp( wfin );
        const auto uf = bayes( rp, data, nfin );
        const auto & u = uf[ nfin - 1 ];
        both( "" );
        both( Form( "==== %s class %d (%d-%d %%): reco bins %d, truth bins %d", label.c_str(), cent, ce[ cent ], ce[ cent + 1 ], nreco, ntruth ) );
        if ( hstored )
        {
            const auto v = to_flat( u );
            double num = 0, den = 0;
            for ( int k = 0; k < nb2; ++k ) { num += std::fabs( v[ k ] - hstored -> GetBinContent( k + 1 ) ); den += std::fabs( hstored -> GetBinContent( k + 1 ) ); }
            both( Form( "CHECK chain (N_p %d, N_f %d) vs stored h_flat_unfold_pt1pt2_%d: sum|diff|/sum = %.2e", nprim, nfin, nfin - 1, den > 0 ? num / den : 1.0 ) );
        }
        else
        {
            both( "CHECK chain: stored result not readable" );
        }

        // refold split: matched part s_j and fake part fs x (mnk + fin + fout)
        double ftot = 0;
        for ( int j = 0; j < nreco; ++j ) { ftot += rp.f[ j ]; }
        const double fs = ( ftot > 0 ? u[ ntruth ] / ftot : 0.0 );
        std::vector< double > rs( nreco, 0.0 );
        for ( int j = 0; j < nreco; ++j )
        {
            double s = 0;
            for ( int i = 0; i < ntruth; ++i ) { if ( rp.t[ i ] > 0 ) { s += rp.m[ j ][ i ] / rp.t[ i ] * u[ i ]; } }
            rs[ j ] = s;
        }
        auto refold = [ & ]( const double fa, const double fo_ )
        {
            std::vector< double > rf( nreco, 0.0 );
            for ( int j = 0; j < nreco; ++j ) { rf[ j ] = rs[ j ] + fa * fs * ( rp.mnk[ j ] + rp.fin[ j ] + fo_ * rp.fout[ j ] ); }
            return rf;
        };
        const auto rf = refold( 1.0, 1.0 );
        double dsum = 0, psum = 0, rsum = 0, fsum = 0;
        for ( int j = 0; j < nreco; ++j ) { dsum += data[ j ]; psum += pr2.r[ j ]; rsum += rf[ j ]; fsum += fs * rp.f[ j ]; }
        std::vector< double > pd( nreco, 0.0 );
        for ( int j = 0; j < nreco; ++j ) { pd[ j ] = pr2.r[ j ] * dsum / psum; }
        double mcf = 0, mct = 0;
        for ( int j = 0; j < nreco; ++j ) { mcf += rp.f[ j ]; mct += rp.r[ j ]; }
        both( Form( "INTEGRALS data %.4g, refold %.4g, refold fake term %.4g (%.1f %%); final response: fake share of the reco yield %.1f %%; fitted fake scale u_fake / F_tot = %.3f (x MC reco total / data = %.3f)",
                    dsum, rsum, fsum, 100 * fsum / rsum, 100 * mcf / mct, fs, fs * mct / dsum ) );

        auto chi2 = [ & ]( const std::vector< double > & pred, const int skip_row, int & ndf )
        {
            double c = 0;
            ndf = 0;
            for ( int j = 0; j < nreco; ++j )
            {
                const int ix = flat_r[ j ] / nbins;
                const int iy = flat_r[ j ] % nbins;
                if ( iy > ix || derr[ j ] <= 0 || ix == skip_row ) { continue; }
                const double p = ( data[ j ] - pred[ j ] ) / derr[ j ];
                c += p * p;
                ++ndf;
            }
            return c;
        };
        // data x_J errors: as forward_fold_v1 (same seed and order of random calls)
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
        auto chi2xj = [ & ]( const std::vector< double > & pred )
        {
            const auto x = rxj_of( pred );
            double c = 0;
            for ( int b = nbins - nx; b < nbins; ++b ) { if ( xde[ b ] > 0 ) { c += ( x[ b ] - xd[ b ] ) * ( x[ b ] - xd[ b ] ) / ( xde[ b ] * xde[ b ] ); } }
            return c;
        };
        int ndf_all = 0, ndf_nu = 0;
        const double c_ref = chi2( rf, -1, ndf_all );
        const double c_ref_nu = chi2( rf, iunder, ndf_nu );
        const double c_sim = chi2( pd, -1, ndf_all );
        const double c_sim_nu = chi2( pd, iunder, ndf_nu );
        both( Form( "SUMMARY %s c%d: refold it%d half plane chi2 %.1f / %d = %.2f, x_J chi2 %.1f (7 bins); simtruth fold half plane %.1f / %d = %.2f, x_J %.1f",
                    label.c_str(), cent, nfin, c_ref, ndf_all, c_ref / ndf_all, chi2xj( rf ), c_sim, ndf_all, c_sim / ndf_all, chi2xj( pd ) ) );
        both( Form( "NOUNDER %s c%d: without the underflow row: refold %.1f / %d = %.2f, simtruth %.1f / %d = %.2f",
                    label.c_str(), cent, c_ref_nu, ndf_nu, c_ref_nu / ndf_nu, c_sim_nu, ndf_nu, c_sim_nu / ndf_nu ) );

        // chi2 per row and per column, pulls and composition per cell
        auto * fo = TFile::Open( Form( "%s/%s_c%d.root", outdir.c_str(), label.c_str(), cent ), "RECREATE" );
        std::vector< TH2D * > owned;
        auto h2 = [ & ]( const char * name, const char * title )
        {
            auto * h = new TH2D( name, title, nbins, ptb.data(), nbins, ptb.data() );
            h -> SetDirectory( nullptr );
            owned.push_back( h );
            return h;
        };
        auto * hp_ref = h2( "h_pull_refold", ";p_{T,1}^{reco} [GeV];p_{T,2}^{reco} [GeV];(data - refold) / #sigma_{data}" );
        auto * hp_sim = h2( "h_pull_simtruth", ";p_{T,1}^{reco} [GeV];p_{T,2}^{reco} [GeV];(data - folded sim. truth) / #sigma_{data}" );
        auto * h_data = h2( "h_data", ";p_{T,1}^{reco} [GeV];p_{T,2}^{reco} [GeV];data" );
        auto * h_ref  = h2( "h_refold", ";p_{T,1}^{reco} [GeV];p_{T,2}^{reco} [GeV];refold" );
        auto * h_sim  = h2( "h_simtruth", ";p_{T,1}^{reco} [GeV];p_{T,2}^{reco} [GeV];folded sim. truth" );
        const char * cn[ 4 ] = { "matched", "matchednk", "fakein", "fakeout" };
        TH2D * hc_fin[ 4 ];
        TH2D * hc_pr2[ 4 ];
        TH2D * hc_ref[ 4 ];
        for ( int q = 0; q < 4; ++q )
        {
            hc_fin[ q ] = h2( Form( "h_frac_%s_final", cn[ q ] ), ";p_{T,1}^{reco} [GeV];p_{T,2}^{reco} [GeV];fraction of the simulated reco yield (final response)" );
            hc_pr2[ q ] = h2( Form( "h_frac_%s_primer", cn[ q ] ), ";p_{T,1}^{reco} [GeV];p_{T,2}^{reco} [GeV];fraction of the simulated reco yield (PRIMER2)" );
            hc_ref[ q ] = h2( Form( "h_frac_%s_refold", cn[ q ] ), ";p_{T,1}^{reco} [GeV];p_{T,2}^{reco} [GeV];fraction of the refolded prediction" );
        }
        std::vector< double > row_r( nbins, 0.0 ), row_s( nbins, 0.0 ), col_r( nbins, 0.0 ), col_s( nbins, 0.0 );
        std::vector< int > row_n( nbins, 0 ), col_n( nbins, 0 );
        for ( int j = 0; j < nreco; ++j )
        {
            const int ix = flat_r[ j ] / nbins;
            const int iy = flat_r[ j ] % nbins;
            if ( iy > ix ) { continue; }
            const int b = hp_ref -> GetBin( ix + 1, iy + 1 );
            h_data -> SetBinContent( b, data[ j ] );
            h_data -> SetBinError( b, derr[ j ] );
            h_ref -> SetBinContent( b, rf[ j ] );
            h_sim -> SetBinContent( b, pd[ j ] );
            const double vf[ 4 ] = { rp.fill[ j ], rp.mnk[ j ], rp.fin[ j ], rp.fout[ j ] };
            const double vp[ 4 ] = { pr2.fill[ j ], pr2.mnk[ j ], pr2.fin[ j ], pr2.fout[ j ] };
            const double vr[ 4 ] = { rs[ j ], fs * rp.mnk[ j ], fs * rp.fin[ j ], fs * rp.fout[ j ] };
            for ( int q = 0; q < 4; ++q )
            {
                if ( rp.r[ j ] > 0 ) { hc_fin[ q ] -> SetBinContent( b, vf[ q ] / rp.r[ j ] ); }
                if ( pr2.r[ j ] > 0 ) { hc_pr2[ q ] -> SetBinContent( b, vp[ q ] / pr2.r[ j ] ); }
                if ( rf[ j ] > 0 ) { hc_ref[ q ] -> SetBinContent( b, vr[ q ] / rf[ j ] ); }
            }
            if ( derr[ j ] <= 0 ) { continue; }
            const double pr = ( data[ j ] - rf[ j ] ) / derr[ j ];
            const double ps = ( data[ j ] - pd[ j ] ) / derr[ j ];
            hp_ref -> SetBinContent( b, pr );
            hp_sim -> SetBinContent( b, ps );
            row_r[ ix ] += pr * pr; row_s[ ix ] += ps * ps; ++row_n[ ix ];
            col_r[ iy ] += pr * pr; col_s[ iy ] += ps * ps; ++col_n[ iy ];
        }
        both( Form( "ROWS %s c%d (reco leading row: chi2 refold / chi2 simtruth / cells)", label.c_str(), cent ) );
        for ( int ix = 0; ix < nbins; ++ix )
        {
            if ( row_n[ ix ] == 0 ) { continue; }
            both( Form( "  row %2d  %5.1f-%5.1f GeV  refold %8.1f (%4.1f %%)  simtruth %9.1f (%4.1f %%)  n %2d", ix, ptb[ ix ], ptb[ ix + 1 ],
                        row_r[ ix ], 100 * row_r[ ix ] / c_ref, row_s[ ix ], 100 * row_s[ ix ] / c_sim, row_n[ ix ] ) );
        }
        both( Form( "COLS %s c%d (reco sub-leading column: chi2 refold / chi2 simtruth / cells)", label.c_str(), cent ) );
        for ( int iy = 0; iy < nbins; ++iy )
        {
            if ( col_n[ iy ] == 0 ) { continue; }
            both( Form( "  col %2d  %5.1f-%5.1f GeV  refold %8.1f (%4.1f %%)  simtruth %9.1f (%4.1f %%)  n %2d", iy, ptb[ iy ], ptb[ iy + 1 ],
                        col_r[ iy ], 100 * col_r[ iy ] / c_ref, col_s[ iy ], 100 * col_s[ iy ] / c_sim, col_n[ iy ] ) );
        }
        {
            double cd = 0, cd1 = 0;
            for ( int j = 0; j < nreco; ++j )
            {
                const int ix = flat_r[ j ] / nbins;
                const int iy = flat_r[ j ] % nbins;
                if ( iy > ix || derr[ j ] <= 0 ) { continue; }
                const double p = ( data[ j ] - rf[ j ] ) / derr[ j ];
                if ( ix == iy ) { cd += p * p; }
                if ( ix == iy + 1 ) { cd1 += p * p; }
            }
            both( Form( "DIAG %s c%d: refold chi2 on the diagonal cells %.1f (%.1f %%), one bin below the diagonal %.1f (%.1f %%)", label.c_str(), cent, cd, 100 * cd / c_ref, cd1, 100 * cd1 / c_ref ) );
        }
        // cell table for the reco leading rows underflow .. top of the measurement window
        both( Form( "CELLS %s c%d: row col pT1 pT2 | data refold pull_refold simtruth pull_sim | final response fractions matched / matched-truth-not-kept / fake-in / fake-out | refold fake share", label.c_str(), cent ) );
        for ( int j = 0; j < nreco; ++j )
        {
            const int ix = flat_r[ j ] / nbins;
            const int iy = flat_r[ j ] % nbins;
            if ( iy > ix || ix < iunder || ix >= whi ) { continue; }
            const double pr = ( derr[ j ] > 0 ? ( data[ j ] - rf[ j ] ) / derr[ j ] : 0.0 );
            const double ps = ( derr[ j ] > 0 ? ( data[ j ] - pd[ j ] ) / derr[ j ] : 0.0 );
            both( Form( "  %2d %2d %5.1f %5.1f | %10.4g %10.4g %+7.2f %10.4g %+8.2f | %.3f %.3f %.3f %.3f | %.3f", ix, iy, ptb[ ix ], ptb[ iy ], data[ j ], rf[ j ], pr, pd[ j ], ps,
                        rp.fill[ j ] / rp.r[ j ], rp.mnk[ j ] / rp.r[ j ], rp.fin[ j ] / rp.r[ j ], rp.fout[ j ] / rp.r[ j ], rf[ j ] > 0 ? fs * rp.f[ j ] / rf[ j ] : 0.0 ) );
        }
        // scans
        TH1D hsa( "h_scan_allfake", ";fake scale f;#chi^{2} half plane", 151, 0.495, 2.005 );
        TH1D hsb( "h_scan_outfake", ";fake-outside scale f;#chi^{2} half plane", 151, 0.495, 2.005 );
        TH1D hsa_nu( "h_scan_allfake_nounder", ";fake scale f;#chi^{2} half plane, no underflow row", 151, 0.495, 2.005 );
        TH1D hsb_nu( "h_scan_outfake_nounder", ";fake-outside scale f;#chi^{2} half plane, no underflow row", 151, 0.495, 2.005 );
        double best[ 4 ] = { 1e30, 1e30, 1e30, 1e30 };
        double fbest[ 4 ] = { 0, 0, 0, 0 };
        for ( int k = 0; k <= 150; ++k )
        {
            const double f = 0.50 + 0.01 * k;
            int n1 = 0;
            const auto ra = refold( f, 1.0 );
            const auto rb2 = refold( 1.0, f );
            const double v[ 4 ] = { chi2( ra, -1, n1 ), chi2( rb2, -1, n1 ), chi2( ra, iunder, n1 ), chi2( rb2, iunder, n1 ) };
            hsa.SetBinContent( k + 1, v[ 0 ] ); hsb.SetBinContent( k + 1, v[ 1 ] ); hsa_nu.SetBinContent( k + 1, v[ 2 ] ); hsb_nu.SetBinContent( k + 1, v[ 3 ] );
            for ( int q = 0; q < 4; ++q ) { if ( v[ q ] < best[ q ] ) { best[ q ] = v[ q ]; fbest[ q ] = f; } }
        }
        both( Form( "SCAN %s c%d: nominal %.1f / %d; (a) all fakes x f: min %.1f at f = %.2f [x_J chi2 there %.1f]; (b) fakes outside x f: min %.1f at f = %.2f [x_J %.1f]",
                    label.c_str(), cent, c_ref, ndf_all, best[ 0 ], fbest[ 0 ], chi2xj( refold( fbest[ 0 ], 1.0 ) ), best[ 1 ], fbest[ 1 ], chi2xj( refold( 1.0, fbest[ 1 ] ) ) ) );
        both( Form( "SCANNU %s c%d: no underflow row, nominal %.1f / %d; (a) min %.1f at f = %.2f; (b) min %.1f at f = %.2f",
                    label.c_str(), cent, c_ref_nu, ndf_nu, best[ 2 ], fbest[ 2 ], best[ 3 ], fbest[ 3 ] ) );
        fo -> cd();
        TH1D hrow( "h_rowchi2_refold", ";reco leading bin;#chi^{2}", nbins, ptb.data() );
        TH1D hrows( "h_rowchi2_simtruth", ";reco leading bin;#chi^{2}", nbins, ptb.data() );
        TH1D hcol( "h_colchi2_refold", ";reco sub-leading bin;#chi^{2}", nbins, ptb.data() );
        TH1D hcols( "h_colchi2_simtruth", ";reco sub-leading bin;#chi^{2}", nbins, ptb.data() );
        for ( int i = 0; i < nbins; ++i ) { hrow.SetBinContent( i + 1, row_r[ i ] ); hrows.SetBinContent( i + 1, row_s[ i ] ); hcol.SetBinContent( i + 1, col_r[ i ] ); hcols.SetBinContent( i + 1, col_s[ i ] ); }
        TH1D hsum( "h_summary", "chi2 refold, ndf, xj chi2 refold, chi2 simtruth, xj chi2 simtruth, fake scale, chi2 refold no underflow, ndf no underflow", 8, 0, 8 );
        const double sv[ 8 ] = { c_ref, static_cast< double >( ndf_all ), chi2xj( rf ), c_sim, chi2xj( pd ), fs * mct / dsum, c_ref_nu, static_cast< double >( ndf_nu ) };
        for ( int q = 0; q < 8; ++q ) { hsum.SetBinContent( q + 1, sv[ q ] ); }
        for ( auto * h : owned ) { h -> Write(); }
        hrow.Write(); hrows.Write(); hcol.Write(); hcols.Write(); hsa.Write(); hsb.Write(); hsa_nu.Write(); hsb_nu.Write(); hsum.Write();
        fo -> Close();
        for ( auto * h : owned ) { delete h; }
        for ( TH1 * h : std::vector< TH1 * >{ R, F, T, Ttest, Rr, tmap, rmap, hdata } ) { delete h; }
        if ( hstored ) { delete hstored; }
    }
    if ( txt ) { fclose( txt ); }
    std::cout << "Wrote " << outdir << "/" << label << ".txt" << std::endl;
    return 0;
}

#endif
