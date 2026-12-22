#ifndef _FORWARD_FOLD_V1_C_
#define _FORWARD_FOLD_V1_C_

// forward_fold_v1.C (2026-12-22): forward-folded comparison at the reconstructed level, built on prior_scheme_scan_v7.C (the scan part
//          is unchanged). The generators of v7 are replaced by hypotheses for the truth: the simulation truth as it is (simtruth), the
//          unfolded p+p shape (pp) and the model curves (Hybrid, X-SCAPE, JEWEL; vacuum and medium), each imposed on the simulation truth
//          as a weight that depends on the pT bin separation only (x_J = 1.19951^-separation), with the pT1 marginal of the simulation
//          kept. The weight is found by a damped multiplicative iteration so that the projected truth x_J of the measurement window
//          matches the target (7 bins over 0.28-1; FFSHAPE lines give the residual). Each hypothesis is folded with the response and
//          scaled to the data integral. Outputs added: reconstructed-level x_J of the data (h_rxj_data, errors from 300 Gaussian toys
//          of the half plane) and of every hypothesis (h_rxj_<gen>), of the refolded result at 2 and nmax iterations (h_rxj_result_it<n>),
//          CPSEUDO chi2 in the reco (pT1, pT2) half plane and FFXJ chi2 over the 7 reco x_J bins (diagonal errors). The closure of every
//          hypothesis with the nominal chain (per-bin prior, update once) is kept (CBIAS / CBINBIAS / h_cxj_*).
//          New arguments: model_file (models_nagle_20261218.root, *_proj histograms) and pp_file (h_final_xj_pp_unfold_range_1_iter_1,
//          the projection before the binning correction, like with like with the projected truth).
//   cd <rundir> && root -l -b -q 'forward_fold_v1.C+("<config>",<cent>,"perbin","<out>",0,2,2,"<ref file>",10,20261212,8,10,2.0,1,"<models>","<pp>")'
// prior_scheme_scan_v7.C (2026-12-22): prior_scheme_scan_v6.C that also says how far each generator's pseudo-data are from the data at the
//          reconstructed level (CPSEUDO lines, h_cpseudo_flat_<gen>): a generator test is a statement about the data only if its
//          pseudo-data resemble them. Nothing else changed.
// prior_scheme_scan_v6.C (2026-12-14): prior_scheme_scan_v5.C for the iteration scan
//          (A1 scaled and A2w unscaled). Changes: (1) toys only at primer N_p = nprim_ref (the
//          frozen primer count of the class), so data toys (prior re-derived) and response toys cost one chain each; the sigma grids
//          are filled only in that row; (2) per x_J bin response-toy error h_xjsim_np<np>_nf<nf> next to the data-toy error stored as
//          the error of h_xj_np<np>_nf<nf>; (3) truth diagonal ratio unfolded (36-43.2, 36-43.2) / (30-36, 30-36) = flat (wlo+1, wlo+1) /
//          (wlo, wlo) vs (N_p, N_f): h_diag grid, DIAG line, and the MC truth value (PRIMER2 truth) and the prior value (truth x weights)
//          h_diag_mc / h_diag_prior; (4) do_gen = 0 skips the generator cross test of v5. Nothing else changed.
// prior_scheme_scan_v5.C (2026-12-14): prior_scheme_scan_v4.C with the third prior scheme "pt2pt1" (prior_qa::build_pt2pt1,
//          priorPt2GivenPt1.h: PYTHIA pT1 kept, pT2 | pT1 reweighted) and a cross test instead of the v4 stress section
//          (each scheme unfolds the other scheme's pseudo-data; both unfold a third truth; bias per x_J bin and on <x_J> vs
//          iteration; refold per reco row). scheme = xj | perbin | pt2pt1 (the scheme of the grid, toys and stored-result check).
//          New section, all at primer N_p = nprim_ref, final iterations 1..nmax, for ALL three schemes:
//            data:  DMEAN / DCHI2 lines, h_dmean_<s>, h_dchi2_<s>, h_dxj_<s>_it<k>; refold chi2 per reco leading row (half plane,
//                   data errors) ROWCHI2 lines and h_rowchi2_<s>; refolded reco h_refold_flat_<s>_it<k> and h_data_flat
//            generators xjdata, perbindata, pt2pt1data (the three schemes' weights from the data primer = cross test), quenched
//                   (PYTHIA pT1 marginal kept, pT2 | pT1 times x_J^-qexp, x_J taken as 1.19951^-(bin separation)), tilt_low,
//                   tilt_high. Pseudo-data as v4 (same PRIMER2 pieces x generator weights, data integral, not fluctuated).
//                   CBIAS lines and h_cbias_<gen>_<s> (bias of <x_J> vs iteration; also noupd = primer pass alone), x_J shapes
//                   h_cxj_<gen>_<s>_it<k>, truth h_ctrue_<gen>, CBINBIAS = unfolded / true per x_J bin at nfin_ref.
//          ntoys = 0 skips the toys (sigma grids then 0). The v4 decomposition cases are not repeated (v4 outputs hold them).
// prior_scheme_scan_v4.C (2026-12-14): prior_scheme_scan_v3.C with the stress tests decomposed (true vs unfolded
//          x_J bin by bin; <x_J> bias vs iteration 1-10; the same with the prior update switched off, and with the true x_J shape as
//          prior; this must close, otherwise the bias is in the fold). Per generator, Bayes iterations 1..nmax of:
//            oneupd     the analysis chain: primer N_p = nprim_ref, ONE update, final N_f = 1..nmax (= a row of h_stress_bias)
//            noupd      prior update off: the primer pass alone (MC truth prior, MC fake template)
//            truexj     prior = the scheme-independent x_J-shape weights built from the TRUE truth (prior_qa::build_xj, as the analysis)
//            trueperbin prior = the per-bin weights built from the true truth (prior_qa::build): the true (pT1, pT2) truth itself
//            trueprior  response rebuilt with the generator weights (true prior AND true fake template): exact closure by construction
//            mcfake     true prior, MC (unweighted) fake template      -> the fake template's share
//            truefake   MC prior, true (generator-weighted) fake template -> the prior's share
//          The pseudo-data are the reco projection of the SAME PRIMER2 response pieces (same simulated pairs, same events) reweighted
//          per truth (pT1, pT2) bin with the generator weights, fakes included, normalized to the data integral, NOT fluctuated.
//          Weights are per truth bin, so efficiency (misses) and migrations do not change; only the truth prior and the fake template do.
//          New outputs: h_sbias_<gen>_<case> (bias of <x_J> vs iteration), h_sxj_<gen>_<case>_it<k> (x_J shapes, all k),
//          h_stress_true_<gen>; table lines "SBIAS <gen> <case> b1 .. b_nmax". Nothing else changed.
// prior_scheme_scan_v3.C (2026-12-14): prior_scheme_scan_v2.C that also writes the stress-test x_J shapes at the nominal
//          point (h_stress_true_<gen>, h_stress_unf_<gen>, unit-normalized densities of the truth leading window) so the stress tests can
//          be shown as distributions (open points deck, slides/open_points_lead25_20261214). Nothing else changed.
// prior_scheme_scan_v2.C (2026-12-14): prior_scheme_scan_v1.C with the truth leading window as arguments (win_lo, win_hi =
//          pT bin indices of the config grid; -1 = measurement range 1 as v1), for the R23 windows (43.2-62.1 GeV in
//          0-10 / 10-30 %, 36-62.1 in 30-50 %, 30-62.1 in 50-90 %, common 43.2-62.1). <x_J>, toy errors and stress biases are those of the
//          window; the "meas" refold chi2 is over reco leading bins of the same window (v1: reco leading >= 30 GeV). Nothing else changed.
// prior_scheme_scan_v1.C (2026-12-12)
//
// Purpose: the one-update chain of the analysis (primer pass with the unweighted prior, ONE prior reweighting step, final unfold)
//          on the full grid of Bayes iterations, for one prior scheme:
//            N_p = iterations of the primer pass whose result is the prior target (PRIMER_ITERATIONS), 1..nmax
//            N_f = iterations of the final unfold (frozen 3 / 2 / 2 / 2), 1..nmax
//          scheme "xj"     = prior_qa::build_xj (x_J-shape weights per leading group and pT-bin separation, the default)
//          scheme "perbin" = prior_qa::build    (one weight per truth (pT1, pT2) bin, PRIOR_BLEND_SPACE=perbin)
//          Per (N_p, N_f): <x_J>, its statistical error from data toys with the prior re-derived in every toy (as
//          unfoldDataStatPrior_AA.C), the response-toy error (as unfoldDataUncertainties_noempty_AA.cxx: response bins smeared by
//          their errors, prior fixed), the bin-by-bin change and sigma_conv = sim (+) data (+) bin-by-bin, yield-weighted as
//          prior/primer_iteration_sigma.C, and the refolding chi2 against the data.
//          Stress tests: pseudo-data without fluctuations folded from a known truth = the PRIMER2 truth times generator weights
//          (data-like x_J-shape weights, data-like per-bin weights, x_J^-1 and x_J^+1 tilts), unfolded by the same chain.
// Inputs : the current directory is a run directory of the chain (response_matrices/ with the PRIMER2 pieces, unfolding_hists/).
//          ref_file: stored final result of this scheme (unfolding_hists_AA_cent_<c>_r03_nominal.root of the scheme's run directory)
//          for the check at (nprim_ref, nfin_ref).
// Outputs: <outfile>.root (TH2D grids, x_J shapes, stress biases) and <outfile>.txt (tables).
// Method : own D'Agostini iteration with a fake cause (as RooUnfoldBayes with handleFakes, checked against the stored results); the
//          weighted response is rebuilt exactly from the PRIMER2 pieces because the weights depend only on the truth bin
//          (fills x w, truth x w, reco = fills x w + fakes x w(truth bin of their pair) + fakes outside the binning).
//   cd <rundir> && root -l -b -q 'prior_scheme_scan_v6.C+("<config>",<cent>,"pt2pt1","<out>",0,3,3,"<ref file>",10,20261212,-1,-1,2.0)'
// Needs ROOT_INCLUDE_PATH with macros/analysis/unfolding (read_binning.h, histo_opps.h, priorReweightQA.h).

#include "read_binning.h"
#include "histo_opps.h"
#include "priorReweightQA.h"
#include "priorPt2GivenPt1.h"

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

int forward_fold_v1( const std::string & config   = "binning_AA.config"
                        , const int cent               = 0
                        , const std::string & scheme   = "xj"
                        , const std::string & outfile  = "prior_scheme_scan"
                        , const int ntoys              = 100
                        , const int nprim_ref          = 2
                        , const int nfin_ref           = 2
                        , const std::string & ref_file = ""
                        , const int nmax               = 6
                        , const unsigned seed          = 20261212
                        , const int win_lo             = -1
                        , const int win_hi             = -1
                        , const double qexp            = 2.0
                        , const int do_gen             = 0
                        , const std::string & model_file = ""
                        , const std::string & pp_file    = "" )
{
    const int isch = ( scheme == "xj" ? 0 : scheme == "perbin" ? 1 : scheme == "pt2pt1" ? 2 : -1 );
    if ( isch < 0 ) { std::cout << "scheme must be xj, perbin or pt2pt1" << std::endl; return 1; }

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
    const int k_range = 1;   // measurement range 1: leading 30.0-43.2 GeV (default window)
    const int wlo = ( win_lo >= 0 ? win_lo : mreg[ k_range ] );
    const int whi = ( win_hi >= 0 ? win_hi : mreg[ k_range + 1 ] );
    if ( wlo < 0 || whi > nbins || whi <= wlo ) { std::cout << "bad window " << wlo << " " << whi << std::endl; return 1; }
    std::vector< prior_qa::lead_group > groups;
    if ( rb.get_prior_groups() == 1 )
    {
        for ( int ib = rb.get_truth_leading_bin(); ib < nbins - 1; ++ib ) { groups.push_back( { ib, ib + 1 } ); }
    }
    else
    {
        for ( int r = 0; r < mbins; ++r ) { groups.push_back( { mreg[ r ], mreg[ r + 1 ] } ); }
    }
    const int prior_smooth = rb.get_prior_smooth();
    const std::string tag = Form( "AA_cent_%d_r03", cent );

    // ---- stored PRIMER2 pieces (as unfoldDataStatPrior_AA.C)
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
    // skim index of every flat bin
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

    // ---- data (skim)
    auto * fd = TFile::Open( Form( "unfolding_hists/unfolding_hists_%s_nominal.root", tag.c_str() ) );
    if ( !fd || fd -> IsZombie() ) { std::cout << "no data file" << std::endl; return 1; }
    auto * hdata = dynamic_cast< TH1D * >( fd -> Get( "h_data_flat_pt1pt2" ) );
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

    // ---- response rebuilt with flat truth weights w (size nb2)
    struct Resp
    {
        std::vector< std::vector< double > > m;    // m[j][i], reco skim j, truth skim i
        std::vector< std::vector< double > > m2;
        std::vector< double > t;
        std::vector< double > r;
        std::vector< double > f;
    };
    auto build_resp = [ & ]( const std::vector< double > & w )
    {
        Resp rp;
        rp.m.assign( nreco, std::vector< double >( ntruth, 0.0 ) );
        rp.m2.assign( nreco, std::vector< double >( ntruth, 0.0 ) );
        rp.t.assign( ntruth, 0.0 );
        rp.r.assign( nreco, 0.0 );
        rp.f.assign( nreco, 0.0 );
        for ( int k = 0; k < nb2; ++k ) { if ( t_of[ k ] >= 0 ) { rp.t[ t_of[ k ] ] = T -> GetBinContent( k + 1 ) * w[ k ]; } }
        for ( int r = 0; r < nb2; ++r )
        {
            const int jr = r_of[ r ];
            if ( jr < 0 ) { continue; }
            double reco = 0;
            double fill = 0;
            for ( int k = 0; k < nb2; ++k )
            {
                const double v = R -> GetBinContent( r + 1, k + 1 );
                if ( v != 0 )
                {
                    const double vw = v * w[ k ];
                    reco += vw;
                    if ( t_of[ k ] >= 0 )
                    {
                        rp.m[ jr ][ t_of[ k ] ] = vw;
                        const double e = R -> GetBinError( r + 1, k + 1 ) * w[ k ];
                        rp.m2[ jr ][ t_of[ k ] ] = e * e;
                        fill += vw;
                    }
                }
                reco += F -> GetBinContent( r + 1, k + 1 ) * w[ k ];
            }
            reco += F -> GetBinContent( r + 1, nb2 + 1 );
            rp.r[ jr ] = reco;
            rp.f[ jr ] = std::max( 0.0, reco - fill );
        }
        return rp;
    };

    // ---- D'Agostini with a fake cause; returns the truth estimate (nt + 1, fake last) after each of niter iterations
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
        for ( int j = 0; j < nreco; ++j )
        {
            pec[ j ][ ntruth ] = ( ftot > 0 ? rp.f[ j ] / ftot : 0.0 );
            eff[ ntruth ] += pec[ j ][ ntruth ];
        }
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
                for ( int i = 0; i < nc; ++i )
                {
                    if ( eff[ i ] > 0 ) { nbar[ i ] += pec[ j ][ i ] * p[ i ] / eff[ i ] * dj; }
                }
            }
            double ntot = 0;
            for ( int i = 0; i < nc; ++i ) { ntot += nbar[ i ]; }
            for ( int i = 0; i < nc; ++i ) { p[ i ] = ( ntot > 0 ? nbar[ i ] / ntot : 0.0 ); }
            out.push_back( nbar );
        }
        return out;
    };

    // skim truth estimate -> flat (nb2)
    auto to_flat = [ & ]( const std::vector< double > & u )
    {
        std::vector< double > v( nb2, 0.0 );
        for ( int i = 0; i < ntruth; ++i ) { if ( flat_t[ i ] >= 0 ) { v[ flat_t[ i ] ] = u[ i ]; } }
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
    // normalized x_J (1/N dN/dx_J) of the measurement range, as histo_opps::project_xj
    auto xj_of = [ & ]( const std::vector< double > & v )
    {
        TH2D h2( "h2_scan", "", nbins, ptb.data(), nbins, ptb.data() );
        h2.SetDirectory( nullptr );
        for ( int ib = 0; ib < nb2; ++ib ) { h2.SetBinContent( h2.GetBin( ib / nbins + 1, ib % nbins + 1 ), v[ ib ] ); }
        TH1D hx( "hx_scan", "", nbins, xjb.data() );
        hx.SetDirectory( nullptr );
        histo_opps::project_xj( &h2, &hx, nbins, wlo, whi, sub_bin, nbins - 2 );
        double s = 0;
        for ( int b = 1; b <= nbins; ++b ) { s += hx.GetBinContent( b ); }
        std::vector< double > x( nbins, 0.0 );
        for ( int b = 1; b <= nbins; ++b ) { x[ b - 1 ] = ( s > 0 ? hx.GetBinContent( b ) / ( s * hx.GetBinWidth( b ) ) : 0.0 ); }
        return x;
    };
    // <x_J> over x_J > 0.28 (bin centres), from a normalized shape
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
    // prior weights of the scheme for a flat target
    auto weights = [ & ]( const std::vector< double > & u_flat, const int sch )
    {
        auto * hu = flat_hist( u_flat, "h_scan_target" );
        prior_qa::weights pw = sch == 1 ? prior_qa::build( Ttest, hu, 1.0, nbins )
                             : sch == 2 ? prior_qa::build_pt2pt1( Ttest, hu, 1.0, nbins )
                                        : prior_qa::build_xj( Ttest, hu, 1.0, nbins, ipt, ixj, groups, sub_bin, nbins - 2, "", 20, prior_smooth );
        std::vector< double > w( nb2, 1.0 );
        for ( int k = 0; k < nb2; ++k ) { w[ k ] = pw.weight -> GetBinContent( k + 1 ); }
        delete pw.truth;
        delete pw.unfold;
        delete pw.target;
        delete pw.weight;
        delete hu;
        return w;
    };
    // fold a truth estimate (nt + 1) with a response
    auto fold = [ & ]( const Resp & rp, const std::vector< double > & u )
    {
        double ftot = 0;
        for ( int j = 0; j < nreco; ++j ) { ftot += rp.f[ j ]; }
        const double fs = ( ftot > 0 ? u[ ntruth ] / ftot : 0.0 );
        std::vector< double > rf( nreco, 0.0 );
        for ( int j = 0; j < nreco; ++j )
        {
            double s = 0;
            for ( int i = 0; i < ntruth; ++i ) { if ( rp.t[ i ] > 0 ) { s += rp.m[ j ][ i ] / rp.t[ i ] * u[ i ]; } }
            rf[ j ] = s + fs * rp.f[ j ];
        }
        return rf;
    };

    const std::vector< double > ones( nb2, 1.0 );
    const Resp pr2 = build_resp( ones );

    // the one-update chain: x[np-1][nf-1] = normalized x_J; optional outputs of the final response and unfolded estimates
    auto chain = [ & ]( const std::vector< double > & d, const int use_perbin, std::vector< std::vector< std::vector< double > > > & x,
                        std::vector< std::vector< std::vector< double > > > * u_out, std::vector< std::vector< double > > * w_out )
    {
        x.assign( nmax, std::vector< std::vector< double > >( nmax ) );
        if ( u_out ) { u_out -> assign( nmax, std::vector< std::vector< double > >() ); }
        if ( w_out ) { w_out -> assign( nmax, std::vector< double >() ); }
        const auto up = bayes( pr2, d, nmax );
        for ( int np = 1; np <= nmax; ++np )
        {
            const auto w = weights( to_flat( up[ np - 1 ] ), use_perbin );
            const Resp rp = build_resp( w );
            const auto uf = bayes( rp, d, nmax );
            for ( int nf = 1; nf <= nmax; ++nf ) { x[ np - 1 ][ nf - 1 ] = xj_of( to_flat( uf[ nf - 1 ] ) ); }
            if ( u_out ) { ( *u_out )[ np - 1 ] = std::vector< std::vector< double > >( uf.begin(), uf.end() ); }
            if ( w_out ) { ( *w_out )[ np - 1 ] = w; }
        }
        return up;
    };

    FILE * txt = fopen( ( outfile + ".txt" ).c_str(), "w" );
    auto both = [ & ]( const std::string & line ) { std::cout << line << std::endl; if ( txt ) { fprintf( txt, "%s\n", line.c_str() ); } };
    const int ce[ 5 ] = { 0, 10, 30, 50, 90 };
    both( Form( "prior_scheme_scan_v7  %s  class %d (%d-%d %%)  scheme %s  run directory %s", tag.c_str(), cent, ce[ cent ], ce[ cent + 1 ], scheme.c_str(), gSystem -> pwd() ) );
    both( Form( "WINDOW truth leading bins %d-%d = %.1f-%.1f GeV, sub-leading > %.1f GeV", wlo, whi, ptb[ wlo ], ptb[ whi ], ptb[ sub_bin ] ) );
    both( Form( "reco bins %d, truth bins %d, leading groups %d, smoothing %d, toys %d", nreco, ntruth, static_cast< int >( groups.size() ), prior_smooth, ntoys ) );

    // ---- nominal (unfluctuated) chain
    std::vector< std::vector< std::vector< double > > > xnom;
    std::vector< std::vector< std::vector< double > > > unom;
    std::vector< std::vector< double > > wnom;
    const auto upr = chain( data, isch, xnom, &unom, &wnom );

    // check 1: primer pass against the stored PRIMER2 result
    {
        auto * fp = TFile::Open( Form( "unfolding_hists/unfolding_hists_%s_PRIMER2_nominal.root", tag.c_str() ) );
        double worst = 0;
        for ( int it = 0; fp && it < nmax; ++it )
        {
            auto * h = dynamic_cast< TH1D * >( fp -> Get( Form( "h_flat_unfold_pt1pt2_%d", it ) ) );
            if ( !h ) { continue; }
            const auto v = to_flat( upr[ it ] );
            double num = 0;
            double den = 0;
            for ( int k = 0; k < nb2; ++k ) { num += std::fabs( v[ k ] - h -> GetBinContent( k + 1 ) ); den += std::fabs( h -> GetBinContent( k + 1 ) ); }
            worst = std::max( worst, den > 0 ? num / den : 1.0 );
        }
        if ( fp ) { fp -> Close(); }
        both( Form( "CHECK primer pass vs stored PRIMER2 (iterations 1-%d): worst sum|diff|/sum = %.2e", nmax, worst ) );
    }
    // check 2: chain at (nprim_ref, nfin_ref) against the stored final result of this scheme
    if ( !ref_file.empty() && nprim_ref >= 1 && nprim_ref <= nmax && nfin_ref >= 1 && nfin_ref <= nmax )
    {
        auto * ff = TFile::Open( ref_file.c_str() );
        auto * h = ( ff && !ff -> IsZombie() ) ? dynamic_cast< TH1D * >( ff -> Get( Form( "h_flat_unfold_pt1pt2_%d", nfin_ref - 1 ) ) ) : nullptr;
        if ( h )
        {
            const auto v = to_flat( unom[ nprim_ref - 1 ][ nfin_ref - 1 ] );
            std::vector< double > vs( nb2, 0.0 );
            double num = 0;
            double den = 0;
            for ( int k = 0; k < nb2; ++k ) { vs[ k ] = h -> GetBinContent( k + 1 ); num += std::fabs( v[ k ] - vs[ k ] ); den += std::fabs( vs[ k ] ); }
            both( Form( "CHECK chain (N_p %d, N_f %d) vs stored %s: sum|diff|/sum = %.2e;  <x_J> own %.4f  stored %.4f", nprim_ref, nfin_ref, ref_file.c_str(),
                        den > 0 ? num / den : 1.0, mean_of( xnom[ nprim_ref - 1 ][ nfin_ref - 1 ] ), mean_of( xj_of( vs ) ) ) );
        }
        else
        {
            both( "CHECK chain: reference not readable" );
        }
        if ( ff ) { ff -> Close(); }
    }

    // ---- refolding chi2 (half plane, data errors) per (N_p, N_f), and the primer pass alone
    auto chi2_of = [ & ]( const Resp & rp, const std::vector< double > & u, int & ndf, double & c_meas, int & ndf_meas )
    {
        const auto rf = fold( rp, u );
        double c = 0;
        ndf = 0;
        c_meas = 0;
        ndf_meas = 0;
        for ( int j = 0; j < nreco; ++j )
        {
            const int ix = flat_r[ j ] / nbins;
            const int iy = flat_r[ j ] % nbins;
            if ( iy > ix || derr[ j ] <= 0 ) { continue; }
            const double pull = ( data[ j ] - rf[ j ] ) / derr[ j ];
            c += pull * pull;
            ++ndf;
            if ( ix >= wlo && ix < whi ) { c_meas += pull * pull; ++ndf_meas; }
        }
        return c;
    };

    auto * fo = TFile::Open( ( outfile + ".root" ).c_str(), "RECREATE" );
    auto grid = [ & ]( const char * name, const char * title )
    {
        auto * h = new TH2D( name, title, nmax, 0.5, nmax + 0.5, nmax, 0.5, nmax + 0.5 );
        h -> SetDirectory( nullptr );
        return h;
    };
    auto * h_mean  = grid( "h_mean_xj", ";N_{iter} final;N_{iter} primer;#LTx_{J}#GT" );
    auto * h_chi2  = grid( "h_refold_chi2", ";N_{iter} final;N_{iter} primer;#chi^{2} refolded vs data" );
    auto * h_chi2m = grid( "h_refold_chi2_meas", ";N_{iter} final;N_{iter} primer;#chi^{2} refolded vs data, reco leading in the window" );
    auto * h_stat  = grid( "h_stat_mean_xj", ";N_{iter} final;N_{iter} primer;#sigma_{stat}(#LTx_{J}#GT), data toys, prior re-derived" );
    auto * h_ssim  = grid( "h_sigma_sim", ";N_{iter} final;N_{iter} primer;#sigma_{sim} [%]" );
    auto * h_sdat  = grid( "h_sigma_data", ";N_{iter} final;N_{iter} primer;#sigma_{data} [%]" );
    auto * h_sbbb  = grid( "h_sigma_bbb", ";N_{iter} final;N_{iter} primer;#sigma_{bin-by-bin} [%]" );
    auto * h_conv  = grid( "h_sigma_conv", ";N_{iter} final;N_{iter} primer;#sigma_{conv} [%]" );
    auto * h_msim  = grid( "h_stat_mean_xj_sim", ";N_{iter} final;N_{iter} primer;#sigma_{sim}(#LTx_{J}#GT), response toys" );

    for ( int np = 1; np <= nmax; ++np )
    {
        const Resp rp = build_resp( wnom[ np - 1 ] );
        for ( int nf = 1; nf <= nmax; ++nf )
        {
            int ndf = 0;
            int ndfm = 0;
            double cm = 0;
            const double c = chi2_of( rp, unom[ np - 1 ][ nf - 1 ], ndf, cm, ndfm );
            h_chi2 -> SetBinContent( nf, np, c / std::max( 1, ndf ) );
            h_chi2m -> SetBinContent( nf, np, cm / std::max( 1, ndfm ) );
            h_mean -> SetBinContent( nf, np, mean_of( xnom[ np - 1 ][ nf - 1 ] ) );
            if ( np == 1 && nf == 1 ) { both( Form( "refold ndf: all %d, reco leading in the window %d", ndf, ndfm ) ); }
        }
    }
    {
        std::string line = "refold chi2/ndf of the primer pass alone (iterations 1..):";
        for ( int it = 0; it < nmax; ++it )
        {
            int ndf = 0;
            int ndfm = 0;
            double cm = 0;
            const double c = chi2_of( pr2, upr[ it ], ndf, cm, ndfm );
            line += Form( " %.2f", c / std::max( 1, ndf ) );
        }
        both( line );
    }

    // ---- data toys (prior re-derived) and response toys (prior fixed at the data-derived weights)
    TRandom3 rnd( seed + 17 * cent + isch );
    std::vector< std::vector< std::vector< double > > > sd1( nmax, std::vector< std::vector< double > >( nmax, std::vector< double >( nbins, 0.0 ) ) );
    auto sd2 = sd1;
    auto ss1 = sd1;
    auto ss2 = sd1;
    std::vector< std::vector< double > > md1( nmax, std::vector< double >( nmax, 0.0 ) );
    auto md2 = md1;
    auto ms1 = md1;
    auto ms2 = md1;
    std::vector< Resp > rnom;
    for ( int np = 1; np <= nmax; ++np ) { rnom.push_back( build_resp( wnom[ np - 1 ] ) ); }
    for ( int t = 0; t < ntoys; ++t )
    {
        std::vector< double > toy( nreco, 0.0 );
        for ( int j = 0; j < nreco; ++j ) { toy[ j ] = std::max( 0.0, data[ j ] + rnd.Gaus() * derr[ j ] ); }
        // v6: chain at the reference primer count only
        const int npt = std::min( std::max( nprim_ref, 1 ), nmax ) - 1;
        std::vector< std::vector< std::vector< double > > > xt( nmax, std::vector< std::vector< double > >( nmax ) );
        {
            const auto upt = bayes( pr2, toy, nmax );
            const Resp rpt = build_resp( weights( to_flat( upt[ npt ] ), isch ) );
            const auto uft = bayes( rpt, toy, nmax );
            for ( int nf = 0; nf < nmax; ++nf ) { xt[ npt ][ nf ] = xj_of( to_flat( uft[ nf ] ) ); }
        }
        for ( int np = npt; np <= npt; ++np )
        {
            // response toy: bins smeared by their errors (truncated at 5 sigma, clipped at 0), reco and truth kept
            Resp rs = rnom[ np ];
            double fill = 0;
            for ( int j = 0; j < nreco; ++j )
            {
                fill = 0;
                for ( int i = 0; i < ntruth; ++i )
                {
                    if ( rs.m[ j ][ i ] == 0 ) { continue; }
                    double g = rnd.Gaus();
                    while ( std::fabs( g ) > 5 ) { g = rnd.Gaus(); }
                    rs.m[ j ][ i ] = std::max( 0.0, rs.m[ j ][ i ] + g * std::sqrt( rs.m2[ j ][ i ] ) );
                    fill += rs.m[ j ][ i ];
                }
                rs.f[ j ] = std::max( 0.0, rs.r[ j ] - fill );
            }
            const auto us = bayes( rs, data, nmax );
            for ( int nf = 0; nf < nmax; ++nf )
            {
                const auto xs = xj_of( to_flat( us[ nf ] ) );
                const auto & xd = xt[ np ][ nf ];
                for ( int b = 0; b < nbins; ++b )
                {
                    sd1[ np ][ nf ][ b ] += xd[ b ];
                    sd2[ np ][ nf ][ b ] += xd[ b ] * xd[ b ];
                    ss1[ np ][ nf ][ b ] += xs[ b ];
                    ss2[ np ][ nf ][ b ] += xs[ b ] * xs[ b ];
                }
                const double a = mean_of( xd );
                const double s = mean_of( xs );
                md1[ np ][ nf ] += a;
                md2[ np ][ nf ] += a * a;
                ms1[ np ][ nf ] += s;
                ms2[ np ][ nf ] += s * s;
            }
        }
        if ( t % 20 == 0 ) { std::cout << "toy " << t << std::endl; }
    }
    auto rms = [ & ]( const double s1, const double s2 ) { if ( ntoys <= 0 ) { return 0.0; } const double m = s1 / ntoys; return std::sqrt( std::max( 0.0, s2 / ntoys - m * m ) ); };
    for ( int np = 0; np < nmax; ++np )
    {
        for ( int nf = 0; nf < nmax; ++nf )
        {
            const auto & x = xnom[ np ][ nf ];
            double peak = 0;
            for ( int b = 0; b < nbins; ++b ) { peak = std::max( peak, x[ b ] ); }
            double sw = 0;
            double s_sim = 0;
            double s_dat = 0;
            double s_bbb = 0;
            for ( int b = 0; b < nbins; ++b )
            {
                const double c = 0.5 * ( xjb[ b ] + xjb[ b + 1 ] );
                if ( c < 0.281 || x[ b ] < 0.05 * peak || x[ b ] <= 0 ) { continue; }
                const double w = x[ b ] * ( xjb[ b + 1 ] - xjb[ b ] );
                sw += w;
                s_sim += w * rms( ss1[ np ][ nf ][ b ], ss2[ np ][ nf ][ b ] ) / ( ss1[ np ][ nf ][ b ] / ntoys );
                s_dat += w * rms( sd1[ np ][ nf ][ b ], sd2[ np ][ nf ][ b ] ) / ( sd1[ np ][ nf ][ b ] / ntoys );
                if ( nf > 0 && xnom[ np ][ nf - 1 ][ b ] > 0 ) { s_bbb += w * std::fabs( x[ b ] / xnom[ np ][ nf - 1 ][ b ] - 1 ); }
            }
            s_sim = ( sw > 0 ? 100 * s_sim / sw : 0 );
            s_dat = ( sw > 0 ? 100 * s_dat / sw : 0 );
            s_bbb = ( sw > 0 ? 100 * s_bbb / sw : 0 );
            h_ssim -> SetBinContent( nf + 1, np + 1, s_sim );
            h_sdat -> SetBinContent( nf + 1, np + 1, s_dat );
            h_sbbb -> SetBinContent( nf + 1, np + 1, nf > 0 ? s_bbb : 0 );
            h_conv -> SetBinContent( nf + 1, np + 1, nf > 0 ? std::sqrt( s_sim * s_sim + s_dat * s_dat + s_bbb * s_bbb ) : 0 );
            h_stat -> SetBinContent( nf + 1, np + 1, rms( md1[ np ][ nf ], md2[ np ][ nf ] ) );
            h_msim -> SetBinContent( nf + 1, np + 1, rms( ms1[ np ][ nf ], ms2[ np ][ nf ] ) );
        }
    }

    // ---- tables
    auto table = [ & ]( TH2D * h, const char * title, const char * fmt )
    {
        both( title );
        std::string hdr = "   N_p \\ N_f";
        for ( int nf = 1; nf <= nmax; ++nf ) { hdr += Form( "  %7d", nf ); }
        both( hdr );
        for ( int np = 1; np <= nmax; ++np )
        {
            std::string line = Form( "   %5d    ", np );
            for ( int nf = 1; nf <= nmax; ++nf ) { line += Form( fmt, h -> GetBinContent( nf, np ) ); }
            both( line );
        }
    };
    table( h_mean, Form( "<x_J> (x_J > 0.28, leading %.1f-%.1f GeV, sub-leading > %.1f GeV)", ptb[ wlo ], ptb[ whi ], ptb[ sub_bin ] ), "  %7.4f" );
    table( h_stat, "statistical error of <x_J>, data toys with the prior re-derived", "  %7.4f" );
    table( h_msim, "response-toy error of <x_J> (prior fixed)", "  %7.4f" );
    table( h_chi2, "refold chi2 / ndf (all reco bins of the half plane)", "  %7.2f" );
    table( h_chi2m, "refold chi2 / ndf (reco leading in the window)", "  %7.2f" );
    table( h_ssim, "sigma_sim [%] (yield-weighted over x_J bins, as primer_iteration_sigma.C)", "  %7.1f" );
    table( h_sdat, "sigma_data [%]", "  %7.1f" );
    table( h_sbbb, "sigma_bin-by-bin [%] (N_f vs N_f - 1)", "  %7.1f" );
    table( h_conv, "sigma_conv [%]", "  %7.1f" );
    for ( int np = 1; np <= nmax; ++np )
    {
        double best = 1e9;
        int ibest = 0;
        for ( int nf = 2; nf <= nmax; ++nf ) { if ( h_conv -> GetBinContent( nf, np ) < best ) { best = h_conv -> GetBinContent( nf, np ); ibest = nf; } }
        both( Form( "PICK N_p %d: smallest sigma_conv %.1f %% at N_f = %d", np, best, ibest ) );
    }
    {
        const int a = std::min( std::max( nprim_ref, 1 ), nmax );
        const int b = std::min( std::max( nfin_ref, 1 ), nmax );
        both( Form( "NOMINAL N_p %d N_f %d: <x_J> %.4f stat %.4f resp %.4f chi2/ndf all %.2f window %.2f sigma_conv %.1f %%", a, b,
                    h_mean -> GetBinContent( b, a ), h_stat -> GetBinContent( b, a ), h_msim -> GetBinContent( b, a ),
                    h_chi2 -> GetBinContent( b, a ), h_chi2m -> GetBinContent( b, a ), h_conv -> GetBinContent( b, a ) ) );
    }

    // ---- v5: data per scheme (refold per reco leading row, <x_J> vs final iteration), cross test and third truth
    const int np_ref = std::min( std::max( nprim_ref, 1 ), nmax );
    const int nf_nom = std::min( std::max( nfin_ref, 1 ), nmax );
    const char * sname[ 3 ] = { "xj", "perbin", "pt2pt1" };
    // final pass at np_ref only, for scheme s: unfolded estimates for iterations 1..nmax and the final response
    auto chain1 = [ & ]( const std::vector< double > & d, const int s, Resp & rp_out )
    {
        const auto up = bayes( pr2, d, nmax );
        rp_out = build_resp( weights( to_flat( up[ np_ref - 1 ] ), s ) );
        return bayes( rp_out, d, nmax );
    };
    fo -> cd();
    {
        TH1D hd( "h_data_flat", ";flat reco bin;counts", nb2, 0, nb2 );
        for ( int j = 0; j < nreco; ++j ) { hd.SetBinContent( flat_r[ j ] + 1, data[ j ] ); hd.SetBinError( flat_r[ j ] + 1, derr[ j ] ); }
        hd.Write();
    }
    for ( int s = 0; s < 3; ++s )
    {
        Resp rp = pr2;
        const auto uf = chain1( data, s, rp );
        TH2D hrc( Form( "h_rowchi2_%s", sname[ s ] ), ";reco leading bin;Bayes iterations (final);#chi^{2}/ndf refolded vs data", nbins, -0.5, nbins - 0.5, nmax, 0.5, nmax + 0.5 );
        TH1D hm( Form( "h_dmean_%s", sname[ s ] ), ";Bayes iterations (final);#LTx_{J}#GT", nmax, 0.5, nmax + 0.5 );
        TH1D hc( Form( "h_dchi2_%s", sname[ s ] ), ";Bayes iterations (final);#chi^{2}/ndf refolded vs data, all rows", nmax, 0.5, nmax + 0.5 );
        std::string lm = Form( "DMEAN %s", sname[ s ] );
        std::string lc = Form( "DCHI2 %s", sname[ s ] );
        for ( int it = 1; it <= nmax; ++it )
        {
            const auto rf = fold( rp, uf[ it - 1 ] );
            std::vector< double > c2( nbins, 0.0 );
            std::vector< int > nd( nbins, 0 );
            double ctot = 0;
            int ntot = 0;
            TH1D hr( Form( "h_refold_flat_%s_it%d", sname[ s ], it ), ";flat reco bin;counts", nb2, 0, nb2 );
            for ( int j = 0; j < nreco; ++j )
            {
                hr.SetBinContent( flat_r[ j ] + 1, rf[ j ] );
                const int ix = flat_r[ j ] / nbins;
                const int iy = flat_r[ j ] % nbins;
                if ( iy > ix || derr[ j ] <= 0 ) { continue; }
                const double p = ( data[ j ] - rf[ j ] ) / derr[ j ];
                c2[ ix ] += p * p;
                ++nd[ ix ];
                ctot += p * p;
                ++ntot;
            }
            hr.Write();
            std::string lr = Form( "ROWCHI2 %s it %d:", sname[ s ], it );
            for ( int ix = 0; ix < nbins; ++ix )
            {
                if ( nd[ ix ] == 0 ) { continue; }
                hrc.SetBinContent( ix + 1, it, c2[ ix ] / nd[ ix ] );
                lr += Form( " r%d %.2f/%d", ix, c2[ ix ], nd[ ix ] );
            }
            if ( it == nf_nom || it == nmax ) { both( lr ); }
            const double m = mean_of( xj_of( to_flat( uf[ it - 1 ] ) ) );
            hm.SetBinContent( it, m );
            hc.SetBinContent( it, ntot > 0 ? ctot / ntot : 0 );
            lm += Form( " %.4f", m );
            lc += Form( " %.2f", ntot > 0 ? ctot / ntot : 0.0 );
            TH1D hx( Form( "h_dxj_%s_it%d", sname[ s ], it ), ";x_{J};1/N dN/dx_{J}", nbins, xjb.data() );
            const auto x = xj_of( to_flat( uf[ it - 1 ] ) );
            for ( int b = 0; b < nbins; ++b ) { hx.SetBinContent( b + 1, x[ b ] ); }
            hx.Write();
        }
        both( lm );
        both( lc );
        hrc.Write();
        hm.Write();
        hc.Write();
    }

    // generators: each scheme's data-derived weights (cross test), a quenched-like third truth, the two tilts (v6: only if do_gen)
    if ( do_gen )
    {
        struct Gen { std::string name; std::vector< double > w; };
        std::vector< Gen > gens;
        const int nx = 7;   // x_J bins of the result, 0.28-1: bins nbins - 7 .. nbins - 1 of the x_J axis
        // reconstructed-level x_J (same projection and window as the truth) of a skim reco vector
        auto rxj_of = [ & ]( const std::vector< double > & r )
        {
            std::vector< double > v( nb2, 0.0 );
            for ( int j = 0; j < nreco; ++j ) { v[ flat_r[ j ] ] = r[ j ]; }
            return xj_of( v );
        };
        // weights by bin separation so that the projected truth x_J of the window matches a target (per unit x_J, 7 bins); pT1 marginal kept
        auto shape_weights = [ & ]( const std::string & name, const std::vector< double > & target )
        {
            std::vector< double > f( nbins, 1.0 );
            std::vector< double > w( nb2, 1.0 );
            std::vector< double > tn( nx, 0.0 );
            double ts = 0;
            for ( int m = 0; m < nx; ++m ) { ts += target[ m ] * ( xjb[ nbins - nx + m + 1 ] - xjb[ nbins - nx + m ] ); }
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
                const auto x = xj_of( tflat );
                double xs = 0;
                for ( int m = 0; m < nx; ++m ) { xs += x[ nbins - nx + m ] * ( xjb[ nbins - nx + m + 1 ] - xjb[ nbins - nx + m ] ); }
                std::vector< double > r( nbins, 1.0 );   // by x_J bin
                res = 0;
                for ( int m = 0; m < nx; ++m )
                {
                    const double xv = x[ nbins - nx + m ] / xs;
                    r[ nbins - nx + m ] = ( xv > 0 ? tn[ m ] / xv : 1.0 );
                    res = std::max( res, std::fabs( r[ nbins - nx + m ] - 1.0 ) );
                }
                if ( iter == 60 ) { break; }
                // separation d feeds x_J bins nbins - d (upper half) and nbins - 1 - d (lower half); d = 0 only the top bin
                for ( int d = 0; d <= nx; ++d )
                {
                    const double ra = ( d >= 1 ? r[ nbins - d ] : r[ nbins - 1 ] );
                    const double rb = ( d < nx ? r[ nbins - 1 - d ] : r[ nbins - nx ] );
                    f[ d ] *= std::sqrt( ra * rb );
                }
                for ( int d = nx + 1; d < nbins; ++d ) { f[ d ] = f[ nx ]; }
            }
            std::string line = Form( "FFSHAPE %s: largest |target / truth - 1| over the 7 bins %.4f; weight by separation 0..7:", name.c_str(), res );
            for ( int d = 0; d <= nx; ++d ) { line += Form( " %.3f", f[ d ] / f[ 0 ] ); }
            both( line );
            return w;
        };
        const char * cls[ 4 ] = { "0_10", "10_30", "30_50", "50_90" };
        gens.push_back( { "simtruth", ones } );
        gens.push_back( { "perbindata", weights( to_flat( upr[ np_ref - 1 ] ), 1 ) } );
        auto add_target = [ & ]( const std::string & name, TFile * f, const std::string & hname )
        {
            auto * h = ( f ? dynamic_cast< TH1 * >( f -> Get( hname.c_str() ) ) : nullptr );
            if ( !h || h -> GetNbinsX() != nx ) { both( "FFSHAPE " + name + ": no histogram " + hname + ", skipped" ); return; }
            std::vector< double > t( nx, 0.0 );
            for ( int m = 0; m < nx; ++m ) { t[ m ] = h -> GetBinContent( m + 1 ); }
            gens.push_back( { name, shape_weights( name, t ) } );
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
            add_target( "hybrid_vacuum", fm, Form( "h_hybridc_vacuum_%s_proj", cls[ cent ] ) );
            for ( const char * v : { "tc145_nowake", "tc145_wake", "tc170_nowake", "tc170_wake" } ) { add_target( std::string( "hybrid_" ) + v, fm, Form( "h_hybridc_%s_%s_proj", v, cls[ cent ] ) ); }
            add_target( "xscape_vacuum", fm, "h_xscape_vacuum_proj" );
            add_target( "xscape_medium", fm, Form( "h_xscape_medium_%s_proj", cls[ cent ] ) );
            add_target( "jewel_vacuum", fm, "h_jewel_vacuum_proj" );
            add_target( "jewel_norecoil", fm, Form( "h_jewel_norecoil_%s_proj", cls[ cent ] ) );
            add_target( "jewel_recoil_4momsub", fm, Form( "h_jewel_recoil_4momsub_%s_proj", cls[ cent ] ) );
            if ( fm ) { fm -> Close(); }
        }
        fo -> cd();
        // data at the reconstructed level, errors from toys of the half plane (the flat vector is symmetric)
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
            TH1D hd( "h_rxj_data", ";x_{J}^{reco};1/N dN/dx_{J}", nbins, xjb.data() );
            for ( int b = 0; b < nbins; ++b ) { xde[ b ] = std::sqrt( s2[ b ] / ntoy_r ); hd.SetBinContent( b + 1, xd[ b ] ); hd.SetBinError( b + 1, xde[ b ] ); }
            hd.Write();
        }
        auto ffxj = [ & ]( const std::string & name, const std::vector< double > & r )
        {
            const auto x = rxj_of( r );
            TH1D hx( Form( "h_rxj_%s", name.c_str() ), ";x_{J}^{reco};1/N dN/dx_{J}", nbins, xjb.data() );
            double c2 = 0;
            for ( int b = 0; b < nbins; ++b )
            {
                hx.SetBinContent( b + 1, x[ b ] );
                if ( b >= nbins - nx && xde[ b ] > 0 ) { c2 += ( x[ b ] - xd[ b ] ) * ( x[ b ] - xd[ b ] ) / ( xde[ b ] * xde[ b ] ); }
            }
            hx.Write();
            both( Form( "FFXJ %s: chi2 of the reco x_J against the data %.1f (7 bins, diagonal), reco <x_J> %.4f (data %.4f)", name.c_str(), c2, mean_of( x ), mean_of( xd ) ) );
        };
        // the result refolded: nominal chain (per-bin prior, update once) at nf_nom and at nmax iterations
        {
            Resp rp = pr2;
            const auto uf = chain1( data, 1, rp );
            for ( const int it : { nf_nom, nmax } ) { ffxj( Form( "result_it%d", it ), fold( rp, uf[ it - 1 ] ) ); }
        }
        double dsum = 0;
        for ( int j = 0; j < nreco; ++j ) { dsum += data[ j ]; }
        for ( const auto & g : gens )
        {
            const Resp rg = build_resp( g.w );
            std::vector< double > pd = rg.r;
            double ps = 0;
            for ( int j = 0; j < nreco; ++j ) { ps += pd[ j ]; }
            for ( int j = 0; j < nreco; ++j ) { pd[ j ] *= dsum / ps; }
            std::vector< double > tflat( nb2, 0.0 );
            for ( int k = 0; k < nb2; ++k ) { tflat[ k ] = T -> GetBinContent( k + 1 ) * g.w[ k ]; }
            const auto xt = xj_of( tflat );
            const double mtrue = mean_of( xt );
            fo -> cd();
            TH1D ht( Form( "h_ctrue_%s", g.name.c_str() ), ";x_{J};1/N dN/dx_{J}", nbins, xjb.data() );
            for ( int b = 0; b < nbins; ++b ) { ht.SetBinContent( b + 1, xt[ b ] ); }
            ht.Write();
            both( Form( "CGEN %s: true <x_J> %.4f", g.name.c_str(), mtrue ) );
            // v7: how far the pseudo-data of this generator are from the data at the reconstructed level (half plane, data errors)
            {
                double c_all = 0, c_win = 0;
                int n_all = 0, n_win = 0;
                TH1D hp( Form( "h_cpseudo_flat_%s", g.name.c_str() ), ";flat reco bin;counts", nb2, 0, nb2 );
                for ( int j = 0; j < nreco; ++j )
                {
                    hp.SetBinContent( flat_r[ j ] + 1, pd[ j ] );
                    const int ix = flat_r[ j ] / nbins;
                    const int iy = flat_r[ j ] % nbins;
                    if ( iy > ix || derr[ j ] <= 0 ) { continue; }
                    const double pull = ( data[ j ] - pd[ j ] ) / derr[ j ];
                    c_all += pull * pull;
                    ++n_all;
                    if ( ix >= wlo && ix < whi ) { c_win += pull * pull; ++n_win; }
                }
                hp.Write();
                both( Form( "CPSEUDO %s: chi2/ndf of the pseudo-data against the data, all %.2f (ndf %d), reco leading in the window %.2f (ndf %d)", g.name.c_str(), n_all ? c_all / n_all : 0.0, n_all, n_win ? c_win / n_win : 0.0, n_win ) );
            }
            ffxj( g.name, pd );
            const auto ups = bayes( pr2, pd, nmax );
            {
                std::string line = Form( "CBIAS %s noupd", g.name.c_str() );
                TH1D hb( Form( "h_cbias_%s_noupd", g.name.c_str() ), ";Bayes iterations;#LTx_{J}#GT unfolded - true", nmax, 0.5, nmax + 0.5 );
                for ( int it = 1; it <= nmax; ++it )
                {
                    const double b = mean_of( xj_of( to_flat( ups[ it - 1 ] ) ) ) - mtrue;
                    hb.SetBinContent( it, b );
                    line += Form( " %+.4f", b );
                }
                hb.Write();
                both( line );
            }
            for ( int s = 1; s < 2; ++s )
            {
                Resp rp = pr2;
                const auto uf = chain1( pd, s, rp );
                std::string line = Form( "CBIAS %s %s", g.name.c_str(), sname[ s ] );
                TH1D hb( Form( "h_cbias_%s_%s", g.name.c_str(), sname[ s ] ), ";Bayes iterations (final);#LTx_{J}#GT unfolded - true", nmax, 0.5, nmax + 0.5 );
                for ( int it = 1; it <= nmax; ++it )
                {
                    const auto x = xj_of( to_flat( uf[ it - 1 ] ) );
                    const double b = mean_of( x ) - mtrue;
                    hb.SetBinContent( it, b );
                    line += Form( " %+.4f", b );
                    TH1D hx( Form( "h_cxj_%s_%s_it%d", g.name.c_str(), sname[ s ], it ), ";x_{J};1/N dN/dx_{J}", nbins, xjb.data() );
                    for ( int k = 0; k < nbins; ++k ) { hx.SetBinContent( k + 1, x[ k ] ); }
                    hx.Write();
                    if ( it == nf_nom )
                    {
                        std::string lb = Form( "CBINBIAS %s %s it %d:", g.name.c_str(), sname[ s ], it );
                        for ( int k = 0; k < nbins; ++k ) { if ( xt[ k ] > 0 ) { lb += Form( " %.3f", x[ k ] / xt[ k ] ); } }
                        both( lb );
                    }
                }
                hb.Write();
                both( line );
            }
        }
    }

    // ---- v6: truth diagonal ratio (wlo+1, wlo+1) / (wlo, wlo) vs (N_p, N_f), MC truth and prior values
    fo -> cd();
    {
        const int ka = ( wlo + 1 ) * nbins + ( wlo + 1 );
        const int kb = wlo * nbins + wlo;
        auto * h_diag  = grid( "h_diag", Form( ";N_{iter} final;N_{iter} primer;unfolded (%.1f-%.1f)^{2} / (%.1f-%.1f)^{2}", ptb[ wlo + 1 ], ptb[ wlo + 2 ], ptb[ wlo ], ptb[ wlo + 1 ] ) );
        TH1D h_dprior( "h_diag_prior", ";N_{iter} primer;prior (truth #times weights) diagonal ratio", nmax, 0.5, nmax + 0.5 );
        for ( int np = 1; np <= nmax; ++np )
        {
            for ( int nf = 1; nf <= nmax; ++nf )
            {
                const auto v = to_flat( unom[ np - 1 ][ nf - 1 ] );
                h_diag -> SetBinContent( nf, np, v[ kb ] > 0 ? v[ ka ] / v[ kb ] : 0 );
            }
            const auto & w = wnom[ np - 1 ];
            const double b = T -> GetBinContent( kb + 1 ) * w[ kb ];
            h_dprior.SetBinContent( np, b > 0 ? T -> GetBinContent( ka + 1 ) * w[ ka ] / b : 0 );
        }
        const double tb = T -> GetBinContent( kb + 1 );
        const double rmc = ( tb > 0 ? T -> GetBinContent( ka + 1 ) / tb : 0 );
        TH1D h_dmc( "h_diag_mc", ";;MC truth diagonal ratio", 1, 0, 1 );
        h_dmc.SetBinContent( 1, rmc );
        const int a = std::min( std::max( nprim_ref, 1 ), nmax );
        std::string line = Form( "DIAG N_p %d (MC truth %.3f, prior %.3f):", a, rmc, h_dprior.GetBinContent( a ) );
        for ( int nf = 1; nf <= nmax; ++nf ) { line += Form( " %.3f", h_diag -> GetBinContent( nf, a ) ); }
        both( line );
        h_diag -> Write();
        h_dprior.Write();
        h_dmc.Write();
    }
    // ---- shapes and grids
    fo -> cd();
    for ( TH2D * h : { h_mean, h_chi2, h_chi2m, h_stat, h_ssim, h_sdat, h_sbbb, h_conv, h_msim } ) { h -> Write(); }
    for ( int np = 1; np <= nmax; ++np )
    {
        for ( int nf = 1; nf <= nmax; ++nf )
        {
            TH1D hx( Form( "h_xj_np%d_nf%d", np, nf ), ";x_{J};1/N dN/dx_{J}", nbins, xjb.data() );
            for ( int b = 0; b < nbins; ++b )
            {
                hx.SetBinContent( b + 1, xnom[ np - 1 ][ nf - 1 ][ b ] );
                hx.SetBinError( b + 1, rms( sd1[ np - 1 ][ nf - 1 ][ b ], sd2[ np - 1 ][ nf - 1 ][ b ] ) );
            }
            hx.Write();
            TH1D hs( Form( "h_xjsim_np%d_nf%d", np, nf ), ";x_{J};response-toy rms of 1/N dN/dx_{J}", nbins, xjb.data() );
            for ( int b = 0; b < nbins; ++b ) { hs.SetBinContent( b + 1, rms( ss1[ np - 1 ][ nf - 1 ][ b ], ss2[ np - 1 ][ nf - 1 ][ b ] ) ); }
            hs.Write();
        }
    }
    fo -> Close();
    if ( txt ) { fclose( txt ); }
    std::cout << "Wrote " << outfile << ".root and .txt" << std::endl;
    return 0;
}

#endif
