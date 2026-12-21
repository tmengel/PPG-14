// proj_correction_stat_v1.C (2026-12-19): statistical uncertainty of the binning-corrected x_J result (proj_correction_v3.C).
// The corrected result is the mean of three finer unfoldings (truth grid 2 times and 3 times finer, direct x_J cells), each unit
// sum over x_J 0.28-1, so its statistical uncertainty is that of the mean of the three and not the one of the projection scaled
// by the correction. Evaluated with toys, for the nominal result of one centrality class (or of p+p):
//   data toys      every toy fluctuates the measured (pT1, pT2) spectrum once (Gaus x bin error, as unfoldDataStatPrior_AA.C) and
//                  unfolds THE SAME toy with the projection response and the three finer responses. rederive = true (Au+Au): the
//                  per-bin prior weights are derived again for every toy (primer pass with the PRIMER2 response, weights =
//                  unfolded / truth per (pT1, pT2) bin, as the chain) and applied per nominal truth bin to all four responses;
//                  the fakes of the finer responses follow the toy's weighted fakes. rederive = false (p+p): weights fixed.
//   response toys  per method, every cell of the (weighted) response matrix fluctuated by Gaus x its error, measured and truth
//                  kept (as unfoldDataUncertainties_noempty_AA.cxx). The three finer responses are filled from the same
//                  simulated events, so their fluctuations are correlated; the uncertainty of the mean is quoted as the mean of
//                  the three sigmas (fully correlated, the upper bound); the uncorrelated combination is printed for comparison.
// Total statistical uncertainty of the corrected result = data toys (+) response toys, per x_J bin and on <x_J> (bin centres).
// Checks printed before the toys: the projection rebuilt here against the stored result, and the three finer unfoldings against
// the stored outputs of finebin_unfold_v2.C / direct_xj_unfold_v2.C (<base>/<method>/vars).
//   inputs   <base>/<x2|x3|direct>/<runtag>/response_matrices/response_matrix_AA_cent_<c>_r03_PRIMER2_nominal.root
//            <base>/<x2|x3|direct>/vars/<finebin|direct>_cent<c>_nominal.root
//            <nomrun>/{response_matrices,unfolding_hists}/..._AA_cent_<c>_r03_{nominal,PRIMER2_nominal}.root
//   output   <outfile>: TTree toys (type 0 data / 1 response, x_J of the projection and of the three methods), h_xj_before,
//            h_xj_after (unit area, errors = total stat), h_stat_{data,resp,tot}_{before,after} (relative, %), h_corr_stat
//            (correction and its data-toy spread), h_cov_after (data toys), TParameters of <x_J> and its stat.
//   root -l -b -q 'proj_correction_stat_v1.C("<base>","run_c0","<nomrun>",0,true,200,100,4357,"<out.root>")'
#ifndef _PROJ_CORRECTION_STAT_V1_C_
#define _PROJ_CORRECTION_STAT_V1_C_

#include "histo_opps.h"

#include "RooUnfoldBayes.h"
#include "RooUnfoldResponse.h"

#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TParameter.h>
#include <TRandom3.h>
#include <TStopwatch.h>
#include <TTree.h>

#include <cmath>
#include <iostream>
#include <string>
#include <vector>

R__LOAD_LIBRARY( libRooUnfold.so )

int proj_correction_stat_v1( const std::string & base = "", const std::string & runtag = "run_c0", const std::string & nomrun = "", const int cls = 0, const bool rederive = true,
                             const int ntoys_data = 200, const int ntoys_resp = 100, const unsigned seed = 4357, const std::string & outfile = "proj_correction_stat.root" )
{
    TH1::AddDirectory( false );
    const int n = 15, nb2 = n * n, k_bb = 8, k_lead_lo = 8, k_lead_hi = 10, k_sub_lo = 2, k_sub_hi = 13, k_xj_first = 8, k_nx = 7, k_iter = 2, k_nm = 3;   // nominal grid, window 30-43.2 GeV, x_J >= 0.28
    const char * mname[k_nm] = { "x2", "x3", "direct" }; const int mk[k_nm] = { 2, 3, 1 };
    const double alpha = std::pow( 30.0 / 7.0, 1.0 / k_bb );
    std::vector< double > xe( k_nx + 1 ); for ( int i = 0; i <= k_nx; ++i ) xe[i] = std::pow( alpha, i - k_nx );
    auto open = [&]( const std::string & run, const char * dir, const char * tag ) { return TFile::Open( Form( "%s/%s_AA_cent_%d_r03_%s.root", run.c_str(), dir, cls, tag ) ); };

    // ---- nominal run: final and PRIMER2 responses, data
    auto * f_n = open( nomrun, "response_matrices/response_matrix", "nominal" ); auto * f_p = open( nomrun, "response_matrices/response_matrix", "PRIMER2_nominal" );
    auto * f_u = open( nomrun, "unfolding_hists/unfolding_hists", "nominal" ); auto * f_up = open( nomrun, "unfolding_hists/unfolding_hists", "PRIMER2_nominal" );
    if ( !f_n || f_n -> IsZombie() || !f_p || f_p -> IsZombie() || !f_u || f_u -> IsZombie() ) { std::cerr << "ERROR: missing file of the nominal run " << nomrun << std::endl; return 1; }
    auto * resp_n = (RooUnfoldResponse *) f_n -> Get( "response_noempty" ); auto * resp_p = (RooUnfoldResponse *) f_p -> Get( "response_noempty" );
    auto * map_rc = (TH1D *) f_n -> Get( "h_flat_reco_mapping" ); auto * map_tc = (TH1D *) f_n -> Get( "h_flat_truth_mapping" );
    auto * map_rp = (TH1D *) f_p -> Get( "h_flat_reco_mapping" ); auto * map_tp = (TH1D *) f_p -> Get( "h_flat_truth_mapping" );
    auto * h_dfull = (TH1D *) f_u -> Get( "h_data_flat_pt1pt2" ); auto * h_dskim = (TH1D *) f_u -> Get( "h_flat_data_skim" ); auto * h_unf_nom = (TH1D *) f_u -> Get( Form( "h_flat_unfold_pt1pt2_%d", k_iter - 1 ) );
    if ( !resp_n || !resp_p || !map_rc || !map_tc || !map_rp || !map_tp || !h_dfull || !h_dskim || !h_unf_nom ) { std::cerr << "ERROR: missing object in the nominal run" << std::endl; return 1; }
    const int nrc = h_dskim -> GetNbinsX();
    for ( int ib = 1; ib <= nb2; ++ib ) if ( map_rc -> GetBinContent( ib ) != map_rp -> GetBinContent( ib ) ) { std::cerr << "ERROR: reco mappings of the final and PRIMER2 responses differ" << std::endl; return 1; }
    // data on the nominal reco bins with its errors (the toys need them)
    auto * h_data = new TH1D( "h_data_toybase", "", nrc, 0, nrc );
    for ( int ib = 0; ib < nb2; ++ib ) { const int r = (int) map_rc -> GetBinContent( ib + 1 ); if ( r > 0 && r <= nrc ) { h_data -> SetBinContent( r, h_dfull -> GetBinContent( ib + 1 ) ); h_data -> SetBinError( r, h_dfull -> GetBinError( ib + 1 ) ); } }
    { double md = 0, se = 0; for ( int r = 1; r <= nrc; ++r ) { md = std::max( md, std::fabs( h_data -> GetBinContent( r ) - h_dskim -> GetBinContent( r ) ) ); se += h_data -> GetBinError( r ); }
      std::cout << "CHECK data: max |skim - stored skim| " << md << ", sum of errors " << se << ", reco bins " << nrc << std::endl; if ( md > 1e-6 || !( se > 0 ) ) { std::cerr << "ERROR: data skim differs or has no errors" << std::endl; return 1; } }

    // nominal weights and flags per nominal flat truth bin (as finebin_unfold_v2.C / direct_xj_unfold_v2.C)
    std::vector< double > w_nom( nb2, 1.0 ); std::vector< char > tcpos( nb2, 0 ), hasp( nb2, 0 );
    for ( int ib = 0; ib < nb2; ++ib )
    {
        const int tc = (int) map_tc -> GetBinContent( ib + 1 ), tp = (int) map_tp -> GetBinContent( ib + 1 );
        tcpos[ib] = ( tc > 0 ); const double den = tp > 0 ? resp_p -> Htruth() -> GetBinContent( tp ) : 0.0; hasp[ib] = ( tp > 0 && den > 0 );
        if ( tcpos[ib] && hasp[ib] ) w_nom[ib] = resp_n -> Htruth() -> GetBinContent( tc ) / den;
    }
    std::vector< double > fn_nom( nrc + 1, 0.0 ), fp_nom( nrc + 1, 0.0 );
    for ( int r = 1; r <= nrc; ++r ) { fn_nom[r] = resp_n -> Hfakes() -> GetBinContent( r ); fp_nom[r] = resp_p -> Hfakes() -> GetBinContent( r ); }

    // ---- x_J (unit sum over the 7 bins) from a flat (pT1, pT2) vector on the grid k times finer, and from direct cells
    auto unit = [&]( std::vector< double > v ) { double s = 0; for ( const auto x : v ) s += x; if ( s > 0 ) for ( auto & x : v ) x /= s; return v; };
    auto project = [&]( const std::vector< double > & flat, const int kk )
    {
        const int nn = n * kk; const double al = std::pow( 30.0 / 7.0, 1.0 / ( k_bb * kk ) );
        std::vector< double > pe( nn + 1 ), xx( nn + 1 ); for ( int i = 0; i <= nn; ++i ) { pe[i] = 7.0 * std::pow( al, i ); xx[i] = std::pow( al, i - nn ); }
        TH2D h2( "h2_proj", "", nn, pe.data(), nn, pe.data() ); TH1D hx( "hx_proj", "", nn, xx.data() );
        for ( int ib = 0; ib < nn * nn; ++ib ) h2.SetBinContent( ib / nn + 1, ib % nn + 1, flat[ib] );
        histo_opps::project_xj( &h2, &hx, nn, k_lead_lo * kk, k_lead_hi * kk, k_sub_lo * kk, nn - 2 * kk );
        std::vector< double > v( k_nx, 0.0 ); for ( int i = k_xj_first * kk; i < nn; ++i ) v[i / kk - k_xj_first] += hx.GetBinContent( i + 1 );
        return unit( v );
    };
    auto bayes = [&]( TH1D & meas, TH1D & truth, TH2D & resp, const TH1D * data )
    {
        RooUnfoldResponse rr( &meas, &truth, &resp ); RooUnfoldBayes unf( &rr, data, k_iter, false, true ); unf.SetVerbose( 0 );
        auto * h = (TH1D *) unf.Hunfold( RooUnfold::kNoError ); std::vector< double > v( h -> GetNbinsX() ); for ( int t = 0; t < h -> GetNbinsX(); ++t ) v[t] = h -> GetBinContent( t + 1 ); delete h; return v;
    };

    // ---- projection with the stored final response (weights fixed); rnd != nullptr fluctuates the response cells
    const auto * hn_resp = resp_n -> Hresponse(); const auto * hn_meas = resp_n -> Hmeasured(); const auto * hn_truth = resp_n -> Htruth(); const int ntc = hn_resp -> GetNbinsY();
    auto coarse_fixed = [&]( const TH1D * data, TRandom3 * rnd )
    {
        TH1D meas( "cm", "", nrc, 0, nrc ), truth( "ct", "", ntc, 0, ntc ); TH2D resp( "cr", "", nrc, 0, nrc, ntc, 0, ntc );
        for ( int r = 1; r <= nrc; ++r ) meas.SetBinContent( r, hn_meas -> GetBinContent( r ) );
        for ( int t = 1; t <= ntc; ++t ) { truth.SetBinContent( t, hn_truth -> GetBinContent( t ) ); for ( int r = 1; r <= nrc; ++r ) { double v = hn_resp -> GetBinContent( r, t ); if ( rnd ) v = std::max( 0.0, v + rnd -> Gaus() * hn_resp -> GetBinError( r, t ) ); if ( v != 0 ) resp.SetBinContent( r, t, v ); } }
        const auto u = bayes( meas, truth, resp, data ); std::vector< double > flat( nb2, 0.0 );
        for ( int ib = 0; ib < nb2; ++ib ) { const int tc = (int) map_tc -> GetBinContent( ib + 1 ); if ( tc > 0 ) flat[ib] = u[tc - 1]; }
        return flat;
    };

    // ---- prior chain from the stored PRIMER2 pieces (unfoldDataStatPrior_AA.C): response with a weight per flat truth bin
    TH2D * R = nullptr, * F = nullptr; TH1D * T = nullptr, * Ttest = nullptr; int ntp = 0;
    if ( rederive )
    {
        R = (TH2D *) f_p -> Get( "h_flat_response_pt1pt2" ); F = (TH2D *) f_p -> Get( "h_flat_fake_by_truth_pt1pt2" ); T = (TH1D *) f_p -> Get( "h_truth_flat_to_response_pt1pt2" ); Ttest = (TH1D *) f_p -> Get( "h_truth_flat_pt1pt2" );
        if ( !R || !F || !T || !Ttest ) { std::cerr << "ERROR: the PRIMER2 file lacks the pieces of the prior chain" << std::endl; return 1; }
        for ( int ib = 1; ib <= nb2; ++ib ) ntp = std::max( ntp, (int) map_tp -> GetBinContent( ib ) );
    }
    // returns the flat unfolded spectrum; fakes[r] = weighted fakes per nominal reco bin of this response
    auto pieces = [&]( const std::vector< double > * w, const TH1D * data, std::vector< double > & fakes )
    {
        auto wt = [&]( const int j ) { return w ? ( *w )[j] : 1.0; };
        TH1D meas( "pm", "", nrc, 0, nrc ), truth( "pt", "", ntp, 0, ntp ); TH2D resp( "pr", "", nrc, 0, nrc, ntp, 0, ntp ); fakes.assign( nrc + 1, 0.0 );
        for ( int j = 0; j < nb2; ++j ) { const int bt = (int) map_tp -> GetBinContent( j + 1 ); if ( bt > 0 ) truth.SetBinContent( bt, T -> GetBinContent( j + 1 ) * wt( j ) ); }
        for ( int r = 0; r < nb2; ++r )
        {
            const int br = (int) map_rp -> GetBinContent( r + 1 ); if ( br <= 0 ) continue;
            double reco = 0, matched = 0;
            for ( int j = 0; j < nb2; ++j ) { const double v = R -> GetBinContent( r + 1, j + 1 ); if ( v == 0 ) continue; const double vw = v * wt( j ); reco += vw; const int bt = (int) map_tp -> GetBinContent( j + 1 ); if ( bt > 0 ) { resp.SetBinContent( br, bt, vw ); matched += vw; } }
            for ( int k = 0; k < nb2; ++k ) reco += F -> GetBinContent( r + 1, k + 1 ) * wt( k );
            reco += F -> GetBinContent( r + 1, nb2 + 1 );
            meas.SetBinContent( br, reco ); fakes[br] = reco - matched;
        }
        const auto u = bayes( meas, truth, resp, data ); std::vector< double > flat( nb2, 0.0 );
        for ( int ib = 0; ib < nb2; ++ib ) { const int bt = (int) map_tp -> GetBinContent( ib + 1 ); if ( bt > 0 ) flat[ib] = u[bt - 1]; }
        return flat;
    };
    // weights = unfolded / truth, both normalized to unit sum (prior_qa::build with fraction 1)
    auto weights = [&]( const std::vector< double > & U )
    {
        double su = 0, st = 0; for ( int j = 0; j < nb2; ++j ) { su += U[j]; st += Ttest -> GetBinContent( j + 1 ); }
        std::vector< double > w( nb2, 1.0 ); for ( int j = 0; j < nb2; ++j ) { const double b = Ttest -> GetBinContent( j + 1 ) / st; if ( b > 0 ) w[j] = std::max( 0.0, ( U[j] / su ) / b ); }
        return w;
    };

    // ---- the three finer responses, on (nominal reco bin) x (own truth bin), unweighted, with cell errors
    struct Meth { int nt { 0 }; TH2D * A { nullptr }; std::vector< double > tr, fake0; std::vector< int > cflat, aux; };
    Meth M[k_nm]; std::vector< double > x_stored[k_nm], x_nom_stored;
    for ( int m = 0; m < k_nm; ++m )
    {
        const bool direct = ( m == 2 ); const int kk = mk[m], nf = n * kk;
        auto * f = open( base + "/" + mname[m] + "/" + runtag, "response_matrices/response_matrix", "PRIMER2_nominal" );
        if ( !f || f -> IsZombie() ) { std::cerr << "ERROR: missing response of " << mname[m] << std::endl; return 1; }
        Meth & me = M[m]; me.fake0.assign( nrc + 1, 0.0 );
        if ( !direct )
        {
            auto * rf = (RooUnfoldResponse *) f -> Get( "response_noempty" ); auto * mtf = (TH1D *) f -> Get( "h_flat_truth_mapping" ); auto * mrf = (TH1D *) f -> Get( "h_flat_reco_mapping" );
            if ( !rf || !mtf || !mrf || mtf -> GetNbinsX() != nf * nf ) { std::cerr << "ERROR: fine response of " << mname[m] << " not as expected" << std::endl; return 1; }
            const auto * h2f = rf -> Hresponse(); const auto * hmf = rf -> Hmeasured(); const auto * htf = rf -> Htruth(); const int nrf = h2f -> GetNbinsX(), ntf = h2f -> GetNbinsY();
            auto coarse_flat = [&]( const int flat ) { return ( flat % nf ) / kk + n * ( ( flat / nf ) / kk ); };
            std::vector< int > rc_of_rf( nrf + 1, 0 ); me.nt = ntf; me.cflat.assign( ntf, -1 ); me.aux.assign( ntf, -1 ); me.tr.assign( ntf, 0.0 );
            for ( int ib = 0; ib < nf * nf; ++ib )
            {
                const int sr = (int) mrf -> GetBinContent( ib + 1 ); if ( sr > 0 && sr <= nrf ) rc_of_rf[sr] = (int) map_rc -> GetBinContent( coarse_flat( ib ) + 1 );
                const int st = (int) mtf -> GetBinContent( ib + 1 ); if ( st > 0 && st <= ntf ) { me.cflat[st - 1] = coarse_flat( ib ); me.aux[st - 1] = ib; }
            }
            me.A = new TH2D( Form( "A_%s", mname[m] ), "", nrc, 0, nrc, ntf, 0, ntf ); std::vector< double > e2( ( nrc + 2 ) * ( ntf + 2 ), 0.0 );
            for ( int a = 1; a <= nrf; ++a )
            {
                const int rc = rc_of_rf[a]; if ( rc <= 0 ) continue; double matched = 0;
                for ( int t = 1; t <= ntf; ++t ) { const double v = h2f -> GetBinContent( a, t ); matched += v; if ( v == 0 ) continue; me.A -> SetBinContent( rc, t, me.A -> GetBinContent( rc, t ) + v ); const double e = h2f -> GetBinError( a, t ); e2[rc * ( ntf + 2 ) + t] += e * e; }
                me.fake0[rc] += hmf -> GetBinContent( a ) - matched;
            }
            for ( int rc = 1; rc <= nrc; ++rc ) for ( int t = 1; t <= ntf; ++t ) me.A -> SetBinError( rc, t, std::sqrt( e2[rc * ( ntf + 2 ) + t] ) );
            for ( int t = 1; t <= ntf; ++t ) me.tr[t - 1] = htf -> GetBinContent( t );
        }
        else
        {
            auto * h2d = (TH2D *) f -> Get( "h_direct_response" ); auto * htd = (TH1D *) f -> Get( "h_direct_truth" );
            if ( !h2d || !htd || htd -> GetNbinsX() != 2 * nb2 || h2d -> GetNbinsX() != nb2 ) { std::cerr << "ERROR: direct histograms not as expected" << std::endl; return 1; }
            for ( int ib = 0; ib < nb2; ++ib ) { if ( !tcpos[ib] ) continue; for ( int h = 0; h < 2; ++h ) if ( htd -> GetBinContent( 2 * ib + h + 1 ) > 0 ) { me.cflat.push_back( ib ); me.aux.push_back( 2 * ib + h ); me.tr.push_back( htd -> GetBinContent( 2 * ib + h + 1 ) ); } }
            me.nt = (int) me.tr.size(); me.A = new TH2D( "A_direct", "", nrc, 0, nrc, me.nt, 0, me.nt ); std::vector< double > e2( ( nrc + 2 ) * ( me.nt + 2 ), 0.0 );
            for ( int t = 0; t < me.nt; ++t ) for ( int ir = 0; ir < nb2; ++ir )
            {
                const int r = (int) map_rc -> GetBinContent( ir + 1 ); if ( r <= 0 || r > nrc ) continue; const double v = h2d -> GetBinContent( ir + 1, me.aux[t] + 1 ); if ( v == 0 ) continue;
                me.A -> SetBinContent( r, t + 1, me.A -> GetBinContent( r, t + 1 ) + v ); const double e = h2d -> GetBinError( ir + 1, me.aux[t] + 1 ); e2[r * ( me.nt + 2 ) + t + 1] += e * e;
            }
            for ( int rc = 1; rc <= nrc; ++rc ) for ( int t = 1; t <= me.nt; ++t ) me.A -> SetBinError( rc, t, std::sqrt( e2[rc * ( me.nt + 2 ) + t] ) );
        }
        double sa = 0, se = 0; for ( int rc = 1; rc <= nrc; ++rc ) for ( int t = 1; t <= me.nt; ++t ) { sa += me.A -> GetBinContent( rc, t ); se += me.A -> GetBinError( rc, t ); }
        std::cout << "method " << mname[m] << ": truth bins " << me.nt << ", sum of cells " << sa << ", sum of cell errors " << se << std::endl;
        if ( !( se > 0 ) ) { std::cerr << "ERROR: response of " << mname[m] << " has no cell errors" << std::endl; return 1; }
        f -> Close();
        auto * fv = TFile::Open( Form( "%s/%s/vars/%s_cent%d_nominal.root", base.c_str(), mname[m], direct ? "direct" : "finebin", cls ) );
        if ( !fv || fv -> IsZombie() ) { std::cerr << "ERROR: missing stored output of " << mname[m] << std::endl; return 1; }
        auto * hs = (TH1D *) fv -> Get( direct ? "h_xj_direct" : "h_xj_fine" ); auto * hn = (TH1D *) fv -> Get( "h_xj_nom" ); if ( !hs || !hn ) { std::cerr << "ERROR: stored histograms missing" << std::endl; return 1; }
        for ( int b = 0; b < k_nx; ++b ) { x_stored[m].push_back( hs -> GetBinContent( k_xj_first + 1 + b ) ); if ( m == 0 ) x_nom_stored.push_back( hn -> GetBinContent( k_xj_first + 1 + b ) ); }
        fv -> Close();
    }
    // one finer unfolding: weights w per nominal flat truth bin, fakes per nominal reco bin (finer grids: fake0 x fr, direct: fd), rnd fluctuates the cells
    auto fine = [&]( const int m, const std::vector< double > & w, const std::vector< double > & fr, const std::vector< double > & fd, const TH1D * data, TRandom3 * rnd )
    {
        const Meth & me = M[m]; const bool direct = ( m == 2 ); const int kk = mk[m], nf = n * kk;
        std::vector< int > sel; std::vector< double > ws;
        for ( int t = 0; t < me.nt; ++t )
        {
            const int c = me.cflat[t]; double wv = 1.0;
            if ( direct ) { wv = hasp[c] ? w[c] : 1.0; if ( wv <= 0 ) continue; }
            else if ( c >= 0 && tcpos[c] && hasp[c] ) wv = w[c];
            sel.push_back( t ); ws.push_back( wv );
        }
        const int nt = (int) sel.size();
        TH1D meas( "fm", "", nrc, 0, nrc ), truth( "ft", "", nt, 0, nt ); TH2D resp( "fr", "", nrc, 0, nrc, nt, 0, nt ); std::vector< double > msum( nrc + 1, 0.0 );
        for ( int i = 0; i < nt; ++i )
        {
            const int t = sel[i]; truth.SetBinContent( i + 1, ws[i] * me.tr[t] );
            for ( int r = 1; r <= nrc; ++r ) { double v = me.A -> GetBinContent( r, t + 1 ); if ( v == 0 ) continue; if ( rnd ) v = std::max( 0.0, v + rnd -> Gaus() * me.A -> GetBinError( r, t + 1 ) ); v *= ws[i]; resp.SetBinContent( r, i + 1, v ); msum[r] += me.A -> GetBinContent( r, t + 1 ) * ws[i]; }
        }
        for ( int r = 1; r <= nrc; ++r ) meas.SetBinContent( r, msum[r] + ( direct ? fd[r] : me.fake0[r] * fr[r] ) );   // measured kept unfluctuated in the response toys
        const auto u = bayes( meas, truth, resp, data );
        if ( !direct ) { std::vector< double > flat( nf * nf, 0.0 ); for ( int i = 0; i < nt; ++i ) if ( me.aux[sel[i]] >= 0 ) flat[me.aux[sel[i]]] = u[i]; return project( flat, kk ); }
        std::vector< double > v( k_nx, 0.0 );
        for ( int i = 0; i < nt; ++i )
        {
            const int flat = me.aux[sel[i]] / 2, half = me.aux[sel[i]] % 2, b1 = flat % n, b2 = flat / n, bl = std::max( b1, b2 ), bs = std::min( b1, b2 );
            if ( bl < k_lead_lo || bl >= k_lead_hi || bs < k_sub_lo || bs >= k_sub_hi ) continue;
            const int xb = n + bs - bl + half; if ( xb > k_xj_first && xb <= n ) v[xb - k_xj_first - 1] += u[i];
        }
        return unit( v );
    };
    auto ratio = [&]( const std::vector< double > & fn ) { std::vector< double > r( nrc + 1, 1.0 ); for ( int i = 1; i <= nrc; ++i ) r[i] = fp_nom[i] > 0 ? fn[i] / fp_nom[i] : 1.0; return r; };
    // all four unfoldings of one data set; returns x[0] = projection, x[1..3] = x2, x3, direct
    auto all4 = [&]( const TH1D * data, const bool toyprior, std::vector< std::vector< double > > & x, std::vector< double > * wout = nullptr )
    {
        x.assign( 4, {} );
        if ( toyprior )
        {
            std::vector< double > fk; const auto U = pieces( nullptr, data, fk ); const auto w = weights( U ); x[0] = project( pieces( &w, data, fk ), 1 );
            const auto fr = ratio( fk ); for ( int m = 0; m < k_nm; ++m ) x[m + 1] = fine( m, w, fr, fk, data, nullptr );
            if ( wout ) *wout = w;
        }
        else { x[0] = project( coarse_fixed( data, nullptr ), 1 ); const auto fr = ratio( fn_nom ); for ( int m = 0; m < k_nm; ++m ) x[m + 1] = fine( m, w_nom, fr, fn_nom, data, nullptr ); }
    };

    // ---- checks on the unfluctuated data
    std::vector< std::vector< double > > x0; all4( h_data, false, x0 );
    { std::vector< double > un( nb2 ); for ( int ib = 0; ib < nb2; ++ib ) un[ib] = h_unf_nom -> GetBinContent( ib + 1 ); const auto xs = project( un, 1 );
      double md[4] = { 0, 0, 0, 0 }; for ( int b = 0; b < k_nx; ++b ) { md[0] = std::max( md[0], std::fabs( x0[0][b] - xs[b] ) ); for ( int m = 0; m < k_nm; ++m ) md[m + 1] = std::max( md[m + 1], std::fabs( x0[m + 1][b] - x_stored[m][b] ) ); }
      std::cout << "CHECK fixed prior, max |rebuilt - stored| per x_J bin (unit sum): projection " << md[0] << ", x2 " << md[1] << ", x3 " << md[2] << ", direct " << md[3] << std::endl;
      if ( md[0] > 1e-5 || md[1] > 1e-5 || md[2] > 1e-5 || md[3] > 1e-5 ) { std::cerr << "ERROR: the stored results are not reproduced" << std::endl; return 1; } }
    if ( rederive )
    {
        std::vector< std::vector< double > > xr; std::vector< double > wr; all4( h_data, true, xr, &wr );
        double md[4] = { 0, 0, 0, 0 }, mw = 0; for ( int b = 0; b < k_nx; ++b ) for ( int m = 0; m < 4; ++m ) md[m] = std::max( md[m], std::fabs( xr[m][b] - x0[m][b] ) );
        for ( int ib = 0; ib < nb2; ++ib ) if ( tcpos[ib] && hasp[ib] && w_nom[ib] > 0 ) mw = std::max( mw, std::fabs( wr[ib] / w_nom[ib] - 1.0 ) );
        std::cout << "CHECK prior chain on the data, max |chain - fixed| per x_J bin: projection " << md[0] << ", x2 " << md[1] << ", x3 " << md[2] << ", direct " << md[3] << "; max relative difference of the weights " << mw << std::endl;
        if ( md[0] > 1e-3 || md[1] > 1e-3 || md[2] > 1e-3 || md[3] > 1e-3 ) { std::cerr << "ERROR: the prior chain does not reproduce the stored results" << std::endl; return 1; }
    }
    if ( f_up ) f_up -> Close();

    // ---- toys
    auto * f_out = TFile::Open( outfile.c_str(), "RECREATE" ); if ( !f_out || f_out -> IsZombie() ) { std::cerr << "ERROR: cannot write " << outfile << std::endl; return 1; }
    auto * tt = new TTree( "toys", "x_J (unit sum over 0.28-1) per toy: type 0 = data toy (common to the four unfoldings), 1 = response toy (independent per method)" ); tt -> SetDirectory( f_out );
    int type = 0, itoy = 0; double xv[4][7]; tt -> Branch( "type", &type, "type/I" ); tt -> Branch( "toy", &itoy, "toy/I" );
    tt -> Branch( "x_proj", xv[0], "x_proj[7]/D" ); tt -> Branch( "x_x2", xv[1], "x_x2[7]/D" ); tt -> Branch( "x_x3", xv[2], "x_x3[7]/D" ); tt -> Branch( "x_direct", xv[3], "x_direct[7]/D" );
    auto xmean = [&]( const std::vector< double > & v ) { double s = 0, sx = 0; for ( int b = 0; b < k_nx; ++b ) { s += v[b]; sx += v[b] * 0.5 * ( xe[b] + xe[b + 1] ); } return s > 0 ? sx / s : 0.0; };
    auto mean3 = [&]( const std::vector< std::vector< double > > & x ) { std::vector< double > v( k_nx ); for ( int b = 0; b < k_nx; ++b ) v[b] = ( x[1][b] + x[2][b] + x[3][b] ) / 3.0; return unit( v ); };
    struct Acc { int nn { 0 }; std::vector< double > s, s2; double m { 0 }, m2 { 0 }; void add( const std::vector< double > & v, const double mm ) { if ( s.empty() ) { s.assign( v.size(), 0 ); s2.assign( v.size(), 0 ); } for ( size_t i = 0; i < v.size(); ++i ) { s[i] += v[i]; s2[i] += v[i] * v[i]; } m += mm; m2 += mm * mm; ++nn; }
                 double rms( const int i ) const { const double a = s[i] / nn; return std::sqrt( std::max( 0.0, s2[i] / nn - a * a ) ); } double rmsm() const { const double a = m / nn; return std::sqrt( std::max( 0.0, m2 / nn - a * a ) ); } };
    Acc d_before, d_after, d_corr, r_m[4]; std::vector< std::vector< double > > d_all;
    TStopwatch sw; TRandom3 rnd( seed );
    for ( itoy = 0, type = 0; itoy < ntoys_data; ++itoy )
    {
        TH1D toy( *h_data ); for ( int r = 1; r <= nrc; ++r ) toy.SetBinContent( r, std::max( 0.0, h_data -> GetBinContent( r ) + rnd.Gaus() * h_data -> GetBinError( r ) ) );
        std::vector< std::vector< double > > x; all4( &toy, rederive, x );
        for ( int m = 0; m < 4; ++m ) for ( int b = 0; b < k_nx; ++b ) xv[m][b] = x[m][b];
        tt -> Fill(); const auto a = mean3( x ); std::vector< double > c( k_nx ); for ( int b = 0; b < k_nx; ++b ) c[b] = x[0][b] > 0 ? a[b] / x[0][b] : 0;
        d_before.add( x[0], xmean( x[0] ) ); d_after.add( a, xmean( a ) ); d_corr.add( c, 0 ); d_all.push_back( a );
        if ( itoy % 20 == 0 ) std::cout << "data toy " << itoy << ", " << sw.RealTime() << " s" << std::endl; sw.Continue();
    }
    TRandom3 rnd_r( seed + 1 ); const auto fr_nom = ratio( fn_nom );
    for ( itoy = 0, type = 1; itoy < ntoys_resp; ++itoy )
    {
        std::vector< std::vector< double > > x( 4 ); x[0] = project( coarse_fixed( h_data, &rnd_r ), 1 ); for ( int m = 0; m < k_nm; ++m ) x[m + 1] = fine( m, w_nom, fr_nom, fn_nom, h_data, &rnd_r );
        for ( int m = 0; m < 4; ++m ) { for ( int b = 0; b < k_nx; ++b ) xv[m][b] = x[m][b]; r_m[m].add( x[m], xmean( x[m] ) ); }
        tt -> Fill();
        if ( itoy % 20 == 0 ) std::cout << "response toy " << itoy << ", " << sw.RealTime() << " s" << std::endl; sw.Continue();
    }

    // ---- summary
    const auto after0 = mean3( x0 ); const double m_before = xmean( x0[0] ), m_after = xmean( after0 );
    auto * h_before = new TH1D( "h_xj_before", ";x_{J};(1/N) dN/dx_{J}", k_nx, xe.data() ); auto * h_after = new TH1D( "h_xj_after", ";x_{J};(1/N) dN/dx_{J}", k_nx, xe.data() );
    auto * h_corr = new TH1D( "h_corr_stat", ";x_{J};binning correction (error: spread over the data toys)", k_nx, xe.data() );
    const char * hn[6] = { "h_stat_data_before", "h_stat_resp_before", "h_stat_tot_before", "h_stat_data_after", "h_stat_resp_after", "h_stat_tot_after" }; TH1D * hs[6];
    for ( int i = 0; i < 6; ++i ) hs[i] = new TH1D( hn[i], ";x_{J};relative statistical uncertainty [%]", k_nx, xe.data() );
    auto * h_resp_unc = new TH1D( "h_stat_resp_after_uncorrelated", ";x_{J};relative statistical uncertainty [%]", k_nx, xe.data() );
    auto * h_cov = new TH2D( "h_cov_after", ";x_{J} bin;x_{J} bin", k_nx, 0, k_nx, k_nx, 0, k_nx );
    std::cout << "SUMMARY class " << cls << " (" << runtag << "), prior " << ( rederive ? "re-derived per toy" : "fixed" ) << ", " << d_after.nn << " data toys, " << r_m[0].nn << " response toys" << std::endl;
    std::cout << "SUMMARY   x_J bin        before   after    corr    +- (data toys) | relative stat [%]: before data resp total | after data resp total (resp uncorrelated)" << std::endl;
    for ( int b = 0; b < k_nx; ++b )
    {
        const double wd = xe[b + 1] - xe[b], y0 = x0[0][b], y1 = after0[b];
        const double db = 100 * d_before.rms( b ) / y0, rb = 100 * r_m[0].rms( b ) / y0, da = 100 * d_after.rms( b ) / y1;
        const double ra = 100 * ( r_m[1].rms( b ) + r_m[2].rms( b ) + r_m[3].rms( b ) ) / 3.0 / y1, ru = 100 * std::sqrt( r_m[1].rms( b ) * r_m[1].rms( b ) + r_m[2].rms( b ) * r_m[2].rms( b ) + r_m[3].rms( b ) * r_m[3].rms( b ) ) / 3.0 / y1;
        const double v[6] = { db, rb, std::hypot( db, rb ), da, ra, std::hypot( da, ra ) }; for ( int i = 0; i < 6; ++i ) hs[i] -> SetBinContent( b + 1, v[i] ); h_resp_unc -> SetBinContent( b + 1, ru );
        h_before -> SetBinContent( b + 1, y0 / wd ); h_before -> SetBinError( b + 1, y0 / wd * v[2] / 100 ); h_after -> SetBinContent( b + 1, y1 / wd ); h_after -> SetBinError( b + 1, y1 / wd * v[5] / 100 );
        h_corr -> SetBinContent( b + 1, y1 / y0 ); h_corr -> SetBinError( b + 1, d_corr.rms( b ) );
        std::cout << Form( "SUMMARY   %.3f-%.3f  %.4f  %.4f  %.4f  %.4f | %5.2f %5.2f %5.2f | %5.2f %5.2f %5.2f (%5.2f)", xe[b], xe[b + 1], y0 / wd, y1 / wd, y1 / y0, d_corr.rms( b ), v[0], v[1], v[2], v[3], v[4], v[5], ru ) << std::endl;
        for ( int c = 0; c < k_nx; ++c ) { double sxy = 0; for ( const auto & a : d_all ) sxy += ( a[b] - d_after.s[b] / d_after.nn ) * ( a[c] - d_after.s[c] / d_after.nn ); h_cov -> SetBinContent( b + 1, c + 1, d_all.empty() ? 0 : sxy / d_all.size() / ( wd * ( xe[c + 1] - xe[c] ) ) ); }
    }
    const double ms_db = d_before.rmsm(), ms_rb = r_m[0].rmsm(), ms_da = d_after.rmsm(), ms_ra = ( r_m[1].rmsm() + r_m[2].rmsm() + r_m[3].rmsm() ) / 3.0;
    std::cout << Form( "SUMMARY   <x_J> before %.4f, stat from the toys: data %.4f, response %.4f, total %.4f", m_before, ms_db, ms_rb, std::hypot( ms_db, ms_rb ) ) << std::endl;
    std::cout << Form( "SUMMARY   <x_J> after  %.4f, stat from the toys: data %.4f, response %.4f (x2 %.4f, x3 %.4f, direct %.4f), total %.4f", m_after, ms_da, ms_ra, r_m[1].rmsm(), r_m[2].rmsm(), r_m[3].rmsm(), std::hypot( ms_da, ms_ra ) ) << std::endl;
    f_out -> cd(); tt -> Write(); h_before -> Write(); h_after -> Write(); h_corr -> Write(); for ( int i = 0; i < 6; ++i ) hs[i] -> Write(); h_resp_unc -> Write(); h_cov -> Write();
    TParameter< double >( "mean_before", m_before ).Write(); TParameter< double >( "mean_after", m_after ).Write();
    TParameter< double >( "mean_stat_data_before", ms_db ).Write(); TParameter< double >( "mean_stat_resp_before", ms_rb ).Write(); TParameter< double >( "mean_stat_before", std::hypot( ms_db, ms_rb ) ).Write();
    TParameter< double >( "mean_stat_data_after", ms_da ).Write(); TParameter< double >( "mean_stat_resp_after", ms_ra ).Write(); TParameter< double >( "mean_stat_after", std::hypot( ms_da, ms_ra ) ).Write();
    f_out -> Close();
    std::cout << "Wrote " << outfile << std::endl;
    return 0;
}
#endif
