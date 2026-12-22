// var_shift_stat_v1.C (2026-12-22): toys of the projection x_J result of one run directory (nominal or a systematic variation),
// so that the statistical uncertainty of the SHIFT variation - nominal can be evaluated toy by toy and the noise of a variation is
// not counted as systematic. Projection only: the toys of proj_correction_stat_v1.C without the three finer unfoldings.
//   data toys      every toy fluctuates the measured (pT1, pT2) spectrum once (Gaus x bin error, as unfoldDataStatPrior_AA.C);
//                  rederive = true (Au+Au): the per-bin prior weights are derived again for every toy (primer pass with the
//                  PRIMER2 response, weights = unfolded / truth per (pT1, pT2) bin), then the final unfolding; false: weights fixed.
//   response toys  every cell of the stored (weighted) final response fluctuated by Gaus x its error, measured and truth kept.
// Random numbers: the same seeds and the same sequence as proj_correction_stat_v1.C. The data toys consume nrc numbers per toy in
// both macros, so data toy t is identical to toy t of proj_correction_stat_v1.C and, for the same data binning, to toy t of every
// variation (a variation that changes the data changes the toy by its own bin errors only). The response toys consume one number
// per cell of the final response (nrc x ntc, zero cells included); proj_correction_stat_v1.C also consumes numbers for the finer
// responses in between, so only response toy 0 is identical to it; between runs with the same response dimensions the sequences
// are the same.
// Checks printed before the toys (as proj_correction_stat_v1.C): data skim against the stored skim, the projection rebuilt with the
// fixed weights against the stored h_flat_unfold_pt1pt2, the prior chain on the data against the fixed weights.
//   inputs   <run>/{response_matrices,unfolding_hists}/..._AA_cent_<c>_r03_{nominal,PRIMER2_nominal}.root (any run directory or
//            link view in which the files of the run carry the tag "nominal")
//   output   <outfile>: TTree toys (type 0 data / 1 response, toy, x_proj[7] unit sum over x_J 0.28-1, mean = <x_J> with bin
//            centers), h_xj_proj_nominal (untoyed, unit sum per bin, not divided by the width), h_stat_{data,resp,tot} (relative, %),
//            TParameters mean_nominal, mean_stat_{data,resp,tot}.
//   root -l -b -q 'var_shift_stat_v1.C("<run>",2,true,200,100,4357,"<out.root>")'
#ifndef _VAR_SHIFT_STAT_V1_C_
#define _VAR_SHIFT_STAT_V1_C_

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

int var_shift_stat_v1( const std::string & run = "", const int cls = 0, const bool rederive = true,
                       const int ntoys_data = 200, const int ntoys_resp = 100, const unsigned seed = 4357, const std::string & outfile = "var_shift_stat.root" )
{
    TH1::AddDirectory( false );
    const int n = 15, nb2 = n * n, k_bb = 8, k_lead_lo = 8, k_lead_hi = 10, k_sub_lo = 2, k_xj_first = 8, k_nx = 7, k_iter = 2;   // nominal grid, window 30-43.2 GeV, x_J >= 0.28
    const double alpha = std::pow( 30.0 / 7.0, 1.0 / k_bb );
    std::vector< double > xe( k_nx + 1 ); for ( int i = 0; i <= k_nx; ++i ) xe[i] = std::pow( alpha, i - k_nx );
    auto open = [&]( const char * dir, const char * tag ) { return TFile::Open( Form( "%s/%s_AA_cent_%d_r03_%s.root", run.c_str(), dir, cls, tag ) ); };

    // ---- run: final and PRIMER2 responses, data
    auto * f_n = open( "response_matrices/response_matrix", "nominal" ); auto * f_p = open( "response_matrices/response_matrix", "PRIMER2_nominal" );
    auto * f_u = open( "unfolding_hists/unfolding_hists", "nominal" );
    if ( !f_n || f_n -> IsZombie() || !f_p || f_p -> IsZombie() || !f_u || f_u -> IsZombie() ) { std::cerr << "ERROR: missing file of the run " << run << std::endl; return 1; }
    auto * resp_n = (RooUnfoldResponse *) f_n -> Get( "response_noempty" ); auto * resp_p = (RooUnfoldResponse *) f_p -> Get( "response_noempty" );
    auto * map_rc = (TH1D *) f_n -> Get( "h_flat_reco_mapping" ); auto * map_tc = (TH1D *) f_n -> Get( "h_flat_truth_mapping" );
    auto * map_rp = (TH1D *) f_p -> Get( "h_flat_reco_mapping" ); auto * map_tp = (TH1D *) f_p -> Get( "h_flat_truth_mapping" );
    auto * h_dfull = (TH1D *) f_u -> Get( "h_data_flat_pt1pt2" ); auto * h_dskim = (TH1D *) f_u -> Get( "h_flat_data_skim" ); auto * h_unf_nom = (TH1D *) f_u -> Get( Form( "h_flat_unfold_pt1pt2_%d", k_iter - 1 ) );
    if ( !resp_n || !resp_p || !map_rc || !map_tc || !map_rp || !map_tp || !h_dfull || !h_dskim || !h_unf_nom ) { std::cerr << "ERROR: missing object in the run" << std::endl; return 1; }
    const int nrc = h_dskim -> GetNbinsX();
    for ( int ib = 1; ib <= nb2; ++ib ) if ( map_rc -> GetBinContent( ib ) != map_rp -> GetBinContent( ib ) ) { std::cerr << "ERROR: reco mappings of the final and PRIMER2 responses differ" << std::endl; return 1; }
    // data on the nominal reco bins with its errors (the toys need them)
    auto * h_data = new TH1D( "h_data_toybase", "", nrc, 0, nrc );
    for ( int ib = 0; ib < nb2; ++ib ) { const int r = (int) map_rc -> GetBinContent( ib + 1 ); if ( r > 0 && r <= nrc ) { h_data -> SetBinContent( r, h_dfull -> GetBinContent( ib + 1 ) ); h_data -> SetBinError( r, h_dfull -> GetBinError( ib + 1 ) ); } }
    { double md = 0, se = 0; for ( int r = 1; r <= nrc; ++r ) { md = std::max( md, std::fabs( h_data -> GetBinContent( r ) - h_dskim -> GetBinContent( r ) ) ); se += h_data -> GetBinError( r ); }
      std::cout << "CHECK data: max |skim - stored skim| " << md << ", sum of errors " << se << ", reco bins " << nrc << std::endl; if ( md > 1e-6 || !( se > 0 ) ) { std::cerr << "ERROR: data skim differs or has no errors" << std::endl; return 1; } }

    // ---- x_J (unit sum over the 7 bins) from a flat (pT1, pT2) vector on the nominal grid
    auto unit = [&]( std::vector< double > v ) { double s = 0; for ( const auto x : v ) s += x; if ( s > 0 ) for ( auto & x : v ) x /= s; return v; };
    auto project = [&]( const std::vector< double > & flat )
    {
        std::vector< double > pe( n + 1 ), xx( n + 1 ); for ( int i = 0; i <= n; ++i ) { pe[i] = 7.0 * std::pow( alpha, i ); xx[i] = std::pow( alpha, i - n ); }
        TH2D h2( "h2_proj", "", n, pe.data(), n, pe.data() ); TH1D hx( "hx_proj", "", n, xx.data() );
        for ( int ib = 0; ib < nb2; ++ib ) h2.SetBinContent( ib / n + 1, ib % n + 1, flat[ib] );
        histo_opps::project_xj( &h2, &hx, n, k_lead_lo, k_lead_hi, k_sub_lo, n - 2 );
        std::vector< double > v( k_nx, 0.0 ); for ( int i = k_xj_first; i < n; ++i ) v[i - k_xj_first] += hx.GetBinContent( i + 1 );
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
    // returns the flat unfolded spectrum of the PRIMER2 pieces with the weights w (nullptr = unweighted)
    auto pieces = [&]( const std::vector< double > * w, const TH1D * data )
    {
        auto wt = [&]( const int j ) { return w ? ( *w )[j] : 1.0; };
        TH1D meas( "pm", "", nrc, 0, nrc ), truth( "pt", "", ntp, 0, ntp ); TH2D resp( "pr", "", nrc, 0, nrc, ntp, 0, ntp );
        for ( int j = 0; j < nb2; ++j ) { const int bt = (int) map_tp -> GetBinContent( j + 1 ); if ( bt > 0 ) truth.SetBinContent( bt, T -> GetBinContent( j + 1 ) * wt( j ) ); }
        for ( int r = 0; r < nb2; ++r )
        {
            const int br = (int) map_rp -> GetBinContent( r + 1 ); if ( br <= 0 ) continue;
            double reco = 0;
            for ( int j = 0; j < nb2; ++j ) { const double v = R -> GetBinContent( r + 1, j + 1 ); if ( v == 0 ) continue; const double vw = v * wt( j ); reco += vw; const int bt = (int) map_tp -> GetBinContent( j + 1 ); if ( bt > 0 ) resp.SetBinContent( br, bt, vw ); }
            for ( int k = 0; k < nb2; ++k ) reco += F -> GetBinContent( r + 1, k + 1 ) * wt( k );
            reco += F -> GetBinContent( r + 1, nb2 + 1 );
            meas.SetBinContent( br, reco );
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
    // projection of one data set; toyprior = prior weights re-derived from this data set
    auto proj = [&]( const TH1D * data, const bool toyprior, std::vector< double > * wout = nullptr )
    {
        if ( !toyprior ) return project( coarse_fixed( data, nullptr ) );
        const auto w = weights( pieces( nullptr, data ) ); if ( wout ) *wout = w;
        return project( pieces( &w, data ) );
    };

    // ---- checks on the unfluctuated data
    const auto x0 = proj( h_data, false );
    { std::vector< double > un( nb2 ); for ( int ib = 0; ib < nb2; ++ib ) un[ib] = h_unf_nom -> GetBinContent( ib + 1 ); const auto xs = project( un );
      double md = 0; for ( int b = 0; b < k_nx; ++b ) md = std::max( md, std::fabs( x0[b] - xs[b] ) );
      std::cout << "CHECK fixed prior, max |rebuilt - stored| per x_J bin (unit sum): projection " << md << std::endl;
      if ( md > 1e-5 ) { std::cerr << "ERROR: the stored result is not reproduced" << std::endl; return 1; } }
    if ( rederive )
    {
        // nominal weights per flat truth bin (final truth / PRIMER2 truth), for the comparison with the chain
        std::vector< double > wr; const auto xr = proj( h_data, true, &wr ); double md = 0, mw = 0;
        for ( int b = 0; b < k_nx; ++b ) md = std::max( md, std::fabs( xr[b] - x0[b] ) );
        for ( int ib = 0; ib < nb2; ++ib )
        {
            const int tc = (int) map_tc -> GetBinContent( ib + 1 ), tp = (int) map_tp -> GetBinContent( ib + 1 ); if ( tc <= 0 || tp <= 0 ) continue;
            const double den = resp_p -> Htruth() -> GetBinContent( tp ); if ( !( den > 0 ) ) continue; const double wn = resp_n -> Htruth() -> GetBinContent( tc ) / den;
            if ( wn > 0 ) mw = std::max( mw, std::fabs( wr[ib] / wn - 1.0 ) );
        }
        std::cout << "CHECK prior chain on the data, max |chain - fixed| per x_J bin: projection " << md << "; max relative difference of the weights " << mw << std::endl;
        if ( md > 1e-3 ) { std::cerr << "ERROR: the prior chain does not reproduce the stored result" << std::endl; return 1; }
    }

    // ---- toys
    auto * f_out = TFile::Open( outfile.c_str(), "RECREATE" ); if ( !f_out || f_out -> IsZombie() ) { std::cerr << "ERROR: cannot write " << outfile << std::endl; return 1; }
    auto * tt = new TTree( "toys", "projection x_J (unit sum over 0.28-1) per toy: type 0 = data toy, 1 = response toy" ); tt -> SetDirectory( f_out );
    int type = 0, itoy = 0; double xv[7], mv = 0;
    tt -> Branch( "type", &type, "type/I" ); tt -> Branch( "toy", &itoy, "toy/I" ); tt -> Branch( "x_proj", xv, "x_proj[7]/D" ); tt -> Branch( "mean", &mv, "mean/D" );
    auto xmean = [&]( const std::vector< double > & v ) { double s = 0, sx = 0; for ( int b = 0; b < k_nx; ++b ) { s += v[b]; sx += v[b] * 0.5 * ( xe[b] + xe[b + 1] ); } return s > 0 ? sx / s : 0.0; };
    struct Acc { int nn { 0 }; std::vector< double > s, s2; double m { 0 }, m2 { 0 }; void add( const std::vector< double > & v, const double mm ) { if ( s.empty() ) { s.assign( v.size(), 0 ); s2.assign( v.size(), 0 ); } for ( size_t i = 0; i < v.size(); ++i ) { s[i] += v[i]; s2[i] += v[i] * v[i]; } m += mm; m2 += mm * mm; ++nn; }
                 double rms( const int i ) const { if ( nn == 0 ) return 0.0; const double a = s[i] / nn; return std::sqrt( std::max( 0.0, s2[i] / nn - a * a ) ); } double rmsm() const { if ( nn == 0 ) return 0.0; const double a = m / nn; return std::sqrt( std::max( 0.0, m2 / nn - a * a ) ); } };
    Acc a_d, a_r;
    auto fill = [&]( const std::vector< double > & x, Acc & a ) { for ( int b = 0; b < k_nx; ++b ) xv[b] = x[b]; mv = xmean( x ); tt -> Fill(); a.add( x, mv ); };
    TStopwatch sw; TRandom3 rnd( seed );
    for ( itoy = 0, type = 0; itoy < ntoys_data; ++itoy )
    {
        TH1D toy( *h_data ); for ( int r = 1; r <= nrc; ++r ) toy.SetBinContent( r, std::max( 0.0, h_data -> GetBinContent( r ) + rnd.Gaus() * h_data -> GetBinError( r ) ) );
        fill( proj( &toy, rederive ), a_d );
        if ( itoy % 20 == 0 ) std::cout << "data toy " << itoy << ", " << sw.RealTime() << " s" << std::endl; sw.Continue();
    }
    const double t_data = sw.RealTime(); sw.Start( true );
    TRandom3 rnd_r( seed + 1 );
    for ( itoy = 0, type = 1; itoy < ntoys_resp; ++itoy )
    {
        fill( project( coarse_fixed( h_data, &rnd_r ) ), a_r );
        if ( itoy % 20 == 0 ) std::cout << "response toy " << itoy << ", " << sw.RealTime() << " s" << std::endl; sw.Continue();
    }
    const double t_resp = sw.RealTime();

    // ---- summary
    const double m0 = xmean( x0 );
    auto * h_nom = new TH1D( "h_xj_proj_nominal", ";x_{J};fraction per x_{J} bin (unit sum over 0.28-1, untoyed)", k_nx, xe.data() );
    const char * hn[3] = { "h_stat_data", "h_stat_resp", "h_stat_tot" }; TH1D * hs[3];
    for ( int i = 0; i < 3; ++i ) hs[i] = new TH1D( hn[i], ";x_{J};relative statistical uncertainty [%]", k_nx, xe.data() );
    std::cout << "SUMMARY class " << cls << " (" << run << "), prior " << ( rederive ? "re-derived per toy" : "fixed" ) << ", " << a_d.nn << " data toys (" << t_data << " s), " << a_r.nn << " response toys (" << t_resp << " s)" << std::endl;
    std::cout << "SUMMARY   x_J bin        fraction | relative stat [%]: data resp total" << std::endl;
    for ( int b = 0; b < k_nx; ++b )
    {
        h_nom -> SetBinContent( b + 1, x0[b] );
        const double d = x0[b] > 0 ? 100 * a_d.rms( b ) / x0[b] : 0, r = x0[b] > 0 ? 100 * a_r.rms( b ) / x0[b] : 0;
        hs[0] -> SetBinContent( b + 1, d ); hs[1] -> SetBinContent( b + 1, r ); hs[2] -> SetBinContent( b + 1, std::hypot( d, r ) );
        std::cout << Form( "SUMMARY   %.3f-%.3f  %.5f | %5.2f %5.2f %5.2f", xe[b], xe[b + 1], x0[b], d, r, std::hypot( d, r ) ) << std::endl;
    }
    std::cout << Form( "SUMMARY   <x_J> %.4f, stat from the toys: data %.4f, response %.4f, total %.4f", m0, a_d.rmsm(), a_r.rmsm(), std::hypot( a_d.rmsm(), a_r.rmsm() ) ) << std::endl;
    f_out -> cd(); tt -> Write(); h_nom -> Write(); for ( int i = 0; i < 3; ++i ) hs[i] -> Write();
    TParameter< double >( "mean_nominal", m0 ).Write(); TParameter< double >( "mean_stat_data", a_d.rmsm() ).Write();
    TParameter< double >( "mean_stat_resp", a_r.rmsm() ).Write(); TParameter< double >( "mean_stat_tot", std::hypot( a_d.rmsm(), a_r.rmsm() ) ).Write();
    f_out -> Close();
    std::cout << "Wrote " << outfile << std::endl;
    return 0;
}
#endif
