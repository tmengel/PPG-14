// feedup_mb_v1.C (2026-12-28)
//
// Purpose: compare data and minimum-bias HIJING on two ingredients of the "feed-up" of low-pT truth dijets into the reco
//   leading rows (UE fluctuations pushing a jet above threshold):
//   (1) upward tails of R = 0.3 rhonf random cones, per centrality class and in sum-E_T slices, for data, MB HIJING and MB
//       HIJING with the response's UE term g x ue_s(E'_T) added (g truncated Gaussian, |g| < 3), at the raw tower scale and at
//       the calibrated jet scale;
//   (2) inclusive accepted jets per MB event, data (h_jet_spectra_meas_<c> of the unfolding efficiency file) against MB HIJING
//       with the jet definition, calibration and smearing of the response (sim_match_calib_v2.C, unmatched-jet branch).
// Definitions (same as the nominal chain):
//   sim E'_T = 0.99 et_cemc + 1.29 et_ihcal + 1.34 et_ohcal; data E_T = et_cemc + et_ihcal + et_ohcal (ue_mb_terms.C).
//   Class weights of MB HIJING: w_c(E'_T) = n_data,c / n_sim of ue_mb_mb_unscaled_weight.txt (10 GeV bins); slices use w.
//   UE term ue_s(x): linear between the knots of UE_TABLE (sim_match_calib_v2.C ue_of_x).
//   Calibrated scale of a cone: X_cal = k(r) r for simulation and k(r) r / 0.9311 for data (in-situ divisor of data jets),
//   k(r) = mean of clamp( calib / raw, 0.8, 2.5 ) of accepted MB HIJING rhonf jets in bins of raw pT (1.3 below 1 GeV, as the
//   response's kcal). The residual Au+Au JES c is ~1 (0.97-1.06 at 25 GeV) and acts on data and simulation alike: not applied
//   to the cones.
//   Sim jets: pT = c(class, calib, f_EM) x calib, then pT (1 + d) + g ue_s(E'_T) kcal, d truncated Gaussian |d| < 0.5 of
//   width JER(pT) (h_jer_smear_r03_EMfracJES_nominal), kcal = clamp( calib / raw ); 20 smearing replicas per jet.
//   Jets: E >= 0, unsubtracted E >= 0, z-dependent acceptance (R = 0.3), finite calibrated pT > 0. Events: is_minbias, |z| <= 60 cm.
// Inputs: data cones, sim cones (rc_cones_v6.C trees E), MB HIJING tree list (mbtree_v1, tree T), weight table, UE table,
//   JER file, residual JES file, efficiency file (data spectra).
// Output (outdir): feedup_mb_v1.root, feedup_mb_v1.txt, PDFs cone_tail_cent<c>.pdf, cone_tail_ratio_vs_sumet.pdf,
//   cone_raw_cent<c>.pdf, mbjet_spectra_cent<c>.pdf, kcal_profile.pdf.
//   root -l -b -q 'feedup_mb_v1.C+("cevents_data.root","cevents_mb_unscaled.root","mb.list","w.txt","ue.txt","jer.root","aajes.root","eff.root","outdir")'

#ifndef _FEEDUP_MB_V1_C_
#define _FEEDUP_MB_V1_C_

#include <sPhenixStyle.C>

#include <TCanvas.h>
#include <TF1.h>
#include <TChain.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TH2.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TMath.h>
#include <TPad.h>
#include <TProfile.h>
#include <TRandom3.h>
#include <TSystem.h>
#include <TTree.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

int feedup_mb_v1( const std::string & data_cones, const std::string & sim_cones, const std::string & mb_list,
                  const std::string & weight_table, const std::string & ue_table, const std::string & jer_file,
                  const std::string & aajes_file, const std::string & eff_file, const std::string & outdir )
{
    SetsPhenixStyle();
    gSystem -> Exec( ( "mkdir -p " + outdir ).c_str() );
    const double k_insitu = 0.9311;
    const int k_nclass = 4;
    const int k_class_lo[4] = { 0, 10, 30, 50 };
    const int k_class_hi[4] = { 10, 30, 50, 90 };
    const char * k_class_name[4] = { "0-10%", "10-30%", "30-50%", "50-90%" };
    const double k_class_nevt[4] = { 70594500., 155562575., 153284487., 305671420. };   // MB class events of the efficiency file (notube)
    const std::vector< double > k_slice = { 0, 200, 400, 600, 800, 1000, 1200, 1400, 2100 };
    const int k_nslice = (int) k_slice.size() - 1;
    const int k_ngroup = k_nclass + k_nslice;   // group g < 4: class; g >= 4: sum-E_T slice

    // ---- tables
    std::map< int, std::vector< double > > wtab;   // x_lo -> { w, w_0_10, w_10_30, w_30_50, w_50_90 }
    {
        std::ifstream in( weight_table );
        if ( !in ) { std::cout << "ERROR: no " << weight_table << std::endl; return 1; }
        std::string l;
        while ( std::getline( in, l ) )
        {
            if ( l.empty() || l[0] == '#' ) continue;
            std::istringstream is( l );
            double xlo, xhi, nd, ns, w, e, w0, w1, w2, w3;
            if ( is >> xlo >> xhi >> nd >> ns >> w >> e >> w0 >> w1 >> w2 >> w3 ) wtab[ (int) std::lround( xlo ) ] = { w, w0, w1, w2, w3 };
        }
    }
    auto weight_of = [&]( double x, int g ) -> double
    {
        const int xlo = (int) std::floor( x / 10.0 ) * 10;
        auto it = wtab.find( xlo );
        if ( it == wtab.end() ) return 0.0;
        if ( g < k_nclass ) return it -> second[ 1 + g ];
        const double lo = k_slice[ g - k_nclass ], hi = k_slice[ g - k_nclass + 1 ];
        return ( x >= lo && x < hi ) ? it -> second[0] : 0.0;
    };
    std::vector< double > tab_x, tab_s;
    {
        std::ifstream in( ue_table );
        std::string l;
        while ( std::getline( in, l ) )
        {
            if ( l.empty() || l[0] == '#' ) continue;
            double x, s;
            if ( sscanf( l.c_str(), "%lf %lf", &x, &s ) == 2 ) { tab_x.push_back( x ); tab_s.push_back( s ); }
        }
        if ( tab_x.size() < 2 ) { std::cout << "ERROR: UE table " << ue_table << std::endl; return 1; }
    }
    auto ue_of_x = [&]( double x ) -> double
    {
        if ( x <= tab_x.front() ) return tab_s.front();
        if ( x >= tab_x.back() ) return tab_s.back();
        for ( size_t q = 1; q < tab_x.size(); ++q )
            if ( x < tab_x[q] ) return tab_s[q - 1] + ( x - tab_x[q - 1] ) / ( tab_x[q] - tab_x[q - 1] ) * ( tab_s[q] - tab_s[q - 1] );
        return tab_s.back();
    };
    TH1 * h_jer = nullptr;
    {
        auto * f = TFile::Open( jer_file.c_str() );
        if ( !f || f -> IsZombie() ) { std::cout << "ERROR: " << jer_file << std::endl; return 1; }
        h_jer = (TH1 *) f -> Get( "h_jer_smear_r03_EMfracJES_nominal" ) -> Clone( "h_jer_c" );
        h_jer -> SetDirectory( nullptr );
        f -> Close();
    }
    TH2 * h_aj[4] = { nullptr, nullptr, nullptr, nullptr };
    {
        auto * f = TFile::Open( aajes_file.c_str() );
        if ( !f || f -> IsZombie() ) { std::cout << "ERROR: " << aajes_file << std::endl; return 1; }
        for ( int c = 0; c < 4; ++c ) { h_aj[c] = (TH2 *) f -> Get( Form( "h_jes_corr_c%d", c ) ) -> Clone( Form( "h_aj_c%d", c ) ); h_aj[c] -> SetDirectory( nullptr ); }
        f -> Close();
    }
    auto aajes = [&]( int c, double pt, double emf ) -> double
    {
        TH2 * h = h_aj[c];
        const double x = std::min( std::max( pt, 25.0 ), h -> GetXaxis() -> GetBinCenter( h -> GetXaxis() -> GetNbins() ) - 1e-6 );
        const double y = std::min( std::max( emf, h -> GetYaxis() -> GetBinCenter( 1 ) + 1e-6 ), h -> GetYaxis() -> GetBinCenter( h -> GetYaxis() -> GetNbins() ) - 1e-6 );
        return h -> Interpolate( x, y );
    };
    auto jer_sigma = [&]( double pt ) { return h_jer -> GetBinContent( std::min( h_jer -> GetNbinsX(), std::max( 1, h_jer -> GetXaxis() -> FindFixBin( pt ) ) ) ); };
    auto accept_eta = []( float eta, float z, float R )
    {
        const float az[3] = { 130.23, 170.299, 301.683 }, rr[3] = { 93.5, 127.503, 225.87 };
        float lo = -999, hi = 999;
        for ( int i = 0; i < 3; ++i ) { lo = std::max( lo, (float) std::asinh( ( -az[i] - z ) / rr[i] ) ); hi = std::min( hi, (float) std::asinh( ( az[i] - z ) / rr[i] ) ); }
        return eta >= lo + R && eta <= hi - R;
    };

    // ---- MB HIJING jets: kcal profile and inclusive spectra
    auto * fout = new TFile( ( outdir + "/feedup_mb_v1.root" ).c_str(), "RECREATE" );
    auto * p_kcal = new TProfile( "p_kcal", ";raw jet p_{T} [GeV];#LT clamp(calib / raw) #GT", 40, 0, 20 );
    std::vector< TH1D * > h_sim_un( k_nclass ), h_sim_sm( k_nclass );
    std::vector< double > sim_wev( k_nclass, 0 );
    for ( int c = 0; c < k_nclass; ++c )
    {
        h_sim_un[c] = new TH1D( Form( "h_mbjet_sim_unsmeared_c%d", c ), ";p_{T}^{jet} [GeV];jets per event", 45, 5, 50 );
        h_sim_sm[c] = new TH1D( Form( "h_mbjet_sim_smeared_c%d", c ), ";p_{T}^{jet} [GeV];jets per event", 45, 5, 50 );
        h_sim_un[c] -> Sumw2();
        h_sim_sm[c] -> Sumw2();
    }
    {
        TChain t( "T" );
        std::ifstream li( mb_list );
        std::string l;
        while ( std::getline( li, l ) ) if ( !l.empty() ) t.Add( l.c_str() );
        int is_mb = 0;
        float z = 0, e3[3] = { 0, 0, 0 };
        std::vector< float > * jpt = nullptr, * jcal = nullptr, * jeta = nullptr, * jE = nullptr, * juE = nullptr, * jem = nullptr;
        t.SetBranchStatus( "*", 0 );
        for ( const char * b : { "is_minbias", "zvrtx", "sumeT_corr_cemc", "sumeT_corr_ihcal", "sumeT_corr_ohcal", "rhonf_jet_pT", "rhonf_jet_calib_emfrac_pT",
                                 "rhonf_jet_eta", "rhonf_jet_E", "rhonf_jet_unsub_E", "rhonf_jet_emfrac" } ) t.SetBranchStatus( b, 1 );
        t.SetBranchAddress( "is_minbias", &is_mb );
        t.SetBranchAddress( "zvrtx", &z );
        t.SetBranchAddress( "sumeT_corr_cemc", &e3[0] );
        t.SetBranchAddress( "sumeT_corr_ihcal", &e3[1] );
        t.SetBranchAddress( "sumeT_corr_ohcal", &e3[2] );
        t.SetBranchAddress( "rhonf_jet_pT", &jpt );
        t.SetBranchAddress( "rhonf_jet_calib_emfrac_pT", &jcal );
        t.SetBranchAddress( "rhonf_jet_eta", &jeta );
        t.SetBranchAddress( "rhonf_jet_E", &jE );
        t.SetBranchAddress( "rhonf_jet_unsub_E", &juE );
        t.SetBranchAddress( "rhonf_jet_emfrac", &jem );
        TRandom3 rng( 20261228 );
        const int k_nrep = 20;
        auto trunc_gaus = [&]( double s, double cut ) { double g; do { g = rng.Gaus( 0, 1 ); } while ( std::fabs( g ) * s > cut ); return g * s; };
        const long n = t.GetEntries();
        long nsel = 0;
        for ( long i = 0; i < n; ++i )
        {
            t.GetEntry( i );
            if ( !is_mb || std::fabs( z ) > 60.0 ) continue;
            ++nsel;
            const double x = 0.99 * e3[0] + 1.29 * e3[1] + 1.34 * e3[2];
            double w[4];
            for ( int c = 0; c < k_nclass; ++c ) { w[c] = weight_of( x, c ); sim_wev[c] += w[c]; }
            const double ues = ue_of_x( std::max( 0.0, x ) );
            for ( size_t j = 0; j < jpt -> size(); ++j )
            {
                const double raw = jpt -> at( j ), cal = jcal -> at( j );
                if ( jE -> at( j ) < 0 || juE -> at( j ) < 0 || !accept_eta( jeta -> at( j ), z, 0.3 ) ) continue;
                if ( !std::isfinite( cal ) || cal <= 0 ) continue;
                const double kcal = raw > 1.0 ? std::min( 2.5, std::max( 0.8, cal / raw ) ) : 1.3;
                p_kcal -> Fill( raw, kcal );
                for ( int c = 0; c < k_nclass; ++c )
                {
                    if ( w[c] <= 0 ) continue;
                    const double pt = cal * aajes( c, cal, jem -> at( j ) );
                    h_sim_un[c] -> Fill( pt, w[c] );
                    for ( int r = 0; r < k_nrep; ++r )
                    {
                        const double d = trunc_gaus( jer_sigma( pt ), 0.5 );
                        const double g = trunc_gaus( 1.0, 3.0 );
                        h_sim_sm[c] -> Fill( pt * ( 1.0 + d ) + g * ues * kcal, w[c] / k_nrep );
                    }
                }
            }
        }
        std::cout << "MB HIJING: " << n << " entries, " << nsel << " selected" << std::endl;
    }
    // k(r) for the cone conversion: fit k(r) = a + b / r + c / r^2 to the profile over 2.5-16 GeV raw (the MB trees hold rhonf
    // jets from about 2.5 GeV raw); below 2.5 GeV the fit value at 2.5 GeV is used (only the X_cal = 5 GeV threshold comes close)
    auto * f_kcal = new TF1( "f_kcal", "[0] + [1] / x + [2] / ( x * x )", 2.5, 16.0 );
    f_kcal -> SetParameters( 1.3, 1.0, 0.0 );
    p_kcal -> Fit( f_kcal, "QR0" );
    auto k_of_r = [&]( double r ) -> double { return f_kcal -> Eval( std::min( 16.0, std::max( 2.5, r ) ) ); };
    auto raw_threshold = [&]( double xcal ) -> double   // smallest r with k(r) r >= xcal
    {
        for ( double r = 0.0; r < 40.0; r += 0.005 ) if ( k_of_r( r ) * r >= xcal ) return r;
        return 40.0;
    };

    // ---- cones
    const int k_ngrid = 81;
    std::vector< double > xgrid( k_ngrid ), rdat( k_ngrid ), rsim( k_ngrid );
    for ( int k = 0; k < k_ngrid; ++k ) { xgrid[k] = 0.25 * k; rsim[k] = raw_threshold( xgrid[k] ); rdat[k] = raw_threshold( xgrid[k] * k_insitu ); }
    const std::vector< double > k_xcal = { 5, 8, 10, 15 };
    const std::vector< double > k_xraw = { 2, 3, 4, 5, 6, 8 };
    // threshold list: 4 calibrated, then 6 raw; data and sim raw cuts
    std::vector< double > thr_dat, thr_sim;
    for ( double X : k_xcal ) { thr_dat.push_back( raw_threshold( X * k_insitu ) ); thr_sim.push_back( raw_threshold( X ) ); }
    for ( double r : k_xraw ) { thr_dat.push_back( r ); thr_sim.push_back( r ); }
    const int k_nthr = (int) thr_dat.size();

    // data: counts per group
    std::vector< double > dat_n( k_ngroup, 0 );
    std::vector< std::vector< double > > dat_grid( k_ngroup, std::vector< double >( k_ngrid, 0 ) ), dat_thr( k_ngroup, std::vector< double >( k_nthr, 0 ) );
    std::vector< TH1D * > h_raw_dat( k_nclass ), h_raw_sim( k_nclass ), h_raw_sm( k_nclass );
    for ( int c = 0; c < k_nclass; ++c )
    {
        h_raw_dat[c] = new TH1D( Form( "h_cone_raw_data_c%d", c ), ";cone p_{T} (raw) [GeV];probability / 0.25 GeV", 200, -25, 25 );
        h_raw_sim[c] = new TH1D( Form( "h_cone_raw_sim_c%d", c ), ";cone p_{T} (raw) [GeV];probability / 0.25 GeV", 200, -25, 25 );
        h_raw_sm[c] = new TH1D( Form( "h_cone_raw_simsm_c%d", c ), ";cone p_{T} (raw) [GeV];probability / 0.25 GeV", 200, -25, 25 );
        for ( auto * h : { h_raw_dat[c], h_raw_sim[c], h_raw_sm[c] } ) h -> Sumw2();
    }
    double dat_mom[4][3] = {};   // per class: n, sum, sum2
    {
        auto * f = TFile::Open( data_cones.c_str() );
        if ( !f || f -> IsZombie() ) { std::cout << "ERROR: " << data_cones << std::endl; return 1; }
        auto * t = (TTree *) f -> Get( "E" );
        int cent = -1;
        float et[3];
        std::vector< float > * res = nullptr;
        t -> SetBranchStatus( "*", 0 );
        for ( const char * b : { "cent", "et_cemc", "et_ihcal", "et_ohcal", "res" } ) t -> SetBranchStatus( b, 1 );
        t -> SetBranchAddress( "cent", &cent );
        t -> SetBranchAddress( "et_cemc", &et[0] );
        t -> SetBranchAddress( "et_ihcal", &et[1] );
        t -> SetBranchAddress( "et_ohcal", &et[2] );
        t -> SetBranchAddress( "res", &res );
        const long n = t -> GetEntries();
        for ( long i = 0; i < n; ++i )
        {
            t -> GetEntry( i );
            if ( cent < 0 || cent >= 90 ) continue;
            const double x = et[0] + et[1] + et[2];
            int gc = -1;
            for ( int c = 0; c < k_nclass; ++c ) if ( cent >= k_class_lo[c] && cent < k_class_hi[c] ) gc = c;
            int gs = -1;
            for ( int s = 0; s < k_nslice; ++s ) if ( x >= k_slice[s] && x < k_slice[s + 1] ) gs = k_nclass + s;
            for ( const float r : *res )
            {
                for ( const int g : { gc, gs } )
                {
                    if ( g < 0 ) continue;
                    dat_n[g] += 1;
                    for ( int k = 0; k < k_ngrid; ++k ) { if ( r > rdat[k] ) dat_grid[g][k] += 1; else break; }
                    for ( int q = 0; q < k_nthr; ++q ) if ( r > thr_dat[q] ) dat_thr[g][q] += 1;
                }
                if ( gc >= 0 ) { h_raw_dat[gc] -> Fill( r ); dat_mom[gc][0] += 1; dat_mom[gc][1] += r; dat_mom[gc][2] += r * r; }
            }
        }
        f -> Close();
        std::cout << "data cones: " << n << " events" << std::endl;
    }
    // simulation: weighted sums for the ratio estimator, unsmeared (u) and smeared (s, analytic truncated-Gaussian tail)
    struct Acc { double sw = 0, sw2 = 0; std::vector< double > swq, sw2q, sw2q2; };
    auto make_acc = [&]( int nk ) { Acc a; a.swq.assign( nk, 0 ); a.sw2q.assign( nk, 0 ); a.sw2q2.assign( nk, 0 ); return a; };
    std::vector< Acc > su_grid( k_ngroup, make_acc( k_ngrid ) ), ss_grid( k_ngroup, make_acc( k_ngrid ) ), su_thr( k_ngroup, make_acc( k_nthr ) ), ss_thr( k_ngroup, make_acc( k_nthr ) );
    const double k_norm3 = TMath::Freq( 3.0 ) - TMath::Freq( -3.0 );
    auto qtail = [&]( double r, double cut, double s ) -> double   // P( r + g s > cut ), g truncated |g| < 3
    {
        if ( s <= 0 ) return r > cut ? 1.0 : 0.0;
        const double tq = ( cut - r ) / s;
        if ( tq >= 3.0 ) return 0.0;
        if ( tq <= -3.0 ) return 1.0;
        return ( TMath::Freq( 3.0 ) - TMath::Freq( tq ) ) / k_norm3;
    };
    double sim_mom[4][3] = {}, simsm_mom[4][3] = {};
    {
        auto * f = TFile::Open( sim_cones.c_str() );
        if ( !f || f -> IsZombie() ) { std::cout << "ERROR: " << sim_cones << std::endl; return 1; }
        auto * t = (TTree *) f -> Get( "E" );
        float et[3];
        std::vector< float > * res = nullptr;
        t -> SetBranchStatus( "*", 0 );
        for ( const char * b : { "et_cemc", "et_ihcal", "et_ohcal", "res" } ) t -> SetBranchStatus( b, 1 );
        t -> SetBranchAddress( "et_cemc", &et[0] );
        t -> SetBranchAddress( "et_ihcal", &et[1] );
        t -> SetBranchAddress( "et_ohcal", &et[2] );
        t -> SetBranchAddress( "res", &res );
        TRandom3 rng( 1228 );
        const long n = t -> GetEntries();
        std::vector< double > qu_g( k_ngrid ), qs_g( k_ngrid ), qu_t( k_nthr ), qs_t( k_nthr );
        for ( long i = 0; i < n; ++i )
        {
            t -> GetEntry( i );
            const double x = 0.99 * et[0] + 1.29 * et[1] + 1.34 * et[2];
            const double s = ue_of_x( std::max( 0.0, x ) );
            for ( const float r : *res )
            {
                for ( int k = 0; k < k_ngrid; ++k ) { qu_g[k] = r > rsim[k] ? 1.0 : 0.0; qs_g[k] = qtail( r, rsim[k], s ); }
                for ( int q = 0; q < k_nthr; ++q ) { qu_t[q] = r > thr_sim[q] ? 1.0 : 0.0; qs_t[q] = qtail( r, thr_sim[q], s ); }
                double g3;
                do { g3 = rng.Gaus( 0, 1 ); } while ( std::fabs( g3 ) > 3.0 );
                const double rsm = r + g3 * s;
                for ( int g = 0; g < k_ngroup; ++g )
                {
                    const double w = weight_of( x, g );
                    if ( w <= 0 ) continue;
                    for ( auto * a : { &su_grid[g], &ss_grid[g], &su_thr[g], &ss_thr[g] } ) { a -> sw += w; a -> sw2 += w * w; }
                    for ( int k = 0; k < k_ngrid; ++k )
                    {
                        su_grid[g].swq[k] += w * qu_g[k]; su_grid[g].sw2q[k] += w * w * qu_g[k]; su_grid[g].sw2q2[k] += w * w * qu_g[k] * qu_g[k];
                        ss_grid[g].swq[k] += w * qs_g[k]; ss_grid[g].sw2q[k] += w * w * qs_g[k]; ss_grid[g].sw2q2[k] += w * w * qs_g[k] * qs_g[k];
                    }
                    for ( int q = 0; q < k_nthr; ++q )
                    {
                        su_thr[g].swq[q] += w * qu_t[q]; su_thr[g].sw2q[q] += w * w * qu_t[q]; su_thr[g].sw2q2[q] += w * w * qu_t[q] * qu_t[q];
                        ss_thr[g].swq[q] += w * qs_t[q]; ss_thr[g].sw2q[q] += w * w * qs_t[q]; ss_thr[g].sw2q2[q] += w * w * qs_t[q] * qs_t[q];
                    }
                    if ( g < k_nclass )
                    {
                        h_raw_sim[g] -> Fill( r, w );
                        h_raw_sm[g] -> Fill( rsm, w );
                        sim_mom[g][0] += w; sim_mom[g][1] += w * r; sim_mom[g][2] += w * r * r;
                        simsm_mom[g][0] += w; simsm_mom[g][1] += w * rsm; simsm_mom[g][2] += w * rsm * rsm;
                    }
                }
            }
        }
        f -> Close();
        std::cout << "sim cones: " << n << " events" << std::endl;
    }
    auto sim_p = [&]( const Acc & a, int k, double & err ) -> double
    {
        if ( a.sw <= 0 ) { err = 0; return 0; }
        const double p = a.swq[k] / a.sw;
        const double v = ( a.sw2q2[k] - 2 * p * a.sw2q[k] + p * p * a.sw2 ) / ( a.sw * a.sw );
        err = std::sqrt( std::max( 0.0, v ) );
        return p;
    };
    auto dat_p = [&]( double nx, double n, double & err ) -> double
    {
        if ( n <= 0 ) { err = 0; return 0; }
        const double p = nx / n;
        err = std::sqrt( std::max( p * ( 1 - p ), 1.0 / n ) / n );
        return p;
    };
    auto group_name = [&]( int g ) -> std::string
    {
        if ( g < k_nclass ) return k_class_name[g];
        return Form( "E_T %.0f-%.0f", k_slice[g - k_nclass], k_slice[g - k_nclass + 1] );
    };

    // ---- table
    std::ofstream txt( outdir + "/feedup_mb_v1.txt" );
    txt << "# feedup_mb_v1.C: random-cone tails P(cone > threshold), data vs MB HIJING (class weights w_c of the weight table) vs MB HIJING + response UE term\n";
    txt << "# calibrated thresholds X_cal: data raw cut r with k(r) r = 0.9311 X_cal, sim raw cut with k(r) r = X_cal; raw thresholds: same raw cut\n";
    txt << "# raw cuts used (data / sim):";
    for ( int q = 0; q < k_nthr; ++q ) txt << Form( " %.3f/%.3f", thr_dat[q], thr_sim[q] );
    txt << "\n# k(r) at r = 2, 3, 4, 5, 6, 8, 10 GeV: ";
    for ( double r : { 2., 3., 4., 5., 6., 8., 10. } ) txt << Form( " %.3f", k_of_r( r ) );
    txt << "\n# group | N_data | sim sum w | per threshold: P_data(err) P_sim(err) P_simUE(err) data/simUE\n";
    for ( int g = 0; g < k_ngroup; ++g )
    {
        txt << group_name( g ) << Form( " | %.0f | %.1f", dat_n[g], su_thr[g].sw );
        for ( int q = 0; q < k_nthr; ++q )
        {
            double ed, eu, es;
            const double pd = dat_p( dat_thr[g][q], dat_n[g], ed );
            const double pu = sim_p( su_thr[g], q, eu );
            const double ps = sim_p( ss_thr[g], q, es );
            const char * lab = q < (int) k_xcal.size() ? Form( "Xcal>%.0f", k_xcal[q] ) : Form( "raw>%.0f", k_xraw[q - k_xcal.size()] );
            txt << Form( " | %s: %.3e(%.1e) %.3e(%.1e) %.3e(%.1e) %.2f", lab, pd, ed, pu, eu, ps, es, ps > 0 ? pd / ps : 0.0 );
        }
        txt << "\n";
    }
    txt << "# cone moments per class (raw): mean, rms for data / sim / sim+UE\n";
    for ( int c = 0; c < k_nclass; ++c )
    {
        auto mr = [&]( double m[3], double & rms ) { const double mu = m[1] / m[0]; rms = std::sqrt( m[2] / m[0] - mu * mu ); return mu; };
        double r1, r2, r3;
        const double m1 = mr( dat_mom[c], r1 ), m2 = mr( sim_mom[c], r2 ), m3 = mr( simsm_mom[c], r3 );
        txt << Form( "%s mean %.3f / %.3f / %.3f rms %.3f / %.3f / %.3f\n", k_class_name[c], m1, m2, m3, r1, r2, r3 );
    }

    // ---- inclusive jets per event: data vs sim
    std::vector< TH1D * > h_dat_jet( k_nclass, nullptr );
    {
        auto * f = TFile::Open( eff_file.c_str() );
        if ( !f || f -> IsZombie() ) { std::cout << "ERROR: " << eff_file << std::endl; return 1; }
        for ( int c = 0; c < k_nclass; ++c )
        {
            auto * h = (TH1D *) f -> Get( Form( "h_jet_spectra_meas_%d", c ) );
            if ( !h ) { std::cout << "ERROR: no h_jet_spectra_meas_" << c << std::endl; return 1; }
            fout -> cd();
            h_dat_jet[c] = (TH1D *) h -> Clone( Form( "h_mbjet_data_c%d", c ) );
            h_dat_jet[c] -> SetDirectory( fout );
            // the stored spectra carry no errors: Poisson from the jet count, N_jet = y x N_evt x width
            for ( int b = 1; b <= h_dat_jet[c] -> GetNbinsX(); ++b )
            {
                const double y = h_dat_jet[c] -> GetBinContent( b ), wd = h_dat_jet[c] -> GetBinWidth( b );
                h_dat_jet[c] -> SetBinError( b, y > 0 ? std::sqrt( y / ( k_class_nevt[c] * wd ) ) : 0.0 );
            }
        }
        f -> Close();
    }
    fout -> cd();
    txt << "# inclusive accepted jets per MB event (pT in [lo, hi) GeV): data (h_jet_spectra_meas, per event per GeV x width) | sim unsmeared | sim smeared | data/sim smeared\n";
    for ( int c = 0; c < k_nclass; ++c )
    {
        h_sim_un[c] -> Scale( 1.0 / sim_wev[c], "width" );
        h_sim_sm[c] -> Scale( 1.0 / sim_wev[c], "width" );
        for ( auto rg : std::vector< std::pair< double, double > >{ { 10, 15 }, { 15, 20 }, { 20, 25 }, { 25, 30 }, { 10, 30 }, { 30, 43 } } )
        {
            auto integ = [&]( TH1D * h, double & e ) { const int b1 = h -> FindFixBin( rg.first + 1e-3 ), b2 = h -> FindFixBin( rg.second - 1e-3 ); return h -> IntegralAndError( b1, b2, e, "width" ); };
            double ed, eu, es;
            const double vd = integ( h_dat_jet[c], ed ), vu = integ( h_sim_un[c], eu ), vs = integ( h_sim_sm[c], es );
            txt << Form( "%s %.0f-%.0f GeV | %.4e(%.1e) | %.4e(%.1e) | %.4e(%.1e) | %.3f(%.3f)\n", k_class_name[c], rg.first, rg.second, vd, ed, vu, eu, vs, es,
                         vs > 0 ? vd / vs : 0.0, vs > 0 ? vd / vs * std::hypot( ed / std::max( vd, 1e-30 ), es / vs ) : 0.0 );
        }
    }
    txt.close();

    // ---- figures
    const int col[3] = { kBlack, kAzure + 2, kRed + 1 };
    auto label = [&]( double x, double y, const std::vector< std::string > & lines, bool sim_only )
    {
        TLatex lt;
        lt.SetNDC();
        lt.SetTextSize( 0.045 );
        lt.DrawLatex( x, y, sim_only ? "#it{#bf{sPHENIX}} Simulation" : "#it{#bf{sPHENIX}} Internal" );
        lt.SetTextSize( 0.038 );
        for ( size_t i = 0; i < lines.size(); ++i ) lt.DrawLatex( x, y - 0.05 * ( i + 1 ), lines[i].c_str() );
    };
    for ( int c = 0; c < k_nclass; ++c )
    {
        // tail vs calibrated threshold
        TCanvas cv( Form( "c_cone_tail_%d", c ), "", 500, 700 );
        auto * p1 = new TPad( "p1", "", 0, 0.30, 1, 1 );
        auto * p2 = new TPad( "p2", "", 0, 0, 1, 0.30 );
        p1 -> SetBottomMargin( 0.02 );
        p2 -> SetTopMargin( 0.02 );
        p2 -> SetBottomMargin( 0.35 );
        p1 -> Draw();
        p2 -> Draw();
        p1 -> cd();
        p1 -> SetLogy();
        auto * fr = p1 -> DrawFrame( 4, 1e-6, 20, 30, ";;P(cone p_{T}^{cal} > X)" );
        fr -> GetXaxis() -> SetLabelSize( 0 );
        std::vector< TGraphErrors * > gr( 3 );
        for ( int m = 0; m < 3; ++m )
        {
            gr[m] = new TGraphErrors();
            for ( int k = 20; k < k_ngrid; ++k )
            {
                double e, p;
                if ( m == 0 ) p = dat_p( dat_grid[c][k], dat_n[c], e );
                else p = sim_p( m == 1 ? su_grid[c] : ss_grid[c], k, e );
                if ( p <= 0 ) continue;
                const int n = gr[m] -> GetN();
                gr[m] -> SetPoint( n, xgrid[k], p );
                gr[m] -> SetPointError( n, 0, e );
            }
            gr[m] -> SetLineColor( col[m] );
            gr[m] -> SetMarkerColor( col[m] );
            gr[m] -> SetFillColorAlpha( col[m], 0.35 );
            gr[m] -> SetMarkerStyle( m == 0 ? 20 : 24 );
            gr[m] -> SetMarkerSize( 0.6 );
        }
        gr[1] -> Draw( "3 same" );
        gr[2] -> Draw( "3 same" );
        gr[0] -> Draw( "P same" );
        label( 0.20, 0.88, { "Au+Au #sqrt{s_{NN}} = 200 GeV", Form( "R = 0.3 random cones, %s", k_class_name[c] ), "X: data k r / 0.9311, sim k r" }, false );
        TLegend lg( 0.20, 0.06, 0.60, 0.24 );
        lg.SetBorderSize( 0 );
        lg.SetFillStyle( 0 );
        lg.SetTextSize( 0.035 );
        lg.AddEntry( gr[0], "data", "P" );
        lg.AddEntry( gr[1], "MB HIJING", "F" );
        lg.AddEntry( gr[2], "MB HIJING + UE term", "F" );
        lg.Draw();
        p2 -> cd();
        auto * fr2 = p2 -> DrawFrame( 4, 0, 20, 3.5, ";X [GeV];data / (HIJING + UE)" );
        fr2 -> GetXaxis() -> SetLabelSize( 0.09 );
        fr2 -> GetXaxis() -> SetTitleSize( 0.11 );
        fr2 -> GetYaxis() -> SetLabelSize( 0.09 );
        fr2 -> GetYaxis() -> SetTitleSize( 0.09 );
        fr2 -> GetYaxis() -> SetTitleOffset( 0.7 );
        fr2 -> GetYaxis() -> SetNdivisions( 505 );
        auto * grr = new TGraphErrors();
        for ( int k = 20; k < k_ngrid; ++k )
        {
            double ed, es;
            const double pd = dat_p( dat_grid[c][k], dat_n[c], ed ), ps = sim_p( ss_grid[c], k, es );
            if ( pd <= 0 || ps <= 0 || es / ps > 0.5 ) continue;
            const int n = grr -> GetN();
            grr -> SetPoint( n, xgrid[k], pd / ps );
            grr -> SetPointError( n, 0, pd / ps * std::hypot( ed / pd, es / ps ) );
        }
        grr -> SetMarkerStyle( 20 );
        grr -> SetMarkerSize( 0.6 );
        grr -> Draw( "P same" );
        TLine one( 4, 1, 20, 1 );
        one.SetLineStyle( 2 );
        one.SetLineColor( kGray + 2 );
        one.Draw();
        p2 -> RedrawAxis();
        cv.SaveAs( ( outdir + Form( "/cone_tail_cent%d-%d.pdf", k_class_lo[c], k_class_hi[c] ) ).c_str() );

        // raw cone distributions
        TCanvas cr( Form( "c_cone_raw_%d", c ), "", 500, 500 );
        cr.SetLogy();
        for ( auto * h : { h_raw_dat[c], h_raw_sim[c], h_raw_sm[c] } ) h -> Scale( 1.0 / h -> Integral() );
        auto * frr = cr.DrawFrame( -25, 1e-8, 25, 5, ";cone p_{T} (raw, subtracted) [GeV];probability / 0.25 GeV" );
        (void) frr;
        h_raw_sim[c] -> SetLineColor( col[1] );
        h_raw_sm[c] -> SetLineColor( col[2] );
        h_raw_dat[c] -> SetMarkerStyle( 20 );
        h_raw_dat[c] -> SetMarkerSize( 0.5 );
        h_raw_sim[c] -> Draw( "hist same" );
        h_raw_sm[c] -> Draw( "hist same" );
        h_raw_dat[c] -> Draw( "P same" );
        label( 0.20, 0.88, { "Au+Au #sqrt{s_{NN}} = 200 GeV", Form( "R = 0.3 random cones, %s", k_class_name[c] ) }, false );
        TLegend lr( 0.60, 0.70, 0.93, 0.85 );
        lr.SetBorderSize( 0 );
        lr.SetFillStyle( 0 );
        lr.SetTextSize( 0.035 );
        lr.AddEntry( h_raw_dat[c], "data", "P" );
        lr.AddEntry( h_raw_sim[c], "MB HIJING", "L" );
        lr.AddEntry( h_raw_sm[c], "+ UE term", "L" );
        lr.Draw();
        cr.SaveAs( ( outdir + Form( "/cone_raw_cent%d-%d.pdf", k_class_lo[c], k_class_hi[c] ) ).c_str() );

        // inclusive jets
        TCanvas cj( Form( "c_mbjet_%d", c ), "", 500, 700 );
        auto * q1 = new TPad( "q1", "", 0, 0.30, 1, 1 );
        auto * q2 = new TPad( "q2", "", 0, 0, 1, 0.30 );
        q1 -> SetBottomMargin( 0.02 );
        q2 -> SetTopMargin( 0.02 );
        q2 -> SetBottomMargin( 0.35 );
        q1 -> Draw();
        q2 -> Draw();
        q1 -> cd();
        q1 -> SetLogy();
        auto * fj = q1 -> DrawFrame( 8, 1e-8, 45, 300, ";;(1/N_{evt}) dN_{jet}/dp_{T} [GeV^{-1}]" );
        fj -> GetXaxis() -> SetLabelSize( 0 );
        h_sim_un[c] -> SetLineColor( col[1] );
        h_sim_sm[c] -> SetLineColor( col[2] );
        h_dat_jet[c] -> SetMarkerStyle( 20 );
        h_dat_jet[c] -> SetMarkerSize( 0.7 );
        h_dat_jet[c] -> SetLineColor( kBlack );
        h_sim_un[c] -> Draw( "hist same" );
        h_sim_sm[c] -> Draw( "hist same" );
        h_dat_jet[c] -> Draw( "P same" );
        label( 0.20, 0.88, { "Au+Au #sqrt{s_{NN}} = 200 GeV, MB events", Form( "anti-k_{t} R = 0.3 inclusive jets, %s", k_class_name[c] ) }, false );
        TLegend lj( 0.20, 0.06, 0.60, 0.24 );
        lj.SetBorderSize( 0 );
        lj.SetFillStyle( 0 );
        lj.SetTextSize( 0.035 );
        lj.AddEntry( h_dat_jet[c], "data", "P" );
        lj.AddEntry( h_sim_un[c], "MB HIJING", "L" );
        lj.AddEntry( h_sim_sm[c], "+ JER + UE term", "L" );
        lj.Draw();
        q2 -> cd();
        auto * fj2 = q2 -> DrawFrame( 8, 0, 45, 3, ";p_{T}^{jet} [GeV];data / sim (smeared)" );
        fj2 -> GetXaxis() -> SetLabelSize( 0.09 );
        fj2 -> GetXaxis() -> SetTitleSize( 0.11 );
        fj2 -> GetYaxis() -> SetLabelSize( 0.09 );
        fj2 -> GetYaxis() -> SetTitleSize( 0.09 );
        fj2 -> GetYaxis() -> SetTitleOffset( 0.7 );
        fj2 -> GetYaxis() -> SetNdivisions( 505 );
        auto * hr = (TH1D *) h_dat_jet[c] -> Clone( Form( "h_mbjet_ratio_c%d", c ) );
        hr -> Divide( h_sim_sm[c] );
        hr -> Draw( "P same" );
        TLine one2( 8, 1, 45, 1 );
        one2.SetLineStyle( 2 );
        one2.SetLineColor( kGray + 2 );
        one2.Draw();
        q2 -> RedrawAxis();
        cj.SaveAs( ( outdir + Form( "/mbjet_spectra_cent%d-%d.pdf", k_class_lo[c], k_class_hi[c] ) ).c_str() );
    }
    // tail ratio vs sum E_T slice
    {
        TCanvas cs( "c_tail_vs_sumet", "", 500, 500 );
        cs.SetLogy();
        auto * fs = cs.DrawFrame( 0, 0.5, 2100, 10, ";sum E_{T} (data) / E'_{T} (sim) [GeV];P_{data} / P_{HIJING+UE}" );
        fs -> GetXaxis() -> SetNdivisions( 505 );
        TLegend ls( 0.55, 0.62, 0.93, 0.80 );
        ls.SetBorderSize( 0 );
        ls.SetFillStyle( 0 );
        ls.SetTextSize( 0.035 );
        const int cc[4] = { kBlack, kAzure + 2, kRed + 1, kGreen + 3 };
        for ( int q = 0; q < (int) k_xcal.size(); ++q )
        {
            auto * g = new TGraphErrors();
            for ( int s = 0; s < k_nslice; ++s )
            {
                const int gi = k_nclass + s;
                double ed, es;
                const double pd = dat_p( dat_thr[gi][q], dat_n[gi], ed ), ps = sim_p( ss_thr[gi], q, es );
                if ( pd <= 0 || ps <= 0 || es / ps > 0.5 ) continue;
                const int n = g -> GetN();
                g -> SetPoint( n, 0.5 * ( k_slice[s] + k_slice[s + 1] ) + 15 * q, pd / ps );
                g -> SetPointError( n, 0, pd / ps * std::hypot( ed / pd, es / ps ) );
            }
            g -> SetMarkerStyle( 20 + q );
            g -> SetMarkerColor( cc[q] );
            g -> SetLineColor( cc[q] );
            g -> Draw( "P same" );
            ls.AddEntry( g, Form( "X^{cal} > %.0f GeV", k_xcal[q] ), "P" );
        }
        ls.Draw();
        TLine one( 0, 1, 2100, 1 );
        one.SetLineStyle( 2 );
        one.SetLineColor( kGray + 2 );
        one.Draw();
        label( 0.20, 0.88, { "Au+Au #sqrt{s_{NN}} = 200 GeV", "R = 0.3 random cones, tail ratio" }, false );
        cs.SaveAs( ( outdir + "/cone_tail_ratio_vs_sumet.pdf" ).c_str() );
        TCanvas ck( "c_kcal", "", 500, 500 );
        ck.DrawFrame( 0, 0.5, 20, 3, ";raw jet p_{T} [GeV];#LT clamp(p_{T}^{calib} / p_{T}^{raw}) #GT" );
        p_kcal -> SetMarkerStyle( 20 );
        p_kcal -> Draw( "P same" );
        f_kcal -> SetLineColor( kRed + 1 );
        f_kcal -> Draw( "same" );
        label( 0.20, 0.88, { "MB HIJING Au+Au #sqrt{s_{NN}} = 200 GeV", "rhonf R = 0.3 jets, EM-fraction JES" }, true );
        ck.SaveAs( ( outdir + "/kcal_profile.pdf" ).c_str() );
    }
    fout -> Write();
    fout -> Close();
    std::cout << "Wrote " << outdir << "/feedup_mb_v1.{root,txt} and PDFs" << std::endl;
    return 0;
}

#endif
