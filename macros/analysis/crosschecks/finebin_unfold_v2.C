// finebin_unfold_v2.C (2026-12-18): finebin_unfold_v1.C for any result of the nominal run directory, for the projection correction
// per systematic variation (PPG-08 form: every variation is corrected with its own correction). Two more arguments:
//   ftag   tag of the fine response in the fine run directory (response_matrix_AA_cent_<c>_r03_<ftag>.root): PRIMER2_nominal, or
//          PRIMER2_posJES / negJES / posJER / negJER for the variations that change the response
//   var    the result of the nominal run directory that is unfolded again: its data stage (h_flat_data_skim of
//          unfolding_hists_..._<var>.root), its bin mappings and its prior (truth of response_matrix_..._<var>.root over the truth of
//          ..._PRIMER2_<var>.root, per nominal truth bin). var = PRIMER2_nominal is the result without the prior update: weight 1.
// The fakes of the fine response are scaled per nominal reco bin by (fakes of the final pass) / (fakes of the PRIMER2 pass) of the
// NOMINAL result for every var (1 for PRIMER2_nominal): in the nominal run directory the PRIMER2 response of a variation is a link
// to the nominal one (all variations share the prior target), so the ratio of the variation's own files would count the response
// change of a JES / JER variation twice. With ftag = PRIMER2_nominal and var = nominal this is v1 exactly.
// For the p+p reference: nomrun = the run directory of the p+p variant, var = nominal, class 0.
// Everything else as v1 (rectangular response, RooUnfoldBayes( response, data, iter, false, true ), projection on the fine grid).
//   root -l -b -q 'finebin_unfold_v2.C("<fine run dir>","<ftag>","<nominal run dir>","<var>",<class>,<k>,<iterations>,"<out.root>")'
#ifndef _FINEBIN_UNFOLD_V2_C_
#define _FINEBIN_UNFOLD_V2_C_

#include "histo_opps.h"

#include "RooUnfoldBayes.h"
#include "RooUnfoldResponse.h"

#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TSystem.h>

#include <cmath>
#include <iostream>
#include <vector>

R__LOAD_LIBRARY( libRooUnfold.so )

int finebin_unfold_v2( const std::string & finerun = "", const std::string & ftag = "PRIMER2_nominal", const std::string & nomrun = "", const std::string & var = "nominal", const int cls = 0, const int k = 2, const int iter = 2, const std::string & outfile = "finebin.root" )
{
    const int k_ncoarse = 15, k_bcoarse = 8, k_lead_lo = 8, k_lead_hi = 10, k_sub_lo = 2, k_xj_first = 8;   // nominal grid, window 30-43.2 GeV, x_J >= 0.28
    const int nf = k_ncoarse * k;
    const double alpha_f = std::pow( 30.0 / 7.0, 1.0 / ( k_bcoarse * k ) );
    auto open = [&]( const std::string & run, const char * dir, const char * tag ) { return TFile::Open( Form( "%s/%s_AA_cent_%d_r03_%s.root", run.c_str(), dir, cls, tag ) ); };
    const bool is_primer = ( var.rfind( "PRIMER2_", 0 ) == 0 );
    const std::string ptag = is_primer ? var : "PRIMER2_" + var;
    auto * f_fine = open( finerun, "response_matrices/response_matrix", ftag.c_str() );
    auto * f_nomr = open( nomrun, "response_matrices/response_matrix", var.c_str() );
    auto * f_nomp = open( nomrun, "response_matrices/response_matrix", ptag.c_str() );
    auto * f_nomu = open( nomrun, "unfolding_hists/unfolding_hists", var.c_str() );
    auto * f_fn = open( nomrun, "response_matrices/response_matrix", "nominal" );
    auto * f_fp = open( nomrun, "response_matrices/response_matrix", "PRIMER2_nominal" );
    if ( !f_fine || f_fine -> IsZombie() || !f_nomr || f_nomr -> IsZombie() || !f_nomp || f_nomp -> IsZombie() || !f_nomu || f_nomu -> IsZombie() || !f_fn || f_fn -> IsZombie() || !f_fp || f_fp -> IsZombie() ) { std::cerr << "ERROR: missing input file" << std::endl; return 1; }
    auto * resp_fn = (RooUnfoldResponse *) f_fn -> Get( "response_noempty" ); auto * resp_fp = (RooUnfoldResponse *) f_fp -> Get( "response_noempty" );
    if ( !resp_fn || !resp_fp ) { std::cerr << "ERROR: missing nominal responses" << std::endl; return 1; }
    auto * resp_f = (RooUnfoldResponse *) f_fine -> Get( "response_noempty" );
    auto * map_tf = (TH1D *) f_fine -> Get( "h_flat_truth_mapping" ); auto * map_rf = (TH1D *) f_fine -> Get( "h_flat_reco_mapping" );
    auto * map_rc = (TH1D *) f_nomr -> Get( "h_flat_reco_mapping" ); auto * map_tc = (TH1D *) f_nomr -> Get( "h_flat_truth_mapping" ); auto * map_tp = (TH1D *) f_nomp -> Get( "h_flat_truth_mapping" );   // the PRIMER2 file keeps its own truth bins (a variation prunes differently)
    auto * resp_n = (RooUnfoldResponse *) f_nomr -> Get( "response_noempty" ); auto * resp_p = (RooUnfoldResponse *) f_nomp -> Get( "response_noempty" );
    auto * h_tflat = (TH1D *) f_nomr -> Get( "h_truth_flat_pt1pt2" );
    auto * h_data = (TH1D *) f_nomu -> Get( "h_flat_data_skim" ); auto * h_unf_nom = (TH1D *) f_nomu -> Get( Form( "h_flat_unfold_pt1pt2_%d", iter - 1 ) );
    if ( !resp_f || !map_tf || !map_rf || !map_rc || !map_tc || !map_tp || !resp_n || !resp_p || !h_tflat || !h_data || !h_unf_nom ) { std::cerr << "ERROR: missing object" << std::endl; return 1; }
    if ( map_tf -> GetNbinsX() != nf * nf ) { std::cerr << "ERROR: fine mapping has " << map_tf -> GetNbinsX() << " bins, expected " << nf * nf << std::endl; return 1; }
    const auto * h2f = resp_f -> Hresponse(); const auto * hmf = resp_f -> Hmeasured(); const auto * htf = resp_f -> Htruth();
    const int nrf = h2f -> GetNbinsX(), ntf = h2f -> GetNbinsY(), nrc = h_data -> GetNbinsX();

    // fine skim bin -> nominal bin
    auto coarse_flat = [&]( const int flat ) { return ( flat % nf ) / k + k_ncoarse * ( ( flat / nf ) / k ); };
    std::vector< int > rc_of_rf( nrf + 1, 0 ), cflat_of_tf( ntf + 1, -1 ), flat_of_tf( ntf + 1, -1 );
    for ( int ib = 0; ib < nf * nf; ++ib )
    {
        const int sr = (int) map_rf -> GetBinContent( ib + 1 ); if ( sr > 0 && sr <= nrf ) rc_of_rf[sr] = (int) map_rc -> GetBinContent( coarse_flat( ib ) + 1 );
        const int st = (int) map_tf -> GetBinContent( ib + 1 ); if ( st > 0 && st <= ntf ) { cflat_of_tf[st] = coarse_flat( ib ); flat_of_tf[st] = ib; }
    }
    // rectangular response: nominal reco skim bins x fine truth skim bins, prior weight per nominal truth bin
    auto * h_meas = new TH1D( "h_meas_rect", "", nrc, 0, nrc ); auto * h_truth = new TH1D( "h_truth_rect", "", ntf, 0, ntf ); auto * h_resp = new TH2D( "h_resp_rect", "", nrc, 0, nrc, ntf, 0, ntf );
    std::vector< double > fake( nrc + 1, 0.0 );
    for ( int a = 1; a <= nrf; ++a ) { if ( rc_of_rf[a] <= 0 ) continue; double matched = 0; for ( int t = 1; t <= ntf; ++t ) matched += h2f -> GetBinContent( a, t ); fake[rc_of_rf[a]] += hmf -> GetBinContent( a ) - matched; }
    for ( int t = 1; t <= ntf; ++t )
    {
        double w = 1.0;
        const int tc = cflat_of_tf[t] >= 0 ? (int) map_tc -> GetBinContent( cflat_of_tf[t] + 1 ) : 0;
        const int tp = cflat_of_tf[t] >= 0 ? (int) map_tp -> GetBinContent( cflat_of_tf[t] + 1 ) : 0;
        if ( tc > 0 && tp > 0 ) { const double num = resp_n -> Htruth() -> GetBinContent( tc ), den = resp_p -> Htruth() -> GetBinContent( tp ); if ( !is_primer && den > 0 ) w = num / den; }   // num = 0: a truth bin the prior removes (zero target)
        h_truth -> SetBinContent( t, w * htf -> GetBinContent( t ) );
        for ( int a = 1; a <= nrf; ++a ) { if ( rc_of_rf[a] <= 0 ) continue; h_resp -> SetBinContent( rc_of_rf[a], t, h_resp -> GetBinContent( rc_of_rf[a], t ) + w * h2f -> GetBinContent( a, t ) ); }
    }
    for ( int r = 1; r <= nrc; ++r ) { const double fn = resp_fn -> Hfakes() -> GetBinContent( r ), fp = resp_fp -> Hfakes() -> GetBinContent( r ); double m = fake[r] * ( ( !is_primer && fp > 0 ) ? fn / fp : 1.0 ); for ( int t = 1; t <= ntf; ++t ) m += h_resp -> GetBinContent( r, t ); h_meas -> SetBinContent( r, m ); }
    RooUnfoldResponse resp( h_meas, h_truth, h_resp );
    RooUnfoldBayes unfold( &resp, h_data, iter, false, true );
    auto * h_unf = (TH1D *) unfold.Hunfold( RooUnfold::kNoError );

    // projection on the fine grid, merged to the nominal x_J bins
    auto project = [&]( const std::vector< double > & flat, const int n, const int kk, const char * name )
    {
        const double al = std::pow( 30.0 / 7.0, 1.0 / ( k_bcoarse * kk ) );
        std::vector< double > pe( n + 1 ), xe( n + 1 ); for ( int i = 0; i <= n; ++i ) { pe[i] = 7.0 * std::pow( al, i ); xe[i] = std::pow( al, i - n ); }
        TH2D h2( Form( "%s_2d", name ), "", n, pe.data(), n, pe.data() ); TH1D hx( Form( "%s_x", name ), "", n, xe.data() );
        for ( int ib = 0; ib < n * n; ++ib ) h2.SetBinContent( ib / n + 1, ib % n + 1, flat[ib] );
        histo_opps::project_xj( &h2, &hx, n, k_lead_lo * kk, k_lead_hi * kk, k_sub_lo * kk, n - 2 * kk );
        std::vector< double > ce( k_ncoarse + 1 ); for ( int i = 0; i <= k_ncoarse; ++i ) ce[i] = xe[i * kk];
        auto * hc = new TH1D( name, ";x_{J};1/N dN/dx_{J} (unit sum)", k_ncoarse, ce.data() ); hc -> SetDirectory( nullptr );
        for ( int i = 0; i < n; ++i ) hc -> AddBinContent( i / kk + 1, hx.GetBinContent( i + 1 ) );
        double s = 0; for ( int b = k_xj_first + 1; b <= k_ncoarse; ++b ) s += hc -> GetBinContent( b );
        if ( s > 0 ) hc -> Scale( 1.0 / s );
        return hc;
    };
    auto mean = [&]( const TH1D * h ) { double s = 0, sx = 0; for ( int b = k_xj_first + 1; b <= k_ncoarse; ++b ) { s += h -> GetBinContent( b ); sx += h -> GetBinContent( b ) * h -> GetBinCenter( b ); } return s > 0 ? sx / s : 0.0; };
    std::vector< double > u_f( nf * nf, 0.0 ), p_f( nf * nf, 0.0 ), u_c( k_ncoarse * k_ncoarse, 0.0 ), p_c( k_ncoarse * k_ncoarse, 0.0 );
    for ( int t = 1; t <= ntf; ++t ) { if ( flat_of_tf[t] < 0 ) continue; u_f[flat_of_tf[t]] = h_unf -> GetBinContent( t ); p_f[flat_of_tf[t]] = h_truth -> GetBinContent( t ); }
    for ( int ib = 0; ib < k_ncoarse * k_ncoarse; ++ib ) { u_c[ib] = h_unf_nom -> GetBinContent( ib + 1 ); p_c[ib] = h_tflat -> GetBinContent( ib + 1 ); }
    auto * h_xj_fine = project( u_f, nf, k, "h_xj_fine" ); auto * h_xj_nom = project( u_c, k_ncoarse, 1, "h_xj_nom" );
    auto * h_xj_prior_fine = project( p_f, nf, k, "h_xj_prior_fine" ); auto * h_xj_prior_nom = project( p_c, k_ncoarse, 1, "h_xj_prior_nom" );
    double su = 0, sn = 0; for ( const auto v : u_f ) su += v; for ( const auto v : u_c ) sn += v;
    std::cout << "FINEBIN var " << var << " fine response " << ftag << " class " << cls << " k " << k << " iter " << iter << " reco bins " << nrc << " truth bins " << ntf << " alpha " << alpha_f
              << " | <x_J> fine " << mean( h_xj_fine ) << " nominal " << mean( h_xj_nom ) << " | prior fine " << mean( h_xj_prior_fine ) << " prior nominal " << mean( h_xj_prior_nom )
              << " | unfolded sum fine / nominal " << ( sn > 0 ? su / sn : 0 ) << std::endl;
    for ( int b = k_xj_first + 1; b <= k_ncoarse; ++b ) std::cout << "  x_J " << h_xj_nom -> GetBinLowEdge( b ) << "-" << h_xj_nom -> GetBinLowEdge( b + 1 ) << " fine " << h_xj_fine -> GetBinContent( b ) << " nominal " << h_xj_nom -> GetBinContent( b ) << std::endl;
    auto * f_out = TFile::Open( outfile.c_str(), "RECREATE" ); if ( !f_out || f_out -> IsZombie() ) { std::cerr << "ERROR: cannot write " << outfile << std::endl; return 1; }
    h_xj_fine -> Write(); h_xj_nom -> Write(); h_xj_prior_fine -> Write(); h_xj_prior_nom -> Write(); f_out -> Close();
    std::cout << "Wrote " << outfile << std::endl;
    return 0;
}
#endif
