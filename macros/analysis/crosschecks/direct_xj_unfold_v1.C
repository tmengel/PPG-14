// direct_xj_unfold_v1.C (ppg14 lead 26, 2026-12-15; CEO 04:56, Tanner's order "finite binning pt1pt2 projection to xj uncertainty").
// Unfolds the NOMINAL data onto the direct truth of createResponse_exclusive_v11_AA.cxx: every nominal truth cell (pT1 bin, pT2 bin)
// split in two by the x_J bin edge that crosses it, so that x_J is read off without sharing a cell half / half between two bins.
//   direct response : h_direct_response, h_direct_truth of response_matrix_AA_cent_<c>_r03_PRIMER2_nominal.root of a v11 run on the
//                     NOMINAL grid (PYTHIA prior, z-vertex x centrality weights). Reco axis mapped to the nominal reco skim bins;
//                     truth halves of nominal truth bins that the nominal drops (minentries) are dropped as well.
//   prior           : as finebin_unfold_v1.C: both halves of a nominal truth bin weighted by (final pass) / (PRIMER2 pass) of Htruth
//                     of the nominal run; inside a bin the split between the halves is PYTHIA's. Fakes: Hfakes of the nominal final
//                     response, unchanged.
//   unfolding       : RooUnfoldBayes( response, nominal h_flat_data_skim, iter, false, true ).
//   x_J             : cells with leading bin 8-9 (30-43.2 GeV) and sub-leading bin 2-12, as histo_opps::project_xj is called for the
//                     nominal; the lower half goes to x_J bin (15 + j - i), the upper half to the next one.
// Output: h_xj_direct, h_xj_nom (nominal result, project_xj), h_xj_prior_direct, h_xj_prior_nom, unit sum over x_J >= 0.28.
//   root -l -b -q 'direct_xj_unfold_v1.C("<v11 run dir>","<nominal run dir>",<class>,<iterations>,"<out.root>")'
#ifndef _DIRECT_XJ_UNFOLD_V1_C_
#define _DIRECT_XJ_UNFOLD_V1_C_

#include "histo_opps.h"

#include "RooUnfoldBayes.h"
#include "RooUnfoldResponse.h"

#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>

#include <cmath>
#include <iostream>
#include <vector>

R__LOAD_LIBRARY( libRooUnfold.so )

int direct_xj_unfold_v1( const std::string & dirrun = "", const std::string & nomrun = "", const int cls = 0, const int iter = 2, const std::string & outfile = "direct.root" )
{
    const int n = 15, k_bbins = 8, k_lead_lo = 8, k_lead_hi = 10, k_sub_lo = 2, k_sub_hi = 13, k_xj_first = 8;   // nominal grid, window 30-43.2 GeV, x_J >= 0.28
    const double alpha = std::pow( 30.0 / 7.0, 1.0 / k_bbins );
    auto open = [&]( const std::string & run, const char * dir, const char * tag ) { return TFile::Open( Form( "%s/%s_AA_cent_%d_r03_%s.root", run.c_str(), dir, cls, tag ) ); };
    auto * f_dir = open( dirrun, "response_matrices/response_matrix", "PRIMER2_nominal" );
    auto * f_nomr = open( nomrun, "response_matrices/response_matrix", "nominal" );
    auto * f_nomp = open( nomrun, "response_matrices/response_matrix", "PRIMER2_nominal" );
    auto * f_nomu = open( nomrun, "unfolding_hists/unfolding_hists", "nominal" );
    if ( !f_dir || f_dir -> IsZombie() || !f_nomr || f_nomr -> IsZombie() || !f_nomp || f_nomp -> IsZombie() || !f_nomu || f_nomu -> IsZombie() ) { std::cerr << "ERROR: missing input file" << std::endl; return 1; }
    auto * h2d = (TH2D *) f_dir -> Get( "h_direct_response" ); auto * htd = (TH1D *) f_dir -> Get( "h_direct_truth" );
    auto * map_rc = (TH1D *) f_nomr -> Get( "h_flat_reco_mapping" ); auto * map_tc = (TH1D *) f_nomr -> Get( "h_flat_truth_mapping" );
    auto * resp_n = (RooUnfoldResponse *) f_nomr -> Get( "response_noempty" ); auto * resp_p = (RooUnfoldResponse *) f_nomp -> Get( "response_noempty" );
    auto * h_tflat = (TH1D *) f_nomr -> Get( "h_truth_flat_pt1pt2" );
    auto * h_data = (TH1D *) f_nomu -> Get( "h_flat_data_skim" ); auto * h_unf_nom = (TH1D *) f_nomu -> Get( Form( "h_flat_unfold_pt1pt2_%d", iter - 1 ) );
    if ( !h2d || !htd || !map_rc || !map_tc || !resp_n || !resp_p || !h_tflat || !h_data || !h_unf_nom ) { std::cerr << "ERROR: missing object" << std::endl; return 1; }
    if ( htd -> GetNbinsX() != 2 * n * n || h2d -> GetNbinsX() != n * n ) { std::cerr << "ERROR: direct histograms are not on the nominal grid" << std::endl; return 1; }
    const int nrc = h_data -> GetNbinsX();

    // direct truth bins kept: halves of the nominal truth bins the nominal keeps, with content
    std::vector< int > didx; std::vector< double > wgt;
    for ( int ib = 0; ib < n * n; ++ib )
    {
        const int tc = (int) map_tc -> GetBinContent( ib + 1 ); if ( tc <= 0 ) continue;
        const double num = resp_n -> Htruth() -> GetBinContent( tc ), den = resp_p -> Htruth() -> GetBinContent( tc );
        const double w = ( den > 0 && num > 0 ) ? num / den : 1.0;
        for ( int h = 0; h < 2; ++h ) { if ( htd -> GetBinContent( 2 * ib + h + 1 ) > 0 ) { didx.push_back( 2 * ib + h ); wgt.push_back( w ); } }
    }
    const int nt = (int) didx.size();
    auto * h_meas = new TH1D( "h_meas_rect", "", nrc, 0, nrc ); auto * h_truth = new TH1D( "h_truth_rect", "", nt, 0, nt ); auto * h_resp = new TH2D( "h_resp_rect", "", nrc, 0, nrc, nt, 0, nt );
    for ( int t = 0; t < nt; ++t )
    {
        h_truth -> SetBinContent( t + 1, wgt[t] * htd -> GetBinContent( didx[t] + 1 ) );
        for ( int ir = 0; ir < n * n; ++ir )
        {
            const int r = (int) map_rc -> GetBinContent( ir + 1 ); if ( r <= 0 || r > nrc ) continue;
            const double v = h2d -> GetBinContent( ir + 1, didx[t] + 1 ); if ( v != 0 ) h_resp -> SetBinContent( r, t + 1, h_resp -> GetBinContent( r, t + 1 ) + wgt[t] * v );
        }
    }
    double s_dir = 0, s_nomresp = 0;
    for ( int r = 1; r <= nrc; ++r ) { double m = resp_n -> Hfakes() -> GetBinContent( r ); for ( int t = 1; t <= nt; ++t ) m += h_resp -> GetBinContent( r, t ); h_meas -> SetBinContent( r, m ); s_dir += m; s_nomresp += resp_n -> Hmeasured() -> GetBinContent( r ); }
    RooUnfoldResponse resp( h_meas, h_truth, h_resp );
    RooUnfoldBayes unfold( &resp, h_data, iter, false, true );
    auto * h_unf = (TH1D *) unfold.Hunfold( RooUnfold::kNoError );

    std::vector< double > xe( n + 1 ); for ( int i = 0; i <= n; ++i ) xe[i] = std::pow( alpha, i - n );
    auto norm = [&]( TH1D * h ) { double s = 0; for ( int b = k_xj_first + 1; b <= n; ++b ) s += h -> GetBinContent( b ); if ( s > 0 ) h -> Scale( 1.0 / s ); h -> SetDirectory( nullptr ); return h; };
    auto project_direct = [&]( const TH1D * h, const char * name )
    {
        auto * hx = new TH1D( name, ";x_{J};1/N dN/dx_{J} (unit sum)", n, xe.data() );
        for ( int t = 0; t < nt; ++t )
        {
            const int flat = didx[t] / 2, half = didx[t] % 2, b1 = flat % n, b2 = flat / n, bl = std::max( b1, b2 ), bs = std::min( b1, b2 );
            if ( bl < k_lead_lo || bl >= k_lead_hi || bs < k_sub_lo || bs >= k_sub_hi ) continue;
            const int xb = n + bs - bl + half;   // ROOT bin: lower half n + d, upper half n + d + 1 (d = bs - bl); the diagonal has no upper half
            if ( xb >= 1 && xb <= n ) hx -> AddBinContent( xb, h -> GetBinContent( t + 1 ) );
        }
        return norm( hx );
    };
    auto project_nom = [&]( const TH1D * h, const char * name )
    {
        std::vector< double > pe( n + 1 ); for ( int i = 0; i <= n; ++i ) pe[i] = 7.0 * std::pow( alpha, i );
        TH2D h2( Form( "%s_2d", name ), "", n, pe.data(), n, pe.data() ); auto * hx = new TH1D( name, ";x_{J};1/N dN/dx_{J} (unit sum)", n, xe.data() );
        for ( int ib = 0; ib < n * n; ++ib ) h2.SetBinContent( ib / n + 1, ib % n + 1, h -> GetBinContent( ib + 1 ) );
        histo_opps::project_xj( &h2, hx, n, k_lead_lo, k_lead_hi, k_sub_lo, k_sub_hi );
        for ( int b = 1; b <= n; ++b ) hx -> SetBinError( b, 0 );
        return norm( hx );
    };
    auto mean = [&]( const TH1D * h ) { double s = 0, sx = 0; for ( int b = k_xj_first + 1; b <= n; ++b ) { s += h -> GetBinContent( b ); sx += h -> GetBinContent( b ) * h -> GetBinCenter( b ); } return s > 0 ? sx / s : 0.0; };
    auto * h_xj_direct = project_direct( h_unf, "h_xj_direct" ); auto * h_xj_prior_direct = project_direct( h_truth, "h_xj_prior_direct" );
    auto * h_xj_nom = project_nom( h_unf_nom, "h_xj_nom" ); auto * h_xj_prior_nom = project_nom( h_tflat, "h_xj_prior_nom" );
    double su = 0, sn = 0; for ( int t = 1; t <= nt; ++t ) su += h_unf -> GetBinContent( t ); for ( int ib = 1; ib <= n * n; ++ib ) sn += h_unf_nom -> GetBinContent( ib );
    std::cout << "DIRECT class " << cls << " iter " << iter << " reco bins " << nrc << " truth bins " << nt << " | measured sum direct / nominal response " << ( s_nomresp > 0 ? s_dir / s_nomresp : 0 )
              << " | <x_J> direct " << mean( h_xj_direct ) << " nominal " << mean( h_xj_nom ) << " | prior direct " << mean( h_xj_prior_direct ) << " prior nominal " << mean( h_xj_prior_nom )
              << " | unfolded sum direct / nominal " << ( sn > 0 ? su / sn : 0 ) << std::endl;
    for ( int b = k_xj_first + 1; b <= n; ++b ) std::cout << "  x_J " << h_xj_nom -> GetBinLowEdge( b ) << "-" << h_xj_nom -> GetBinLowEdge( b + 1 ) << " direct " << h_xj_direct -> GetBinContent( b ) << " nominal " << h_xj_nom -> GetBinContent( b ) << " ratio " << ( h_xj_nom -> GetBinContent( b ) > 0 ? h_xj_direct -> GetBinContent( b ) / h_xj_nom -> GetBinContent( b ) : 0 ) << std::endl;
    auto * f_out = TFile::Open( outfile.c_str(), "RECREATE" ); if ( !f_out || f_out -> IsZombie() ) { std::cerr << "ERROR: cannot write " << outfile << std::endl; return 1; }
    h_xj_direct -> Write(); h_xj_nom -> Write(); h_xj_prior_direct -> Write(); h_xj_prior_nom -> Write(); f_out -> Close();
    std::cout << "Wrote " << outfile << std::endl;
    return 0;
}
#endif
