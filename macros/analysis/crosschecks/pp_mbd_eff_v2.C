#ifndef _PP_MBD_EFF_V2_C_
#define _PP_MBD_EFF_V2_C_
// pp_mbd_eff_v2.C (2026-12-29): v1 with "pass" defined exactly as the event selection of the p+p response (pp_to_pairs_v2.C): mbd_hit == 1,
// MBD vertex defined (finite, > -998) and |z_MBD| <= 60 cm. v1 asked only for mbd_hit == 1. The denominator is unchanged (all events with
// |z_truth| <= 60 cm). A missing h_nevt in the merge is an error. Header of v1:
// pp_mbd_eff_v2.C (2026-12-29): efficiency of the MBD requirement for truth dijets in p+p as a function of x_J, with the definition of
// D. Lis for the p+p dijet measurement (his message of 2026-12-28): the truth x_J distribution filled directly, with and without the
// MBD requirement (mbd_hit == 1, two tubes), for events with a truth vertex within 60 cm. Our p+p unfolding drops simulated events
// without the MBD hit, so its truth is conditional on the hit; the unfolded x_J is corrected with all / pass per x_J bin.
// Truth dijet as in pp_to_pairs_v2.C: the two hardest R = 0.3 truth jets, leading 30-43.2 GeV, sub-leading >= 10.07 GeV, both in the
// z-dependent acceptance (evaluated at the truth vertex, since events without an MBD vertex are counted), delta phi > 7 pi / 8.
// x_J in the 7 bins of the result (0.28 x 1.19951^k, last edge 1). Samples stitched on the hardest R = 0.4 truth jet at the boundaries
// of the p+p binning config, weight = cross section / entries of the tree (the normalization of condor/analysis/pp_unfold.sh).
// One pass fills one sample; "merge" adds the sample files with their weights and writes the efficiency.
// Inputs : fill:  <infile> one PYTHIA tree of D. Lis ("ttree"), <outfile>, <lo>, <hi> stitching window of the sample [GeV]
//          merge: pp_mbd_eff_merge_v2( "<file>:<xsec>;<file>:<xsec>;...", "<outfile>" )
// Output : h_xj_all, h_xj_pass (unweighted, per sample), h_nevt; merged: h_xj_all, h_xj_pass (weighted), h_eff (pass / all, binomial
//          errors from the effective entries), h_corr (all / pass normalized to unit mean weight over the measured bins = the factor
//          for a unit-area distribution), mean_shift (TParameter: <x_J> of all minus <x_J> of pass)
//   root -l -b -q 'pp_mbd_eff_v2.C+("in.root","out.root",33,42)'
#include <TFile.h>
#include <TH1D.h>
#include <TMath.h>
#include <TParameter.h>
#include <TTree.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <numeric>
#include <sstream>
#include <string>
#include <vector>

int pp_mbd_eff_v2( const std::string & infile, const std::string & outfile, const double lo = 0, const double hi = 1e9, const long maxev = -1 )
{
    const float k_min_dphi = 7.0 * TMath::Pi() / 8.0, k_R = 0.3;
    const double k_lead_lo = 30.0, k_lead_hi = 43.2, k_sub = 10.07;
    double xe[ 8 ];
    for ( int k = 0; k < 7; ++k ) { xe[ k ] = 0.28 * std::pow( 1.19951, k ); }
    xe[ 7 ] = 1.0;
    auto calc_dphi = []( float a, float b ) { float d = std::fabs( a - b ); if ( d > TMath::Pi() ) { d = 2 * TMath::Pi() - d; } return d; };
    auto accept_eta = []( float eta, float z, float R )
    {
        const float az[ 3 ] = { 130.23, 170.299, 301.683 }, rr[ 3 ] = { 93.5, 127.503, 225.87 }; float l = -999, h = 999;
        for ( int i = 0; i < 3; ++i ) { l = std::max( l, (float) std::asinh( ( -az[ i ] - z ) / rr[ i ] ) ); h = std::min( h, (float) std::asinh( ( az[ i ] - z ) / rr[ i ] ) ); }
        return eta >= l + R && eta <= h - R;
    };
    auto * f = TFile::Open( infile.c_str() );
    if ( !f || f -> IsZombie() ) { std::cout << "ERROR: cannot open " << infile << std::endl; return 1; }
    auto * t = dynamic_cast< TTree * >( f -> Get( "ttree" ) );
    if ( !t ) { std::cout << "ERROR: no ttree in " << infile << std::endl; return 1; }
    std::vector< float > * tpt = nullptr, * teta = nullptr, * tphi = nullptr, * t4 = nullptr;
    float tz = 0, vz = 0; int mbd_hit = 0;
    t -> SetBranchStatus( "*", 0 );
    for ( const char * b : { "truth_jet_pt_3", "truth_jet_eta_3", "truth_jet_phi_3", "truth_jet_pt_4", "truth_vertex_z", "mbd_hit", "mbd_vertex_z" } ) { t -> SetBranchStatus( b, 1 ); }
    t -> SetBranchAddress( "truth_jet_pt_3", &tpt ); t -> SetBranchAddress( "truth_jet_eta_3", &teta ); t -> SetBranchAddress( "truth_jet_phi_3", &tphi );
    t -> SetBranchAddress( "truth_jet_pt_4", &t4 ); t -> SetBranchAddress( "truth_vertex_z", &tz ); t -> SetBranchAddress( "mbd_hit", &mbd_hit ); t -> SetBranchAddress( "mbd_vertex_z", &vz );
    auto * fo = TFile::Open( outfile.c_str(), "RECREATE" );
    auto * h_all = new TH1D( "h_xj_all", ";x_{J};truth dijets", 7, xe ); auto * h_pass = new TH1D( "h_xj_pass", ";x_{J};truth dijets", 7, xe );
    auto * h_pt_all = new TH1D( "h_pt1_all", ";p_{T,1}^{truth} [GeV];truth dijets", 14, 30, 44 ); auto * h_pt_pass = new TH1D( "h_pt1_pass", ";p_{T,1}^{truth} [GeV];truth dijets", 14, 30, 44 );
    auto * h_n = new TH1D( "h_nevt", "", 3, 0, 3 );
    h_all -> Sumw2(); h_pass -> Sumw2(); h_pt_all -> Sumw2(); h_pt_pass -> Sumw2();
    const long n = maxev > 0 ? std::min( (Long64_t) maxev, t -> GetEntries() ) : t -> GetEntries();
    h_n -> SetBinContent( 1, t -> GetEntries() ); h_n -> SetBinContent( 2, n );
    for ( long i = 0; i < n; ++i )
    {
        t -> GetEntry( i );
        if ( !std::isfinite( tz ) || std::fabs( tz ) > 60.0 ) { continue; }
        float tl = -999; for ( const auto & p : *t4 ) { tl = std::max( tl, p ); }
        if ( tl < lo || tl >= hi ) { continue; }
        const int nt = tpt -> size();
        if ( nt < 2 ) { continue; }
        std::vector< int > it( nt ); std::iota( it.begin(), it.end(), 0 );
        std::sort( it.begin(), it.end(), [ & ]( int a, int b ) { return tpt -> at( a ) > tpt -> at( b ); } );
        const float p1 = tpt -> at( it[ 0 ] ), p2 = tpt -> at( it[ 1 ] );
        if ( p1 < k_lead_lo || p1 >= k_lead_hi || p2 < k_sub ) { continue; }
        if ( !accept_eta( teta -> at( it[ 0 ] ), tz, k_R ) || !accept_eta( teta -> at( it[ 1 ] ), tz, k_R ) ) { continue; }
        if ( calc_dphi( tphi -> at( it[ 0 ] ), tphi -> at( it[ 1 ] ) ) <= k_min_dphi ) { continue; }
        const double xj = p2 / p1;
        h_all -> Fill( xj ); h_pt_all -> Fill( p1 );
        if ( mbd_hit == 1 && std::isfinite( vz ) && vz > -998 && std::fabs( vz ) <= 60.0 ) { h_pass -> Fill( xj ); h_pt_pass -> Fill( p1 ); }
    }
    h_n -> SetBinContent( 3, h_all -> GetEntries() );
    fo -> Write(); fo -> Close();
    std::cout << "Wrote " << outfile << std::endl;
    return 0;
}

int pp_mbd_eff_merge_v2( const std::string & list, const std::string & outfile )
{
    TH1D * h[ 4 ] = { nullptr, nullptr, nullptr, nullptr };
    const char * hn[ 4 ] = { "h_xj_all", "h_xj_pass", "h_pt1_all", "h_pt1_pass" };
    std::stringstream ss( list ); std::string item;
    while ( std::getline( ss, item, ';' ) )
    {
        const size_t q = item.rfind( ':' );
        if ( q == std::string::npos ) { continue; }
        const double xsec = atof( item.substr( q + 1 ).c_str() );
        auto * f = TFile::Open( item.substr( 0, q ).c_str() );
        if ( !f || f -> IsZombie() ) { std::cout << "ERROR: cannot open " << item << std::endl; return 1; }
        auto * hnev = dynamic_cast< TH1 * >( f -> Get( "h_nevt" ) );
        if ( !hnev ) { std::cout << "ERROR: no h_nevt in " << item << std::endl; return 1; }
        const double nev = hnev -> GetBinContent( 2 );
        const double w = xsec / nev;
        std::cout << item.substr( 0, q ) << ": weight " << w << ", truth dijets " << dynamic_cast< TH1 * >( f -> Get( "h_nevt" ) ) -> GetBinContent( 3 ) << std::endl;
        for ( int k = 0; k < 4; ++k )
        {
            auto * hi = dynamic_cast< TH1D * >( f -> Get( hn[ k ] ) );
            if ( !h[ k ] ) { h[ k ] = dynamic_cast< TH1D * >( hi -> Clone() ); h[ k ] -> SetDirectory( nullptr ); h[ k ] -> Scale( w ); }
            else { h[ k ] -> Add( hi, w ); }
        }
    }
    if ( !h[ 0 ] ) { std::cout << "ERROR: empty list" << std::endl; return 1; }
    auto * fo = TFile::Open( outfile.c_str(), "RECREATE" );
    auto ratio = [ & ]( TH1D * pass, TH1D * all, const char * name, const char * title )
    {
        auto * e = dynamic_cast< TH1D * >( pass -> Clone( name ) ); e -> SetTitle( title );
        for ( int b = 1; b <= e -> GetNbinsX(); ++b )
        {
            const double a = all -> GetBinContent( b ), p = pass -> GetBinContent( b ), ea = all -> GetBinError( b );
            const double eff = a > 0 ? p / a : 0, neff = ea > 0 ? a * a / ( ea * ea ) : 0;
            e -> SetBinContent( b, eff ); e -> SetBinError( b, neff > 0 ? std::sqrt( std::max( 0.0, eff * ( 1 - eff ) / neff ) ) : 0 );
        }
        return e;
    };
    auto * he = ratio( h[ 1 ], h[ 0 ], "h_eff", ";x_{J};MBD efficiency" );
    auto * hp = ratio( h[ 3 ], h[ 2 ], "h_eff_pt1", ";p_{T,1}^{truth} [GeV];MBD efficiency" );
    // factor for a unit-area distribution: (all / pass) per bin, normalized so that sum(pass x corr) = sum(pass)
    auto * hc = dynamic_cast< TH1D * >( he -> Clone( "h_corr" ) ); hc -> SetTitle( ";x_{J};correction of the unit-area distribution" );
    double sa = 0, sp = 0, ma = 0, mp = 0;
    for ( int b = 1; b <= 7; ++b ) { sa += h[ 0 ] -> GetBinContent( b ); sp += h[ 1 ] -> GetBinContent( b ); ma += h[ 0 ] -> GetBinContent( b ) * h[ 0 ] -> GetBinCenter( b ); mp += h[ 1 ] -> GetBinContent( b ) * h[ 1 ] -> GetBinCenter( b ); }
    for ( int b = 1; b <= 7; ++b )
    {
        const double eff = he -> GetBinContent( b ), ee = he -> GetBinError( b );
        hc -> SetBinContent( b, eff > 0 ? ( sp / sa ) / eff : 0 ); hc -> SetBinError( b, eff > 0 ? ( sp / sa ) * ee / ( eff * eff ) : 0 );
    }
    fo -> cd();
    for ( int k = 0; k < 4; ++k ) { h[ k ] -> Write( hn[ k ] ); }
    he -> Write(); hp -> Write(); hc -> Write();
    TParameter< double >( "eff_integrated", sp / sa ).Write(); TParameter< double >( "mean_shift", ma / sa - mp / sp ).Write();
    std::cout << "integrated efficiency " << sp / sa << ", <x_J> all - pass " << ma / sa - mp / sp << std::endl << "x_J bin   eff   corr" << std::endl;
    for ( int b = 1; b <= 7; ++b ) { std::cout << Form( "%.3f-%.3f  %.4f +- %.4f   %.4f +- %.4f", he -> GetBinLowEdge( b ), he -> GetBinLowEdge( b + 1 ), he -> GetBinContent( b ), he -> GetBinError( b ), hc -> GetBinContent( b ), hc -> GetBinError( b ) ) << std::endl; }
    fo -> Close();
    std::cout << "Wrote " << outfile << std::endl;
    return 0;
}
#endif
