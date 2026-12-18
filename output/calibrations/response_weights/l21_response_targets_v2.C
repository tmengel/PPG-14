// l21_response_targets_v2.C (ppg14 CEO, 2026-12-17; Tanner 12-17: "Remake the reweight targets with that trend"). v1 with the flow trend
// of the fallback template (FLOW_A2/A3_TREND_C<c> and _MAX_C<c>) read from a trend file (trendcov_<tag>.txt of comb_closure_plots.C or a
// binning config, TEnv format) instead of the constants of the stored trend2 hard-coded in v1. Everything else is v1 (below).
// l21_response_targets_v1.C (desk work-sphnxuser03, 2026-12-16; Tanner: "get me the UE terms and in response event weighting files for both
// cases"): the DATA targets of the response event weights, for the population that enters the measurement (signal-like dijets), per class.
//   pairs: exclusive leading pair of the data selection (jets pT >= 8 GeV, E >= 0, unsubtracted E >= 0, eta acceptance; event dropped with a
//          jet >= 74.5 GeV), reco leading 25.01-74.5 GeV, sub-leading >= 8.40 GeV (the reco region of the response).
//   signal-like weight: +1 in the window dphi > 7pi/8, -r in the sideband 0.8-2.5 rad, r = template ratio window / sideband with v2, v3 FITTED
//          PER 5 % CENTRALITY BIN and pT2 bin on the |deta| > 0.8 leading-partner pairs (rows 25-62 GeV), dphi <= 2.5 (as l11_routeA_inputs_v2.C:
//          one template per class over-predicts the background at the central edge of a class); kappa = 1 (no correlated term). Two passes.
//   chain:  the chain's own data target (makeUnfoldingHists.C): every event with a leading jet >= 25.01 GeV and >= 2 jets, weight 1.
// Histograms per class c (the chain's axes): h_centrality_signal_c<c> / _chain_c<c> (20 bins, 0-100 %); h_sumeT_signal_c<c> / _chain_c<c>
//   (200 bins, 0-2000 GeV, the tree's sumeT = event sum E_T including the jets: target for pair trees whose sumeT includes the jet deposit,
//   A1_scaled / sim_match_calib_v3, v7); h_sumeTue_signal_c<c> / _chain_c<c> (sumeT minus the raw E_T = unsubtracted E / cosh(eta) of the two
//   leading jets: target for pair trees with a HIJING-only sumeT, A2w_unscaled / sim_match_calib_v10 friend).
// Output: <out>.root and a summary on stdout (means and 5 % fractions).
#ifndef _L21_RESPONSE_TARGETS_V2_C_
#define _L21_RESPONSE_TARGETS_V2_C_

#include <TFile.h>
#include <TH1D.h>
#include <TEnv.h>
#include <TMath.h>
#include <TTree.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

int l21_response_targets_v2( const char * datafile, const char * outfile, const char * trendfile )
{
    const double PI = TMath::Pi();
    const int NB = 15; double e[ NB + 1 ]; for( int i = 0; i <= NB; ++i ) e[ i ] = 7.0 * std::pow( 30.0 / 7.0, i / 8.0 );
    const int ce[ 5 ] = { 0, 10, 30, 50, 90 };
    // flow trend (FLOW_A2/A3_TREND_C<c>: a + b pT2, plateau above pT2_max) from the trend file
    double a2p[ 4 ][ 3 ], a3p[ 4 ][ 3 ];
    {
        TEnv env; if( env.ReadFile( trendfile, kEnvLocal ) != 0 ) { printf( "cannot read %s\n", trendfile ); return 1; }
        for( int c = 0; c < 4; ++c ) for( int h = 2; h <= 3; ++h )
        {
            const std::string s = env.GetValue( Form( "FLOW_A%d_TREND_C%d", h, c ), "" ); double a = 0, b = 0;
            if( sscanf( s.c_str(), "%lf:%lf", &a, &b ) != 2 ) { printf( "no FLOW_A%d_TREND_C%d in %s\n", h, c, trendfile ); return 1; }
            const double m = env.GetValue( Form( "FLOW_A%d_TREND_MAX_C%d", h, c ), 999. );
            double * p = h == 2 ? a2p[ c ] : a3p[ c ]; p[ 0 ] = a; p[ 1 ] = b; p[ 2 ] = m;
            printf( "trend A%d C%d: %.6f + %.6f pT2, plateau %.2f\n", h, c, a, b, m );
        }
    }
    auto I = [ & ]( double lo, double hi, double v2, double v3 ) { return ( hi - lo ) + v2 * ( std::sin( 2 * hi ) - std::sin( 2 * lo ) ) + 2 * v3 / 3 * ( std::sin( 3 * hi ) - std::sin( 3 * lo ) ); };
    auto rr = [ & ]( int c, double pt2 ) { const double v2 = a2p[ c ][ 0 ] + a2p[ c ][ 1 ] * std::min( pt2, a2p[ c ][ 2 ] ), v3 = std::min( 0.5, a3p[ c ][ 0 ] + a3p[ c ][ 1 ] * std::min( pt2, a3p[ c ][ 2 ] ) );
                                           return I( 7 * PI / 8, PI, v2, v3 ) / I( 0.8, 2.5, v2, v3 ); };
    TFile * f = TFile::Open( datafile ); if( !f || f -> IsZombie() ) return 1;
    auto * t = (TTree *) f -> Get( "T" ); if( !t ) return 1;
    int cent; float sumeT; std::vector< float > * pt = nullptr, * eta = nullptr, * phi = nullptr, * je = nullptr, * jue = nullptr; std::vector< int > * acc = nullptr;
    t -> SetBranchStatus( "*", 0 );
    for( auto n : { "cent", "sumeT", "jet_pT", "jet_eta", "jet_phi", "jet_E", "jet_unsub_E", "jet_accept_eta" } ) t -> SetBranchStatus( n, 1 );
    t -> SetBranchAddress( "cent", &cent ); t -> SetBranchAddress( "sumeT", &sumeT ); t -> SetBranchAddress( "jet_pT", &pt ); t -> SetBranchAddress( "jet_eta", &eta );
    t -> SetBranchAddress( "jet_phi", &phi ); t -> SetBranchAddress( "jet_E", &je ); t -> SetBranchAddress( "jet_unsub_E", &jue ); t -> SetBranchAddress( "jet_accept_eta", &acc );
    TFile fo( outfile, "RECREATE" );
    std::vector< TH1D * > hc_s( 4 ), hc_c( 4 ), hs_s( 4 ), hs_c( 4 ), hu_s( 4 ), hu_c( 4 );
    for( int c = 0; c < 4; ++c )
    {
        hc_s[ c ] = new TH1D( Form( "h_centrality_signal_c%d", c ), ";Centrality;signal-like pairs", 20, 0, 100 );
        hc_c[ c ] = new TH1D( Form( "h_centrality_chain_c%d", c ), ";Centrality;events (chain)", 20, 0, 100 );
        hs_s[ c ] = new TH1D( Form( "h_sumeT_signal_c%d", c ), ";#Sigma E_{T} [GeV];signal-like pairs", 200, 0, 2000 );
        hs_c[ c ] = new TH1D( Form( "h_sumeT_chain_c%d", c ), ";#Sigma E_{T} [GeV];events (chain)", 200, 0, 2000 );
        hu_s[ c ] = new TH1D( Form( "h_sumeTue_signal_c%d", c ), ";#Sigma E_{T} - E_{T}^{raw}(jets 1, 2) [GeV];signal-like pairs", 200, 0, 2000 );
        hu_c[ c ] = new TH1D( Form( "h_sumeTue_chain_c%d", c ), ";#Sigma E_{T} - E_{T}^{raw}(jets 1, 2) [GeV];events (chain)", 200, 0, 2000 );
        for( auto * h : { hc_s[ c ], hc_c[ c ], hs_s[ c ], hs_c[ c ], hu_s[ c ], hu_c[ c ] } ) h -> Sumw2();
    }
    auto dphi = [ & ]( double a, double b ) { double d = std::fmod( std::fabs( a - b ), 2 * PI ); return d > PI ? 2 * PI - d : d; };
    std::vector< int > good;
    // pass 1: |deta| > 0.8 leading-partner dphi per 5 % bin and pT2 bin, leading 25.01-62.1 GeV
    std::vector< TH1D * > hgap( 20 * NB );
    for( int q = 0; q < 20 * NB; ++q ) { hgap[ q ] = new TH1D( Form( "hgap%d", q ), "", 40, 0, PI ); hgap[ q ] -> Sumw2(); hgap[ q ] -> SetDirectory( nullptr ); }
    auto jbin = [ & ]( double x ) { for( int q = 0; q < NB; ++q ) if( x >= e[ q ] && x < e[ q + 1 ] ) return q; return -1; };
    for( Long64_t ie = 0; ie < t -> GetEntries(); ++ie )
    {
        t -> GetEntry( ie ); if( cent < 0 || cent >= 90 ) continue; const int c5 = std::min( 19, cent / 5 );
        good.clear(); bool bad = false;
        for( size_t q = 0; q < pt -> size(); ++q ) { if( pt -> at( q ) < 8.0 || je -> at( q ) < 0 || jue -> at( q ) < 0 || acc -> at( q ) != 1 ) continue; if( pt -> at( q ) >= e[ 13 ] ) { bad = true; continue; } good.push_back( q ); }
        if( bad || good.size() < 2 ) continue;
        std::sort( good.begin(), good.end(), [ & ]( int a, int b ) { return pt -> at( a ) > pt -> at( b ); } );
        const int l1 = good[ 0 ]; if( pt -> at( l1 ) < e[ 7 ] || pt -> at( l1 ) >= e[ 12 ] ) continue;
        for( size_t q = 1; q < good.size(); ++q ) { const int g = good[ q ]; if( pt -> at( g ) < e[ 1 ] || std::fabs( eta -> at( g ) - eta -> at( l1 ) ) <= 0.8 ) continue; const int j = jbin( pt -> at( g ) ); if( j >= 0 ) hgap[ c5 * NB + j ] -> Fill( dphi( phi -> at( l1 ), phi -> at( g ) ) ); }
    }
    auto fitv = [ & ]( TH1D * h, double & v2, double & v3 ) -> bool
    {
        double M[ 3 ][ 3 ] = {}, V[ 3 ] = {}; v2 = 0; v3 = 0; if( h -> GetEntries() < 50 ) return false;
        for( int b = 1; b <= h -> GetNbinsX(); ++b ) { const double x = h -> GetBinCenter( b ); if( x > 2.5 ) continue; const double y = h -> GetBinContent( b ), er = h -> GetBinError( b ); if( !( er > 0 ) ) continue;
            const double g[ 3 ] = { 1, std::cos( 2 * x ), std::cos( 3 * x ) }; for( int p = 0; p < 3; ++p ) { V[ p ] += g[ p ] * y / ( er * er ); for( int q = 0; q < 3; ++q ) M[ p ][ q ] += g[ p ] * g[ q ] / ( er * er ); } }
        auto det3 = [ ]( double A[ 3 ][ 3 ] ) { return A[0][0] * ( A[1][1] * A[2][2] - A[1][2] * A[2][1] ) - A[0][1] * ( A[1][0] * A[2][2] - A[1][2] * A[2][0] ) + A[0][2] * ( A[1][0] * A[2][1] - A[1][1] * A[2][0] ); };
        const double dt = det3( M ); if( !( std::fabs( dt ) > 0 ) ) return false;
        double P[ 3 ]; for( int p = 0; p < 3; ++p ) { double Mp[ 3 ][ 3 ]; for( int a = 0; a < 3; ++a ) for( int b = 0; b < 3; ++b ) Mp[ a ][ b ] = ( b == p ) ? V[ a ] : M[ a ][ b ]; P[ p ] = det3( Mp ) / dt; }
        if( !( P[ 0 ] > 0 ) ) return false; v2 = P[ 1 ] / ( 2 * P[ 0 ] ); v3 = std::min( 0.5, std::max( 0.0, P[ 2 ] / ( 2 * P[ 0 ] ) ) ); return true;
    };
    // r per (5 % bin, pT2 bin); bins with too few pairs fall back to the class trend
    std::vector< double > r5( 20 * NB, 0 ); int nfall = 0;
    for( int c5 = 0; c5 < 18; ++c5 ) for( int j = 1; j < NB; ++j )
    {
        int c = -1; for( int k = 0; k < 4; ++k ) if( 5 * c5 >= ce[ k ] && 5 * c5 < ce[ k + 1 ] ) c = k;
        double v2, v3; if( fitv( hgap[ c5 * NB + j ], v2, v3 ) ) r5[ c5 * NB + j ] = I( 7 * PI / 8, PI, v2, v3 ) / I( 0.8, 2.5, v2, v3 ); else { r5[ c5 * NB + j ] = rr( c, 0.5 * ( e[ j ] + e[ j + 1 ] ) ); ++nfall; }
    }
    printf( "per-5 %% templates: %d of %d (5 %% bin, pT2 bin) cells fell back to the class trend (fewer than 50 pairs)\n", nfall, 18 * ( NB - 1 ) );
    // pass 2: targets
    for( Long64_t ie = 0; ie < t -> GetEntries(); ++ie )
    {
        t -> GetEntry( ie );
        int c = -1; for( int k = 0; k < 4; ++k ) if( cent >= ce[ k ] && cent < ce[ k + 1 ] ) c = k;
        if( c < 0 ) continue;
        good.clear(); bool bad = false;
        for( size_t q = 0; q < pt -> size(); ++q )
        {
            if( pt -> at( q ) < 8.0 || je -> at( q ) < 0 || jue -> at( q ) < 0 || acc -> at( q ) != 1 ) continue;
            if( pt -> at( q ) >= e[ 13 ] ) { bad = true; continue; }
            good.push_back( q );
        }
        if( bad || good.size() < 2 ) continue;
        std::sort( good.begin(), good.end(), [ & ]( int a, int b ) { return pt -> at( a ) > pt -> at( b ); } );
        const int l1 = good[ 0 ], l2 = good[ 1 ];
        if( pt -> at( l1 ) < e[ 7 ] ) continue;
        const double etj = jue -> at( l1 ) / std::cosh( eta -> at( l1 ) ) + jue -> at( l2 ) / std::cosh( eta -> at( l2 ) );
        const double xue = sumeT - etj;
        // chain target: every such event
        hc_c[ c ] -> Fill( cent ); hs_c[ c ] -> Fill( sumeT ); hu_c[ c ] -> Fill( xue );
        if( pt -> at( l2 ) < e[ 1 ] ) continue;
        const double d = dphi( phi -> at( l1 ), phi -> at( l2 ) );
        double w = 0;
        const int c5 = std::min( 17, cent / 5 ), j2 = jbin( pt -> at( l2 ) );
        if( d > 7 * PI / 8 ) w = 1; else if( d > 0.8 && d < 2.5 ) w = -( j2 >= 1 ? r5[ c5 * NB + j2 ] : rr( c, pt -> at( l2 ) ) ); else continue;
        hc_s[ c ] -> Fill( cent, w ); hs_s[ c ] -> Fill( sumeT, w ); hu_s[ c ] -> Fill( xue, w );
    }
    printf( "l21_response_targets_v1: %s\n", datafile );
    for( int c = 0; c < 4; ++c )
    {
        printf( "class %d-%d %%: signal-like pairs %.0f (chain events %.0f)\n", ce[ c ], ce[ c + 1 ], hc_s[ c ] -> Integral(), hc_c[ c ] -> Integral() );
        printf( "   5 %% fractions, signal | chain:" );
        for( int b = ce[ c ] / 5 + 1; b <= ce[ c + 1 ] / 5; ++b ) printf( "  %.3f|%.3f", hc_s[ c ] -> GetBinContent( b ) / hc_s[ c ] -> Integral(), hc_c[ c ] -> GetBinContent( b ) / hc_c[ c ] -> Integral() );
        printf( "\n   mean sum E_T, signal | chain: %.1f | %.1f GeV;  jets removed: %.1f | %.1f GeV\n", hs_s[ c ] -> GetMean(), hs_c[ c ] -> GetMean(), hu_s[ c ] -> GetMean(), hu_c[ c ] -> GetMean() );
    }
    fo.Write(); fo.Close(); f -> Close();
    printf( "wrote %s\n", outfile );
    return 0;
}
#endif
