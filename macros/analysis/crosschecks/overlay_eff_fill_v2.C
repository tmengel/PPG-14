#ifndef _OVERLAY_EFF_FILL_V2_C_
#define _OVERLAY_EFF_FILL_V2_C_
// overlay_eff_fill_v2.C (2026-12-29): v1 plus the per-sample truth window of the combined mode: an event of a sample is used only if its
// truth leading pT >= the sample's LO edge (tlo_sample: 10 / 21 / 30 GeV for Jet10 / Jet20 / Jet30), as in_window() of the analysis.
// v1 applied the combined weight to every event with truth leading >= 10 GeV of every sample, so Jet20 (Jet30) events below 21 (30) GeV
// were added with the weight of the region they do not cover (double counting there, dominated by the Jet20 events at 17-21 GeV).
// The unweighted own-background inputs (h_caljets_*, h_calevt) and h_tlead keep every selected event, as in v1.
// From v1: fill step of the sub-leading (masking) efficiency and of the response study on PYTHIA jets
// embedded into minimum-bias Au+Au DATA events (overlay trees of the PPG-04 production, ppg04/auau/overlay_v001/trees, read only).
// The background of these events is real data, so the true masking efficiency measured here is a data-driven one.
// Jets: anti-kT R = 0.3, rho subtraction without flow (jet_rhonf_r03_*), UNCALIBRATED; the reco pT is multiplied by one constant
// <scale> (1.37, the matched raw / truth = 0.73 of the overlay itself, as in overlay_closure_fill_v1.C) to reach the analysis scale.
// The in-situ factor is not involved (it divides calibrated data jets only).
// Event selection (overlay_closure_fill_v1.C): is_minbias, |z| < 60 cm, 0 <= cent_bin < 90; classes 0-10 / 10-30 / 30-50 / 50-90 %.
// Accepted reco jet: E > 0, inside the vertex-dependent acceptance (AnaUtils::accept_jet_eta copied), scaled pT >= reco_min (8 GeV).
// Truth matching: one to one, greedy in truth pT, Delta R < 0.225, on all reco jets with E > 0. Truth jets exist above 5 GeV only.
// Sample weight per event (combined mode of the analysis config): w = (N_30 / s_30) / sum_k [ LO_k <= truth leading ] N_k / s_k with
// LO = 10 / 21 / 30 GeV for Jet10 / Jet20 / Jet30, cross sections 3.997e-6 / 6.218e-8 / 2.505e-9 (same as the HIJING config), N_k the
// events of each full sample (arguments). No turn-on correction; events with a truth leading jet below 10 GeV are counted, not used.
// Task A, definitions of mask_eff_fill_v1.C ("mode 0"):
//   respM pair (m1, m2): the two hardest truth-MATCHED accepted reco jets, leading in [25, 74.5), sub-leading >= 8.4, |dphi| >= 7pi/8.
//   data-like pair (l1, l2): the two hardest accepted jets; an event with an accepted jet >= 74.5 GeV is dropped.
//   modes: 0 pass ((l1, l2) == (m1, m2)), 1 event dropped, 2 unsub-E failure (NOT AVAILABLE: no unsub-E branch, never filled),
//          3 l1 != m1, 4 l1 == m1 and l2 != m2 matched, 5 same with l2 unmatched (UE fluctuation of the data background).
//   spike cut: hardest accepted jet > CC_MAXRATIO (2.5) x truth leading pT removes the event from everything except the _nospike sums.
//   h_rm3_c<c> / h_pass3_c<c>: TH3 centrality percentile (100) x leading row (0: 25-30, 1: 30-36, 2: 36-43.2, 3: 43.2-74.5 GeV) x pT,2
//     of m2 (0.1 GeV, 8-50), weighted; h_ex3_c<c>: same for data-like pairs with |dphi| >= 7pi/8 (pT,2 of l2).
//   h_mode_c<c>: reco cell (i*15+j of m1, m2) x mode; h_rm_ns_c<c> / h_pass_ns_c<c>: cell, without the spike cut.
//   Own Poisson inputs (unweighted, every selected event once): h_caljets_{unm,all} (percentile x pT, 200 x 0.5 GeV, accepted jets not
//     truth-matched / all) and h_calevt (events per percentile), the format of subleading_eff.C.
// Task B, response bookkeeping (dijet_pair_matching_v3.C, thresholds of the jet10 samples: truth 7 / 7 GeV):
//   truth pair: truth jets 0 and 1 (hardest two), both >= 7 GeV, in the acceptance (truth eta, same vertex), |dphi| > 7pi/8.
//   reco pair: the respM pair. Fill: truth pair and reco pair, the reco legs are the matches of truth jets 0 and 1 (either order).
//   h_tr_c<c>: truth flat (i*15+j) x reco flat for Fill; h_fake_c<c>: reco flat of Fake and FakeMiss; h_miss_c<c>: truth flat of Miss
//   and FakeMiss; h_res_c<c>: truth pT x reco / truth of every matched accepted jet; h_resF_c<c>: same for the two Fill legs.
// Inputs : <filelist> overlay trees of ONE sample; <tlo_sample> its LO edge; <scale>; N_k of the three samples.
// Output : <outfile>; h_nevt (0 read, 1 selected, 2 truth leading >= 10, 3 respM pair, 4 spike-cut respM pairs).
//   root -l -b -q 'overlay_eff_fill_v2.C+("files.list","out.root",1.37,1520000,1520000,1520000,-1,21)'
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TH3D.h>
#include <TMath.h>
#include <TSystem.h>
#include <TTree.h>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

int overlay_eff_fill_v2( const std::string & filelist, const std::string & outfile, const double scale = 1.37,
                         const double n10 = 1520000, const double n20 = 1520000, const double n30 = 1520000,
                         const Long64_t maxevents = -1, const double tlo_sample = 0.0 )
{
    const int k_nb = 15, k_nc = 4, k_ncell = k_nb * k_nb, k_nmode = 6;
    const double k_alpha = 1.19951, k_r = 0.3, k_match = 0.225, k_pi = TMath::Pi(), k_dphicut = 7.0 * TMath::Pi() / 8.0;
    const double k_reco_min = 8.0, k_truth_min = 7.0;
    const double k_lo[ 3 ] = { 10, 21, 30 }, k_xs[ 3 ] = { 3.997e-6, 6.218e-8, 2.505e-9 }, k_n[ 3 ] = { n10, n20, n30 };
    std::vector< double > ptb( k_nb + 1 );
    for ( int i = 0; i <= k_nb; ++i ) ptb[ i ] = 7.0 * std::pow( k_alpha, i );
    const double k_lead = ptb[ 7 ], k_sub = ptb[ 1 ], k_max = ptb[ 13 ];   // 25.01, 8.40, 74.50 GeV (binning_AA.config)
    const double maxratio = gSystem -> Getenv( "CC_MAXRATIO" ) ? atof( gSystem -> Getenv( "CC_MAXRATIO" ) ) : 2.5;
    auto accept = [ k_r ]( const float eta, const float z )
    {
        const float az[ 3 ] = { 130.23, 170.299, 301.683 }, rr[ 3 ] = { 93.5, 127.503, 225.87 };
        float lo = -999, hi = 999;
        for ( int i = 0; i < 3; ++i )
        {
            lo = std::max( lo, static_cast< float >( std::asinh( ( -az[ i ] - z ) / rr[ i ] ) ) );
            hi = std::min( hi, static_cast< float >( std::asinh( ( az[ i ] - z ) / rr[ i ] ) ) );
        }
        return eta >= lo + k_r && eta <= hi - k_r;
    };
    auto dphi = [ k_pi ]( double a, double b )
    {
        double d = std::fabs( a - b );
        while ( d > 2 * k_pi ) d -= 2 * k_pi;
        return d > k_pi ? 2 * k_pi - d : d;
    };
    auto ptbin = [ & ]( double pt )
    {
        if ( pt < ptb[ 0 ] ) return -1;
        for ( int i = 0; i < k_nb; ++i ) if ( pt < ptb[ i + 1 ] ) return i;
        return k_nb - 1;
    };
    auto lrow = [ & ]( double pt ) { return pt < ptb[ 8 ] ? 0 : ( pt < ptb[ 9 ] ? 1 : ( pt < ptb[ 10 ] ? 2 : 3 ) ); };
    auto weight = [ & ]( double tlead )
    {
        double l = 0;
        for ( int k = 0; k < 3; ++k ) if ( tlead >= k_lo[ k ] ) l += k_n[ k ] / k_xs[ k ];
        return l > 0 ? ( k_n[ 2 ] / k_xs[ 2 ] ) / l : 0.0;
    };

    auto * fout = TFile::Open( outfile.c_str(), "RECREATE" );
    if ( !fout || fout -> IsZombie() )
    {
        std::cout << "ERROR: overlay_eff_fill_v2 cannot write " << outfile << std::endl;
        return 1;
    }
    const double rowb[ 5 ] = { 0, 1, 2, 3, 4 };
    std::vector< double > pctb( 101 ), fineb( 421 );
    for ( int i = 0; i <= 100; ++i ) pctb[ i ] = i;
    for ( int i = 0; i <= 420; ++i ) fineb[ i ] = 8.0 + 0.1 * i;
    TH3D * h_rm3[ k_nc ], * h_pass3[ k_nc ], * h_ex3[ k_nc ];
    TH2D * h_mode[ k_nc ], * h_tr[ k_nc ], * h_res[ k_nc ], * h_resF[ k_nc ];
    TH1D * h_rmns[ k_nc ], * h_passns[ k_nc ], * h_fake[ k_nc ], * h_miss[ k_nc ];
    for ( int c = 0; c < k_nc; ++c )
    {
        h_rm3[ c ] = new TH3D( Form( "h_rm3_c%d", c ), ";centrality [%];leading row;p_{T,2} [GeV]", 100, pctb.data(), 4, rowb, 420, fineb.data() );
        h_pass3[ c ] = new TH3D( Form( "h_pass3_c%d", c ), ";centrality [%];leading row;p_{T,2} [GeV]", 100, pctb.data(), 4, rowb, 420, fineb.data() );
        h_ex3[ c ] = new TH3D( Form( "h_ex3_c%d", c ), ";centrality [%];leading row;p_{T,2} [GeV]", 100, pctb.data(), 4, rowb, 420, fineb.data() );
        h_mode[ c ] = new TH2D( Form( "h_mode_c%d", c ), ";reco cell i*15+j;mode", k_ncell, 0, k_ncell, k_nmode, 0, k_nmode );
        h_rmns[ c ] = new TH1D( Form( "h_rm_ns_c%d", c ), ";reco cell;respM pairs (no spike cut)", k_ncell, 0, k_ncell );
        h_passns[ c ] = new TH1D( Form( "h_pass_ns_c%d", c ), ";reco cell;mode-0 pairs (no spike cut)", k_ncell, 0, k_ncell );
        h_tr[ c ] = new TH2D( Form( "h_tr_c%d", c ), ";truth cell i*15+j;reco cell i*15+j", k_ncell, 0, k_ncell, k_ncell, 0, k_ncell );
        h_fake[ c ] = new TH1D( Form( "h_fake_c%d", c ), ";reco cell;fake pairs", k_ncell, 0, k_ncell );
        h_miss[ c ] = new TH1D( Form( "h_miss_c%d", c ), ";truth cell;missed pairs", k_ncell, 0, k_ncell );
        h_res[ c ] = new TH2D( Form( "h_res_c%d", c ), ";p_{T}^{truth} [GeV];p_{T}^{reco} / p_{T}^{truth}", 60, 5, 65, 200, 0, 2 );
        h_resF[ c ] = new TH2D( Form( "h_resF_c%d", c ), ";p_{T}^{truth} [GeV];p_{T}^{reco} / p_{T}^{truth}", 60, 5, 65, 200, 0, 2 );
        for ( TH1 * h : std::vector< TH1 * >{ h_rm3[ c ], h_pass3[ c ], h_ex3[ c ], h_mode[ c ], h_rmns[ c ], h_passns[ c ], h_tr[ c ], h_fake[ c ], h_miss[ c ], h_res[ c ], h_resF[ c ] } ) h -> Sumw2();
    }
    auto * h_cj_unm = new TH2D( "h_caljets_unm", ";centrality [%];p_{T} [GeV]", 100, 0, 100, 200, 0, 100 );
    auto * h_cj_all = new TH2D( "h_caljets_all", ";centrality [%];p_{T} [GeV]", 100, 0, 100, 200, 0, 100 );
    auto * h_cevt = new TH1D( "h_calevt", ";centrality [%];events", 100, 0, 100 );
    auto * h_nevt = new TH1D( "h_nevt", ";;entries", 5, 0, 5 );
    auto * h_tlead = new TH1D( "h_tlead", ";truth leading p_{T} [GeV];selected events", 100, 0, 100 );

    std::ifstream in( filelist );
    std::string fn;
    Long64_t nread = 0;
    while ( std::getline( in, fn ) )
    {
        if ( fn.empty() ) continue;
        auto * f = TFile::Open( fn.c_str() );
        auto * t = f && !f -> IsZombie() ? static_cast< TTree * >( f -> Get( "T" ) ) : nullptr;
        if ( !t )
        {
            std::cout << "ERROR: overlay_eff_fill_v2 no tree in " << fn << std::endl;
            return 1;
        }
        float zvtx = 0;
        int is_mb = 0, cent_bin = 0;
        std::vector< float > * jpt = nullptr, * jeta = nullptr, * jphi = nullptr, * je = nullptr, * tpt = nullptr, * teta = nullptr, * tphi = nullptr;
        t -> SetBranchStatus( "*", 0 );
        auto on = [ & ]( const char * n, void * p )
        {
            t -> SetBranchStatus( n, 1 );
            t -> SetBranchAddress( n, p );
        };
        on( "zvtx", &zvtx );
        on( "is_minbias", &is_mb );
        on( "cent_bin", &cent_bin );
        on( "jet_rhonf_r03_pt", &jpt );
        on( "jet_rhonf_r03_eta", &jeta );
        on( "jet_rhonf_r03_phi", &jphi );
        on( "jet_rhonf_r03_e", &je );
        on( "jet_truth_r03_pt", &tpt );
        on( "jet_truth_r03_eta", &teta );
        on( "jet_truth_r03_phi", &tphi );
        const Long64_t n = t -> GetEntries();
        for ( Long64_t e = 0; e < n; ++e )
        {
            if ( maxevents >= 0 && nread >= maxevents ) break;
            t -> GetEntry( e );
            ++nread;
            h_nevt -> Fill( 0.5 );
            if ( !is_mb || std::fabs( zvtx ) >= 60 || cent_bin < 0 || cent_bin >= 90 ) continue;
            h_nevt -> Fill( 1.5 );
            const int c = cent_bin < 10 ? 0 : ( cent_bin < 30 ? 1 : ( cent_bin < 50 ? 2 : 3 ) );
            const double pct = cent_bin + 0.5;
            // truth jets sorted in pT
            std::vector< int > tord( tpt -> size() );
            for ( size_t k = 0; k < tord.size(); ++k ) tord[ k ] = k;
            std::sort( tord.begin(), tord.end(), [ & ]( int a, int b ) { return ( *tpt )[ a ] > ( *tpt )[ b ]; } );
            const double tlead = tord.empty() ? 0.0 : ( *tpt )[ tord[ 0 ] ];
            h_tlead -> Fill( tlead );
            // matching on all reco jets with E > 0, greedy in truth pT
            std::vector< int > jmatch( jpt -> size(), -1 ), tmatch( tpt -> size(), -1 );
            for ( const int ti : tord )
            {
                int best = -1;
                double bd = k_match;
                for ( size_t k = 0; k < jpt -> size(); ++k )
                {
                    if ( jmatch[ k ] >= 0 || ( *je )[ k ] <= 0 ) continue;
                    const double d = std::hypot( ( *jeta )[ k ] - ( *teta )[ ti ], dphi( ( *jphi )[ k ], ( *tphi )[ ti ] ) );
                    if ( d < bd )
                    {
                        bd = d;
                        best = k;
                    }
                }
                if ( best >= 0 )
                {
                    jmatch[ best ] = ti;
                    tmatch[ ti ] = best;
                }
            }
            // accepted reco jets (scaled pT >= 8 GeV), sorted
            std::vector< int > good;
            bool over = false;
            for ( size_t k = 0; k < jpt -> size(); ++k )
            {
                if ( ( *je )[ k ] <= 0 || !accept( ( *jeta )[ k ], zvtx ) ) continue;
                const double p = scale * ( *jpt )[ k ];
                if ( p < k_reco_min ) continue;
                if ( p >= k_max ) over = true;
                good.push_back( k );
                h_cj_all -> Fill( pct, p );
                if ( jmatch[ k ] < 0 ) h_cj_unm -> Fill( pct, p );
            }
            h_cevt -> Fill( pct );
            std::sort( good.begin(), good.end(), [ & ]( int a, int b ) { return ( *jpt )[ a ] > ( *jpt )[ b ]; } );
            const double w = weight( tlead );
            if ( !( w > 0 ) || tlead < tlo_sample ) continue;
            h_nevt -> Fill( 2.5 );
            // single-jet response of every matched accepted jet
            for ( const int k : good ) if ( jmatch[ k ] >= 0 ) h_res[ c ] -> Fill( ( *tpt )[ jmatch[ k ] ], scale * ( *jpt )[ k ] / ( *tpt )[ jmatch[ k ] ], w );
            // respM pair: the two hardest matched accepted jets
            int m1 = -1, m2 = -1;
            for ( const int k : good )
            {
                if ( jmatch[ k ] < 0 ) continue;
                if ( m1 < 0 ) m1 = k;
                else if ( m2 < 0 ) m2 = k;
            }
            const auto P = [ & ]( int k ) { return scale * ( *jpt )[ k ]; };
            const bool hasM = m1 >= 0 && m2 >= 0 && P( m1 ) >= k_lead && P( m1 ) < k_max && P( m2 ) >= k_sub && dphi( ( *jphi )[ m1 ], ( *jphi )[ m2 ] ) >= k_dphicut;
            const int l1 = good.size() > 0 ? good[ 0 ] : -1, l2 = good.size() > 1 ? good[ 1 ] : -1;
            const double plead = l1 >= 0 ? P( l1 ) : 0.0;
            const bool spike = maxratio > 0 && plead > maxratio * tlead;
            // truth pair
            bool hasT = false;
            int tcell = -1;
            if ( tord.size() >= 2 )
            {
                const int t0 = tord[ 0 ], t1 = tord[ 1 ];
                hasT = ( *tpt )[ t0 ] >= k_truth_min && ( *tpt )[ t1 ] >= k_truth_min && accept( ( *teta )[ t0 ], zvtx ) && accept( ( *teta )[ t1 ], zvtx )
                       && dphi( ( *tphi )[ t0 ], ( *tphi )[ t1 ] ) > k_dphicut;
                if ( hasT )
                {
                    const int ti = ptbin( ( *tpt )[ t0 ] ), tj = ptbin( ( *tpt )[ t1 ] );
                    tcell = ( ti < 0 || tj < 0 ) ? -1 : ti * k_nb + tj;
                    if ( tcell < 0 ) hasT = false;
                }
            }
            if ( hasM )
            {
                const int cell = ptbin( P( m1 ) ) * k_nb + ptbin( P( m2 ) );
                int mode = 0;
                if ( over ) mode = 1;
                else if ( l1 != m1 ) mode = 3;
                else if ( l2 != m2 ) mode = jmatch[ l2 ] >= 0 ? 4 : 5;
                h_rmns[ c ] -> Fill( cell + 0.5, w );
                if ( mode == 0 ) h_passns[ c ] -> Fill( cell + 0.5, w );
                if ( !spike )
                {
                    h_nevt -> Fill( 3.5 );
                    h_mode[ c ] -> Fill( cell + 0.5, mode + 0.5, w );
                    h_rm3[ c ] -> Fill( pct, lrow( P( m1 ) ) + 0.5, P( m2 ), w );
                    if ( mode == 0 ) h_pass3[ c ] -> Fill( pct, lrow( P( m1 ) ) + 0.5, P( m2 ), w );
                }
                else
                {
                    h_nevt -> Fill( 4.5 );
                }
            }
            if ( !spike && !over && l1 >= 0 && l2 >= 0 && P( l1 ) >= k_lead && P( l2 ) >= k_sub && dphi( ( *jphi )[ l1 ], ( *jphi )[ l2 ] ) >= k_dphicut )
            {
                h_ex3[ c ] -> Fill( pct, lrow( P( l1 ) ) + 0.5, P( l2 ), w );
            }
            // response categories (no spike cut, as the response)
            const int t0 = tord.size() > 0 ? tord[ 0 ] : -1, t1 = tord.size() > 1 ? tord[ 1 ] : -1;
            const bool same = hasM && hasT && ( ( jmatch[ m1 ] == t0 && jmatch[ m2 ] == t1 ) || ( jmatch[ m1 ] == t1 && jmatch[ m2 ] == t0 ) );
            const int rcell = hasM ? ptbin( P( m1 ) ) * k_nb + ptbin( P( m2 ) ) : -1;
            if ( same )
            {
                h_tr[ c ] -> Fill( tcell + 0.5, rcell + 0.5, w );
                h_resF[ c ] -> Fill( ( *tpt )[ jmatch[ m1 ] ], P( m1 ) / ( *tpt )[ jmatch[ m1 ] ], w );
                h_resF[ c ] -> Fill( ( *tpt )[ jmatch[ m2 ] ], P( m2 ) / ( *tpt )[ jmatch[ m2 ] ], w );
            }
            else
            {
                if ( hasM ) h_fake[ c ] -> Fill( rcell + 0.5, w );
                if ( hasT ) h_miss[ c ] -> Fill( tcell + 0.5, w );
            }
        }
        f -> Close();
        if ( maxevents >= 0 && nread >= maxevents ) break;
    }
    fout -> cd();
    fout -> Write();
    std::cout << "OK overlay_eff_fill_v2: read " << nread << ", selected " << h_nevt -> GetBinContent( 2 ) << ", truth leading >= 10 " << h_nevt -> GetBinContent( 3 )
              << ", respM " << h_nevt -> GetBinContent( 4 ) << " (+ " << h_nevt -> GetBinContent( 5 ) << " spike) -> " << outfile << std::endl;
    fout -> Close();
    return 0;
}

#endif
