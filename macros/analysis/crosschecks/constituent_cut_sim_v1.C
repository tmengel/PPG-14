#ifndef _CONSTITUENT_CUT_SIM_V1_C_
#define _CONSTITUENT_CUT_SIM_V1_C_
// constituent_cut_sim_v1.C (2026-12-29): feasibility look at a jet-level "constituent" requirement against underlying-event (UE)
// fluctuation jets, embedded simulation. One sample per call, on the matched tree of sim_match_calib_v2.C made with the arguments
// of the final_v2 response (mask_eff_sim_v1.sh). Event selection, sample weights, class weighting (class cut x z-vertex x sum-E_T
// reweight, CC_CENTMODE 3) and spike cut (CC_MAXRATIO, default 2.5) are those of mask_eff_fill_v1.C.
// The stored trees have no tower arrays (AnaTreev3 set_save_towers is off in every production), so the only "constituent"
// variables available are the jet-level ones (subtracted jet 4-vector and layer fractions):
//   v0 f_EM = jet_cemcfrac, v1 f_IH = jet_ihcalfrac, v2 f_OH = 1 - f_EM - f_IH, v3 max(f_EM, f_IH, f_OH),
//   v4 m / pT = sign(m^2) sqrt(|m^2|) / pT_raw, m^2 = E^2 - (pT_raw cosh eta)^2 of the subtracted jet (E = jet_E, pT_raw = jet_raw_pT).
// Jets: accepted (pT >= reco_min, E >= 0, unsub E >= 0, jet_accept_eta == 1), jet pT = the response pT (jet_pT).
// Classes of a reco jet: truth partner pT (jet_truth_match_idx -> truth_jet_pT); unmatched -> filled at truth pT = -1.5 (first truth bin, [-2, -1)).
// Output (per class c, variable v):
//   h_jet_c<c>_v<v>   TH3 (variable, truth partner pT [-2, 48) GeV, reco bin index of the config): all accepted jets of the event.
//   h_sub_c<c>_v<v>   TH3 (variable, reco bin of l2, region): sub-leading jet l2 of the data-like exclusive pair (two hardest accepted
//                     jets, l1 in [reco_lead, max bin), l2 >= reco_sub, no accepted jet above the max bin); region 0 window
//                     (|dphi| >= 7pi/8) with truth(l2) >= 7 GeV, 1 window other (unmatched or truth < 7), 2 / 3 the same for the
//                     sideband 0.8 <= |dphi| <= 2.5.
//   h_pair_c<c>       TH3 (cut configuration, mode, category): pair yields with a cut on the jets. Configuration q = v * 42 + d * 21 + k
//                     (d = 0: keep var >= x_k, d = 1: keep var <= x_k; x_k = 0.05 k for v0-v3, -0.5 + 0.075 k for v4), q = 210 no cut.
//                     Mode 0: cut on jets below reco_lead only (sub-leading candidates), mode 1: on all jets. Jets failing the cut are
//                     removed before the pairs are formed. Categories: response pair (two hardest truth-matched accepted jets with E >= 0,
//                     l1 window, l2 >= reco_sub, |dphi| >= 7pi/8; dijet_pair_matching.C): 0 Fill (legs = truth jets 0 and 1 of an accepted
//                     truth dijet: pT > 14 / 7 GeV, truth_jet_accept_eta, |dphi| > 7pi/8), 1 Fake (no truth dijet), 2 FakeMiss (truth
//                     dijet, other legs); data-like exclusive pair in the window: 3 legs = truth jets 0 and 1, 4 both legs matched to
//                     truth >= 7 GeV otherwise, 5 a leg unmatched or matched to truth < 7 GeV; 6 data-like pair in the sideband.
// Run: root -l -b -q 'constituent_cut_sim_v1.C+("matched.root","jet10e","binning_AA.config","nevents.txt","rwdir","out.root",-1)'

#include <read_binning.h>

#include <TEnv.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH3D.h>
#include <TMath.h>
#include <TSystem.h>
#include <TTree.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>

int constituent_cut_sim_v1( const std::string & infile      = "matched.root",
                            const std::string & sample      = "jet10e",
                            const std::string & config      = "binning_AA.config",
                            const std::string & neventsfile = "nevents.txt",
                            const std::string & rwdir       = ".",
                            const std::string & outfile     = "constituent_cut_sim.root",
                            const long maxev                = -1 )
{
    read_binning rb( config.c_str() );
    const int nbins = rb.get_nbins();
    float ipt_bins[ 64 ]; rb.get_pt_bins( ipt_bins );
    const int ncls = rb.get_number_centrality_bins();
    const float reco_lead = rb.get_reco_leading_cut(), reco_sub = rb.get_reco_subleading_cut(), reco_min = rb.get_reco_pt_min_cut();
    const int max_reco_bin = rb.get_maximum_reco_bin(), lead_bin0 = rb.get_reco_leading_bin();
    const double vtx_cut = rb.get_vtx_cut();
    float cedge[ 16 ]; rb.get_centrality_bins( cedge );
    std::cout << "reco cuts " << reco_lead << " / " << reco_sub << ", jet min " << reco_min << ", leading bins " << lead_bin0 << " .. " << max_reco_bin - 1
              << " (max " << ipt_bins[ max_reco_bin ] << "), classes " << ncls << std::endl;
    std::cout << "CC_CENTMODE 3: class cut x z-vertex x sum-E_T reweight" << std::endl;

    // ---- sample weights (mask_eff_fill_v1.C) ----
    const int ns = rb.get_n_samples(), iref = rb.get_sample_ref();
    std::vector< double > nev( ns ), cs( ns ), smax( ns, -1. ); std::vector< float > sb( ns + 1 );
    std::vector< std::vector< std::array< double, 3 > > > turnon( ns );
    int isample = -1;
    {
        std::string dir = neventsfile.substr( 0, neventsfile.find_last_of( '/' ) );
        if ( neventsfile.find( '/' ) == std::string::npos ) dir = ".";
        for ( int k = 0; k < ns; ++k ) { nev[ k ] = rb.get_n_events( k, dir ); cs[ k ] = rb.get_xsec( k ); if ( rb.get_sample_name( k ) == sample ) isample = k; }
        for ( int k = 0; k <= ns; ++k ) sb[ k ] = rb.get_sample_boundary( k );
        auto split = []( const std::string & s, char c ) { std::vector< std::string > o; std::string cur; for ( char ch : s ) { if ( ch == c ) { o.push_back( cur ); cur.clear(); } else cur += ch; } if ( !cur.empty() ) o.push_back( cur ); return o; };
        TEnv env( config.c_str() );
        for ( const auto & it : split( env.GetValue( "SAMPLE_MAX", "" ), ',' ) ) { auto f = split( it, ':' ); if ( f.size() == 2 ) for ( int k = 0; k < ns; ++k ) if ( rb.get_sample_name( k ) == f[ 0 ] ) smax[ k ] = atof( f[ 1 ].c_str() ); }
        for ( const auto & it : split( env.GetValue( "SAMPLE_TURNON", "" ), ',' ) ) { auto f = split( it, ':' ); if ( f.size() == 4 ) for ( int k = 0; k < ns; ++k ) if ( rb.get_sample_name( k ) == f[ 0 ] ) turnon[ k ].push_back( { atof( f[ 1 ].c_str() ), atof( f[ 2 ].c_str() ), atof( f[ 3 ].c_str() ) } ); }
    }
    if ( isample < 0 ) { std::cout << "ERROR: sample " << sample << " not in SAMPLES" << std::endl; return 1; }
    for ( int k = 0; k < ns; ++k ) if ( !( nev[ k ] > 0 ) ) { std::cout << "ERROR: no event count for " << rb.get_sample_name( k ) << std::endl; return 1; }
    auto s_eff = [&]( int k, float pt ) { for ( const auto & t : turnon[ k ] ) if ( pt >= t[ 0 ] && pt < t[ 1 ] ) return t[ 2 ]; return 1.0; };
    auto in_window = [&]( float pt ) { return sb[ isample ] > 0 && pt >= sb[ isample ] && pt < sb[ ns ] && ( smax[ isample ] < 0 || pt < smax[ isample ] ); };
    auto sample_weight = [&]( float pt )
    {
        double lumi = 0; for ( int k = 0; k < ns; ++k ) if ( sb[ k ] > 0 && pt >= sb[ k ] && ( smax[ k ] < 0 || pt < smax[ k ] ) ) lumi += s_eff( k, pt ) * nev[ k ] / cs[ k ];
        return lumi > 0 ? ( nev[ iref ] / cs[ iref ] ) / lumi : 0.0;
    };
    std::cout << "sample " << sample << " (" << isample << "), window from " << sb[ isample ] << ", N = " << nev[ isample ] << std::endl;

    // ---- per-class reweights ----
    std::vector< TH1D * > h_vtx( ncls, nullptr ), h_se( ncls, nullptr );
    for ( int c = 0; c < ncls; ++c )
    {
        TFile fv( Form( "%s/vertex/vertex_reweight_AA_cent_%d_r03_nominal.root", rwdir.c_str(), c ) ), fs( Form( "%s/sumeT/sumeT_reweight_AA_cent_%d_r03_nominal.root", rwdir.c_str(), c ) );
        if ( fv.IsZombie() || fs.IsZombie() || !fv.Get( "h_mbd_reweight" ) || !fs.Get( "h_sumeT_reweight" ) ) { std::cout << "ERROR: reweight files of class " << c << " in " << rwdir << std::endl; return 1; }
        h_vtx[ c ] = (TH1D *) fv.Get( "h_mbd_reweight" ) -> Clone( Form( "rw_vtx_%d", c ) ); h_vtx[ c ] -> SetDirectory( nullptr );
        h_se[ c ] = (TH1D *) fs.Get( "h_sumeT_reweight" ) -> Clone( Form( "rw_se_%d", c ) ); h_se[ c ] -> SetDirectory( nullptr );
    }

    auto * f = TFile::Open( infile.c_str() );
    if ( !f || f -> IsZombie() ) { std::cout << "ERROR: cannot open " << infile << std::endl; return 1; }
    auto * t = (TTree *) f -> Get( "T" );
    if ( !t ) { std::cout << "ERROR: no tree T in " << infile << std::endl; return 1; }
    t -> SetBranchStatus( "*", 0 );
    float zvrtx = 0, sumeT = 0; int cent = -1;
    std::vector< float > *tpt = nullptr, *teta = nullptr, *tphi = nullptr, *jpt = nullptr, *jraw = nullptr, *jE = nullptr, *juE = nullptr, *jeta = nullptr, *jphi = nullptr;
    std::vector< float > *jem = nullptr, *jih = nullptr;
    std::vector< int > *tacc = nullptr, *jacc = nullptr, *jtm = nullptr;
    auto on = [t]( const char * n, void * a ) { t -> SetBranchStatus( n, 1 ); t -> SetBranchAddress( n, a ); };
    on( "zvrtx", &zvrtx ); on( "sumeT", &sumeT ); on( "cent", &cent );
    on( "truth_jet_pT", &tpt ); on( "truth_jet_eta", &teta ); on( "truth_jet_phi", &tphi ); on( "truth_jet_accept_eta", &tacc );
    on( "jet_pT", &jpt ); on( "jet_raw_pT", &jraw ); on( "jet_E", &jE ); on( "jet_unsub_E", &juE ); on( "jet_eta", &jeta ); on( "jet_phi", &jphi );
    on( "jet_cemcfrac", &jem ); on( "jet_ihcalfrac", &jih ); on( "jet_accept_eta", &jacc ); on( "jet_truth_match_idx", &jtm );

    TFile * fout = TFile::Open( outfile.c_str(), "RECREATE" );
    if ( !fout || fout -> IsZombie() ) { std::cout << "ERROR: cannot create " << outfile << std::endl; return 1; }
    const int nvar = 5, nthr = 21, ncfg = nvar * 2 * nthr + 1, nocut = ncfg - 1, ncat = 7;
    const double vlo[ nvar ] = { -0.5, -0.5, -0.5, -0.5, -1.5 }, vhi[ nvar ] = { 1.5, 1.5, 1.5, 1.5, 1.5 };
    const int vnb[ nvar ] = { 80, 80, 80, 80, 60 };
    const char * vtit[ nvar ] = { "f_{EM}", "f_{IH}", "f_{OH}", "max layer fraction", "m / p_{T}" };
    auto thr = [&]( int v, int k ) { return v < 4 ? 0.05 * k : -0.5 + 0.075 * k; };
    std::vector< std::array< TH3D *, nvar > > h_jet( ncls ), h_sub( ncls );
    std::vector< TH3D * > h_pair( ncls, nullptr );
    for ( int c = 0; c < ncls; ++c )
    {
        for ( int v = 0; v < nvar; ++v )
        {
            h_jet[ c ][ v ] = new TH3D( Form( "h_jet_c%d_v%d", c, v ), Form( ";%s;truth partner p_{T} [GeV];reco bin", vtit[ v ] ), vnb[ v ], vlo[ v ], vhi[ v ], 50, -2, 48, nbins, 0, nbins );
            h_sub[ c ][ v ] = new TH3D( Form( "h_sub_c%d_v%d", c, v ), Form( ";%s;reco bin of l_{2};region", vtit[ v ] ), vnb[ v ], vlo[ v ], vhi[ v ], nbins, 0, nbins, 4, 0, 4 );
            h_jet[ c ][ v ] -> Sumw2(); h_sub[ c ][ v ] -> Sumw2();
        }
        h_pair[ c ] = new TH3D( Form( "h_pair_c%d", c ), ";cut configuration;mode;category", ncfg, 0, ncfg, 2, 0, 2, ncat, 0, ncat );
        h_pair[ c ] -> Sumw2();
    }
    TH1D * h_nev = new TH1D( "h_nev", "events read, in window, selected;;", 3, 0, 3 );
    const double maxratio = gSystem -> Getenv( "CC_MAXRATIO" ) ? atof( gSystem -> Getenv( "CC_MAXRATIO" ) ) : 2.5;
    std::cout << "spike cut: pT,1 / truth leading <= " << maxratio << ( maxratio > 0 ? "" : " (off)" ) << std::endl;

    auto ptbin = [&]( float pt ) { for ( int ib = 0; ib < nbins; ++ib ) if ( pt >= ipt_bins[ ib ] && pt < ipt_bins[ ib + 1 ] ) return ib; return nbins; };
    auto dphi_of = []( float a, float b ) { double d = std::fabs( a - b ); if ( d > TMath::Pi() ) d = 2 * TMath::Pi() - d; return d; };
    const double k_dphi = 7.0 * TMath::Pi() / 8.0, k_sb_lo = 0.8, k_sb_hi = 2.5, k_truth_sub = 7.0;

    const long nent = ( maxev > 0 && maxev < t -> GetEntries() ) ? maxev : t -> GetEntries();
    std::vector< double > wc( ncls );
    std::vector< std::array< double, nvar > > var;
    for ( long ie = 0; ie < nent; ++ie )
    {
        t -> GetEntry( ie );
        h_nev -> Fill( 0.5 );
        if ( std::fabs( zvrtx ) > vtx_cut ) continue;
        float tlead = -1;
        for ( const auto & p : *tpt ) tlead = std::max( tlead, p );
        if ( !in_window( tlead ) ) continue;
        h_nev -> Fill( 1.5 );
        const double ws = sample_weight( tlead );
        bool any = false;
        for ( int c = 0; c < ncls; ++c )
        {
            wc[ c ] = 0;
            if ( !( cent >= cedge[ c ] && cent < cedge[ c + 1 ] ) ) continue;
            const int bv = h_vtx[ c ] -> FindBin( zvrtx ), bs = h_se[ c ] -> FindBin( sumeT );
            if ( bv < 1 || bv > h_vtx[ c ] -> GetNbinsX() || bs < 1 || bs > h_se[ c ] -> GetNbinsX() ) continue;
            wc[ c ] = ws * std::max( 0.0, h_vtx[ c ] -> GetBinContent( bv ) ) * std::max( 0.0, h_se[ c ] -> GetBinContent( bs ) );
            if ( wc[ c ] > 0 ) any = true;
        }
        if ( !any ) continue;
        // truth dijet: truth jets 0 and 1 in pT order (dijet_pair_matching.C)
        std::vector< int > tord( tpt -> size() ); std::iota( tord.begin(), tord.end(), 0 );
        std::sort( tord.begin(), tord.end(), [&]( int a, int b ) { return tpt -> at( a ) > tpt -> at( b ); } );
        const int t0 = tord.size() > 0 ? tord[ 0 ] : -1, t1 = tord.size() > 1 ? tord[ 1 ] : -1;
        const bool tcand = t1 >= 0 && tpt -> at( t0 ) > 14.0 && tpt -> at( t1 ) > 7.0 && tacc -> at( t0 ) == 1 && tacc -> at( t1 ) == 1
                           && dphi_of( tphi -> at( t0 ), tphi -> at( t1 ) ) > k_dphi;
        auto is_tpair = [&]( int a, int b ) { const int ta = jtm -> at( a ), tb = jtm -> at( b ); return tcand && ( ( ta == t0 && tb == t1 ) || ( ta == t1 && tb == t0 ) ); };
        auto tpart = [&]( int k ) { const int ti = jtm -> at( k ); return ( ti >= 0 && ti < (int) tpt -> size() ) ? tpt -> at( ti ) : -1.f; };
        // jet variables
        const int nj = jpt -> size();
        var.assign( nj, {} );
        for ( int k = 0; k < nj; ++k )
        {
            const double em = jem -> at( k ), ih = jih -> at( k ), oh = 1.0 - em - ih;
            const double pr = jraw -> at( k ), pz = pr * std::sinh( jeta -> at( k ) ), e = jE -> at( k );
            const double m2 = e * e - pr * pr - pz * pz;
            var[ k ] = { em, ih, oh, std::max( em, std::max( ih, oh ) ), pr > 0 ? ( m2 >= 0 ? 1. : -1. ) * std::sqrt( std::fabs( m2 ) ) / pr : 0. };
        }
        // data-like accepted jets and the response jets
        std::vector< int > good, resp; bool bad = false;
        for ( int k = 0; k < nj; ++k )
        {
            if ( jpt -> at( k ) < reco_min || jE -> at( k ) < 0 || jacc -> at( k ) != 1 ) continue;
            if ( jtm -> at( k ) >= 0 ) resp.push_back( k );
            if ( juE -> at( k ) < 0 ) continue;
            if ( jpt -> at( k ) >= ipt_bins[ max_reco_bin ] ) bad = true;
            good.push_back( k );
        }
        auto bypt = [&]( int a, int b ) { return jpt -> at( a ) > jpt -> at( b ); };
        std::sort( good.begin(), good.end(), bypt ); std::sort( resp.begin(), resp.end(), bypt );
        const float plead = !good.empty() ? jpt -> at( good[ 0 ] ) : ( !resp.empty() ? jpt -> at( resp[ 0 ] ) : 0.f );
        if ( maxratio > 0 && plead > maxratio * tlead ) continue;
        h_nev -> Fill( 2.5 );
        // jet-level distributions
        for ( const auto & k : good )
        {
            const int ib = ptbin( jpt -> at( k ) );
            if ( ib >= nbins ) continue;
            const float tp = tpart( k );
            for ( int c = 0; c < ncls; ++c )
            {
                if ( !( wc[ c ] > 0 ) ) continue;
                for ( int v = 0; v < nvar; ++v ) h_jet[ c ][ v ] -> Fill( var[ k ][ v ], tp < 0 ? -1.5 : std::min( 47.9f, tp ), ib + 0.5, wc[ c ] );
            }
        }
        // sub-leading jet of the uncut data-like pair
        if ( !bad && good.size() >= 2 && jpt -> at( good[ 0 ] ) >= reco_lead && ptbin( jpt -> at( good[ 0 ] ) ) < max_reco_bin && jpt -> at( good[ 1 ] ) >= reco_sub )
        {
            const int l1 = good[ 0 ], l2 = good[ 1 ];
            const double d = dphi_of( jphi -> at( l1 ), jphi -> at( l2 ) );
            const int reg = d >= k_dphi ? 0 : ( d >= k_sb_lo && d <= k_sb_hi ? 2 : -1 );
            if ( reg >= 0 )
            {
                const int r = reg + ( tpart( l2 ) >= k_truth_sub ? 0 : 1 );
                for ( int c = 0; c < ncls; ++c )
                {
                    if ( !( wc[ c ] > 0 ) ) continue;
                    for ( int v = 0; v < nvar; ++v ) h_sub[ c ][ v ] -> Fill( var[ l2 ][ v ], ptbin( jpt -> at( l2 ) ) + 0.5, r + 0.5, wc[ c ] );
                }
            }
        }
        // pair yields for every cut configuration and mode
        auto passes = [&]( int k, int q, int mode )
        {
            if ( q == nocut ) return true;
            if ( mode == 0 && jpt -> at( k ) >= reco_lead ) return true;
            const int v = q / ( 2 * nthr ), d = ( q / nthr ) % 2, kk = q % nthr;
            return d == 0 ? var[ k ][ v ] >= thr( v, kk ) : var[ k ][ v ] <= thr( v, kk );
        };
        for ( int q = 0; q < ncfg; ++q )
        {
            for ( int mode = 0; mode < 2; ++mode )
            {
                if ( q == nocut && mode == 1 ) continue;
                std::vector< int > cat;
                // response pair
                int m1 = -1, m2 = -1;
                for ( const auto & k : resp ) { if ( !passes( k, q, mode ) ) continue; if ( m1 < 0 ) m1 = k; else { m2 = k; break; } }
                if ( m2 >= 0 && jpt -> at( m1 ) >= reco_lead && ptbin( jpt -> at( m1 ) ) < max_reco_bin && jpt -> at( m2 ) >= reco_sub && dphi_of( jphi -> at( m1 ), jphi -> at( m2 ) ) >= k_dphi )
                {
                    cat.push_back( !tcand ? 1 : ( is_tpair( m1, m2 ) ? 0 : 2 ) );
                }
                // data-like pair
                if ( !bad )
                {
                    int l1 = -1, l2 = -1;
                    for ( const auto & k : good ) { if ( !passes( k, q, mode ) ) continue; if ( l1 < 0 ) l1 = k; else { l2 = k; break; } }
                    if ( l2 >= 0 && jpt -> at( l1 ) >= reco_lead && ptbin( jpt -> at( l1 ) ) < max_reco_bin && jpt -> at( l2 ) >= reco_sub )
                    {
                        const double d = dphi_of( jphi -> at( l1 ), jphi -> at( l2 ) );
                        if ( d >= k_dphi ) cat.push_back( is_tpair( l1, l2 ) ? 3 : ( ( tpart( l1 ) >= k_truth_sub && tpart( l2 ) >= k_truth_sub ) ? 4 : 5 ) );
                        else if ( d >= k_sb_lo && d <= k_sb_hi ) cat.push_back( 6 );
                    }
                }
                for ( const auto & ca : cat )
                {
                    for ( int c = 0; c < ncls; ++c ) if ( wc[ c ] > 0 ) h_pair[ c ] -> Fill( q + 0.5, mode + 0.5, ca + 0.5, wc[ c ] );
                }
            }
        }
    }
    std::cout << "events read " << h_nev -> GetBinContent( 1 ) << ", in window " << h_nev -> GetBinContent( 2 ) << ", selected " << h_nev -> GetBinContent( 3 ) << std::endl;
    fout -> cd(); fout -> Write(); fout -> Close();
    std::cout << "Wrote " << outfile << std::endl;
    return 0;
}
#endif
