// v2 (ppg14 CEO, 2026-12-17; Tanner: "The p+p results will need to be re-unfolded from Dans tree", "same binning"): v1 with the
// resolution term of the A2W_AAJES_IS nominal. jer_file / jer_hist (new last arguments, both non-empty): sigma = content of the
// histogram (D. Lis, JERSmear_dlis_2026-12-09.root, h_jer_smear_r03_EMfracJES_{nominal,sysup,sysdown}) at the TRUTH pT of the matched
// truth jet (unmatched: at the calibrated reco pT), first / last bin outside the axis, as in sim_match_calib_v13desk.C. jer_sigma is
// then ignored. Empty: v1 exactly. No residual Au+Au JES and no UE term (p+p).
//   root -l -b -q 'pp_to_pairs_v2.C+("in.root","out.root",0.0,20,-1,7.0,17.38,"JERSmear_dlis_2026-12-09.root","h_jer_smear_r03_EMfracJES_nominal")'
// p+p cross check (ppg14 lead 26, 2026-12-15; Tanner: "Reprocess the pp trees Dan pointed to with the same unfold machinery- just
// not cent or sum et reweighing or Ue jer"): one p+p simulation tree of D. Lis (read only, tree "ttree", R = 0.3 branches *_3)
// -> a pair tree "T" in the format createResponse_exclusive_v3_AA.cxx reads, so that the response and unfolding macros of the
// Au+Au chain run unchanged.
// What is done as in the nominal Au+Au matching (sim_match_calib_v3.C -> dijet_pair_matching_v3.C):
//   truth jets in pT order; reco jets (EM-fraction calibrated pT, finite, >= 5 GeV) in pT order; each truth jet takes the first
//   unused reco jet within dR <= 0.225; flat resolution term: pT_smeared = pT + d x pT_truth (matched) or pT (1 + d) (unmatched),
//   d from a Gaussian of width jer_sigma truncated at +-0.5, seeded per event; jets re-ranked in smeared pT;
//   truth candidate = truth jets 0 and 1, accepted when pT1 > truth_lead, pT2 > 7, both in the eta acceptance, delta phi > 7 pi / 8;
//   reco candidate = the two hardest matched reco jets in the eta acceptance with E > 0 and pT > 7, leading > reco_lead,
//   delta phi >= 7 pi / 8; category 0 fill (reco pair = matches of truth jets 0 and 1), 1 miss, 2 fake, 5 fake + miss.
// What differs, because it is p+p: no UE term; cent = 5 (class 0 as stand-in) and sumeT = 500 for every event, so that the
//   centrality and sum-E_T weights of the response macro are constants; psi2 = dpsi2 = 0.
// Event selection: mbd_hit == 1, MBD vertex defined, |z| < 60 cm. The trigger bit of the simulation (D. Lis: bit 22) is NOT asked.
// truth_lead_pt = the hardest R = 0.4 truth jet (truth_jet_pt_4), the variable D. Lis stitches his samples on.
// jer_sigma: 0.060 default order of the CEO (flat JER 6 % on the simulation); 0 = no smearing. Never an in-situ factor here.
// His trees are ana.583 / calo001 / MDC2 run 28, not the tags of this analysis.
//   root -l -b -q 'pp_to_pairs_v2.C+("in.root","out.root",0.060,20,-1)'
#ifndef _PP_TO_PAIRS_V2_C_
#define _PP_TO_PAIRS_V2_C_

#include <TFile.h>
#include <TH1.h>
#include <TMath.h>
#include <TRandom3.h>
#include <TTree.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>

int pp_to_pairs_v2( const std::string & infile, const std::string & outfile, const double jer_sigma = 0.060, const int sample_id = 0, const long maxev = -1,
                    const float truth_lead = 7.0, const float reco_lead = 17.38, const std::string & jer_file = "", const std::string & jer_hist = "" )
{
    const float k_max_dr = 0.225, k_min_dphi = 7.0 * TMath::Pi() / 8.0, k_sub = 7.0, k_R = 0.3;
    auto calc_dphi = []( float a, float b ) { float d = std::fabs( a - b ); if ( d > TMath::Pi() ) d = 2 * TMath::Pi() - d; return d; };
    auto accept_eta = []( float eta, float z, float R )
    {
        const float az[3] = { 130.23, 170.299, 301.683 }, rr[3] = { 93.5, 127.503, 225.87 }; float lo = -999, hi = 999;
        for ( int i = 0; i < 3; ++i ) { lo = std::max( lo, (float) std::asinh( ( -az[i] - z ) / rr[i] ) ); hi = std::min( hi, (float) std::asinh( ( az[i] - z ) / rr[i] ) ); }
        return eta >= lo + R && eta <= hi - R;
    };

    TH1 * h_jer = nullptr;
    if ( !jer_file.empty() )
    {
        auto * fj = TFile::Open( jer_file.c_str(), "READ" );
        auto * hj = ( fj && !fj -> IsZombie() ) ? dynamic_cast< TH1 * >( fj -> Get( jer_hist.c_str() ) ) : nullptr;
        if ( !hj ) { std::cout << "ERROR: no histogram " << jer_hist << " in " << jer_file << std::endl; return 1; }
        h_jer = (TH1 *) hj -> Clone( "h_jer_term" ); h_jer -> SetDirectory( nullptr ); fj -> Close();
        std::cout << "  resolution term " << jer_hist << " of " << jer_file << std::endl;
    }
    auto sigma_of = [&]( double pt ) -> double
    {
        if ( !h_jer ) return jer_sigma;
        return h_jer -> GetBinContent( std::min( h_jer -> GetNbinsX(), std::max( 1, h_jer -> GetXaxis() -> FindFixBin( pt ) ) ) );
    };

    auto * f = TFile::Open( infile.c_str(), "READ" );
    if ( !f || f -> IsZombie() ) { std::cout << "ERROR: cannot open " << infile << std::endl; return 1; }
    auto * t = (TTree *) f -> Get( "ttree" );
    if ( !t ) { std::cout << "ERROR: no ttree in " << infile << std::endl; return 1; }
    std::vector< float > * t4 = nullptr, * tpt = nullptr, * teta = nullptr, * tphi = nullptr, * rpt = nullptr, * re = nullptr, * reta = nullptr, * rphi = nullptr;
    float vz = 0; int mbd_hit = 0;
    t -> SetBranchStatus( "*", 0 );
    auto on = [t]( const char * n, void * a ) { if ( !t -> GetBranch( n ) ) { std::cout << "ERROR: missing branch " << n << std::endl; return false; } t -> SetBranchStatus( n, 1 ); t -> SetBranchAddress( n, a ); return true; };
    if ( !( on( "truth_jet_pt_4", &t4 ) && on( "truth_jet_pt_3", &tpt ) && on( "truth_jet_eta_3", &teta ) && on( "truth_jet_phi_3", &tphi ) && on( "jet_pt_emcalib_3", &rpt )
            && on( "jet_e_3", &re ) && on( "jet_eta_3", &reta ) && on( "jet_phi_3", &rphi ) && on( "mbd_vertex_z", &vz ) && on( "mbd_hit", &mbd_hit ) ) ) return 1;

    auto * fo = TFile::Open( outfile.c_str(), "RECREATE" );
    if ( !fo || fo -> IsZombie() ) { std::cout << "ERROR: cannot write " << outfile << std::endl; return 1; }
    auto * to = new TTree( "T", Form( "p+p pair tree (pp_to_pairs_v2.C), JER %s", h_jer ? jer_hist.c_str() : Form( "flat %.4f", jer_sigma ) ) );
    int o_cent = 5, o_category = 0, o_reco_pair = 0, o_m1 = -1, o_m2 = -1, o_event = 0;
    float o_z = 0, o_sumeT = 500, o_psi2 = 0, o_dpsi2 = 0, o_tl = 0, o_tp1 = 0, o_tp2 = 0, o_tf1 = 0, o_tf2 = 0, o_rp1 = 0, o_rp2 = 0, o_rdphi = 0, o_tdphi = 0;
    to -> Branch( "event_id", &o_event, "event_id/I" ); to -> Branch( "cent", &o_cent, "cent/I" ); to -> Branch( "zvrtx", &o_z, "zvrtx/F" ); to -> Branch( "sumeT", &o_sumeT, "sumeT/F" );
    to -> Branch( "psi2", &o_psi2, "psi2/F" ); to -> Branch( "dpsi2", &o_dpsi2, "dpsi2/F" ); to -> Branch( "truth_lead_pt", &o_tl, "truth_lead_pt/F" );
    to -> Branch( "category", &o_category, "category/I" ); to -> Branch( "reco_pair", &o_reco_pair, "reco_pair/I" );
    to -> Branch( "truth_pt1", &o_tp1, "truth_pt1/F" ); to -> Branch( "truth_pt2", &o_tp2, "truth_pt2/F" ); to -> Branch( "truth_phi1", &o_tf1, "truth_phi1/F" ); to -> Branch( "truth_phi2", &o_tf2, "truth_phi2/F" );
    to -> Branch( "truth_dphi", &o_tdphi, "truth_dphi/F" ); to -> Branch( "truth_match_idx1", &o_m1, "truth_match_idx1/I" ); to -> Branch( "truth_match_idx2", &o_m2, "truth_match_idx2/I" );
    to -> Branch( "reco_pt1", &o_rp1, "reco_pt1/F" ); to -> Branch( "reco_pt2", &o_rp2, "reco_pt2/F" ); to -> Branch( "reco_dphi", &o_rdphi, "reco_dphi/F" );

    TRandom3 rng; const double k_trunc = 0.5;
    auto smear_draw = [&]( double sg ) -> double
    {
        if ( !( sg > 0 ) ) return 0.0;
        const double hi = TMath::Freq( k_trunc / sg ); double u = ( 1.0 - hi ) + rng.Rndm() * ( 2.0 * hi - 1.0 );
        if ( u <= 0.0 ) u = 1e-16; if ( u >= 1.0 ) u = 1.0 - 1e-16;
        return sg * TMath::NormQuantile( u );
    };

    const long n = maxev > 0 ? std::min( (Long64_t) maxev, t -> GetEntries() ) : t -> GetEntries();
    long n_sel = 0, n_cat[6] = { 0, 0, 0, 0, 0, 0 };
    for ( long i = 0; i < n; ++i )
    {
        t -> GetEntry( i );
        if ( i % 1000000 == 0 ) std::cout << "  " << i << " / " << n << std::endl;
        if ( mbd_hit != 1 || !std::isfinite( vz ) || vz < -998 || std::fabs( vz ) > 60.0 ) continue;
        ++n_sel;
        const int nt = tpt -> size();
        std::vector< int > it( nt ); std::iota( it.begin(), it.end(), 0 );
        std::sort( it.begin(), it.end(), [&]( int a, int b ) { return tpt -> at( a ) > tpt -> at( b ); } );
        std::vector< int > ir;
        for ( size_t k = 0; k < rpt -> size(); ++k ) if ( std::isfinite( rpt -> at( k ) ) && rpt -> at( k ) >= 5.0 ) ir.push_back( k );
        std::sort( ir.begin(), ir.end(), [&]( int a, int b ) { return rpt -> at( a ) > rpt -> at( b ); } );
        const int nr = ir.size();
        // truth -> reco, first unused reco jet (calibrated-pT order) inside the radius
        std::vector< int > t2r( nt, -1 ), r2t( nr, -1 );
        for ( int a = 0; a < nt; ++a ) for ( int b = 0; b < nr; ++b )
        {
            if ( r2t[b] >= 0 ) continue;
            if ( std::hypot( teta -> at( it[a] ) - reta -> at( ir[b] ), calc_dphi( tphi -> at( it[a] ), rphi -> at( ir[b] ) ) ) > k_max_dr ) continue;
            t2r[a] = b; r2t[b] = a; break;
        }
        rng.SetSeed( 1u + ( ( (unsigned int) sample_id * 1000003u ) ^ ( (unsigned int) i * 2654435761u ) ) );
        std::vector< float > rsm( nr );
        for ( int b = 0; b < nr; ++b ) { const double d = smear_draw( sigma_of( r2t[b] >= 0 ? tpt -> at( it[r2t[b]] ) : rpt -> at( ir[b] ) ) ); rsm[b] = r2t[b] >= 0 ? rpt -> at( ir[b] ) + d * tpt -> at( it[r2t[b]] ) : rpt -> at( ir[b] ) * ( 1.0 + d ); }

        // truth candidate: truth jets 0 and 1
        bool has_t = false; float tdphi = -999;
        if ( nt >= 2 )
        {
            tdphi = calc_dphi( tphi -> at( it[0] ), tphi -> at( it[1] ) );
            has_t = tpt -> at( it[0] ) > truth_lead && tpt -> at( it[1] ) > k_sub && accept_eta( teta -> at( it[0] ), vz, k_R ) && accept_eta( teta -> at( it[1] ), vz, k_R ) && tdphi > k_min_dphi;
        }
        // reco candidate: the two hardest matched, accepted reco jets in smeared pT
        std::vector< int > ord;
        for ( int b = 0; b < nr; ++b ) if ( r2t[b] >= 0 && re -> at( ir[b] ) > 0 && rsm[b] > k_sub && accept_eta( reta -> at( ir[b] ), vz, k_R ) ) ord.push_back( b );
        std::stable_sort( ord.begin(), ord.end(), [&]( int a, int b ) { return rsm[a] > rsm[b]; } );
        bool pair = false, has_r = false; float rdphi = -999;
        if ( ord.size() >= 2 && rsm[ord[0]] > reco_lead ) { pair = true; rdphi = calc_dphi( rphi -> at( ir[ord[0]] ), rphi -> at( ir[ord[1]] ) ); has_r = rdphi >= k_min_dphi; }
        if ( !has_t && !has_r ) continue;
        const bool is_truth_pair = has_t && has_r && ( ( r2t[ord[0]] == 0 && r2t[ord[1]] == 1 ) || ( r2t[ord[0]] == 1 && r2t[ord[1]] == 0 ) );
        o_category = has_t ? ( has_r ? ( is_truth_pair ? 0 : 5 ) : 1 ) : 2;
        ++n_cat[o_category];
        o_event = (int) i; o_z = vz; o_reco_pair = ( pair && has_r ) ? 1 : 0;
        o_tl = -999; for ( const auto & p : * t4 ) o_tl = std::max( o_tl, p );
        if ( nt >= 2 ) { o_tp1 = tpt -> at( it[0] ); o_tp2 = tpt -> at( it[1] ); o_tf1 = tphi -> at( it[0] ); o_tf2 = tphi -> at( it[1] ); o_tdphi = tdphi; o_m1 = t2r[0]; o_m2 = t2r[1]; }
        else { o_tp1 = o_tp2 = o_tf1 = o_tf2 = o_tdphi = -999; o_m1 = o_m2 = -1; }
        if ( o_reco_pair ) { o_rp1 = rsm[ord[0]]; o_rp2 = rsm[ord[1]]; o_rdphi = rdphi; } else { o_rp1 = o_rp2 = o_rdphi = -999; }
        to -> Fill();
    }
    fo -> cd(); to -> Write(); fo -> Close();
    std::cout << "PP_PAIRS " << outfile << " entries read " << n << " selected " << n_sel << " fill " << n_cat[0] << " miss " << n_cat[1] << " fake " << n_cat[2] << " fake+miss " << n_cat[5] << " (tree entries of the input, the normalisation D. Lis uses: " << t -> GetEntries() << ")" << std::endl;
    return 0;
}

#endif
