// PPG-14 copy (2026-12-21) of ppg14/macros/preprocessing/matching/alljet_pairs_v1.C (= desk condor_mirror/alljet_pairs_v1.C), code unchanged.
// Input here: the full matched tree of sim_match_calib_v2.C (the final matcher, condor/analysis/mirror_final_v1.sh).
// alljet_pairs_v1.C (desk work-sphnxuser03, 2026-12-16; Tanner: "Try the mirrored response through the full unfolding chain"):
// pair tree of the MIRRORED (all-jet) response, branch-compatible with dijet_pair_matching_v3.C so that createResponse_exclusive_AA.cxx
// reads it unchanged, plus dphi_region. Input: the full matched tree of sim_match_calib_v3.C (all reco jets, matched or not).
//   reco pair  = the two highest-pT reco jets with the DATA selection (makeUnfoldingHists.C): pT >= 8 GeV, E >= 0, unsubtracted E >= 0,
//                jet_accept_eta; an event with an accepted jet at or above the last reco edge (74.5 GeV) has no reco pair (the data drop it);
//                leading >= 17.38 GeV. Matching status is NOT used.
//   dphi_region of the reco pair: 1 window (dphi > 7pi/8 = bins 29-32 of the data histogram), 2 sideband (bins 9-26 of 32 = 0.785-2.553 rad,
//                the bins makeUnfoldingHists.C integrates for the level), 0 otherwise. createResponse (DESK_ALLJET_RFILE)
//                weights region 1 by +1 and region 2 by -r(class, reco pT2 bin), the data's combinatoric rule applied to the simulation.
//   truth pair = the two hardest truth jets, both jet_accept_eta, dphi > 7pi/8, pT1 > 7 GeV, pT2 >= 3.38 GeV; createResponse turns a truth
//                pair outside its truth axis into "no truth pair" (Fill -> Fake, Miss -> skipped).
//   category   0 Fill = truth pair and reco pair in region 1 or 2; 1 Miss = truth pair, no reco pair in region 1 or 2; 2 Fake = no truth pair,
//                reco pair in region 1 or 2; nothing else is written.
//   Spike cut (as comb_closure_fill_v7/v8): an event with reco pT1 > 2.5 x truth-leading pT is dropped (low pT-hat events whose leading reco
//   jet is a UE fluctuation, single-event weight spikes). jet5 (jet5only = 1): as filter_jet5_pairs.C, rows with truth leading >= 10.0717 GeV
//   and Fake rows are dropped.
// Output: tree T with the branches createResponse reads (cent zvrtx sumeT psi2 dpsi2 category reco_pair truth_pt1 truth_pt2 truth_lead_pt
//   reco_pt1 reco_pt2 truth_match_idx1 truth_match_idx2 truth_phi1 truth_phi2) + is_minbias, event_id, dphi_region, truth_in_acc, reco_in_acc.
//   root -l -b -q 'alljet_pairs_v1.C+("matched.root","excl.root",0)'
#ifndef _ALLJET_PAIRS_V1_C_
#define _ALLJET_PAIRS_V1_C_

#include <TFile.h>
#include <TMath.h>
#include <TTree.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>
#include <vector>

int alljet_pairs_v1( const std::string & infile = "matched.root", const std::string & outfile = "excl.root", const int jet5only = 0 )
{
    const double PI = TMath::Pi();
    const float reco_min = 8.0F, reco_lead = 17.38F, reco_max = 74.4965F, truth_pt1 = 7.0F, truth_pt2 = 3.3813F, maxratio = 2.5F, jet5max = 10.0717F;
    auto * f = TFile::Open( infile.c_str() );
    if( !f || f -> IsZombie() ) { std::cout << "ERROR: cannot open " << infile << std::endl; return 1; }
    auto * t = (TTree *) f -> Get( "T" );
    if( !t ) { std::cout << "ERROR: no tree T in " << infile << std::endl; return 1; }
    t -> SetBranchStatus( "*", 0 );
    int event_id = -1, cent = -1, is_minbias = 0; float zvrtx = 0, sumeT = 0, psi2 = -999;
    std::vector< float > * tpt = nullptr, * teta = nullptr, * tphi = nullptr, * jpt = nullptr, * jE = nullptr, * juE = nullptr, * jeta = nullptr, * jphi = nullptr;
    std::vector< int > * tacc = nullptr, * jacc = nullptr, * trm = nullptr;
    auto on = [ t ]( const char * n, void * a ) { t -> SetBranchStatus( n, 1 ); t -> SetBranchAddress( n, a ); };
    on( "event_id", &event_id ); on( "cent", &cent ); on( "is_minbias", &is_minbias ); on( "zvrtx", &zvrtx ); on( "sumeT", &sumeT ); on( "psi2", &psi2 );
    on( "truth_jet_pT", &tpt ); on( "truth_jet_eta", &teta ); on( "truth_jet_phi", &tphi ); on( "truth_jet_accept_eta", &tacc ); on( "truth_jet_reco_match_idx", &trm );
    on( "jet_pT", &jpt ); on( "jet_E", &jE ); on( "jet_unsub_E", &juE ); on( "jet_eta", &jeta ); on( "jet_phi", &jphi ); on( "jet_accept_eta", &jacc );

    TFile * fo = TFile::Open( outfile.c_str(), "RECREATE" );
    if( !fo || fo -> IsZombie() ) { std::cout << "ERROR: cannot create " << outfile << std::endl; return 1; }
    auto * to = new TTree( "T", "all-jet (mirrored) dijet pairs" );
    int o_event_id, o_cent, o_minbias, o_category, o_reco_pair, o_truth_in_acc, o_reco_in_acc, o_region, o_tm1, o_tm2;
    float o_zvrtx, o_sumeT, o_psi2, o_dpsi2, o_tpt1, o_tpt2, o_teta1, o_teta2, o_tphi1, o_tphi2, o_tlead, o_rpt1, o_rpt2, o_rdphi;
    to -> Branch( "event_id", &o_event_id, "event_id/I" ); to -> Branch( "cent", &o_cent, "cent/I" ); to -> Branch( "is_minbias", &o_minbias, "is_minbias/I" );
    to -> Branch( "zvrtx", &o_zvrtx, "zvrtx/F" ); to -> Branch( "sumeT", &o_sumeT, "sumeT/F" ); to -> Branch( "psi2", &o_psi2, "psi2/F" ); to -> Branch( "dpsi2", &o_dpsi2, "dpsi2/F" );
    to -> Branch( "truth_lead_pt", &o_tlead, "truth_lead_pt/F" ); to -> Branch( "category", &o_category, "category/I" );
    to -> Branch( "truth_in_acc", &o_truth_in_acc, "truth_in_acc/I" ); to -> Branch( "reco_pair", &o_reco_pair, "reco_pair/I" ); to -> Branch( "reco_in_acc", &o_reco_in_acc, "reco_in_acc/I" );
    to -> Branch( "truth_pt1", &o_tpt1, "truth_pt1/F" ); to -> Branch( "truth_eta1", &o_teta1, "truth_eta1/F" ); to -> Branch( "truth_phi1", &o_tphi1, "truth_phi1/F" );
    to -> Branch( "truth_pt2", &o_tpt2, "truth_pt2/F" ); to -> Branch( "truth_eta2", &o_teta2, "truth_eta2/F" ); to -> Branch( "truth_phi2", &o_tphi2, "truth_phi2/F" );
    to -> Branch( "truth_match_idx1", &o_tm1, "truth_match_idx1/I" ); to -> Branch( "truth_match_idx2", &o_tm2, "truth_match_idx2/I" );
    to -> Branch( "reco_pt1", &o_rpt1, "reco_pt1/F" ); to -> Branch( "reco_pt2", &o_rpt2, "reco_pt2/F" ); to -> Branch( "reco_dphi", &o_rdphi, "reco_dphi/F" );
    to -> Branch( "dphi_region", &o_region, "dphi_region/I" );

    auto dphi = [ & ]( double a, double b ) { double d = std::fmod( std::fabs( a - b ), 2 * PI ); return d > PI ? 2 * PI - d : d; };
    long n_in = 0, n_spike = 0, n_fill = 0, n_miss = 0, n_fake = 0, n_win = 0, n_sb = 0;
    std::vector< int > good, tord;
    for( Long64_t ie = 0; ie < t -> GetEntries(); ++ie )
    {
        t -> GetEntry( ie ); ++n_in;
        // truth: two hardest truth jets
        tord.resize( tpt -> size() ); for( size_t k = 0; k < tord.size(); ++k ) tord[ k ] = k;
        std::sort( tord.begin(), tord.end(), [ & ]( int a, int b ) { return tpt -> at( a ) > tpt -> at( b ); } );
        const float tlead = tord.empty() ? -999.F : tpt -> at( tord[ 0 ] );
        bool tpair = false; int t0 = -1, t1 = -1;
        if( tord.size() >= 2 )
        {
            t0 = tord[ 0 ]; t1 = tord[ 1 ];
            tpair = tacc -> at( t0 ) == 1 && tacc -> at( t1 ) == 1 && tpt -> at( t0 ) > truth_pt1 && tpt -> at( t1 ) >= truth_pt2 && dphi( tphi -> at( t0 ), tphi -> at( t1 ) ) > 7 * PI / 8;
        }
        if( jet5only && !( tlead < jet5max ) ) continue;
        // reco: the data's exclusive pair from all jets
        good.clear(); bool bad = false;
        for( size_t k = 0; k < jpt -> size(); ++k )
        {
            if( jpt -> at( k ) < reco_min || jE -> at( k ) < 0 || juE -> at( k ) < 0 || jacc -> at( k ) != 1 ) continue;
            if( jpt -> at( k ) >= reco_max ) { bad = true; continue; }
            good.push_back( k );
        }
        std::sort( good.begin(), good.end(), [ & ]( int a, int b ) { return jpt -> at( a ) > jpt -> at( b ); } );
        int region = 0; bool rpair = false; int l1 = -1, l2 = -1; double rd = -999;
        if( !bad && good.size() >= 2 && jpt -> at( good[ 0 ] ) >= reco_lead )
        {
            l1 = good[ 0 ]; l2 = good[ 1 ]; rpair = true;
            if( tlead > 0 && jpt -> at( l1 ) > maxratio * tlead ) { ++n_spike; continue; }   // spike cut: drop the event
            rd = dphi( jphi -> at( l1 ), jphi -> at( l2 ) );
            region = rd > 7 * PI / 8 ? 1 : ( ( rd >= 8 * PI / 32 && rd < 26 * PI / 32 ) ? 2 : 0 );   // the data histogram: 32 bins, sideband bins 9-26
        }
        int cat = -1;
        if( tpair ) cat = ( region > 0 ) ? 0 : 1;
        else if( region > 0 && !jet5only ) cat = 2;
        if( cat < 0 ) continue;
        o_event_id = event_id; o_cent = cent; o_minbias = is_minbias; o_zvrtx = zvrtx; o_sumeT = sumeT; o_psi2 = psi2;
        o_tlead = tlead; o_category = cat; o_truth_in_acc = tpair ? 1 : 0; o_reco_pair = rpair ? 1 : 0; o_reco_in_acc = region > 0 ? 1 : 0; o_region = region;
        o_tpt1 = tpair ? tpt -> at( t0 ) : -999.F; o_tpt2 = tpair ? tpt -> at( t1 ) : -999.F;
        o_teta1 = t0 >= 0 ? teta -> at( t0 ) : -999.F; o_teta2 = t1 >= 0 ? teta -> at( t1 ) : -999.F;
        o_tphi1 = t0 >= 0 ? tphi -> at( t0 ) : -999.F; o_tphi2 = t1 >= 0 ? tphi -> at( t1 ) : -999.F;
        o_tm1 = t0 >= 0 ? trm -> at( t0 ) : -1; o_tm2 = t1 >= 0 ? trm -> at( t1 ) : -1;
        { double d = t0 >= 0 && psi2 > -900 ? std::fmod( std::fabs( tphi -> at( t0 ) - psi2 ), PI ) : 0; if( d > PI / 2 ) d = PI - d; o_dpsi2 = d; }
        o_rpt1 = rpair ? jpt -> at( l1 ) : -999.F; o_rpt2 = rpair ? jpt -> at( l2 ) : -999.F; o_rdphi = rd;
        to -> Fill();
        if( cat == 0 ) ++n_fill; else if( cat == 1 ) ++n_miss; else ++n_fake;
        if( region == 1 ) ++n_win; else if( region == 2 ) ++n_sb;
    }
    fo -> cd(); to -> Write(); fo -> Close();
    std::cout << "alljet_pairs_v1: events " << n_in << ", spike-cut " << n_spike << "; rows Fill " << n_fill << " Miss " << n_miss << " Fake " << n_fake
              << " (window " << n_win << ", sideband " << n_sb << ")" << ( jet5only ? " [jet5 filter]" : "" ) << std::endl;
    std::cout << "wrote " << outfile << std::endl;
    return 0;
}
#endif
