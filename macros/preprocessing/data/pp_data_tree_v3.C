// v3 (ppg14 CEO, 2026-12-17; Tanner approved "Run p+p with the data pT shifted by +-2.6 %"): v2 with a last argument scale (default 1) that
// multiplies the data jet pT after the in-situ division, for the JES variation of the p+p reference (1.026, 0.974). Nothing else changed.
// v2 (ppg14 CEO, 2026-12-17; Tanner: "The p+p results will need to be re-unfolded from Dans tree", "same binning"): v1 with the in-situ
// factor of the A2W_AAJES_IS nominal, pT / 0.9311 (jes_insitu_v3.root), instead of 0.935. Nothing else changed.
// p+p cross check (ppg14 lead 26, 2026-12-15): the p+p dijet skim of D. Lis (read only, tree "ttree", R = 0.3 branches *_3)
// -> a tree "T" in the format the Au+Au data stage (makeUnfoldingHists_v3.C and its p+p copy) reads.
// Event selection as in his unfoldXJ.cxx / dijetfinder.cc: jet trigger (gl1_scaled bit 18 or 34), mbd_hit == 1, MBD vertex
//   defined, timing |calib_lead_time| < 6 and |calib_lead_time - calib_delta_time| < 3. The vertex cut is left to the data stage.
// Jets: jet_pT = EM-fraction calibrated pT (jet_pt_emcalib_3), divided by the in-situ factor 0.9311 when insitu = 1 (data only;
//   the factor is never multiplied and never applied to simulation); jets with a non-finite pT are dropped.
// Stand-ins so that the Au+Au macros run unchanged: cent = 5 (class 0), sumeT = 500, mbd_untimed = 0, bunch_class = 0,
//   jet_unsub_pT = jet_pT and jet_unsub_E = jet_E (no underlying-event subtraction in p+p),
//   jet_accept_eta = the z-dependent eta acceptance of this analysis (R = 0.3), from the MBD vertex.
// His trees are ana.583 / calo001, not the tags of this analysis.
//   root -l -b -q 'pp_data_tree_v3.C+("in.root","out.root",1,-1,1.026)'
#ifndef _PP_DATA_TREE_V3_C_
#define _PP_DATA_TREE_V3_C_

#include <TFile.h>
#include <TTree.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>
#include <vector>

int pp_data_tree_v3( const std::string & infile, const std::string & outfile, const int insitu = 1, const long maxev = -1, const double scale = 1.0 )
{
    const double k_insitu = 0.9311;
    auto accept_eta = []( float eta, float z, float R )
    {
        const float az[3] = { 130.23, 170.299, 301.683 }, rr[3] = { 93.5, 127.503, 225.87 }; float lo = -999, hi = 999;
        for ( int i = 0; i < 3; ++i ) { lo = std::max( lo, (float) std::asinh( ( -az[i] - z ) / rr[i] ) ); hi = std::min( hi, (float) std::asinh( ( az[i] - z ) / rr[i] ) ); }
        return eta >= lo + R && eta <= hi - R;
    };
    auto * f = TFile::Open( infile.c_str(), "READ" );
    if ( !f || f -> IsZombie() ) { std::cout << "ERROR: cannot open " << infile << std::endl; return 1; }
    auto * t = (TTree *) f -> Get( "ttree" );
    if ( !t ) { std::cout << "ERROR: no ttree in " << infile << std::endl; return 1; }
    std::vector< float > * rpt = nullptr, * re = nullptr, * reta = nullptr, * rphi = nullptr;
    float vz = 0, lead_time = 0, delta_time = 0; int mbd_hit = 0, run = 0; ULong64_t gl1 = 0;
    t -> SetBranchStatus( "*", 0 );
    auto on = [t]( const char * n, void * a ) { if ( !t -> GetBranch( n ) ) { std::cout << "ERROR: missing branch " << n << std::endl; return false; } t -> SetBranchStatus( n, 1 ); t -> SetBranchAddress( n, a ); return true; };
    if ( !( on( "jet_pt_emcalib_3", &rpt ) && on( "jet_e_3", &re ) && on( "jet_eta_3", &reta ) && on( "jet_phi_3", &rphi ) && on( "mbd_vertex_z", &vz ) && on( "mbd_hit", &mbd_hit )
            && on( "calib_lead_time", &lead_time ) && on( "calib_delta_time", &delta_time ) && on( "gl1_scaled", &gl1 ) && on( "runnumber", &run ) ) ) return 1;

    auto * fo = TFile::Open( outfile.c_str(), "RECREATE" );
    if ( !fo || fo -> IsZombie() ) { std::cout << "ERROR: cannot write " << outfile << std::endl; return 1; }
    auto * to = new TTree( "T", Form( "p+p data (pp_data_tree_v3.C), in-situ %s", insitu ? "pT / 0.9311" : "off" ) );
    int o_cent = 5, o_untimed = 0, o_bunch = 0; float o_sumeT = 500;
    std::vector< float > o_pt, o_upt, o_e, o_ue, o_eta, o_phi; std::vector< int > o_acc;
    to -> Branch( "runnumber", &run, "runnumber/I" ); to -> Branch( "cent", &o_cent, "cent/I" ); to -> Branch( "zvrtx", &vz, "zvrtx/F" ); to -> Branch( "sumeT", &o_sumeT, "sumeT/F" );
    to -> Branch( "mbd_untimed", &o_untimed, "mbd_untimed/I" ); to -> Branch( "bunch_class", &o_bunch, "bunch_class/I" );
    to -> Branch( "jet_pT", &o_pt ); to -> Branch( "jet_unsub_pT", &o_upt ); to -> Branch( "jet_E", &o_e ); to -> Branch( "jet_unsub_E", &o_ue );
    to -> Branch( "jet_eta", &o_eta ); to -> Branch( "jet_phi", &o_phi ); to -> Branch( "jet_accept_eta", &o_acc );

    const long n = maxev > 0 ? std::min( (Long64_t) maxev, t -> GetEntries() ) : t -> GetEntries();
    long n_trig = 0, n_vtx = 0, n_time = 0;
    for ( long i = 0; i < n; ++i )
    {
        t -> GetEntry( i );
        if ( i % 500000 == 0 ) std::cout << "  " << i << " / " << n << std::endl;
        if ( !( ( ( gl1 >> 18 ) & 0x1 ) || ( ( gl1 >> 34 ) & 0x1 ) ) ) continue;
        ++n_trig;
        if ( mbd_hit != 1 || !std::isfinite( vz ) || vz < -998 ) continue;
        ++n_vtx;
        if ( !( std::fabs( lead_time ) < 6 && std::fabs( lead_time - delta_time ) < 3 ) ) continue;
        ++n_time;
        o_pt.clear(); o_upt.clear(); o_e.clear(); o_ue.clear(); o_eta.clear(); o_phi.clear(); o_acc.clear();
        for ( size_t k = 0; k < rpt -> size(); ++k )
        {
            if ( !std::isfinite( rpt -> at( k ) ) ) continue;
            const float pt = scale * ( insitu ? rpt -> at( k ) / k_insitu : rpt -> at( k ) );
            o_pt.push_back( pt ); o_upt.push_back( pt ); o_e.push_back( re -> at( k ) ); o_ue.push_back( re -> at( k ) );
            o_eta.push_back( reta -> at( k ) ); o_phi.push_back( rphi -> at( k ) ); o_acc.push_back( accept_eta( reta -> at( k ), vz, 0.3 ) ? 1 : 0 );
        }
        to -> Fill();
    }
    fo -> cd(); to -> Write(); fo -> Close();
    std::cout << "PP_DATA " << outfile << " entries read " << n << " trigger " << n_trig << " vertex " << n_vtx << " timing " << n_time << std::endl;
    return 0;
}

#endif
