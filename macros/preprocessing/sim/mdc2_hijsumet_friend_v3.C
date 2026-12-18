// mdc2_hijsumet_friend_v3.C (ppg14 lead 25, 2026-12-13): HIJING-only sum ET friends for the MDC2 jet10 / jet20 / jet30 trees (step 4b of
//   the 12-13 order). v3 of mdc2_hijsumet_friend_v2.C, which had a WRONG KEY (never used for a production): v2 joined on evtseq alone,
//   assuming evtseq unique over run 31. It is not (lead 24, 12-13): in the run-31 MB HIJING production evtseq = 200 x (segment mod 50) + i + 1,
//   so it restarts every 50 segments. v3 joins on (HIJING segment, evtseq) with HIJING segment = MDC2 segment / 2 (checked on
//   mdc2_v4_jet10_00000.root: all 1989 events match the truth vertex exactly with this key, MDC2 segment 2k -> HIJING segment k) and
//   cross-checks every event: |truth_zvtx of T - vtx_z of the truth| < 1 mm, else the file fails. The MDC2 jet samples use HIJING segments
//   0-14999 (MDC2 segment up to 29998), not 10,000 distinct events: the 186 segments of these not embedded in embed_v002 are
//   lists/sim/hijsumet_v1/g4hits_mdc2_extra_segments.list (truth in mdc2_jet_hijtruth_v2/).
//   Truth: hijing_truth_sumet_v2.C; et_truth = et_truth_vtx[1] (Tanner 12-13, "the sum eT of the particles in the towers"), the |eta_p| < 1.1
//   value kept as et_truth_v1. Map (lead 24, map_mb_<mode>_vtx_v3.txt, PPG22 form "# MU p0 p1 p2" / "# SIGMA2 q0 q1 q2"):
//   reco = mu(t) + sqrt(sigma2(t)) * gauss(0, 1), t clamped at 1800 GeV (lead 24). The Gaussian is seeded by (HIJING segment, evtseq),
//   so the same HIJING event gets the same value in every sample and a rerun is identical; the unsmeared mu(t) is written as *_mean.
//   Lead 24 (12-13): both maps give the data-footing E'_T (0.99 / 1.29 / 1.34 x the layer sums), the variable of his weight w(sum ET).
//   map_nom = map_mb_unscaled_vtx_v3.txt (E'_T, with ue_mb_mb_unscaled_weight.txt) -> sumeT_hij_dat, used by B_unscaled; map_alt =
//   map_mb_scaled_vtx_v3.txt (reco sum E_T of the scaled towers, with ue_mb_mb_scaled_weight.txt) -> sumeT_hij_dat_alt, used by B_scaled.
//   The two mean maps agree to 0.01 % (lead 24); the smearings are independent (different seeds). Pair each with the weight of its own set.
//   Inputs : list of MDC2 tree files (mdc2_v4_jetNN_SSSSS.root, tree T), list of truth files (tree H), the two maps, output directory.
//   Output : <outdir>/hijsumet_<input name without "mdc2_v4_">, tree "hij" in T's entry order: segment, event_id, et_truth, et_truth_v1,
//            et_truth_vtx[3], et_truth_lay[3], vtx_z_truth, b, npart, sumeT_hij_dat, sumeT_hij_dat_alt, sumeT_hij_dat_mean, sumeT_hij_dat_alt_mean
//            (names as hijsumet_merge_v2.C, so cand_match_v9.sh reads both). Smeared values clamped at 0.
//   A file with an event without truth is not written (the event list must be complete); written as .tmp and renamed.
//   root -l -b -q 'mdc2_hijsumet_friend_v3.C+("mdc2.list","truth.list","map_nom.txt","map_alt.txt","outdir")'
#ifndef _MDC2_HIJSUMET_FRIEND_V3_C_
#define _MDC2_HIJSUMET_FRIEND_V3_C_

#include <TFile.h>
#include <TChain.h>
#include <TTree.h>
#include <TRandom3.h>
#include <TSystem.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <map>
#include <string>
#include <utility>
#include <vector>

int mdc2_hijsumet_friend_v3( const std::string & mdc2list  = "mdc2.list",
                             const std::string & truthlist = "truth.list",
                             const std::string & map_nom   = "map_nom.txt",
                             const std::string & map_alt   = "map_alt.txt",
                             const std::string & outdir    = "." )
{
    constexpr double k_tmax = 1800.0;   // lead 24: the v3 fit holds up to t = 1800 GeV; t is clamped there
    struct Map { double mu[3] { 0, 0, 0 }; double s2[3] { 0, 0, 0 }; };
    auto read_map = []( const std::string & fn, Map & m ) -> bool
    {
        std::ifstream in( fn ); if ( !in ) { std::cout << "ERROR: cannot read map " << fn << std::endl; return false; }
        std::string l; int got = 0;
        while ( std::getline( in, l ) )
        {
            if ( sscanf( l.c_str(), "# MU %lf %lf %lf", &m.mu[0], &m.mu[1], &m.mu[2] ) == 3 ) got |= 1;
            if ( sscanf( l.c_str(), "# SIGMA2 %lf %lf %lf", &m.s2[0], &m.s2[1], &m.s2[2] ) == 3 ) got |= 2;
        }
        if ( got != 3 ) { std::cout << "ERROR: map " << fn << " lacks the # MU / # SIGMA2 lines" << std::endl; return false; }
        std::cout << "map " << fn << ": mu = " << m.mu[0] << " + " << m.mu[1] << " t + " << m.mu[2] << " t^2, sigma^2 = " << m.s2[0] << " + " << m.s2[1] << " t + " << m.s2[2] << " t^2" << std::endl;
        return true;
    };
    auto mu = [k_tmax]( const Map & m, double t ) { t = std::min( t, k_tmax ); return m.mu[0] + t * ( m.mu[1] + t * m.mu[2] ); };
    auto sig = [k_tmax]( const Map & m, double t ) { t = std::min( t, k_tmax ); return std::sqrt( std::max( 0.0, m.s2[0] + t * ( m.s2[1] + t * m.s2[2] ) ) ); };
    Map msc, mun;
    if ( !read_map( map_nom, msc ) || !read_map( map_alt, mun ) ) return 1;
    TRandom3 rng;

    // truth table keyed by (HIJING segment, evtseq)
    struct Truth { float et, lay[3], b; int npart; float et1, vtx[3], vz; };
    std::map< std::pair< int, int >, Truth > truth;
    {
        TChain h( "H" ); std::ifstream in( truthlist ); std::string l; int nf = 0;
        while ( std::getline( in, l ) ) if ( !l.empty() ) { h.Add( l.c_str() ); ++nf; }
        if ( nf == 0 || h.GetEntries() <= 0 ) { std::cout << "ERROR: no truth in " << truthlist << std::endl; return 1; }
        int seg = 0, evtseq = 0, npart = 0; float et = 0, lay[3] = { 0, 0, 0 }, b = 0, vtx[3] = { 0, 0, 0 }, vz = 0;
        h.SetBranchStatus( "*", 0 );
        for ( const auto & n : { "seg", "evtseq", "npart", "et_truth", "et_truth_lay", "et_truth_vtx", "vtx_z", "b" } ) h.SetBranchStatus( n, 1 );
        h.SetBranchAddress( "seg", &seg ); h.SetBranchAddress( "evtseq", &evtseq ); h.SetBranchAddress( "npart", &npart );
        h.SetBranchAddress( "et_truth", &et ); h.SetBranchAddress( "et_truth_lay", lay ); h.SetBranchAddress( "b", &b );
        h.SetBranchAddress( "et_truth_vtx", vtx ); h.SetBranchAddress( "vtx_z", &vz );
        for ( Long64_t i = 0; i < h.GetEntries(); ++i )
        {
            h.GetEntry( i );
            if ( !truth.emplace( std::make_pair( seg, evtseq ), Truth { vtx[1], { lay[0], lay[1], lay[2] }, b, npart, et, { vtx[0], vtx[1], vtx[2] }, vz } ).second ) { std::cout << "ERROR: duplicate (seg, evtseq) (" << seg << ", " << evtseq << ") in the truth" << std::endl; return 1; }
        }
        std::cout << "truth: " << nf << " files, " << truth.size() << " events" << std::endl;
    }

    gSystem -> Exec( Form( "mkdir -p %s", outdir.c_str() ) );
    std::ifstream in( mdc2list ); std::string fn; int nfile = 0, nfail = 0; long nev = 0;
    while ( std::getline( in, fn ) )
    {
        if ( fn.empty() ) continue;
        ++nfile;
        auto * f = TFile::Open( fn.c_str() );
        if ( !f || f -> IsZombie() ) { std::cout << "ERROR: cannot open " << fn << std::endl; ++nfail; continue; }
        auto * t = (TTree *) f -> Get( "T" );
        if ( !t ) { std::cout << "ERROR: no tree T in " << fn << std::endl; ++nfail; f -> Close(); continue; }
        int segment = 0, event_id = 0; float tzv = 0;
        t -> SetBranchStatus( "*", 0 ); t -> SetBranchStatus( "segment", 1 ); t -> SetBranchStatus( "event_id", 1 ); t -> SetBranchStatus( "truth_zvtx", 1 );
        t -> SetBranchAddress( "segment", &segment ); t -> SetBranchAddress( "event_id", &event_id ); t -> SetBranchAddress( "truth_zvtx", &tzv );
        std::string base = fn.substr( fn.find_last_of( '/' ) + 1 );
        const std::string pfx = "mdc2_v4_";
        if ( base.compare( 0, pfx.size(), pfx ) == 0 ) base = base.substr( pfx.size() );
        const std::string out = outdir + "/hijsumet_" + base;
        auto * fo = TFile::Open( ( out + ".tmp" ).c_str(), "RECREATE" );
        auto * to = new TTree( "hij", "HIJING-only sum ET of the MDC2 event: truth HIJING ET (vtx) mapped and smeared to reco (lead 24 map v3, key (segment / 2, evtseq))" );
        int o_seg = 0, o_evt = 0, o_npart = 0; float o_et = 0, o_lay[3] = { 0, 0, 0 }, o_b = 0, o_sc = 0, o_uns = 0, o_scm = 0, o_unm = 0, o_et1 = 0, o_vtx[3] = { 0, 0, 0 }, o_vz = 0;
        to -> Branch( "segment", &o_seg, "segment/I" ); to -> Branch( "event_id", &o_evt, "event_id/I" );
        to -> Branch( "et_truth", &o_et, "et_truth/F" ); to -> Branch( "et_truth_lay", o_lay, "et_truth_lay[3]/F" );
        to -> Branch( "et_truth_v1", &o_et1, "et_truth_v1/F" ); to -> Branch( "et_truth_vtx", o_vtx, "et_truth_vtx[3]/F" );
        to -> Branch( "vtx_z_truth", &o_vz, "vtx_z_truth/F" ); to -> Branch( "b", &o_b, "b/F" ); to -> Branch( "npart", &o_npart, "npart/I" );
        to -> Branch( "sumeT_hij_dat", &o_sc, "sumeT_hij_dat/F" ); to -> Branch( "sumeT_hij_dat_alt", &o_uns, "sumeT_hij_dat_alt/F" );
        to -> Branch( "sumeT_hij_dat_mean", &o_scm, "sumeT_hij_dat_mean/F" ); to -> Branch( "sumeT_hij_dat_alt_mean", &o_unm, "sumeT_hij_dat_alt_mean/F" );
        bool ok = true;
        for ( Long64_t i = 0; i < t -> GetEntries(); ++i )
        {
            t -> GetEntry( i );
            const int hseg = segment / 2;
            const auto it = truth.find( std::make_pair( hseg, event_id ) );
            if ( it == truth.end() ) { std::cout << "ERROR: " << fn << " entry " << i << " (segment " << segment << ", event " << event_id << ") has no truth" << std::endl; ok = false; break; }
            if ( std::fabs( it -> second.vz - tzv ) > 0.1 ) { std::cout << "ERROR: " << fn << " entry " << i << " (HIJING segment " << hseg << ", event " << event_id << "): vertex " << tzv << " vs truth " << it -> second.vz << std::endl; ok = false; break; }
            o_seg = segment; o_evt = event_id; o_et = it -> second.et; for ( int k = 0; k < 3; ++k ) { o_lay[k] = it -> second.lay[k]; o_vtx[k] = it -> second.vtx[k]; }
            o_et1 = it -> second.et1; o_vz = it -> second.vz;
            o_b = it -> second.b; o_npart = it -> second.npart;
            o_scm = mu( msc, o_et ); o_unm = mu( mun, o_et );
            const UInt_t key = 20000u * (UInt_t) hseg + (UInt_t) event_id;
            rng.SetSeed( 2 * key + 1 ); o_sc = std::max( 0.0, o_scm + sig( msc, o_et ) * rng.Gaus( 0, 1 ) );
            rng.SetSeed( 2 * key + 2 ); o_uns = std::max( 0.0, o_unm + sig( mun, o_et ) * rng.Gaus( 0, 1 ) );
            to -> Fill();
        }
        const long n = to -> GetEntries();
        fo -> cd(); to -> Write(); fo -> Close(); f -> Close();
        if ( !ok ) { ++nfail; gSystem -> Unlink( ( out + ".tmp" ).c_str() ); continue; }
        gSystem -> Rename( ( out + ".tmp" ).c_str(), out.c_str() );
        nev += n;
    }
    std::cout << "FRIEND " << nfile << " files, " << nfail << " failed, " << nev << " events" << std::endl;
    return nfail > 0 ? 1 : 0;
}

#endif
