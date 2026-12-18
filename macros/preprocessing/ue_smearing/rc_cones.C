#ifndef _RC_CONES_C_
#define _RC_CONES_C_
// rc_cones.C (2026-12-12, lead 24): per-event random-cone tree for the sum-E_T-dependent UE term (Tanner 12-12: "Create a sum ET
// dependent UE smearing term"). Against the earlier versions:
//   1. Simulation is NOT cut on its own centrality (CEO 12-12: the simulation is reweighted by sum E_T, so no sim centrality cut anywhere).
//      Data keep cent in [0, 90) (the data minimum-bias definition). The tree still stores cent for comparisons.
//   2. Per-layer cone residuals res_cemc / res_ihcal / res_ohcal (same cones as res) for the per-layer cross check.
//   3. truth_et: scalar sum of truth-jet pT (> 3 GeV, |eta| < 1.1) of the event, so that the HIJING-only sum E_T of an embedded event can
//      be approximated by et_cemc + et_ihcal + et_ohcal - truth_et (the PYTHIA jets add to the sum E_T; matters in peripheral events).
// Selection: is_minbias, abs(zvrtx) < 60 cm; data: no untimed MBD tube; simulation: cones within dR < 0.6 of a
// truth jet above 3 GeV dropped (event kept); trees without truth jets (minimum-bias HIJING) keep every cone.
// et_<layer> = the tree's sumeT_corr_<layer> (AnaUtils::calc_sumeT per layer; the matching macro's sumeT is their sum).
//   root -l -b -q 'rc_cones.C+("files.list", true, "cevents_emb.root")'
#include <TFile.h>
#include <TTree.h>
#include <TH1D.h>

#include <cmath>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

int rc_cones( const char * listfile, const bool is_sim, const char * outfile )
{
    const char * k_layer[3] = { "cemc", "ihcal", "ohcal" };
    auto calc_dr = []( float e1, float p1, float e2, float p2 ) { float dp = std::fabs( p1 - p2 ); if ( dp > M_PI ) { dp = 2 * M_PI - dp; 
}return std::sqrt( ( e1 - e2 ) * ( e1 - e2 ) + dp * dp ); };

    std::vector<std::string> files; { std::ifstream li( listfile ); std::string l; while ( std::getline( li, l ) ) { if ( !l.empty() ) { files.push_back( l ); 
}
}}
    if ( files.empty() ) { std::cout << "ERROR: empty list " << listfile << std::endl; return 1; }

    TFile * fo = TFile::Open( outfile, "RECREATE" );
    if ( !fo || fo -> IsZombie() ) { std::cout << "ERROR: cannot open " << outfile << std::endl; return 1; }
    int o_run = 0;
    int o_cent = -1;
    int o_blk = 0; float o_z = 0;
    float o_et[3] = { 0, 0, 0 };
    float o_tet = 0;
    std::vector<float> o_res;
    std::vector<float> o_resl[3];
    TTree * te = new TTree( "E", "selected events, rhonf cone residuals (R = 0.3), no sim centrality cut" );
    te -> Branch( "run", &o_run, "run/I" ); te -> Branch( "cent", &o_cent, "cent/I" ); te -> Branch( "blk", &o_blk, "blk/I" ); te -> Branch( "zvrtx", &o_z, "zvrtx/F" );
    for ( int L = 0; L < 3; ++L ) { te -> Branch( ( std::string( "et_" ) + k_layer[L] ).c_str(), &o_et[L], ( std::string( "et_" ) + k_layer[L] + "/F" ).c_str() );
}
    te -> Branch( "truth_et", &o_tet, "truth_et/F" );
    te -> Branch( "res", &o_res );
    for ( int L = 0; L < 3; ++L ) { te -> Branch( ( std::string( "res_" ) + k_layer[L] ).c_str(), &o_resl[L] );
}

    long nsel = 0;
    long ncone = 0;
    long ndrop = 0;
    for ( size_t fi = 0; fi < files.size(); ++fi )
    {
        const auto & fn = files[fi];
        TFile * f = TFile::Open( fn.c_str() );
        if ( !f || f -> IsZombie() ) { std::cout << "ERROR: cannot open " << fn << std::endl; return 1; }
        TTree * t = (TTree *) f -> Get( "T" );
        if ( !t ) { std::cout << "ERROR: no tree T in " << fn << std::endl; return 1; }
        t -> SetBranchStatus( "*", false );
        int run = 0;
        int mb = 0;
        int cent = -1;
        int unt_s = 0;
        int unt_n = 0; float zv = 0;
        float et[3] = { 0, 0, 0 };
        std::vector<float> * rce = nullptr;
        std::vector<float> * rcp = nullptr;
        std::vector<float> * tpt = nullptr;
        std::vector<float> * teta = nullptr;
        std::vector<float> * tphi = nullptr;
        std::vector<float> * rc[3] = { nullptr, nullptr, nullptr };
        auto on = [&]( const char * b, void * a ) { t -> SetBranchStatus( b, true ); t -> SetBranchAddress( b, a ); };
        on( "runnumber", &run ); on( "is_minbias", &mb ); on( "cent", &cent ); on( "zvrtx", &zv );
        on( "rc_eta", &rce ); on( "rc_phi", &rcp );
        for ( int L = 0; L < 3; ++L ) { on( ( std::string( "rhonf_rc_sumpT_" ) + k_layer[L] ).c_str(), &rc[L] ); on( ( std::string( "sumeT_corr_" ) + k_layer[L] ).c_str(), &et[L] ); }
        const bool has_truth = is_sim && t -> GetBranch( "truth_jet_pT" );
        if ( has_truth ) { on( "truth_jet_pT", &tpt ); on( "truth_jet_eta", &teta ); on( "truth_jet_phi", &tphi ); }
        if ( !is_sim ) { on( "mbd_pmt_untimed_S", &unt_s ); on( "mbd_pmt_untimed_N", &unt_n ); }

        const Long64_t n = t -> GetEntries();
        for ( Long64_t i = 0; i < n; ++i )
        {
            t -> GetEntry( i );
            if ( std::fabs( zv ) > 60.0 ) { continue;
}
            if ( !mb ) { continue;
}
            if ( !is_sim && unt_s + unt_n > 0 ) { continue;
}
            if ( !is_sim && ( cent < 0 || cent >= 90 ) ) { continue;
}
            ++nsel;
            o_res.clear(); for (auto & L : o_resl) { L.clear();
}
            o_tet = 0;
            if ( has_truth ) { for ( size_t q = 0; q < tpt -> size(); ++q ) { if ( tpt -> at( q ) > 3.0 && std::fabs( teta -> at( q ) ) < 1.1 ) { o_tet += tpt -> at( q );
}
}
}
            for ( size_t j = 0; j < rce -> size(); ++j )
            {
                if ( has_truth )
                {
                    bool near = false;
                    for ( size_t q = 0; q < tpt -> size(); ++q ) { if ( tpt -> at( q ) > 3.0 && calc_dr( rce -> at( j ), rcp -> at( j ), teta -> at( q ), tphi -> at( q ) ) < 0.6 ) { near = true; break; }
}
                    if ( near ) { ++ndrop; continue; }
                }
                double sum = 0; bool ok = true;
                for (auto & L : rc) { if ( j >= L -> size() ) { ok = false; break; } sum += L -> at( j ); }
                if ( !ok ) { continue;
}
                ++ncone; o_res.push_back( sum );
                for ( int L = 0; L < 3; ++L ) { o_resl[L].push_back( rc[L] -> at( j ) );
}
            }
            o_run = run; o_cent = cent; o_blk = fi; o_z = zv; for ( int L = 0; L < 3; ++L ) { o_et[L] = et[L];
}
            te -> Fill();
        }
        f -> Close();
        fo -> cd();
    }
    std::cout << "files " << files.size() << ", selected events " << nsel << ", cones " << ncone << ", dropped near truth jets " << ndrop << std::endl;
    fo -> Write(); fo -> Close();
    std::cout << "Wrote " << outfile << std::endl;
    return 0;
}
#endif
