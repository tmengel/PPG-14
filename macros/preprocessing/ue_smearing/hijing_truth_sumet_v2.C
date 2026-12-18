// hijing_truth_sumet_v2.C (ppg14 lead 24, 2026-12-13)
// HIJING truth sum E_T per event for the truth -> reco sum E_T map in minimum bias (Tanner's order of 12-13, step 2).
// v2 = v1 plus the VERTEX-PROJECTED tower acceptance (Tanner 12-13: "The truth sum eT should just be the sum eT of the particles in the
// towers. not the whole event."). v1 accepted |eta_p| < 1.1 with eta_p of the momentum, i.e. as seen from the origin; for z_vtx != 0 that
// is not the set of particles that point into the towers. v2 adds:
//   vtx_z = z of the collision vertex [cm] (PHHepMCGenEvent::get_collision_vertex, cm) and
//   et_truth_vtx[3] = sum of E/cosh(eta_p) of the particles whose straight line from the production vertex (collision vertex + HepMC
//   production vertex, mm -> cm) crosses the radius R of a calorimeter inside its tower z range |z| < Z (projective |eta_det| < 1.1 edge),
//   R / Z = [0] CEMC 93.5 / 130.23 cm, [1] IHCal 127.503 / 170.299 cm, [2] OHCal 225.87 / 301.683 cm (AnaUtils::accept_jet_eta).
//   The map uses et_truth_vtx[1] (the IHCal/OHCal tower binning, eta edge 1.1, defines all three retowered 24 x 64 arrays that
//   AnaUtils::calc_sumeT sums; [1] and [2] have the same Z/R). et_truth (v1, origin |eta_p| < 1.1) is kept for comparison.
// Input:  a list of G4Hits DSTs; only the branch DST#PHHepMCGenEventMap is read (plain TTree, no Fun4All), so a 9 GB file costs ~100 MB.
// Output: tree "H" (seg = segment number parsed from the file name, ient = entry in the file, evtseq = EventHeader sequence,
//         embid = embedding id of the GenEvent used, b = impact parameter [fm], npart, et_truth [GeV], et_truth_lay[3] = the same in the
//         EMCal / IHCal acceptances below, nfs = number of particles summed).
// Definition of the truth sum E_T (agreed with lead 25, identical in the jet samples):
//   the HIJING GenEvent (minimum bias: the only one, embedding id 0; embedded samples: the background HIJING event, not the PYTHIA one),
//   final-state particles (HepMC status 1), all species except neutrinos (|pdg| 12, 14, 16), no pT or E threshold,
//   |eta| < 1.1 with eta of the particle momentum (vertex independent), E_T = E / cosh(eta) (= E sin(theta), the reco calc_sumeT form).
//   et_truth_lay: [0] |eta| < 1.1 (= et_truth), [1] |eta| < 1.0, [2] |eta| < 0.9 (cross checks of the acceptance edge only).
//   root -l -b -q 'hijing_truth_sumet_v2.C+("g4hits.list","truth.root",0)'
#ifndef _HIJING_TRUTH_SUMET_V2_C_
#define _HIJING_TRUTH_SUMET_V2_C_

#include <phhepmc/PHHepMCGenEvent.h>
#include <phhepmc/PHHepMCGenEventMap.h>

#include <ffaobjects/EventHeader.h>

#include <HepMC/GenEvent.h>
#include <HepMC/HeavyIon.h>

#include <TFile.h>
#include <TSystem.h>
#include <TTree.h>

#include <cmath>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

R__LOAD_LIBRARY( libphhepmc_io.so )
R__LOAD_LIBRARY( libffaobjects.so )

int hijing_truth_sumet_v2( const std::string & listfile = "g4hits.list",
                           const std::string & outfile  = "truth.root",
                           const int           nmax     = 0 )
{
    std::vector< std::string > files;
    {
        std::ifstream in( listfile );
        std::string l;
        while ( std::getline( in, l ) ) if ( !l.empty() ) files.push_back( l );
    }
    if ( files.empty() ) { std::cout << "ERROR: empty list " << listfile << std::endl; return 1; }
    if ( !gSystem -> AccessPathName( outfile.c_str() ) ) { std::cout << "ERROR: " << outfile << " exists" << std::endl; return 1; }

    TFile * fo = TFile::Open( outfile.c_str(), "RECREATE" );
    if ( !fo || fo -> IsZombie() ) { std::cout << "ERROR: cannot open " << outfile << std::endl; return 1; }
    int o_seg = -1, o_ient = -1, o_evtseq = -1, o_embid = -1, o_npart = -1, o_nfs = 0;
    float o_b = -1, o_et = 0, o_etl[3] = { 0, 0, 0 }, o_vz = 0, o_etv[3] = { 0, 0, 0 };
    TTree * h = new TTree( "H", "HIJING truth sum E_T excl. neutrinos, E/cosh(eta): |eta_p| < 1.1 (et_truth), vertex-projected tower acceptance (et_truth_vtx)" );
    h -> Branch( "seg", &o_seg, "seg/I" );
    h -> Branch( "ient", &o_ient, "ient/I" );
    h -> Branch( "evtseq", &o_evtseq, "evtseq/I" );
    h -> Branch( "embid", &o_embid, "embid/I" );
    h -> Branch( "b", &o_b, "b/F" );
    h -> Branch( "npart", &o_npart, "npart/I" );
    h -> Branch( "nfs", &o_nfs, "nfs/I" );
    h -> Branch( "et_truth", &o_et, "et_truth/F" );
    h -> Branch( "et_truth_lay", o_etl, "et_truth_lay[3]/F" );
    h -> Branch( "vtx_z", &o_vz, "vtx_z/F" );
    h -> Branch( "et_truth_vtx", o_etv, "et_truth_vtx[3]/F" );
    const float k_eta[3] = { 1.1, 1.0, 0.9 };
    const double k_r[3] = { 93.5, 127.503, 225.87 };
    const double k_z[3] = { 130.23, 170.299, 301.683 };

    long ntot = 0;
    for ( const auto & fn : files )
    {
        const auto p = fn.rfind( '-' );
        o_seg = ( p == std::string::npos ) ? -1 : std::atoi( fn.substr( p + 1, 6 ).c_str() );
        TFile * f = TFile::Open( fn.c_str() );
        if ( !f || f -> IsZombie() ) { std::cout << "ERROR: cannot open " << fn << std::endl; return 1; }
        auto * t = (TTree *) f -> Get( "T" );
        if ( !t ) { std::cout << "ERROR: no T in " << fn << std::endl; return 1; }
        t -> SetBranchStatus( "*", 0 );
        t -> SetBranchStatus( "DST#PHHepMCGenEventMap*", 1 );
        t -> SetBranchStatus( "DST#EventHeader*", 1 );
        PHHepMCGenEventMap * gmap = nullptr;
        EventHeader * hdr = nullptr;
        t -> SetBranchAddress( "DST#PHHepMCGenEventMap", &gmap );
        t -> SetBranchAddress( "DST#EventHeader", &hdr );
        for ( Long64_t i = 0; i < t -> GetEntries(); ++i )
        {
            if ( nmax > 0 && ntot >= nmax ) break;
            t -> GetEntry( i );
            o_ient = (int) i;
            o_evtseq = hdr ? hdr -> get_EvtSequence() : -1;
            o_embid = -1; o_b = -1; o_npart = -1; o_nfs = 0; o_et = 0; o_vz = 0; for ( auto & x : o_etl ) x = 0; for ( auto & x : o_etv ) x = 0;
            if ( !gmap || gmap -> size() == 0 ) { std::cout << "ERROR: no GenEvent in " << fn << " entry " << i << std::endl; return 1; }
            // minimum bias: one GenEvent; embedded samples: take the HIJING (background) event = the lowest embedding id
            const PHHepMCGenEvent * ge = nullptr;
            for ( auto it = gmap -> begin(); it != gmap -> end(); ++it )
                if ( !ge || it -> second -> get_embedding_id() < ge -> get_embedding_id() ) ge = it -> second;
            o_embid = ge -> get_embedding_id();
            o_vz = ge -> get_collision_vertex().z();
            const HepMC::GenEvent * ev = ge -> getEvent();
            if ( !ev ) { std::cout << "ERROR: empty GenEvent in " << fn << " entry " << i << std::endl; return 1; }
            if ( ev -> heavy_ion() )
            {
                o_b = ev -> heavy_ion() -> impact_parameter();
                o_npart = ev -> heavy_ion() -> Npart_proj() + ev -> heavy_ion() -> Npart_targ();
            }
            for ( auto pit = ev -> particles_begin(); pit != ev -> particles_end(); ++pit )
            {
                const auto * pa = *pit;
                if ( pa -> status() != 1 ) continue;
                const int apdg = std::abs( pa -> pdg_id() );
                if ( apdg == 12 || apdg == 14 || apdg == 16 ) continue;
                const auto & m = pa -> momentum();
                const double pt = m.perp();
                if ( pt <= 0 ) continue;
                const double eta = m.pseudoRapidity();
                const double et = m.e() / std::cosh( eta );
                for ( int k = 0; k < 3; ++k ) if ( std::fabs( eta ) < k_eta[k] ) o_etl[k] += et;
                if ( std::fabs( eta ) < 1.1 ) { o_et += et; ++o_nfs; }
                // vertex-projected acceptance: straight line from the production point to the radius of each calorimeter
                double z0 = o_vz, r0 = 0;
                if ( const auto * pv = pa -> production_vertex() )
                {
                    z0 += 0.1 * pv -> position().z();
                    r0 = 0.1 * pv -> position().perp();
                }
                const double sh = std::sinh( eta );
                for ( int k = 0; k < 3; ++k )
                {
                    if ( r0 >= k_r[k] ) continue;
                    if ( std::fabs( z0 + ( k_r[k] - r0 ) * sh ) < k_z[k] ) o_etv[k] += et;
                }
            }
            fo -> cd();
            h -> Fill();
            ++ntot;
        }
        f -> Close();
        std::cout << "hijing_truth_sumet_v2: " << fn << " done, " << ntot << " events so far" << std::endl;
        if ( nmax > 0 && ntot >= nmax ) break;
    }
    fo -> cd();
    h -> Write();
    fo -> Close();
    std::cout << "hijing_truth_sumet_v2: " << ntot << " events -> " << outfile << std::endl;
    return 0;
}

#endif
