#ifndef _HIJSUMET_MERGE_V2_C_
#define _HIJSUMET_MERGE_V2_C_
// Friend trees of the HIJING-only sum E_T for embed_v002 and embed_v002_unscaled (Tanner's order of 12-13, step 4a; ppg14 lead 25).
// v2 (12-13): truth from hijing_truth_sumet_v2.C. Tanner: the truth sum E_T is "the sum eT of the particles in the towers", so
// et_truth = et_truth_vtx[1] (vertex-projected IHCal-radius tower acceptance, lead 24); the v1 value (|eta_p| < 1.1 from the origin)
// is kept as et_truth_v1, plus et_truth_vtx[3] and the generator vertex vtx_z_truth. New reco branch sumeT_hij_dat = 0.99 / 1.29 / 1.34 x
// the raw HIJ layer sums: the data-footing E'_T on which lead 24's weight w(sum ET) and map are defined (lead 24, 12-13; sumeT_hij_sc_tot
// at 1.00 / 1.29 / 1.32 is NOT that variable). It is the same for embed_v002 and embed_v002_unscaled. Other reco branches as v1.
// Inputs:
//   blocklist  lines "<block>" (e.g. Jet30_c000_00); the block files are <embdir>/embed_v3_<block>.root (tree T)
//   embdir     embed_v002 directory; unsdir = embed_v002_unscaled directory (must have the same (segment, event_id) per entry)
//   partdir    hij_<block>_p<k>.root of condor/sim/hijsumet_v1.sh (tree "hij": segment, event_id, zvrtx, sumeT_hij[3] unscaled HIJ
//              towers, sumeT_emb[3] combined towers, both calc_sumeT with the MBD vertex)
//   truthlist  truth_v2_*.root of condor/sim/hijsumet_truth_v2.sh (tree H: seg, evtseq, et_truth, et_truth_lay[3], et_truth_vtx[3], vtx_z, b, npart);
//              "" = no truth
// Output per block <outdir>/hijsumet_<block>.root, tree "hij" with T's entry order (AddFriend to T of either directory):
//   segment, event_id (copies for checking), sumeT_hij[3] (unscaled HIJ), sumeT_hij_sc[3] (x 1.00 / 1.29 / 1.32, the scales of
//   embed_v002), sumeT_hij_tot, sumeT_hij_sc_tot, et_truth (= et_truth_vtx[1]), et_truth_v1, et_truth_vtx[3], et_truth_lay[3] (v1 layer split),
//   vtx_z_truth, b, npart (-1 if no truth entry).
// Key: segment = 2 x HIJING segment + half, event_id = evtsequence of the HIJING event; truth key (segment / 2, evtsequence).
// Every T entry must have a hij entry with the same zvrtx (else the block fails); the unscaled scales are the HIJ sums themselves
// (the unscaled trees use 1 / 1 / 1).
//   root -l -b -q 'hijsumet_merge_v2.C("blocks.txt", "embed_v002", "embed_v002_unscaled", "parts", "truth.list", "out")'

#include <TChain.h>
#include <TFile.h>
#include <TSystem.h>
#include <TTree.h>

#include <cmath>
#include <fstream>
#include <iostream>
#include <map>
#include <string>
#include <vector>

int hijsumet_merge_v2( const std::string & blocklist = "blocks.txt",
                       const std::string & embdir    = "embed_v002",
                       const std::string & unsdir    = "embed_v002_unscaled",
                       const std::string & partdir   = "parts",
                       const std::string & truthlist = "",
                       const std::string & outdir    = "out" )
{
    const float k_scale[3] = { 1.00, 1.29, 1.32 };
    const float k_data[3] = { 0.99, 1.29, 1.34 };   // data-footing E'_T factors (lead 24 weight and map)
    struct Truth { float et; float lay[3]; float b; int npart; float et1; float vtx[3]; float vz; };
    std::map< std::pair< int, int >, Truth > truth;
    if ( !truthlist.empty() )
    {
        TChain h( "H" );
        std::ifstream in( truthlist );
        std::string l;
        while ( std::getline( in, l ) ) if ( !l.empty() ) h.Add( l.c_str() );
        int seg = 0, ev = 0, np = 0;
        float et = 0, lay[3] = { 0, 0, 0 }, b = 0, vtx[3] = { 0, 0, 0 }, vz = 0;
        h.SetBranchAddress( "seg", &seg );
        h.SetBranchAddress( "evtseq", &ev );
        h.SetBranchAddress( "et_truth", &et );
        h.SetBranchAddress( "et_truth_lay", lay );
        h.SetBranchAddress( "b", &b );
        h.SetBranchAddress( "npart", &np );
        h.SetBranchAddress( "et_truth_vtx", vtx );
        h.SetBranchAddress( "vtx_z", &vz );
        for ( Long64_t i = 0; i < h.GetEntries(); ++i )
        {
            h.GetEntry( i );
            truth[ { seg, ev } ] = { vtx[1], { lay[0], lay[1], lay[2] }, b, np, et, { vtx[0], vtx[1], vtx[2] }, vz };
        }
        std::cout << "truth: " << truth.size() << " HIJING events" << std::endl;
    }
    gSystem -> Exec( ( "mkdir -p " + outdir ).c_str() );
    std::ifstream bl( blocklist );
    std::string block;
    int nblock = 0, nbad = 0;
    long nev = 0, nnotruth = 0;
    while ( bl >> block )
    {
        const std::string out = outdir + "/hijsumet_" + block + ".root";
        if ( !gSystem -> AccessPathName( out.c_str() ) ) { std::cout << "ERROR: " << out << " exists" << std::endl; ++nbad; continue; }
        // hij parts of the block
        TChain hc( "hij" );
        if ( hc.Add( ( partdir + "/hij_" + block + "_p*.root" ).c_str() ) == 0 ) { std::cout << "ERROR: no parts for " << block << std::endl; ++nbad; continue; }
        int hseg = 0, hev = 0;
        float hz = 0, hs[3] = { 0, 0, 0 };
        hc.SetBranchAddress( "segment", &hseg );
        hc.SetBranchAddress( "event_id", &hev );
        hc.SetBranchAddress( "zvrtx", &hz );
        hc.SetBranchAddress( "sumeT_hij", hs );
        struct Hij { float z; float s[3]; };
        std::map< std::pair< int, int >, Hij > hij;
        for ( Long64_t i = 0; i < hc.GetEntries(); ++i )
        {
            hc.GetEntry( i );
            hij[ { hseg, hev } ] = { hz, { hs[0], hs[1], hs[2] } };
        }
        TFile * fe = TFile::Open( ( embdir + "/embed_v3_" + block + ".root" ).c_str() );
        TFile * fu = TFile::Open( ( unsdir + "/embed_v3_" + block + ".root" ).c_str() );
        if ( !fe || fe -> IsZombie() || !fu || fu -> IsZombie() ) { std::cout << "ERROR: no embed file for " << block << std::endl; ++nbad; continue; }
        auto * te = static_cast< TTree * >( fe -> Get( "T" ) );
        auto * tu = static_cast< TTree * >( fu -> Get( "T" ) );
        bool ok = te && tu && te -> GetEntries() == tu -> GetEntries();
        int eseg = 0, eev = 0, useg = 0, uev = 0;
        float ez = 0;
        if ( ok )
        {
            te -> SetBranchStatus( "*", 0 );
            tu -> SetBranchStatus( "*", 0 );
            for ( const auto * n : { "segment", "event_id", "zvrtx" } ) te -> SetBranchStatus( n, 1 );
            for ( const auto * n : { "segment", "event_id" } ) tu -> SetBranchStatus( n, 1 );
            te -> SetBranchAddress( "segment", &eseg );
            te -> SetBranchAddress( "event_id", &eev );
            te -> SetBranchAddress( "zvrtx", &ez );
            tu -> SetBranchAddress( "segment", &useg );
            tu -> SetBranchAddress( "event_id", &uev );
        }
        TFile * fo = TFile::Open( ( out + ".tmp" ).c_str(), "RECREATE" );
        auto * to = new TTree( "hij", "HIJING-only sum E_T, friend of embed_v002 T (lead 25, 12-13)" );
        int o_seg = 0, o_ev = 0, o_np = -1;
        float o_s[3], o_sc[3], o_tot = 0, o_sctot = 0, o_dat = 0, o_et = -1, o_lay[3], o_b = -1, o_et1 = -1, o_vtx[3], o_vz = -999;
        to -> Branch( "segment", &o_seg, "segment/I" );
        to -> Branch( "event_id", &o_ev, "event_id/I" );
        to -> Branch( "sumeT_hij", o_s, "sumeT_hij[3]/F" );
        to -> Branch( "sumeT_hij_sc", o_sc, "sumeT_hij_sc[3]/F" );
        to -> Branch( "sumeT_hij_tot", &o_tot, "sumeT_hij_tot/F" );
        to -> Branch( "sumeT_hij_sc_tot", &o_sctot, "sumeT_hij_sc_tot/F" );
        to -> Branch( "sumeT_hij_dat", &o_dat, "sumeT_hij_dat/F" );
        to -> Branch( "et_truth", &o_et, "et_truth/F" );
        to -> Branch( "et_truth_lay", o_lay, "et_truth_lay[3]/F" );
        to -> Branch( "et_truth_v1", &o_et1, "et_truth_v1/F" );
        to -> Branch( "et_truth_vtx", o_vtx, "et_truth_vtx[3]/F" );
        to -> Branch( "vtx_z_truth", &o_vz, "vtx_z_truth/F" );
        to -> Branch( "b", &o_b, "b/F" );
        to -> Branch( "npart", &o_np, "npart/I" );
        for ( Long64_t i = 0; ok && i < te -> GetEntries(); ++i )
        {
            te -> GetEntry( i );
            tu -> GetEntry( i );
            if ( useg != eseg || uev != eev ) { std::cout << "ERROR: " << block << " entry " << i << ": unscaled tree order differs" << std::endl; ok = false; break; }
            const auto it = hij.find( { eseg, eev } );
            if ( it == hij.end() || std::fabs( it -> second.z - ez ) > 1e-3 ) { std::cout << "ERROR: " << block << " entry " << i << " (" << eseg << ", " << eev << "): no hij entry with this vertex" << std::endl; ok = false; break; }
            o_seg = eseg;
            o_ev = eev;
            o_tot = o_sctot = o_dat = 0;
            for ( int L = 0; L < 3; ++L )
            {
                o_s[L] = it -> second.s[L];
                o_sc[L] = k_scale[L] * o_s[L];
                o_tot += o_s[L];
                o_sctot += o_sc[L];
                o_dat += k_data[L] * o_s[L];
            }
            const auto jt = truth.find( { eseg / 2, eev } );
            if ( jt != truth.end() )
            {
                o_et = jt -> second.et;
                for ( int L = 0; L < 3; ++L ) { o_lay[L] = jt -> second.lay[L]; o_vtx[L] = jt -> second.vtx[L]; }
                o_et1 = jt -> second.et1;
                o_vz = jt -> second.vz;
                o_b = jt -> second.b;
                o_np = jt -> second.npart;
            }
            else
            {
                o_et = o_b = -1;
                o_lay[0] = o_lay[1] = o_lay[2] = -1;
                o_vtx[0] = o_vtx[1] = o_vtx[2] = o_et1 = -1;
                o_vz = -999;
                o_np = -1;
                ++nnotruth;
            }
            to -> Fill();
        }
        if ( ok )
        {
            fo -> cd();
            to -> Write();
            nev += to -> GetEntries();
        }
        fo -> Close();
        fe -> Close();
        fu -> Close();
        if ( ok ) gSystem -> Rename( ( out + ".tmp" ).c_str(), out.c_str() );
        else { gSystem -> Unlink( ( out + ".tmp" ).c_str() ); ++nbad; }
        ++nblock;
    }
    std::cout << "MERGE " << nblock << " blocks, " << nbad << " failed, " << nev << " events, " << nnotruth << " without truth" << std::endl;
    return nbad == 0 ? 0 : 1;
}

#endif
