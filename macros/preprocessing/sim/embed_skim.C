// Skim of the embedding analysis trees of the 2026-12 re-make (Fun4All_DijetTree_Embed.C, AnaTreev3, one tree per DST):
// merge of a block of trees with the R = 0.3 truth jets joined. Successor of emboct_skim.C (AnaTreev2).
//   - reconstructed side: every branch of the AnaTreev3 tree is copied unchanged (three jet collections, both jet energy
//     scales, random cones), except the tower maps and the truth jets of the DST. Jets are in the order of the tree.
//   - truth: truthfile = regenerated R = 0.3 jets (tree "truth"), joined by (segment, half, evtsequence), or "DST" = the
//     AntiKt_Truth_r03 jets of the DST. Sorted by pT. Flavor and check variables as in emboct_skim.C:
//     truth_jet_flavor = |pid| of the hard-process parton of highest pT within dR < 0.6 (-1 = none, always -1 for "DST");
//     truth_jet_maxpT_r04 (regenerated) against truth_jet_maxpT_r04_dst (R = 0.4 jets of the DST) checks the join.
//   - segment = 2 x DST segment + half, event_id = evtsequence, sample_id = number in the sample name (Jet30 -> 30).
// An event without a truth entry makes the macro fail. Input list: one tree per line, named ana_<segment>_<half>.root.
//   root -l -b -q 'embed_skim.C("trees.list", "truth_Jet30_chunk000.root", "Jet30", "skim.root")'

#ifndef _EMBED_SKIM_C_
#define _EMBED_SKIM_C_

#include <TFile.h>
#include <TLeaf.h>
#include <TSystem.h>
#include <TTree.h>
#include <TVector2.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <string>
#include <tuple>
#include <vector>

void embed_skim(
    const std::string & listfile  = "trees.list",
    const std::string & truthfile = "DST",
    const std::string & sample    = "Jet10",
    const std::string & outfile   = "skim.root" )
{
    const float k_radius = 0.3;
    const bool dst_truth = ( truthfile == "DST" );
    int sample_id = std::atoi( sample.substr( 3 ).c_str() );
    auto fail = []( const std::string & message )
    {
        std::cout << "ERROR: embed_skim: " << message << std::endl;
        gSystem -> Exit( 1 );
    };
    if ( sample_id <= 0 )
    {
        fail( "no number in the sample name " + sample );
    }

    // regenerated truth: index by (segment, half, evtsequence)
    int r_seg = 0;
    int r_half = 0;
    int r_evt = 0;
    float r_vz = 0;
    std::vector< float > * r_pt = nullptr;
    std::vector< float > * r_eta = nullptr;
    std::vector< float > * r_phi = nullptr;
    std::vector< float > * r_E = nullptr;
    std::vector< float > * r_pt4 = nullptr;
    std::vector< float > * p_pt = nullptr;
    std::vector< float > * p_eta = nullptr;
    std::vector< float > * p_phi = nullptr;
    std::vector< int > * p_pid = nullptr;
    TFile * ft = dst_truth ? nullptr : TFile::Open( truthfile.c_str() );
    TTree * tt = ( ft && !ft -> IsZombie() ) ? ft -> Get< TTree >( "truth" ) : nullptr;
    if ( !dst_truth && !tt )
    {
        fail( "no tree truth in " + truthfile );
    }
    std::map< std::tuple< int, int, int >, Long64_t > entry;
    if ( tt )
    {
        tt -> SetBranchStatus( "*", false );
        auto on = [tt, &fail]( const char * name, auto * address )
        {
            if ( !tt -> GetBranch( name ) )
            {
                fail( std::string( "no truth branch " ) + name );
            }
            tt -> SetBranchStatus( name, true );
            tt -> SetBranchAddress( name, address );
        };
        on( "segment", &r_seg );
        on( "half", &r_half );
        on( "evtsequence", &r_evt );
        for ( Long64_t i = 0; i < tt -> GetEntries(); ++i )
        {
            tt -> GetEntry( i );
            entry[ { r_seg, r_half, r_evt } ] = i;
        }
        on( "vz", &r_vz );
        on( "truth_jet_pT_r03", &r_pt );
        on( "truth_jet_eta_r03", &r_eta );
        on( "truth_jet_phi_r03", &r_phi );
        on( "truth_jet_E_r03", &r_E );
        on( "truth_jet_pT_r04", &r_pt4 );
        on( "parton_pid", &p_pid );
        on( "parton_pT", &p_pt );
        on( "parton_eta", &p_eta );
        on( "parton_phi", &p_phi );
    }

    std::vector< std::string > files;
    {
        std::ifstream in( listfile );
        std::string line;
        while ( in >> line )
        {
            files.push_back( line );
        }
    }
    if ( files.empty() )
    {
        fail( "no trees in " + listfile );
    }

    TFile * fout = TFile::Open( outfile.c_str(), "RECREATE" );
    TTree * to = nullptr;
    int segment = 0;
    int half = 0;
    int event_id = 0;
    float truth_zvtx = 0;
    float maxpt_r04 = -1;
    float maxpt_r04_dst = -1;
    float zvrtx = 0;
    int evtsequence = 0;
    std::vector< float > t_pt;
    std::vector< float > t_eta;
    std::vector< float > t_phi;
    std::vector< float > t_E;
    std::vector< float > t_parton_pt;
    std::vector< float > t_parton_dr;
    std::vector< int > t_flavor;
    std::vector< float > * d_pt = nullptr;
    std::vector< float > * d_eta = nullptr;
    std::vector< float > * d_phi = nullptr;
    std::vector< float > * d_E = nullptr;
    long nev = 0;
    long nnotruth = 0;
    long ncheck = 0;
    long nbad = 0;

    for ( const auto & name : files )
    {
        int seg = -1;
        int hf = -1;
        const auto pos = name.rfind( "ana_" );
        if ( pos == std::string::npos || std::sscanf( name.c_str() + pos, "ana_%d_%d.root", &seg, &hf ) != 2 )
        {
            fail( "cannot parse " + name );
        }
        TFile * f = TFile::Open( name.c_str() );
        TTree * t = ( f && !f -> IsZombie() ) ? f -> Get< TTree >( "T" ) : nullptr;
        if ( !t )
        {
            fail( "no tree T in " + name );
        }
        // the truth jets of the DST are read, not copied; the tower maps are dropped
        const std::vector< std::string > dropped = { "truth_jet_pT", "truth_jet_eta", "truth_jet_phi", "truth_jet_E" };
        for ( const auto & b : dropped )
        {
            if ( !t -> GetBranch( b.c_str() ) )
            {
                fail( "no branch " + b + " in " + name );
            }
            t -> SetBranchStatus( b.c_str(), false );
        }
        if ( t -> GetBranch( "cemc_tower_E" ) )
        {
            t -> SetBranchStatus( "*_tower_*", false );
        }
        if ( !to )
        {
            fout -> cd();
            to = t -> CloneTree( 0 );
            to -> SetDirectory( fout );
            to -> SetTitle( ( "embedding " + sample + ", R = 0.3 truth: " + ( dst_truth ? "DST" : "regenerated" ) ).c_str() );
            to -> Branch( "sample_id", &sample_id, "sample_id/I" );
            to -> Branch( "segment", &segment, "segment/I" );
            to -> Branch( "half", &half, "half/I" );
            to -> Branch( "event_id", &event_id, "event_id/I" );
            to -> Branch( "truth_zvtx", &truth_zvtx, "truth_zvtx/F" );
            to -> Branch( "truth_jet_pT", &t_pt );
            to -> Branch( "truth_jet_eta", &t_eta );
            to -> Branch( "truth_jet_phi", &t_phi );
            to -> Branch( "truth_jet_E", &t_E );
            to -> Branch( "truth_jet_flavor", &t_flavor );
            to -> Branch( "truth_jet_parton_pT", &t_parton_pt );
            to -> Branch( "truth_jet_parton_dr", &t_parton_dr );
            to -> Branch( "truth_jet_maxpT_r04", &maxpt_r04, "truth_jet_maxpT_r04/F" );
            to -> Branch( "truth_jet_maxpT_r04_dst", &maxpt_r04_dst, "truth_jet_maxpT_r04_dst/F" );
            // the clone must not stay tied to the first input file
            t -> GetListOfClones() -> Remove( to );
        }
        t -> CopyAddresses( to );
        for ( const auto & b : dropped )
        {
            t -> SetBranchStatus( b.c_str(), true );
        }
        d_pt = d_eta = d_phi = d_E = nullptr;
        t -> SetBranchAddress( "truth_jet_pT", &d_pt );
        t -> SetBranchAddress( "truth_jet_eta", &d_eta );
        t -> SetBranchAddress( "truth_jet_phi", &d_phi );
        t -> SetBranchAddress( "truth_jet_E", &d_E );

        for ( Long64_t i = 0; i < t -> GetEntries(); ++i )
        {
            t -> GetEntry( i );
            evtsequence = static_cast< int >( t -> GetLeaf( "evtsequence" ) -> GetValue() );
            zvrtx = t -> GetLeaf( "zvrtx" ) -> GetValue();
            if ( !dst_truth )
            {
                const auto it = entry.find( { seg, hf, evtsequence } );
                if ( it == entry.end() )
                {
                    ++nnotruth;
                    continue;
                }
                tt -> GetEntry( it -> second );
            }
            const auto & pt = dst_truth ? *d_pt : *r_pt;
            const auto & eta = dst_truth ? *d_eta : *r_eta;
            const auto & phi = dst_truth ? *d_phi : *r_phi;
            const auto & E = dst_truth ? *d_E : *r_E;
            segment = 2 * seg + hf;
            half = hf;
            event_id = evtsequence;
            truth_zvtx = dst_truth ? zvrtx : r_vz;

            std::vector< size_t > order( pt.size() );
            std::iota( order.begin(), order.end(), 0 );
            std::sort( order.begin(), order.end(), [&pt]( size_t a, size_t b ) { return pt[a] > pt[b]; } );
            t_pt.clear();
            t_eta.clear();
            t_phi.clear();
            t_E.clear();
            t_flavor.clear();
            t_parton_pt.clear();
            t_parton_dr.clear();
            for ( const auto j : order )
            {
                t_pt.push_back( pt[j] );
                t_eta.push_back( eta[j] );
                t_phi.push_back( TVector2::Phi_mpi_pi( phi[j] ) );
                t_E.push_back( E[j] );
                int flavor = -1;
                float parton_pt = 0;
                float parton_dr = 999;
                for ( size_t q = 0; !dst_truth && q < p_pt -> size(); ++q )
                {
                    const float dr = std::hypot( eta[j] - p_eta -> at( q ), TVector2::Phi_mpi_pi( phi[j] - p_phi -> at( q ) ) );
                    if ( p_pt -> at( q ) >= 1 && dr < 2 * k_radius && p_pt -> at( q ) > parton_pt )
                    {
                        parton_pt = p_pt -> at( q );
                        parton_dr = dr;
                        flavor = std::abs( p_pid -> at( q ) );
                    }
                }
                t_flavor.push_back( flavor );
                t_parton_pt.push_back( parton_pt );
                t_parton_dr.push_back( parton_dr );
            }
            maxpt_r04 = -1;
            maxpt_r04_dst = -1;
            if ( !dst_truth )
            {
                for ( const float v : *r_pt4 )
                {
                    maxpt_r04 = std::max( maxpt_r04, v );
                }
                for ( const float v : *d_pt )
                {
                    maxpt_r04_dst = std::max( maxpt_r04_dst, v );
                }
                if ( maxpt_r04_dst > 10 )
                {
                    ++ncheck;
                    nbad += ( std::abs( maxpt_r04 / maxpt_r04_dst - 1 ) > 0.15 );
                }
            }
            to -> Fill();
            ++nev;
        }
        f -> Close();
    }
    fout -> cd();
    to -> Write();
    fout -> Close();
    std::cout << "SKIM " << sample << ": " << files.size() << " trees, " << nev << " events written, " << nnotruth
              << " without truth entry; leading R = 0.4 truth jet above 10 GeV checked in " << ncheck << " events, " << nbad
              << " differ by more than 15 %" << std::endl;
    if ( nev == 0 || nnotruth > 0 )
    {
        gSystem -> Exit( 1 );
    }
    gSystem -> Exit( 0 );
}

#endif
