// septladder_rawpt_v1.C (2026-12-22): September ladder (docs/SEPT_LADDER.md), element E6 on the data side. Copies the unfolding input
// tree T of the sub1 store with jet_pT replaced by jet_raw_pT (the uncalibrated reco pT; no EM-fraction JES, no residual Au+Au JES, no
// in-situ factor), all other branches unchanged, and copies every other key of the file (h_mb_cent). The unfolding macros
// (makeUnfoldingHists_v3, getBackground_v2) read "jet_pT" and sort by it, so the swap is all they need.
// Note: the JETVETO quantity (jet_unsub_pT - jet_pT) changes with the swap (it uses jet_pT).
// Input : ${FINAL_STORE}/data/unfold_input_sub1_emf_div.root (read only)
// Output: a NEW file (refused if it exists), e.g. ${SEPTLADDER_STORE}/data_raw/unfold_input_sub1_rawpt.root
// Run   : root -l -b -q 'septladder_rawpt_v1.C+("in.root","out.root")'   (maxev > 0: first maxev entries, for tests)
#ifndef _SEPTLADDER_RAWPT_V1_C_
#define _SEPTLADDER_RAWPT_V1_C_

#include <TFile.h>
#include <TKey.h>
#include <TSystem.h>
#include <TTree.h>

#include <iostream>
#include <string>
#include <vector>

int septladder_rawpt_v1( const std::string & infile, const std::string & outfile, const long maxev = -1 )
{
    if ( !gSystem->AccessPathName( outfile.c_str() ) )
    {
        std::cout << "ERROR: " << outfile << " exists" << std::endl;
        return 1;
    }
    auto * fin = TFile::Open( infile.c_str(), "READ" );
    if ( !fin || fin->IsZombie() )
    {
        std::cout << "ERROR: cannot open " << infile << std::endl;
        return 1;
    }
    auto * tin = dynamic_cast< TTree * >( fin->Get( "T" ) );
    if ( !tin || !tin->GetBranch( "jet_pT" ) || !tin->GetBranch( "jet_raw_pT" ) )
    {
        std::cout << "ERROR: no tree T with jet_pT and jet_raw_pT in " << infile << std::endl;
        return 1;
    }
    std::vector< float > * jet_pt { nullptr };
    std::vector< float > * jet_raw_pt { nullptr };
    tin->SetBranchAddress( "jet_pT", &jet_pt );
    tin->SetBranchAddress( "jet_raw_pT", &jet_raw_pt );

    const std::string tmp = outfile + ".tmp";
    auto * fout = TFile::Open( tmp.c_str(), "RECREATE" );
    if ( !fout || fout->IsZombie() )
    {
        std::cout << "ERROR: cannot create " << tmp << std::endl;
        return 1;
    }
    auto * tout = tin->CloneTree( 0 );
    tout->SetTitle( ( std::string( tin->GetTitle() ) + "; septladder_rawpt_v1: jet_pT := jet_raw_pT" ).c_str() );

    const long n = ( maxev > 0 && maxev < tin->GetEntries() ) ? maxev : tin->GetEntries();
    long n_changed = 0;
    for ( long i = 0; i < n; ++i )
    {
        tin->GetEntry( i );
        if ( jet_pt->size() != jet_raw_pt->size() )
        {
            std::cout << "ERROR: entry " << i << ": jet_pT and jet_raw_pT differ in size" << std::endl;
            return 1;
        }
        if ( *jet_pt != *jet_raw_pt ) ++n_changed;
        *jet_pt = *jet_raw_pt;
        tout->Fill();
        if ( i % 2000000 == 0 ) std::cout << "  " << i << " / " << n << std::endl;
    }
    fout->cd();
    tout->Write();

    // all other keys (h_mb_cent)
    TIter next( fin->GetListOfKeys() );
    while ( auto * key = dynamic_cast< TKey * >( next() ) )
    {
        if ( std::string( key->GetName() ) == "T" ) continue;
        auto * obj = key->ReadObj();
        fout->cd();
        obj->Write( key->GetName() );
        std::cout << "  copied " << key->GetClassName() << " " << key->GetName() << std::endl;
    }
    fout->Close();
    fin->Close();
    if ( gSystem->Rename( tmp.c_str(), outfile.c_str() ) != 0 )
    {
        std::cout << "ERROR: rename " << tmp << std::endl;
        return 1;
    }
    std::cout << "septladder_rawpt_v1: " << n << " entries (" << n_changed << " with jet_pT != jet_raw_pT before the swap), wrote " << outfile << std::endl;
    return 0;
}

#endif
