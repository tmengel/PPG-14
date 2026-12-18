// Jet5 pair tree for the lowered truth floor (2026-11-24): keep only rows with the event's leading truth jet below ptmax, drop the
// unmatched reco pairs (category 2 = fake) and turn fake + miss (5) into a miss (1). Jet5 then adds matched pairs and misses only.
//   root -l -b -q 'filter_jet5_pairs.C("in.root", "out.root", 10.0717)'
#ifndef _FILTER_JET5_PAIRS_C_
#define _FILTER_JET5_PAIRS_C_

#include <TFile.h>
#include <TTree.h>

#include <cstdio>
#include <iostream>

void filter_jet5_pairs( const char * in, const char * out, const float ptmax = 10.0717 )
{
    TFile * fi = TFile::Open( in ); TTree * t = (TTree *) fi->Get( "T" ); int cat = 0; float lead = 0; t->SetBranchAddress( "category", &cat ); t->SetBranchAddress( "truth_lead_pt", &lead );
    TFile * fo = TFile::Open( out, "RECREATE" ); TTree * o = t->CloneTree( 0 ); long n[3] = { 0, 0, 0 };
    for ( Long64_t i = 0; i < t->GetEntries(); ++i ) { t->GetEntry( i ); if ( !( lead < ptmax ) || cat == 2 ) { continue; 
}if ( cat == 5 ) { cat = 1; ++n[2]; } ++n[cat == 0 ? 0 : 1]; o->Fill(); }
    o->Write(); fo->Close(); std::cout << "filter_jet5_pairs " << out << ": kept " << n[0] << " matched, " << n[1] << " misses (" << n[2] << " of them from fake + miss) of " << t->GetEntries() << " rows" << std::endl;
}

#endif
