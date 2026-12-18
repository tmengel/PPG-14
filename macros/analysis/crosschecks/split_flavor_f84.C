// Flavor split of the exclusive pair trees of the lowered-floor set (2026-11-30), rule:
// qq = both leading truth jets matched to quarks, qg/gg = at least one gluon and the other a quark or gluon; rows with an unmatched leg go
// to neither. Samples without a flavor tag (jet5, jet10n, jet15n: truth_flavor = -1 in every row) are left out of the flavor set.
//   root -l -b -q 'split_flavor_f84.C("<dir with <sample>_scaled.root>")'   writes <sample>_scaled_{qq,qg_gg}.root next to them
#ifndef _SPLIT_FLAVOR_F84_C_
#define _SPLIT_FLAVOR_F84_C_

#include <TFile.h>
#include <TString.h>
#include <TTree.h>

#include <cstdio>

void split_flavor_f84( const char * dir )
{
    const TString q1 = "(truth_flavor1>=1 && truth_flavor1<=6)", q2 = "(truth_flavor2>=1 && truth_flavor2<=6)", qq = q1 + " && " + q2;
    const TString qggg = "(truth_flavor1==21 || truth_flavor2==21) && (truth_flavor1==21 || " + q1 + ") && (truth_flavor2==21 || " + q2 + ")";
    for ( const char * s : { "jet10", "jet10e", "jet15e", "jet20", "jet20e", "jet30", "jet30e", "jet40e", "jet50e" } )
    {
        TFile fin( Form( "%s/%s_scaled.root", dir, s ), "READ" ); TTree * t = (TTree *) fin.Get( "T" ); if ( !t ) { printf( "no tree in %s\n", s ); return; }
        for ( int k = 0; k < 2; ++k ) { TFile fout( Form( "%s/%s_scaled_%s.root", dir, s, k == 0 ? "qq" : "qg_gg" ), "RECREATE" ); TTree * c = t->CopyTree( k == 0 ? qq : qggg ); c->Write(); printf( "%s %s: %lld of %lld rows\n", s, k == 0 ? "qq" : "qg_gg", c->GetEntries(), t->GetEntries() ); fout.Close(); }
    }
}

#endif
