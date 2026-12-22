#ifndef _TREE_COMPARE_V1_C_
#define _TREE_COMPARE_V1_C_
// tree_compare_v1.C (2026-12-22): compares the TTree <tree> of two files leaf by leaf, for the reproduction run of the final chain
// (reproduced against stored unfolding input and response trees): number of entries, and per leaf the number of values, their
// sum and the sum of squares (double precision, entry order). Identical files give identical numbers; a difference prints the leaf.
// Prints "TREECMP <file> entries <a> <b> leaves <n> differing <k>". Returns 0 if nothing differs.
//   root -l -b -q 'tree_compare_v1.C("<file a>","<file b>","T")'
#include <TFile.h>
#include <TLeaf.h>
#include <TTree.h>

#include <cmath>
#include <iostream>
#include <string>

int tree_compare_v1( const std::string & fa, const std::string & fb, const std::string & tree = "T" )
{
    auto * a = TFile::Open( fa.c_str() ); auto * b = TFile::Open( fb.c_str() );
    if ( !a || a -> IsZombie() || !b || b -> IsZombie() ) { std::cout << "TREECMP cannot open " << fa << " / " << fb << std::endl; return 1; }
    auto * ta = (TTree *) a -> Get( tree.c_str() ); auto * tb = (TTree *) b -> Get( tree.c_str() );
    if ( !ta || !tb ) { std::cout << "TREECMP no tree " << tree << std::endl; return 1; }
    ta -> SetEstimate( -1 ); tb -> SetEstimate( -1 );
    int nleaf = 0, ndiff = 0;
    if ( ta -> GetEntries() != tb -> GetEntries() ) ++ndiff;
    for ( auto * lo : *ta -> GetListOfLeaves() )
    {
        const std::string n = lo -> GetName();
        ++nleaf;
        if ( !tb -> GetLeaf( n.c_str() ) ) { std::cout << "  leaf " << n << " missing in the second file" << std::endl; ++ndiff; continue; }
        const Long64_t na = ta -> Draw( n.c_str(), "", "goff" ), nb = tb -> Draw( n.c_str(), "", "goff" );
        double sa = 0, qa = 0, sb = 0, qb = 0;
        for ( Long64_t i = 0; i < na; ++i ) { const double v = ta -> GetV1()[i]; if ( std::isfinite( v ) ) { sa += v; qa += v * v; } }
        for ( Long64_t i = 0; i < nb; ++i ) { const double v = tb -> GetV1()[i]; if ( std::isfinite( v ) ) { sb += v; qb += v * v; } }
        if ( na != nb || sa != sb || qa != qb ) { std::cout << "  leaf " << n << ": n " << na << " / " << nb << ", sum " << sa << " / " << sb << ", sum2 " << qa << " / " << qb << std::endl; ++ndiff; }
    }
    if ( tb -> GetListOfLeaves() -> GetEntries() != nleaf ) ++ndiff;
    std::cout << "TREECMP " << fa.substr( fa.rfind( '/' ) + 1 ) << " entries " << ta -> GetEntries() << " " << tb -> GetEntries() << " leaves " << nleaf << " differing " << ndiff << std::endl;
    return ndiff ? 2 : 0;
}
#endif
