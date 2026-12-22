#ifndef _MAKE_UNITY_EFFICIENCY_V1_C_
#define _MAKE_UNITY_EFFICIENCY_V1_C_
// make_unity_efficiency_v1.C (2026-12-22): copy of a sub-leading efficiency file (probability_hists_AA_r03*.root) with every
// histogram set to 1 in all bins (errors 0), i.e. no efficiency correction. Input of the cross check "NOEFF" of the chain
// final_v2 (final_v2_noeff_v1.sh): the size of the efficiency correction on the result, used as the upper limit of the
// inclusive-selection term per x_J bin (an uncertainty of a correction is not taken larger than the correction).
// Input: <infile>. Output: <outfile> (not overwritten).
//   root -l -b -q 'make_unity_efficiency_v1.C("<infile>","<outfile>")'
#include <TFile.h>
#include <TH1.h>
#include <TKey.h>
#include <TSystem.h>

#include <iostream>
#include <string>

int make_unity_efficiency_v1( const std::string & infile, const std::string & outfile )
{
    if ( !gSystem -> AccessPathName( outfile.c_str() ) ) { std::cout << "make_unity_efficiency_v1 - " << outfile << " exists" << std::endl; return 1; }
    auto * fi = TFile::Open( infile.c_str() );
    if ( !fi || fi -> IsZombie() ) { std::cout << "make_unity_efficiency_v1 - cannot open " << infile << std::endl; return 1; }
    auto * fo = TFile::Open( outfile.c_str(), "CREATE" );
    if ( !fo || fo -> IsZombie() ) return 1;
    int n = 0;
    for ( auto * ko : *fi -> GetListOfKeys() )
    {
        auto * o = ( (TKey *) ko ) -> ReadObj();
        if ( o -> InheritsFrom( "TH1" ) )
        {
            auto * h = (TH1 *) o;
            for ( int b = 0; b <= h -> GetNcells(); ++b ) { h -> SetBinContent( b, 1. ); h -> SetBinError( b, 0. ); }
            ++n;
        }
        fo -> cd();
        o -> Write( ko -> GetName() );
    }
    fo -> Close();
    std::cout << "Wrote " << outfile << " (" << n << " histograms set to 1)" << std::endl;
    return 0;
}
#endif
