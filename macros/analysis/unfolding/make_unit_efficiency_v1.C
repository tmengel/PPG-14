// make_unit_efficiency_v1.C (2026-12-21): sub-leading efficiency file with every efficiency set to 1, for the mirrored (all-jet) response
// (condor/analysis/mirror_final_chain_v1.sh). In the mirrored construction the sub-leading inefficiency is carried by the response (the
// reco pair is formed from all reco jets, matched or not), so the data must NOT be divided by it. The data stage (makeUnfoldingHists_v3.C,
// EFF_PER_PAIR: 1 needs h_pt2_bin_correction_<c>) and unfoldData_noempty_AA.cxx (h_pt2_bin_log_correction_<c>) read the file
// <run>/unfolding_hists/probability_hists_AA_r03.root; this macro writes it from the nominal file: every TH1 of the input is cloned with the
// same name and binning, contents 1 and errors 0. Objects that are not TH1 are not copied. The 12-16 mirror used a hand-made unit file with
// h_pt2_bin_log_correction_0-3 only.
//   root -l -b -q 'make_unit_efficiency_v1.C+("probability_hists_AA_r03_nominal.root","probability_hists_AA_r03.root")'
#ifndef _MAKE_UNIT_EFFICIENCY_V1_C_
#define _MAKE_UNIT_EFFICIENCY_V1_C_

#include <TFile.h>
#include <TH1.h>
#include <TKey.h>

#include <iostream>
#include <string>

int make_unit_efficiency_v1( const std::string & infile, const std::string & outfile )
{
    auto * fi = TFile::Open( infile.c_str() );
    if( !fi || fi -> IsZombie() ) { std::cout << "ERROR: cannot open " << infile << std::endl; return 1; }
    auto * fo = TFile::Open( outfile.c_str(), "CREATE" );
    if( !fo || fo -> IsZombie() ) { std::cout << "ERROR: cannot create " << outfile << " (exists?)" << std::endl; return 1; }
    int n = 0, nlog = 0, nfine = 0;
    for( auto * k : *fi -> GetListOfKeys() )
    {
        auto * o = ( (TKey *) k ) -> ReadObj();
        if( !o -> InheritsFrom( "TH1" ) ) continue;
        auto * h = (TH1 *) o -> Clone( o -> GetName() );
        h -> SetDirectory( fo );
        for( int b = 0; b <= h -> GetNcells() - 1; ++b ) { h -> SetBinContent( b, 1.0 ); h -> SetBinError( b, 0.0 ); }
        fo -> cd(); h -> Write( o -> GetName(), TObject::kOverwrite );
        const std::string nm = o -> GetName();
        if( nm.rfind( "h_pt2_bin_log_correction_", 0 ) == 0 ) ++nlog;
        if( nm.rfind( "h_pt2_bin_correction_", 0 ) == 0 ) ++nfine;
        ++n;
    }
    fo -> Close(); fi -> Close();
    std::cout << "make_unit_efficiency_v1: " << n << " histograms set to 1 (" << nlog << " h_pt2_bin_log_correction_, " << nfine
              << " h_pt2_bin_correction_), wrote " << outfile << std::endl;
    return ( nlog >= 4 && nfine >= 4 ) ? 0 : 1;
}
#endif
