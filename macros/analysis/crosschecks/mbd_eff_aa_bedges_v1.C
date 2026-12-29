#ifndef _MBD_EFF_AA_BEDGES_V1_C_
#define _MBD_EFF_AA_BEDGES_V1_C_
// mbd_eff_aa_bedges_v1.C (PPG-14, 2026-12-29): minimum-bias HIJING impact-parameter distribution and the b edges of the centrality
// classes 0-10, 10-30, 30-50, 50-90 % (and 90-100 %) as percentiles of the generated HIJING events (no detector requirement).
// Input: the HIJING truth trees of the HIJING events under the embedding, embed_v002_hijtruth_v2/truth_v2_*.root (tree H, branch b;
// condor/sim/hijsumet_truth_v2.sh, all events of the 18329 run-31 HIJING segments). Output: h_b_mb (4000 bins 0-20 fm) and the edges
// (TVectorD b_edges: b at 0, 10, 30, 50, 90, 100 %) in outfile, printed.
// Run: root -l -b -q 'mbd_eff_aa_bedges_v1.C+("truth.list","bedges.root")'

#include <TFile.h>
#include <TH1D.h>
#include <TTree.h>
#include <TVectorD.h>

#include <fstream>
#include <iostream>
#include <string>

int mbd_eff_aa_bedges_v1( const std::string & listfile = "truth.list", const std::string & outfile = "bedges.root" )
{
    TH1D * h = new TH1D( "h_b_mb", "minimum-bias HIJING;b [fm];events", 4000, 0, 20 );
    h -> SetDirectory( nullptr );
    std::ifstream in( listfile ); std::string fn; long ntot = 0; float bmax = 0;
    while ( std::getline( in, fn ) )
    {
        if ( fn.empty() ) continue;
        auto * f = TFile::Open( fn.c_str() );
        if ( !f || f -> IsZombie() ) { std::cout << "ERROR: cannot open " << fn << std::endl; return 1; }
        auto * t = (TTree *) f -> Get( "H" );
        if ( !t ) { std::cout << "ERROR: no tree H in " << fn << std::endl; return 1; }
        float b = -1;
        t -> SetBranchStatus( "*", 0 ); t -> SetBranchStatus( "b", 1 ); t -> SetBranchAddress( "b", &b );
        const long n = t -> GetEntries();
        for ( long i = 0; i < n; ++i ) { t -> GetEntry( i ); h -> Fill( b ); bmax = std::max( bmax, b ); }
        ntot += n;
        delete f;
    }
    if ( ntot == 0 ) { std::cout << "ERROR: no events" << std::endl; return 1; }
    const int nq = 6; double q[ nq ] = { 0.0, 0.10, 0.30, 0.50, 0.90, 1.0 }, x[ nq ];
    h -> GetQuantiles( nq, x, q );
    std::cout << "events " << ntot << ", underflow " << h -> GetBinContent( 0 ) << ", overflow " << h -> GetBinContent( h -> GetNbinsX() + 1 ) << ", max b " << bmax << std::endl;
    TVectorD edges( nq );
    for ( int i = 0; i < nq; ++i ) { edges[ i ] = x[ i ]; std::cout << "b at " << 100 * q[ i ] << " % = " << x[ i ] << " fm" << std::endl; }
    TFile fo( outfile.c_str(), "RECREATE" );
    if ( fo.IsZombie() ) { std::cout << "ERROR: cannot create " << outfile << std::endl; return 1; }
    h -> Write(); edges.Write( "b_edges" ); fo.Close();
    std::cout << "Wrote " << outfile << std::endl;
    return 0;
}

#endif
