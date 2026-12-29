#ifndef _OVERLAY_EFF_MB_V1_C_
#define _OVERLAY_EFF_MB_V1_C_
// overlay_eff_mb_v1.C (2026-12-29): jet counts of minimum-bias Au+Au data at the scale of the overlay study, the input of the
// Poisson (chain-formula) sub-leading efficiency "own scale" in overlay_eff_ana_v1.C.
// Input: the PPG-04 minimum-bias data trees (ppg04/auau/data_v001, runs 54911-54913, the runs of the overlay, read only).
// Jets: anti-kT R = 0.3 rho subtraction without flow (jet_rhonf_r03_*), uncalibrated, multiplied by <scale> (1.37, the overlay
// raw / truth); accepted = E > 0 and the vertex-dependent acceptance of overlay_eff_fill_v1.C; selection is_minbias, |z| < 60 cm,
// 0 <= cent_bin < 90.
// Output: <outfile> with h_caljets_all (percentile x pT, 200 x 0.5 GeV, accepted jets >= 5 GeV) and h_calevt (events per percentile),
// the format read by subleading_eff.C.
//   root -l -b -q 'overlay_eff_mb_v1.C+("files.list","out.root",1.37,-1)'
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TTree.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

int overlay_eff_mb_v1( const std::string & filelist, const std::string & outfile, const double scale = 1.37, const Long64_t maxevents = -1 )
{
    const double k_r = 0.3;
    auto accept = [ k_r ]( const float eta, const float z )
    {
        const float az[ 3 ] = { 130.23, 170.299, 301.683 }, rr[ 3 ] = { 93.5, 127.503, 225.87 };
        float lo = -999, hi = 999;
        for ( int i = 0; i < 3; ++i )
        {
            lo = std::max( lo, static_cast< float >( std::asinh( ( -az[ i ] - z ) / rr[ i ] ) ) );
            hi = std::min( hi, static_cast< float >( std::asinh( ( az[ i ] - z ) / rr[ i ] ) ) );
        }
        return eta >= lo + k_r && eta <= hi - k_r;
    };
    auto * fout = TFile::Open( outfile.c_str(), "RECREATE" );
    if ( !fout || fout -> IsZombie() )
    {
        std::cout << "ERROR: overlay_eff_mb_v1 cannot write " << outfile << std::endl;
        return 1;
    }
    auto * h_cj = new TH2D( "h_caljets_all", ";centrality [%];p_{T} [GeV]", 100, 0, 100, 200, 0, 100 );
    auto * h_cevt = new TH1D( "h_calevt", ";centrality [%];events", 100, 0, 100 );
    auto * h_nevt = new TH1D( "h_nevt", ";;entries", 2, 0, 2 );   // 0 read, 1 selected
    auto * h_rawmin = new TH1D( "h_rawmin", ";smallest stored raw jet p_{T} [GeV];events", 100, 0, 10 );

    std::ifstream in( filelist );
    std::string fn;
    Long64_t nread = 0;
    while ( std::getline( in, fn ) )
    {
        if ( fn.empty() ) continue;
        auto * f = TFile::Open( fn.c_str() );
        auto * t = f && !f -> IsZombie() ? static_cast< TTree * >( f -> Get( "T" ) ) : nullptr;
        if ( !t )
        {
            std::cout << "ERROR: overlay_eff_mb_v1 no tree in " << fn << std::endl;
            return 1;
        }
        float zvtx = 0;
        int is_mb = 0, cent_bin = 0;
        std::vector< float > * jpt = nullptr, * jeta = nullptr, * je = nullptr;
        t -> SetBranchStatus( "*", 0 );
        auto on = [ & ]( const char * n, void * p )
        {
            t -> SetBranchStatus( n, 1 );
            t -> SetBranchAddress( n, p );
        };
        on( "zvtx", &zvtx );
        on( "is_minbias", &is_mb );
        on( "cent_bin", &cent_bin );
        on( "jet_rhonf_r03_pt", &jpt );
        on( "jet_rhonf_r03_eta", &jeta );
        on( "jet_rhonf_r03_e", &je );
        const Long64_t n = t -> GetEntries();
        for ( Long64_t e = 0; e < n; ++e )
        {
            if ( maxevents >= 0 && nread >= maxevents ) break;
            t -> GetEntry( e );
            ++nread;
            h_nevt -> Fill( 0.5 );
            if ( !is_mb || std::fabs( zvtx ) >= 60 || cent_bin < 0 || cent_bin >= 90 ) continue;
            h_nevt -> Fill( 1.5 );
            const double pct = cent_bin + 0.5;
            h_cevt -> Fill( pct );
            double rmin = 99;
            for ( size_t k = 0; k < jpt -> size(); ++k )
            {
                rmin = std::min( rmin, static_cast< double >( ( *jpt )[ k ] ) );
                if ( ( *je )[ k ] <= 0 || !accept( ( *jeta )[ k ], zvtx ) ) continue;
                const double p = scale * ( *jpt )[ k ];
                if ( p >= 5.0 ) h_cj -> Fill( pct, p );
            }
            h_rawmin -> Fill( std::min( 9.99, rmin ) );
        }
        f -> Close();
        if ( maxevents >= 0 && nread >= maxevents ) break;
    }
    fout -> cd();
    fout -> Write();
    std::cout << "OK overlay_eff_mb_v1: read " << nread << ", selected " << h_nevt -> GetBinContent( 2 ) << " -> " << outfile << std::endl;
    fout -> Close();
    return 0;
}

#endif
