#ifndef _CENTCALIB_TABLE_C_
#define _CENTCALIB_TABLE_C_

// centcalib_table.C (ppg14 lead 24, 2026-12-13). The centrality tables of the seven run-number neighbours of the nine
// recovered runs, as an input for data_tree.C / dijet_ntuple.C (re-assignment of the class of the nine, method "nn" of
// centcalib_derive.C: the calibration of the nearest neighbour taken as is, s = 1). CEO 12-13: rebuild the nine with the
// neighbour-table centrality.
//
// Per neighbour, per bunch class b = 0, 1, 2 (main, -5 ns, +5 ns) and pooled (b = 3: classes 0-2 together, used for events with
// another bunch class), per z bin (12 x 10 cm in |z| < 60 cm):
//   h_above_<run>_b<b>  (z bin, k)  counts with Q = mbd_q_N + mbd_q_S >= k (unit charge bins, k = 0..2500, k = 2500 is 0)
//   h_fcls_<run>_b<b>   (z bin, c)  fraction of the events with official class 1..c (c = 1..100; class -1 is in the total only)
// The bunch classes are kept apart because the official calo001 calibration of the neighbours has one map per bunch class: at a
// fixed class the median Q of the -5 ns events is 0.5 % lower and of the +5 ns events 1 % higher than of the main bunch
// (skim_part_03, |z| < 10 cm, classes 5-70). The deck's nn numbers (centcalib_derive.C) used the pooled map.
// nn_map (TNamed): "<nine run>:<neighbour> ..." with the nearest neighbour in run number.
// Input: the skims of centcalib_skim.C (tree C; is_minbias, |z| < 60 cm, no untimed MBD tube); only the neighbours are read.
// Run: root -l -b -q 'centcalib_table.C+("skim/a.root,skim/b.root","centcalib_tables_nn.root")'

#include <TChain.h>
#include <TFile.h>
#include <TH2D.h>
#include <TNamed.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <map>
#include <string>
#include <vector>

int centcalib_table( const std::string & skims = "skim/skim_part_*.root",
                        const std::string & outfile = "centcalib_tables_nn.root" )
{
    const std::vector< int > k_nine = { 54677, 54684, 54689, 54693, 54697, 54754, 54768, 54794, 54798 };
    const std::vector< int > k_nb = { 54676, 54682, 54707, 54747, 54748, 54803, 54804 };
    const int k_nq = 2500;
    const int k_nz = 12;
    const int k_nc = 100;
    const int k_nb_cls = 4;
    const double k_zmax = 60;

    auto * ch = new TChain( "C" );
    for( size_t i0 = 0; i0 <= skims.size(); )
    {
        const size_t i1 = std::min( skims.find( ',', i0 ), skims.size() );
        if( i1 > i0 ) { ch -> Add( skims.substr( i0, i1 - i0 ).c_str() );
}
        i0 = i1 + 1;
    }
    if( ch -> GetNtrees() == 0 )
    {
        std::cout << "centcalib_table - no skims " << skims << std::endl;
        return 1;
    }
    int run = 0;
    int cent = 0;
    int bunch = 0;
    float z = 0;
    float q = 0;
    ch -> SetBranchStatus( "*", false );
    for( const char * b : { "run", "cent", "bunch", "z", "q" } ) { ch -> SetBranchStatus( b, true );
}
    ch -> SetBranchAddress( "run", &run ); ch -> SetBranchAddress( "cent", &cent ); ch -> SetBranchAddress( "bunch", &bunch );
    ch -> SetBranchAddress( "z", &z ); ch -> SetBranchAddress( "q", &q );
    auto zbin = [ & ]( float zz ) { return std::clamp( static_cast< int >( ( zz + k_zmax ) / ( 2 * k_zmax / k_nz ) ), 0, k_nz - 1 ); };

    // counts per neighbour, bunch class (3 = pooled), z bin: charge in unit bins and official class
    std::map< int, std::vector< std::vector< std::vector< double > > > > hq;
    std::map< int, std::vector< std::vector< std::vector< double > > > > hc;
    for( const int r : k_nb )
    {
        hq[ r ].assign( k_nb_cls, std::vector< std::vector< double > >( k_nz, std::vector< double >( k_nq, 0 ) ) );
        hc[ r ].assign( k_nb_cls, std::vector< std::vector< double > >( k_nz, std::vector< double >( k_nc + 1, 0 ) ) );
    }
    const long nent = ch -> GetEntries();
    long nused = 0;
    for( long i = 0; i < nent; i++ )
    {
        ch -> GetEntry( i );
        if( !hq.contains( run ) || bunch < 0 || bunch > 2 ) { continue;
}
        const int iz = zbin( z );
        const int k = std::clamp( static_cast< int >( q ), 0, k_nq - 1 );
        const int c = std::clamp( cent, 0, k_nc );
        for( const int b : { bunch, 3 } )
        {
            hq[ run ][ b ][ iz ][ k ] += 1;
            hc[ run ][ b ][ iz ][ c ] += 1;
        }
        nused++;
    }
    std::cout << "centcalib_table - " << nent << " entries, " << nused << " of the neighbours (bunch classes 0-2)" << std::endl;

    TFile * fout = TFile::Open( outfile.c_str(), "RECREATE" );
    if( !fout || fout -> IsZombie() )
    {
        std::cout << "centcalib_table - cannot create " << outfile << std::endl;
        return 1;
    }
    for( const int r : k_nb )
    {
        for( int b = 0; b < k_nb_cls; b++ )
        {
            auto * h_above = new TH2D( Form( "h_above_%d_b%d", r, b ), ";z bin;Q_{MBD} threshold", k_nz, 0, k_nz, k_nq + 1, 0, k_nq + 1 );
            auto * h_fcls = new TH2D( Form( "h_fcls_%d_b%d", r, b ), ";z bin;official class", k_nz, 0, k_nz, k_nc + 1, 0, k_nc + 1 );
            double nmin = 1e30;
            for( int iz = 0; iz < k_nz; iz++ )
            {
                std::vector< double > above( k_nq + 1, 0 );
                for( int k = k_nq - 1; k >= 0; k-- ) { above[ k ] = above[ k + 1 ] + hq[ r ][ b ][ iz ][ k ];
}
                for( int k = 0; k <= k_nq; k++ ) { h_above -> SetBinContent( iz + 1, k + 1, above[ k ] );
}
                double cum = 0;
                for( int c = 1; c <= k_nc; c++ )
                {
                    cum += hc[ r ][ b ][ iz ][ c ];
                    h_fcls -> SetBinContent( iz + 1, c + 1, above[ 0 ] > 0 ? cum / above[ 0 ] : 0 );
                }
                nmin = std::min( nmin, above[ 0 ] );
            }
            std::cout << "  " << r << " b" << b << ": " << h_above -> Integral( 1, k_nz, 1, 1 ) << " events, fewest in a z bin " << nmin << std::endl;
            if( nmin < 1000 ) { std::cout << "centcalib_table - WARNING: " << r << " b" << b << " has a z bin with " << nmin << " events" << std::endl;
}
        }
    }
    std::string map;
    for( const int r : k_nine )
    {
        int best = k_nb[ 0 ];
        for( const int o : k_nb ) { if( std::abs( o - r ) < std::abs( best - r ) ) { best = o; 
}}
        map += Form( "%s%d:%d", map.empty() ? "" : " ", r, best );
    }
    TNamed( "nn_map", map.c_str() ).Write();
    TNamed( "skims", skims.c_str() ).Write();
    fout -> Write();
    fout -> Close();
    std::cout << "centcalib_table - nn_map " << map << std::endl;
    std::cout << "centcalib_table - wrote " << outfile << std::endl;
    return 0;
}

#endif
