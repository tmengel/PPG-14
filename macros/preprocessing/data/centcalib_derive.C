#ifndef _CENTCALIB_DERIVE_C_
#define _CENTCALIB_DERIVE_C_

// centcalib_derive.C (ppg14 lead 24, 2026-12-13). Our own centrality calibration of the nine recovered runs, from the
// skims of centcalib_skim.C (tree C). Tanner 12-13: "Can you make your own cent calibs? Or use neighboring runs."
//
// Why: the nine runs got the older, single-class CentralityScale / Centrality / CentralityVertexScale payloads in calo004
// (divisions 1769 vs 1833 at 1 %, no classes 99-100, 10 instead of 22 vertex bins, hit cut |t| < 20 ns instead of the
// bunch-class window), their neighbours the calo001 bunch-class set. The tree keeps the MbdOut charge sum
// Q = mbd_q_S + mbd_q_N (no run or vertex scale), so the class can be re-assigned offline.
//
// Method (the official one, in tree Q): the reference is the seven run-number neighbours (official classes). Per z bin
// (12 x 10 cm, which takes the place of the vertex scale), the reference gives the survival function S_z(Q) = fraction of
// events with charge above Q, and the official class fractions F_z(c) = fraction with class <= c. A run gets a scale s on
// its charge, fitted so that the shape of s Q in 0-60 % (30 bins of 2 % between reference boundaries, per z bin, normalised
// inside 0-60 % so that the peripheral content of the run does not enter) matches the reference; then an event gets
// p = S_z(s Q) and the class c = the smallest c with F_z(c) >= p (official convention: class c = (c-1, c] %).
//   own : s fitted per run (nine runs, each neighbour against the other six, each run of the 118 sample)
//   nn  : Tanner's alternative, the calibration of the nearest neighbour taken as is: its S_z and F_z, s = 1
// Events: bunch class 0-2 (main, -5 ns, +5 ns); the analysis classes are cent in [0,10), [10,30), [30,50), [50,90) as in
// the run validation (with class c = (c-1, c] % this is 0-9, 9-29, 29-49, 49-89 %: noted in the deck).
// Output: histograms (charge, class distributions, sum E_T profiles, MB / leading-jet / pair counts per analysis class) and
// a text file with the fitted scales.
// Run: root -l -b -q 'centcalib_derive.C+("skim/a.root,skim/b_*.root","out.root","scales.txt")' (skims: comma-separated patterns)

#include <dijetana/DijetUtils.h>

#include <TChain.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TProfile.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <string>
#include <vector>

int centcalib_derive( const std::string & skims = "skim/skim_part_*.root",
                         const std::string & outfile = "centcalib_derive.root",
                         const std::string & txtfile = "centcalib_scales.txt" )
{
    const std::set< int > k_nine = { 54677, 54684, 54689, 54693, 54697, 54754, 54768, 54794, 54798 };
    const std::vector< int > k_nb = { 54676, 54682, 54707, 54747, 54748, 54803, 54804 };
    const int k_nq = 2500;
    const int k_nz = 12;
    const int k_nc = 100;
    const double k_qmax = 2500;
    const double k_zmax = 60;
    const double k_lead = 25.0103;
    const double k_sub = 10.0717;
    const double k_pmin = 30;
    const double k_pmax = 62.1;
    const double k_dphi = 7 * M_PI / 8;
    // analysis classes: CENTRALITY_EDGES of configs/analysis.config
    const std::vector< double > class_edges = DijetUtils::AnalysisConfig().get_list( "CENTRALITY_EDGES" );
    const std::vector< int > k_acls( class_edges.begin(), class_edges.end() );

    auto * ch = new TChain( "C" );
    // skims: comma-separated list of file patterns (keeps incomplete skims of a killed pass out)
    for( size_t i0 = 0; i0 <= skims.size(); )
    {
        const size_t i1 = std::min( skims.find( ',', i0 ), skims.size() );
        if( i1 > i0 ) { ch -> Add( skims.substr( i0, i1 - i0 ).c_str() );
}
        i0 = i1 + 1;
    }
    if( ch -> GetNtrees() == 0 )
    {
        std::cout << "centcalib_derive - no skims " << skims << std::endl;
        return 1;
    }
    int run = 0;
    int cent = 0;
    int bunch = 0;
    int bad = 0;
    int ngood = 0;
    float z = 0;
    float q = 0;
    float sumet = 0;
    float pt1 = 0;
    float pt2 = 0;
    float dphi = 0;
    ch -> SetBranchAddress( "run", &run ); ch -> SetBranchAddress( "z", &z ); ch -> SetBranchAddress( "q", &q );
    ch -> SetBranchAddress( "cent", &cent ); ch -> SetBranchAddress( "bunch", &bunch ); ch -> SetBranchAddress( "sumet", &sumet );
    ch -> SetBranchAddress( "pt1", &pt1 ); ch -> SetBranchAddress( "pt2", &pt2 ); ch -> SetBranchAddress( "dphi", &dphi );
    ch -> SetBranchAddress( "bad", &bad ); ch -> SetBranchAddress( "ngood", &ngood );
    const long nent = ch -> GetEntries();
    auto zbin = [ & ]( float zz ) { return std::clamp( static_cast< int >( ( zz + k_zmax ) / ( 2 * k_zmax / k_nz ) ), 0, k_nz - 1 ); };

    // pass 1: per run and z bin, charge histograms (counts in unit bins) and official class counts
    std::map< int, std::vector< std::vector< double > > > hq;
    std::map< int, std::vector< std::vector< double > > > hc;
    for( long i = 0; i < nent; i++ )
    {
        ch -> GetEntry( i );
        if( bunch < 0 || bunch > 2 ) { continue;
}
        if( !hq.contains( run ) )
        {
            hq[ run ].assign( k_nz, std::vector< double >( k_nq, 0 ) );
            hc[ run ].assign( k_nz, std::vector< double >( k_nc + 1, 0 ) );
        }
        const int iz = zbin( z );
        hq[ run ][ iz ][ std::clamp( static_cast< int >( q ), 0, k_nq - 1 ) ] += 1;
        hc[ run ][ iz ][ std::clamp( cent, 0, k_nc ) ] += 1;   // class -1 (none) counted as 0
    }
    std::cout << "centcalib_derive - pass 1: " << nent << " entries, " << hq.size() << " runs" << std::endl;

    // a calibration table: per z bin the cumulative charge counts from the top and the official class fractions
    struct Table
    {
        std::vector< std::vector< double > > above;   // above[z][k] = counts with Q >= k (unit bins), above[z][k_nq] = 0
        std::vector< std::vector< double > > fcls;    // fcls[z][c] = fraction with official class 1..c
        std::vector< double > ntot;
    };
    auto make_table = [ & ]( const std::vector< int > & runs )
    {
        Table t;
        t.above.assign( k_nz, std::vector< double >( k_nq + 1, 0 ) );
        t.fcls.assign( k_nz, std::vector< double >( k_nc + 1, 0 ) );
        t.ntot.assign( k_nz, 0 );
        for( int iz = 0; iz < k_nz; iz++ )
        {
            std::vector< double > hsum( k_nq, 0 );
            std::vector< double > csum( k_nc + 1, 0 );
            for( const int r : runs )
            {
                if( !hq.contains( r ) ) { continue;
}
                for( int k = 0; k < k_nq; k++ ) { hsum[ k ] += hq[ r ][ iz ][ k ];
}
                for( int c = 0; c <= k_nc; c++ ) { csum[ c ] += hc[ r ][ iz ][ c ];
}
            }
            for( int k = k_nq - 1; k >= 0; k-- ) { t.above[ iz ][ k ] = t.above[ iz ][ k + 1 ] + hsum[ k ];
}
            t.ntot[ iz ] = t.above[ iz ][ 0 ];
            double cum = 0;
            for( int c = 1; c <= k_nc; c++ ) { cum += csum[ c ]; t.fcls[ iz ][ c ] = t.ntot[ iz ] > 0 ? cum / t.ntot[ iz ] : 0; }
        }
        return t;
    };
    // counts with charge above x (linear inside the unit bin)
    auto above_at = []( const std::vector< double > & above, double x )
    {
        const int n = above.size() - 1;
        if( x <= 0 ) { return above[ 0 ];
}
        if( x >= n ) { return 0.0;
}
        const int k = static_cast< int >( x );
        const double f = x - k;
        return above[ k ] - f * ( above[ k ] - above[ k + 1 ] );
    };
    // charge at which the fraction above equals p (inverse of the survival function)
    auto q_at = []( const std::vector< double > & above, double p )
    {
        const double target = p * above[ 0 ];
        const int n = above.size() - 1;
        for( int k = n - 1; k >= 0; k-- )
        {
            if( above[ k ] >= target )
            {
                const double d = above[ k ] - above[ k + 1 ];
                return d > 0 ? k + ( above[ k ] - target ) / d : static_cast< double >( k );
            }
        }
        return 0.0;
    };
    auto run_above = [ & ]( int r, int iz )
    {
        std::vector< double > a( k_nq + 1, 0 );
        for( int k = k_nq - 1; k >= 0; k-- ) { a[ k ] = a[ k + 1 ] + hq[ r ][ iz ][ k ];
}
        return a;
    };
    // fit of the charge scale of run r against table t: chi2 of the 2 % slices in 0-60 %, normalised inside 0-60 %
    auto fit_scale = [ & ]( int r, const Table & t, double & err, double & chi2min, int & ndf )
    {
        const int nsl = 30;
        std::vector< std::vector< double > > bnd( k_nz, std::vector< double >( nsl + 1, 0 ) );
        std::vector< std::vector< double > > ra( k_nz );
        for( int iz = 0; iz < k_nz; iz++ )
        {
            ra[ iz ] = run_above( r, iz );
            for( int k = 0; k <= nsl; k++ ) { bnd[ iz ][ k ] = k == 0 ? 1e9 : q_at( t.above[ iz ], 0.02 * k );
}
        }
        auto chi2 = [ & ]( double s, int & nd )
        {
            double c2 = 0;
            nd = 0;
            for( int iz = 0; iz < k_nz; iz++ )
            {
                if( t.ntot[ iz ] < 1000 || ra[ iz ][ 0 ] < 1000 ) { continue;
}
                const double ntot = above_at( ra[ iz ], bnd[ iz ][ nsl ] / s );
                if( ntot < 300 ) { continue;
}
                for( int k = 0; k < nsl; k++ )
                {
                    const double n = above_at( ra[ iz ], bnd[ iz ][ k + 1 ] / s ) - ( k == 0 ? 0 : above_at( ra[ iz ], bnd[ iz ][ k ] / s ) );
                    const double e = ntot / nsl;
                    c2 += ( n - e ) * ( n - e ) / e;
                    nd++;
                }
                nd--;
            }
            return c2;
        };
        double best = 1;
        double cbest = 1e30;
        for( double s = 0.90; s <= 1.10; s += 0.0002 )
        {
            int nd = 0;
            const double c2 = chi2( s, nd );
            if( c2 < cbest ) { cbest = c2; best = s; ndf = nd; }
        }
        // error from the parabola through the scan (delta chi2 = 1)
        const double h = 0.002;
        int nd = 0;
        const double cl = chi2( best - h, nd );
        const double cr = chi2( best + h, nd );
        const double curv = ( cl + cr - 2 * cbest ) / ( h * h );
        err = curv > 0 ? std::sqrt( 2.0 / curv ) : -1;
        chi2min = cbest;
        return best;
    };
    // class of a charge x in z bin iz with table t
    auto assign = [ & ]( const Table & t, int iz, double x )
    {
        const double p = t.ntot[ iz ] > 0 ? above_at( t.above[ iz ], x ) / t.ntot[ iz ] : 1;
        for( int c = 1; c <= k_nc; c++ ) { if( t.fcls[ iz ][ c ] >= p ) { return c; 
}}
        return k_nc;
    };

    const Table t_ref = make_table( k_nb );
    std::map< int, Table > t_nb;
    std::map< int, Table > t_loo;
    for( const int r : k_nb )
    {
        t_nb[ r ] = make_table( { r } );
        std::vector< int > others;
        for( const int o : k_nb ) { if( o != r ) { others.push_back( o ); 
}}
        t_loo[ r ] = make_table( others );
    }
    auto nearest = [ & ]( int r )
    {
        int best = k_nb[ 0 ];
        for( const int o : k_nb ) { if( std::abs( o - r ) < std::abs( best - r ) ) { best = o; 
}}
        return best;
    };

    // scales: every run against the neighbour reference (the neighbours themselves leave-one-out)
    std::map< int, double > scale;
    std::ofstream txt( txtfile );
    txt << "# run\tgroup\ts_own\terr\tchi2\tndf\tnearest_neighbour\n";
    std::set< int > nbset( k_nb.begin(), k_nb.end() );
    for( auto & [ r, v ] : hq )
    {
        double err = 0;
        double c2 = 0;
        int ndf = 0;
        const bool is_nb = nbset.contains( r );
        const double s = fit_scale( r, is_nb ? t_loo[ r ] : t_ref, err, c2, ndf );
        scale[ r ] = s;
        std::string grp = "118"; if ( k_nine.contains( r ) ) { grp = "nine"; } else if ( is_nb ) { grp = "neighbour"; }
        txt << r << "\t" << grp << "\t" << s << "\t" << err << "\t" << c2 << "\t" << ndf << "\t" << nearest( r ) << "\n";
        if( grp != "118" ) { std::cout << r << " " << grp << " s = " << s << " +- " << err << " chi2/ndf " << c2 << "/" << ndf << std::endl;
}
    }
    txt.close();

    // pass 2: re-assignment and the comparisons
    TFile * fout = TFile::Open( outfile.c_str(), "RECREATE" );
    const std::vector< std::string > groups = { "nine", "nb", "r118" };
    const std::vector< std::string > methods = { "off", "own", "nn" };
    std::map< std::string, TH1D * > h_cent;
    std::map< std::string, TH1D * > h_q;
    std::map< std::string, TH1D * > h_qs;
    std::map< std::string, TH1D * > h_nmb;
    std::map< std::string, TH1D * > h_nlead;
    std::map< std::string, TH1D * > h_npair;
    std::map< std::string, TProfile * > p_sumet;
    for( const auto & g : groups )
    {
        h_q[ g ] = new TH1D( Form( "h_q_%s", g.c_str() ), ";Q_{MBD};events", 250, 0, k_qmax );
        h_qs[ g ] = new TH1D( Form( "h_qs_%s", g.c_str() ), ";s #times Q_{MBD};events", 250, 0, k_qmax );
        for( const auto & m : methods )
        {
            const std::string k = g + "_" + m;
            h_cent[ k ] = new TH1D( Form( "h_cent_%s", k.c_str() ), ";centrality [%];events", 100, 0, 100 );
            p_sumet[ k ] = new TProfile( Form( "p_sumet_%s", k.c_str() ), ";centrality [%];#LT#Sigma E_{T}#GT [GeV]", 100, 0, 100 );
            h_nmb[ k ] = new TH1D( Form( "h_nmb_%s", k.c_str() ), ";class;MB events", 4, 0, 4 );
            h_nlead[ k ] = new TH1D( Form( "h_nlead_%s", k.c_str() ), ";class;events with leading jet", 4, 0, 4 );
            h_npair[ k ] = new TH1D( Form( "h_npair_%s", k.c_str() ), ";class;dijet pairs", 4, 0, 4 );
        }
    }
    std::map< int, TH1D * > h_cent_run_off;
    std::map< int, TH1D * > h_cent_run_own;
    std::map< int, TH1D * > h_cent_run_nn;
    std::map< int, TH1D * > h_q_run;
    std::map< int, TH1D * > h_qs_run;
    for( const int r : k_nine )
    {
        h_cent_run_off[ r ] = new TH1D( Form( "h_cent_off_%d", r ), ";centrality [%];events", 100, 0, 100 );
        h_cent_run_own[ r ] = new TH1D( Form( "h_cent_own_%d", r ), ";centrality [%];events", 100, 0, 100 );
        h_cent_run_nn[ r ] = new TH1D( Form( "h_cent_nn_%d", r ), ";centrality [%];events", 100, 0, 100 );
        h_q_run[ r ] = new TH1D( Form( "h_q_%d", r ), ";Q_{MBD};events", 250, 0, k_qmax );
        h_qs_run[ r ] = new TH1D( Form( "h_qs_%d", r ), ";s #times Q_{MBD};events", 250, 0, k_qmax );
    }
    auto acls = [ & ]( int c )
    {
        for( int k = 0; k + 1 < (int) k_acls.size(); k++ ) { if( c >= k_acls[ k ] && c < k_acls[ k + 1 ] ) { return k; 
}}
        return -1;
    };
    // closure of the method on the neighbours: same class as the official one
    TH2D * h_closure = new TH2D( "h_closure_nb", ";official class;own class (leave-one-out)", 100, 0.5, 100.5, 100, 0.5, 100.5 );
    for( long i = 0; i < nent; i++ )
    {
        ch -> GetEntry( i );
        if( bunch < 0 || bunch > 2 ) { continue;
}
        const bool is_nine = k_nine.contains( run );
        const bool is_nb = nbset.contains( run );
        std::string g = "r118"; if ( is_nine ) { g = "nine"; } else if ( is_nb ) { g = "nb"; }
        const int iz = zbin( z );
        const double s = scale[ run ];
        std::map< std::string, int > cls;
        cls[ "off" ] = cent;
        cls[ "own" ] = assign( is_nb ? t_loo[ run ] : t_ref, iz, s * q );
        cls[ "nn" ] = is_nine ? assign( t_nb[ nearest( run ) ], iz, q ) : cent;
        h_q[ g ] -> Fill( q );
        h_qs[ g ] -> Fill( s * q );
        if( is_nb ) { h_closure -> Fill( cent, cls[ "own" ] );
}
        if( is_nine )
        {
            h_q_run[ run ] -> Fill( q );
            h_qs_run[ run ] -> Fill( s * q );
            if( cent > 0 ) { h_cent_run_off[ run ] -> Fill( cent - 0.5 );
}
            h_cent_run_own[ run ] -> Fill( cls[ "own" ] - 0.5 );
            h_cent_run_nn[ run ] -> Fill( cls[ "nn" ] - 0.5 );
        }
        const bool lead = !bad && ngood >= 2 && pt1 >= k_lead;
        const bool pair = lead && pt1 >= k_pmin && pt1 < k_pmax && pt2 >= k_sub && dphi >= k_dphi;
        for( const auto & m : methods )
        {
            const int c = cls[ m ];
            const std::string k = g + "_" + m;
            if( c > 0 )
            {
                h_cent[ k ] -> Fill( c - 0.5 );
                p_sumet[ k ] -> Fill( c - 0.5, sumet );
            }
            const int a = acls( c );
            if( a < 0 ) { continue;
}
            h_nmb[ k ] -> Fill( a );
            if( lead ) { h_nlead[ k ] -> Fill( a );
}
            if( pair ) { h_npair[ k ] -> Fill( a );
}
        }
    }
    fout -> Write();
    fout -> Close();
    std::cout << "centcalib_derive - wrote " << outfile << " and " << txtfile << std::endl;
    return 0;
}

#endif
