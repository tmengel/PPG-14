#ifndef _XCHK_READOUT_CORR_V1_C_
#define _XCHK_READOUT_CORR_V1_C_
// xchk_readout_corr_v1.C (2026-12-23): read-out of cross-check runs of the chain "final_v2" against the nominal, with the nominal
// binning correction of the class applied to both (as the cross checks of the note): per class the unit-area x_J distribution in the
// 7 bins over 0.28-1, the change per bin [%] and the shift of <x_J>.
// Projection as systematics/sys_binning_correction.C: h_flat_unfold_pt1pt2_1 (2 iterations) on the 15 x 15 pT grid, histo_opps::project_xj over the
// leading bins 30-43.2 GeV, sub-leading from 10.1 GeV.
// Inputs : entries  "label=pattern;label=pattern;..." with %d for the class in each pattern (unfolding_hists_AA_cent_%d_r03_nominal.root)
//          nominal  pattern of the nominal run
//          corrfile proj_correction_v11.root (h_corr_nominal_cent<c>)
// Output : text table <out> (also printed)
//   root -l -b -q 'xchk_readout_corr_v1.C("V4TREND=/path/unfolding_hists_AA_cent_%d_r03_nominal.root","<nominal pattern>","<corrfile>","out.txt")'
#include "histo_opps.h"

#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>

#include <cmath>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

int xchk_readout_corr_v1( const std::string & entries, const std::string & nominal, const std::string & corrfile, const std::string & out = "" )
{
    const int k_nx = 7, k_first = 9, n = 15;
    const double xe[ k_nx + 1 ] = { 0.28, 0.336, 0.403, 0.483, 0.579, 0.695, 0.834, 1.0 };
    const char * cn[ 4 ] = { "0-10 %", "10-30 %", "30-50 %", "50-90 %" };
    const double alpha = std::pow( 30.0 / 7.0, 1.0 / 8 );
    auto * f_c = TFile::Open( corrfile.c_str() );
    if ( !f_c || f_c -> IsZombie() )
    {
        std::cout << "xchk_readout_corr_v1 - cannot open " << corrfile << std::endl;
        return 1;
    }
    using Vec = std::vector< double >;
    auto project = [ & ]( const std::string & pattern, int c, TH1 * hc, Vec & v ) -> bool
    {
        auto * f = TFile::Open( Form( pattern.c_str(), c ) );
        if ( !f || f -> IsZombie() ) return false;
        auto * hf = static_cast< TH1 * >( f -> Get( "h_flat_unfold_pt1pt2_1" ) );
        if ( !hf ) return false;
        std::vector< double > pe( n + 1 ), xx( n + 1 );
        for ( int i = 0; i <= n; ++i )
        {
            pe[ i ] = 7.0 * std::pow( alpha, i );
            xx[ i ] = std::pow( alpha, i - n );
        }
        TH2D h2( "h2_tmp", "", n, pe.data(), n, pe.data() );
        TH1D hx( "hx_tmp", "", n, xx.data() );
        h2.SetDirectory( nullptr );
        hx.SetDirectory( nullptr );
        for ( int ib = 0; ib < n * n; ++ib ) h2.SetBinContent( ib / n + 1, ib % n + 1, hf -> GetBinContent( ib + 1 ) );
        histo_opps::project_xj( &h2, &hx, n, 8, 10, 2, 13 );
        v.assign( k_nx, 0 );
        double a = 0;
        for ( int b = 0; b < k_nx; ++b )
        {
            v[ b ] = hx.GetBinContent( k_first + b ) / ( xe[ b + 1 ] - xe[ b ] ) * hc -> GetBinContent( b + 1 );
            a += v[ b ] * ( xe[ b + 1 ] - xe[ b ] );
        }
        for ( auto & x : v ) x /= a;
        f -> Close();
        return a > 0;
    };
    auto mean = [ & ]( const Vec & v )
    {
        double s = 0;
        for ( int b = 0; b < k_nx; ++b ) s += v[ b ] * ( xe[ b + 1 ] - xe[ b ] ) * 0.5 * ( xe[ b ] + xe[ b + 1 ] );
        return s;
    };
    std::vector< std::pair< std::string, std::string > > ent;
    std::stringstream ss( entries );
    std::string tok;
    while ( std::getline( ss, tok, ';' ) )
    {
        const size_t p = tok.find( '=' );
        if ( p != std::string::npos ) ent.emplace_back( tok.substr( 0, p ), tok.substr( p + 1 ) );
    }
    std::ostringstream o;
    o << "# xchk_readout_corr_v1: unit-area x_J over 0.28-1 after the nominal binning correction; change per bin [%] and shift of <x_J> against the nominal\n";
    o << "# nominal: " << nominal << "\n";
    for ( int c = 0; c < 4; ++c )
    {
        auto * hc = static_cast< TH1 * >( f_c -> Get( Form( "h_corr_nominal_cent%d", c ) ) );
        Vec vn;
        if ( !hc || !project( nominal, c, hc, vn ) )
        {
            std::cout << "xchk_readout_corr_v1 - no nominal for class " << c << std::endl;
            return 1;
        }
        o << "\nAu+Au " << cn[ c ] << "\n" << Form( "  %-12s", "nominal" );
        for ( int b = 0; b < k_nx; ++b ) o << Form( " %7.3f", vn[ b ] );
        o << Form( "   <x_J> %.4f\n", mean( vn ) );
        for ( const auto & e : ent )
        {
            Vec v;
            if ( !project( e.second, c, hc, v ) )
            {
                o << Form( "  %-12s missing\n", e.first.c_str() );
                continue;
            }
            o << Form( "  %-12s", e.first.c_str() );
            for ( int b = 0; b < k_nx; ++b ) o << Form( " %7.3f", v[ b ] );
            o << Form( "   <x_J> %.4f  shift %+.4f\n  %-12s", mean( v ), mean( v ) - mean( vn ), "  change %" );
            for ( int b = 0; b < k_nx; ++b ) o << Form( " %+7.1f", 100 * ( v[ b ] / vn[ b ] - 1 ) );
            o << "\n";
        }
    }
    std::cout << o.str();
    if ( !out.empty() )
    {
        std::ofstream f( out );
        f << o.str();
    }
    return 0;
}

#endif
