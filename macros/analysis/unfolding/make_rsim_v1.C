// PPG-14 copy (2026-12-21) of desk work-sphnxuser03/condor_mirror/make_rsim_v1.C; code unchanged, include guard added.
// Used by condor/analysis/mirror_final_chain_v1.sh: root -l -b -q 'make_rsim_v1.C+("<dir with h_etain files>","<out prefix>")'
// make_rsim_v1.C (desk work-sphnxuser03, 2026-12-16): r(class, reco pT2 bin) of the mirrored response, the data's combinatoric rule
// (makeUnfoldingHists.C) applied to the simulation: window background = r x (pairs in the sideband bins 9-26 of 32),
//   r = Int_{7pi/8}^{pi} T / ( 18 x pi/32 x <T>_{0.8-2.5} ),  T = 1 + 2 v2 cos 2dphi + 2 v3 cos 3dphi
// with v2, v3 fitted (dphi <= 2.5) to the simulation's own |deta| > 0.8 leading-partner pairs (h_etain of comb_closure_fill_v9desk, reco
// leading rows 25-62 GeV, summed over all samples), as the data fit their own; flat: v2 = v3 = 0 (r = 4/18).
// Output: <out>_fit.txt and <out>_flat.txt, lines "class j r".
#ifndef _MAKE_RSIM_V1_C_
#define _MAKE_RSIM_V1_C_

#include <TFile.h>
#include <TH1D.h>
#include <TMath.h>
#include <TSystemDirectory.h>
#include <cmath>
#include <cstdio>
#include <map>
#include <string>
void make_rsim_v1( const char * simdir, const char * out )
{
    std::map< std::string, TH1D * > H;
    TSystemDirectory dir( "d", simdir );
    for( auto * o : *dir.GetListOfFiles() )
    {
        std::string fn = o -> GetName(); if( fn.size() < 6 || fn.substr( fn.size() - 5 ) != ".root" ) continue;
        TFile * f = TFile::Open( ( std::string( simdir ) + "/" + fn ).c_str() );
        for( auto * k : *f -> GetListOfKeys() ) { std::string n = k -> GetName(); if( n.rfind( "h_etain_c", 0 ) ) continue;
            auto * h = (TH1D *) f -> Get( n.c_str() ); auto it = H.find( n ); if( it == H.end() ) { auto * c = (TH1D *) h -> Clone( ( n + "_s" ).c_str() ); c -> SetDirectory( nullptr ); H[ n ] = c; } else it -> second -> Add( h ); }
        f -> Close();
    }
    const double PI = TMath::Pi();
    auto I = [ & ]( double v2, double v3, double lo, double hi ) { return ( hi - lo ) + v2 * ( std::sin( 2 * hi ) - std::sin( 2 * lo ) ) + 2 * v3 / 3 * ( std::sin( 3 * hi ) - std::sin( 3 * lo ) ); };
    auto rr = [ & ]( double v2, double v3 ) { return I( v2, v3, 7 * PI / 8, PI ) / ( 18 * PI / 32 * I( v2, v3, 0.8, 2.5 ) / 1.7 ); };
    FILE * ff = fopen( Form( "%s_fit.txt", out ), "w" ), * fl = fopen( Form( "%s_flat.txt", out ), "w" );
    fprintf( ff, "# make_rsim_v1 (simulation's own v2 / v3 per class and reco pT2 bin, %s)\n", simdir ); fprintf( fl, "# make_rsim_v1 flat template\n" );
    for( int c = 0; c < 4; ++c ) for( int j = 0; j < 15; ++j )
    {
        TH1D * s = nullptr;
        for( int i = 7; i < 13; ++i ) { auto it = H.find( Form( "h_etain_c%d_%d_%d_s0", c, i, j ) ); if( it == H.end() ) continue; if( !s ) s = (TH1D *) it -> second -> Clone( Form( "s%d_%d", c, j ) ); else s -> Add( it -> second ); }
        double v2 = 0, v3 = 0;
        if( s )
        {
            double M[ 3 ][ 3 ] = {}, V[ 3 ] = {};
            for( int b = 1; b <= s -> GetNbinsX(); ++b ) { const double x = s -> GetBinCenter( b ); if( x > 2.5 ) continue; const double y = s -> GetBinContent( b ), er = s -> GetBinError( b ); if( !( er > 0 ) ) continue;
                const double g[ 3 ] = { 1, std::cos( 2 * x ), std::cos( 3 * x ) }; for( int p = 0; p < 3; ++p ) { V[ p ] += g[ p ] * y / ( er * er ); for( int q = 0; q < 3; ++q ) M[ p ][ q ] += g[ p ] * g[ q ] / ( er * er ); } }
            auto det3 = [ ]( double A[ 3 ][ 3 ] ) { return A[0][0] * ( A[1][1] * A[2][2] - A[1][2] * A[2][1] ) - A[0][1] * ( A[1][0] * A[2][2] - A[1][2] * A[2][0] ) + A[0][2] * ( A[1][0] * A[2][1] - A[1][1] * A[2][0] ); };
            const double dt = det3( M );
            if( std::fabs( dt ) > 0 ) { double P[ 3 ]; for( int p = 0; p < 3; ++p ) { double Mp[ 3 ][ 3 ]; for( int a = 0; a < 3; ++a ) for( int b = 0; b < 3; ++b ) Mp[ a ][ b ] = ( b == p ) ? V[ a ] : M[ a ][ b ]; P[ p ] = det3( Mp ) / dt; }
                if( P[ 0 ] > 0 ) { v2 = P[ 1 ] / ( 2 * P[ 0 ] ); v3 = std::min( 0.5, std::max( 0.0, P[ 2 ] / ( 2 * P[ 0 ] ) ) ); } }
        }
        fprintf( ff, "%d %d %.5f   # v2 %.4f v3 %.4f\n", c, j, rr( v2, v3 ), v2, v3 ); fprintf( fl, "%d %d %.5f\n", c, j, rr( 0, 0 ) );
    }
    fclose( ff ); fclose( fl ); printf( "wrote %s_fit.txt and %s_flat.txt\n", out, out );
}
#endif
