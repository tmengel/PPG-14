// l22_mirror_closure_v3.C (PPG-14, 2026-12-18): v2 with the figure showing the simulation-truth closure only (Tanner, 12-18: the
// quenched-truth closure is removed as a cross check). The calculation is unchanged, so the simulation-truth numbers are those of v2;
// the quenched rows of the .txt are a record and are not used in the note. y range 0.5-1.8. v2 header follows.
// v2 (2026-12-17): as v1 (candidates/a2w_jer_sumw_v1/production/closure), y range of the plot 0.3-3.2 so that the legend is clear of the points.
// l22_mirror_closure_v2.C (desk work-sphnxuser03, 2026-12-16; Tanner: "Can you submit that test to condor"): EMBEDDED METHOD CLOSURE of the
// mirrored (all-jet) response, on statistically independent halves of the embedding (comb_closure_fill_v10desk, condor_kappasim/out/A1v10:
// even entries -> response, odd entries -> pseudo-data and its truth).
//   MIRROR  response = even (win - r_E x sb) per (reco cell, extended truth cell), r_E from the even half's own flow fit (h_etain, as l18);
//           misses through the truth normalisation h_truth (all truth pairs), no-truth-pair column as fakes at the simulation fraction;
//           pseudo-data = odd (win - r_O x sb) summed over truth, r_O fitted on the odd half itself (the data procedure), no SLE.
//   MIRROR, r_E: the same pseudo-data subtracted with the response's r_E (separates the flow-fit fluctuation from the rest).
//   NOMINAL construction on the same halves, as l19 (1): matched-only response (h_respM, truth pT2 >= 7 GeV, fakes at the simulation fraction),
//           pseudo-data odd (win - r_O x sb) / SLE(pT2) with the nominal SLE.
// Truth shapes of the pseudo-data: "sim" (as generated) and "quenched" (every event of the odd half weighted by q(x_J,truth) =
//   published x_J / simulation truth x_J of the class, applied per truth cell with the project_xj rule; Au+Au truth is quenched, the
//   response prior stays the even half's simulation truth). Reco pseudo-data and truth carry the same q.
// Unfolding: the nominal scheme (primer N_p from the response truth, prior = primer result per cell, then N_f), 2+2, 3+3, 2+8; statistical
// error of the ratio from 200 Gaussian toys of the pseudo-data (bin errors of the odd half). Output: <outdir>/l22_mirror_closure.txt,
// <outdir>/l22_mirror_closure_cent<c>.pdf (unfolded / truth vs x_J, 2+2).
// Limits: the response and the pseudo-data use the same flow estimator (h_etain fit), not the data stage's trend2 fit; the simulation is
// the A1v9 recipe of the l19 closure (sigma 0.107, chain45 UE, sum-E_T weights), so the result compares directly with l19 (0.81 / 0.64).
#ifndef _L22_MIRROR_CLOSURE_V3_C_
#define _L22_MIRROR_CLOSURE_V3_C_

#include <sPhenixStyle.C>

#include <TCanvas.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TKey.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TMath.h>
#include <TPad.h>
#include <TRandom3.h>
#include <TSystem.h>
#include <TSystemDirectory.h>
#include <TTree.h>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <cstdio>
#include <map>
#include <string>
#include <vector>

int l22_mirror_closure_v3( const char * evendir, const char * odddir, const char * slefile, const char * pubsys, const char * outdir )
{
    SetsPhenixStyle();
    gSystem -> Exec( Form( "mkdir -p %s", outdir ) );
    FILE * out = fopen( Form( "%s/l22_mirror_closure.txt", outdir ), "w" );
    if( !out ) return 1;
    const double PI = TMath::Pi();
    const int NB = 15, KX = 4, NE = NB + KX, NT = NE * NE + 1, NONE = NT - 1;
    double e[ NB + 1 ]; for( int i = 0; i <= NB; ++i ) e[ i ] = 7.0 * std::pow( 30.0 / 7.0, i / 8.0 );
    const int ilead = 7, imax = 13, jsub = 1;
    const int ce[ 5 ] = { 0, 10, 30, 50, 90 };
    const char * cname[ 4 ] = { "0-10 %", "10-30 %", "30-50 %", "50-90 %" };
    const double xje[ 8 ] = { 0.28, 0.336, 0.403, 0.483, 0.579, 0.695, 0.834, 1.0 };
    auto bin = [ & ]( double x ) { for( int i = 0; i < NB; ++i ) if( x >= e[ i ] && x < e[ i + 1 ] ) return i; return NB; };
    auto dphi = [ & ]( double a, double b ) { double d = std::fmod( std::fabs( a - b ), 2 * PI ); return d > PI ? 2 * PI - d : d; };
    auto cls = [ & ]( int c ) { for( int k = 0; k < 4; ++k ) if( c >= ce[ k ] && c < ce[ k + 1 ] ) return k; return -1; };
    auto fitv = [ & ]( TH1D * h, double & v2, double & v3 )
    {
        double M[ 3 ][ 3 ] = {}, V[ 3 ] = {}; v2 = 0; v3 = 0;
        for( int b = 1; b <= h -> GetNbinsX(); ++b )
        {
            const double x = h -> GetBinCenter( b ); if( x > 2.5 ) continue;
            const double y = h -> GetBinContent( b ), er = h -> GetBinError( b ); if( !( er > 0 ) ) continue;
            const double g[ 3 ] = { 1, std::cos( 2 * x ), std::cos( 3 * x ) };
            for( int p = 0; p < 3; ++p ) { V[ p ] += g[ p ] * y / ( er * er ); for( int q = 0; q < 3; ++q ) M[ p ][ q ] += g[ p ] * g[ q ] / ( er * er ); }
        }
        auto det3 = [ ]( double A[ 3 ][ 3 ] ) { return A[0][0] * ( A[1][1] * A[2][2] - A[1][2] * A[2][1] ) - A[0][1] * ( A[1][0] * A[2][2] - A[1][2] * A[2][0] ) + A[0][2] * ( A[1][0] * A[2][1] - A[1][1] * A[2][0] ); };
        const double dt = det3( M ); if( !( std::fabs( dt ) > 0 ) ) return;
        double P[ 3 ];
        for( int p = 0; p < 3; ++p ) { double Mp[ 3 ][ 3 ]; for( int a = 0; a < 3; ++a ) for( int b = 0; b < 3; ++b ) Mp[ a ][ b ] = ( b == p ) ? V[ a ] : M[ a ][ b ]; P[ p ] = det3( Mp ) / dt; }
        if( P[ 0 ] > 0 ) { v2 = P[ 1 ] / ( 2 * P[ 0 ] ); v3 = std::min( 0.5, std::max( 0.0, P[ 2 ] / ( 2 * P[ 0 ] ) ) ); }
    };
    auto ratio = [ & ]( double v2, double v3 ) { auto I = [ & ]( double lo, double hi ) { return ( hi - lo ) + v2 * ( std::sin( 2 * hi ) - std::sin( 2 * lo ) ) + 2 * v3 / 3 * ( std::sin( 3 * hi ) - std::sin( 3 * lo ) ); }; return I( 7 * PI / 8, PI ) / I( 0.8, 2.5 ); };

    // ---- simulation sums of one half
    auto load = [ & ]( const char * simdir, std::map< std::string, TH1 * > & H, const char * tag ) -> bool
    {
        TSystemDirectory dir( "d", simdir ); int nf = 0;
        for( auto * o : *dir.GetListOfFiles() )
        {
            std::string fn = o -> GetName(); if( fn.size() < 6 || fn.substr( fn.size() - 5 ) != ".root" ) continue;
            TFile * f = TFile::Open( ( std::string( simdir ) + "/" + fn ).c_str() ); if( !f || f -> IsZombie() ) return false;
            ++nf;
            for( auto * key : *f -> GetListOfKeys() )
            {
                const std::string n = key -> GetName();
                if( !( n.rfind( "h_resp_", 0 ) == 0 || n.rfind( "h_respM_c", 0 ) == 0 || n.rfind( "h_truth_c", 0 ) == 0 || n.rfind( "h_etain_c", 0 ) == 0 ) ) continue;
                auto * h = (TH1 *) f -> Get( n.c_str() );
                auto it = H.find( n );
                if( it == H.end() ) { auto * c = (TH1 *) h -> Clone( ( n + "_" + tag ).c_str() ); c -> SetDirectory( nullptr ); H[ n ] = c; } else it -> second -> Add( h );
            }
            f -> Close();
        }
        fprintf( out, "# %s half: %s (%d files)\n", tag, simdir, nf );
        return nf > 0;
    };
    std::map< std::string, TH1 * > HE, HO;
    if( !load( evendir, HE, "even" ) || !load( odddir, HO, "odd" ) ) { fprintf( out, "missing input\n" ); fclose( out ); return 1; }

    // ---- unfolding engine on dense cells
    struct Prob
    {
        std::vector< int > rows, cols;          // reco cells (i * NB + j), truth cells (extended index)
        std::vector< std::vector< double > > M; // [row][col] response (weighted pairs), >= 0
        std::vector< double > T;                // truth per column (all events)
        std::vector< double > F;                // fakes per row (fixed-fraction mode)
        bool floatfake = false;                 // no-pair column unfolded as a truth bin
    };
    // one Bayes pass of n_it iterations from prior p (per column); fakes fixed: data scaled by matched / (matched + fake) of the prior-weighted response
    auto bayes = [ & ]( const Prob & P, const std::vector< double > & d, const std::vector< double > & prior, int n_it ) -> std::vector< double >
    {
        const int m = P.rows.size(), n = P.cols.size();
        std::vector< std::vector< double > > Pr( m, std::vector< double >( n, 0 ) ); std::vector< double > eff( n, 0 );
        for( int k = 0; k < n; ++k ) for( int a = 0; a < m; ++a ) { Pr[ a ][ k ] = P.T[ k ] > 0 ? P.M[ a ][ k ] / P.T[ k ] : 0; eff[ k ] += Pr[ a ][ k ]; }
        // fake fraction with the response reweighted to the prior
        std::vector< double > dc( d );
        if( !P.floatfake )
            for( int a = 0; a < m; ++a )
            {
                double mt = 0, ms = 0; for( int k = 0; k < n; ++k ) { mt += Pr[ a ][ k ] * prior[ k ]; ms += P.M[ a ][ k ]; }
                const double scale = ms > 0 ? mt / ms : 0;                  // prior / simulation normalisation in this row
                const double fk = P.F[ a ] * scale;
                dc[ a ] = d[ a ] * ( mt + fk > 0 ? mt / ( mt + fk ) : 1.0 );
            }
        std::vector< double > x( prior );
        for( int it = 0; it < n_it; ++it )
        {
            std::vector< double > fold( m, 0 ), nx( n, 0 );
            for( int a = 0; a < m; ++a ) for( int k = 0; k < n; ++k ) fold[ a ] += Pr[ a ][ k ] * x[ k ];
            for( int k = 0; k < n; ++k )
            {
                if( !( eff[ k ] > 0 ) ) { nx[ k ] = 0; continue; }
                double s = 0; for( int a = 0; a < m; ++a ) if( fold[ a ] > 0 ) s += Pr[ a ][ k ] * x[ k ] / fold[ a ] * dc[ a ];
                nx[ k ] = s / eff[ k ];
            }
            x.swap( nx );
        }
        return x;
    };
    // the nominal scheme: primer Np from the simulation truth, prior = primer result per cell, then Nf
    auto chain = [ & ]( const Prob & P, const std::vector< double > & d, int Np, int Nf ) -> std::vector< double >
    {
        std::vector< double > p0( P.T );
        double sd = 0, sf = 0; for( size_t a = 0; a < d.size(); ++a ) sd += d[ a ];
        for( size_t a = 0; a < P.rows.size(); ++a ) for( size_t k = 0; k < P.cols.size(); ++k ) sf += P.M[ a ][ k ];
        for( auto & v : p0 ) v *= sf > 0 ? sd / sf : 1.0;
        std::vector< double > u = bayes( P, d, p0, Np );
        return bayes( P, d, u, Nf );
    };
    auto fold = [ & ]( const Prob & P, const std::vector< double > & x ) -> std::vector< double >
    {
        const int m = P.rows.size(), n = P.cols.size(); std::vector< double > r( m, 0 );
        for( int a = 0; a < m; ++a )
        {
            double mt = 0, ms = 0;
            for( int k = 0; k < n; ++k ) { const double p = P.T[ k ] > 0 ? P.M[ a ][ k ] / P.T[ k ] : 0; mt += p * x[ k ]; ms += P.M[ a ][ k ]; }
            r[ a ] = mt + ( P.floatfake ? 0.0 : P.F[ a ] * ( ms > 0 ? mt / ms : 0 ) );
        }
        return r;
    };
    // x_J of the truth cells (extended index), project_xj rules, truth pT1 30-43.2 (standard bins 8, 9), pT2 standard bin >= 2
    auto xj = [ & ]( const Prob & P, const std::vector< double > & x ) -> std::vector< double >
    {
        std::vector< double > h( 7, 0 );
        for( size_t k = 0; k < P.cols.size(); ++k )
        {
            const int t = P.cols[ k ]; if( t == NONE ) continue;
            const int ix = t / NE - KX, iy = t % NE - KX;
            if( ix < 8 || ix > 9 || iy < 2 || iy > ix ) continue;
            const int dd = ix - iy;
            if( dd == 0 ) h[ 6 ] += x[ k ];
            else { if( 6 - dd >= 0 ) h[ 6 - dd ] += 0.5 * x[ k ]; if( 7 - dd >= 0 && 7 - dd <= 6 ) h[ 7 - dd ] += 0.5 * x[ k ]; }
        }
        double s = 0; for( int m = 0; m < 7; ++m ) s += h[ m ];
        for( int m = 0; m < 7; ++m ) h[ m ] = s > 0 ? h[ m ] / s / ( xje[ m + 1 ] - xje[ m ] ) : 0;
        return h;
    };


    TRandom3 rng( 20261216 );
    TFile * fsle = TFile::Open( slefile ); TFile * fpub = TFile::Open( pubsys );
    if( !fsle || fsle -> IsZombie() || !fpub || fpub -> IsZombie() ) { fprintf( out, "no SLE or published file\n" ); fclose( out ); return 1; }
    fprintf( out, "# SLE %s\n# published %s\n", slefile, pubsys );
    for( int c = 0; c < 4; ++c )
    {
        auto * HwE = (TH2D *) HE[ Form( "h_resp_win_c%d", c ) ], * HsE = (TH2D *) HE[ Form( "h_resp_sb_c%d", c ) ], * HME = (TH2D *) HE[ Form( "h_respM_c%d", c ) ];
        auto * HtE = (TH1D *) HE[ Form( "h_truth_c%d", c ) ];
        auto * HwO = (TH2D *) HO[ Form( "h_resp_win_c%d", c ) ], * HsO = (TH2D *) HO[ Form( "h_resp_sb_c%d", c ) ];
        auto * HtO = (TH1D *) HO[ Form( "h_truth_c%d", c ) ];
        auto * hsle = (TH1D *) fsle -> Get( Form( "h_pt2_bin_log_correction_%d", c ) ); auto * hpub = (TH1D *) fpub -> Get( Form( "h_xj_cent%d", c ) );
        if( !HwE || !HsE || !HME || !HtE || !HwO || !HsO || !HtO || !hsle || !hpub ) { fprintf( out, "class %s: missing input\n", cname[ c ] ); continue; }
        auto fit_r = [ & ]( std::map< std::string, TH1 * > & H, const char * tag ) -> std::vector< double >
        {
            std::vector< double > r( NB, 0.231 );
            for( int j = jsub; j < NB; ++j )
            {
                TH1D * s = nullptr;
                for( int i = ilead; i < imax; ++i ) { auto * h = (TH1D *) H[ Form( "h_etain_c%d_%d_%d_s0", c, i, j ) ]; if( !h ) continue; if( !s ) s = (TH1D *) h -> Clone( Form( "es_%s_%d_%d", tag, c, j ) ); else s -> Add( h ); }
                if( s ) { double v2, v3; fitv( s, v2, v3 ); r[ j ] = ratio( v2, v3 ); delete s; }
            }
            return r;
        };
        const auto rE = fit_r( HE, "e" ), rO = fit_r( HO, "o" );
        auto sle = [ & ]( int j ) { const double v = hsle -> GetBinContent( j + 1 ); return v > 1e-3 ? v : 1e-3; };
        fprintf( out, "\nclass %s\n  r (window / sideband of the flow), pT2 bins 1-6, even | odd:", cname[ c ] );
        for( int j = 1; j <= 6; ++j ) fprintf( out, " %.3f|%.3f", rE[ j ], rO[ j ] );
        fprintf( out, "\n" );
        // problems on the reco cells the odd half fills: 0 MIRROR, 1 NOMINAL construction
        Prob PB[ 2 ];
        for( int mode = 0; mode < 2; ++mode )
        {
            Prob & P = PB[ mode ];
            for( int i = ilead; i < imax; ++i ) for( int j = jsub; j <= i; ++j )
            {
                const int r = i * NB + j; double s = 0;
                for( int t = 0; t < NT; ++t ) s += HwO -> GetBinContent( r + 1, t + 1 ) + HsO -> GetBinContent( r + 1, t + 1 );
                if( s > 0 ) P.rows.push_back( r );
            }
            auto Mr = [ & ]( int r, int t ) { return mode == 1 ? HME -> GetBinContent( r + 1, t + 1 ) : HwE -> GetBinContent( r + 1, t + 1 ) - rE[ r % NB ] * HsE -> GetBinContent( r + 1, t + 1 ); };
            P.F.assign( P.rows.size(), 0 );
            for( int t = 0; t < NT; ++t )
            {
                const double T = HtE -> GetBinContent( t + 1 ); if( !( T > 0 ) ) continue;
                const bool fakecol = ( t == NONE ) || ( mode == 1 && t % NE < KX );
                if( fakecol ) { for( size_t a = 0; a < P.rows.size(); ++a ) P.F[ a ] += std::max( 0.0, Mr( P.rows[ a ], t ) ); continue; }
                std::vector< double > col( P.rows.size() ); double cs = 0;
                for( size_t a = 0; a < P.rows.size(); ++a ) { col[ a ] = std::max( 0.0, Mr( P.rows[ a ], t ) ); cs += col[ a ]; }
                if( !( cs > 0 ) ) continue;
                P.cols.push_back( t ); P.T.push_back( T );
                if( P.M.empty() ) P.M.assign( P.rows.size(), std::vector< double >() );
                for( size_t a = 0; a < P.rows.size(); ++a ) P.M[ a ].push_back( col[ a ] );
            }
        }
        // quenched weight per truth cell: q = published / simulation truth (even half) per x_J bin, the project_xj rule for the cell
        std::vector< double > xsim;
        {
            std::vector< double > Tall( PB[ 0 ].cols.size() ); for( size_t k = 0; k < Tall.size(); ++k ) Tall[ k ] = PB[ 0 ].T[ k ];
            xsim = xj( PB[ 0 ], Tall );
        }
        std::vector< double > qb( 7, 1.0 );
        for( int m = 0; m < 7; ++m ) { const double p = hpub -> GetBinContent( hpub -> FindBin( 0.5 * ( xje[ m ] + xje[ m + 1 ] ) ) ); qb[ m ] = xsim[ m ] > 0 && p > 0 ? p / xsim[ m ] : 1.0; }
        fprintf( out, "  quenched weight q per x_J bin (published / simulation truth):" ); for( int m = 0; m < 7; ++m ) fprintf( out, " %.3f", qb[ m ] ); fprintf( out, "\n" );
        auto qcell = [ & ]( int t ) -> double
        {
            if( t == NONE ) return 1.0;
            const int ix = t / NE, iy = t % NE; if( iy > ix ) return 1.0;
            const int dd = ix - iy; if( dd == 0 ) return qb[ 6 ];
            const int a = std::max( 0, 6 - dd ), b = std::max( 0, 7 - dd ); return 0.5 * ( qb[ a ] + qb[ b ] );
        };
        const char * qname[ 2 ] = { "sim", "quenched" };
        const char * mname[ 3 ] = { "MIRROR", "MIRROR, r_E", "NOMINAL construction" };
        std::vector< double > RAT[ 3 ][ 2 ], RATe[ 3 ][ 2 ];
        for( int qm = 0; qm < 2; ++qm )
        {
            for( int v = 0; v < 3; ++v )
            {
                const int mode = v == 2 ? 1 : 0; const Prob & P = PB[ mode ]; const int m = P.rows.size();
                std::vector< double > d( m, 0 ), de( m, 0 );
                for( int a = 0; a < m; ++a )
                {
                    const int r = P.rows[ a ], j = r % NB; const double rr = v == 1 ? rE[ j ] : rO[ j ], sl = v == 2 ? sle( j ) : 1.0;
                    double s = 0, s2 = 0;
                    for( int t = 0; t < NT; ++t )
                    {
                        const double q = qm ? qcell( t ) : 1.0;
                        s += q * ( HwO -> GetBinContent( r + 1, t + 1 ) - rr * HsO -> GetBinContent( r + 1, t + 1 ) );
                        s2 += q * q * ( std::pow( HwO -> GetBinError( r + 1, t + 1 ), 2 ) + rr * rr * std::pow( HsO -> GetBinError( r + 1, t + 1 ), 2 ) );
                    }
                    d[ a ] = s / sl; de[ a ] = std::sqrt( s2 ) / sl;
                }
                std::vector< double > tq( P.cols.size() ); for( size_t k = 0; k < P.cols.size(); ++k ) tq[ k ] = ( qm ? qcell( P.cols[ k ] ) : 1.0 ) * HtO -> GetBinContent( P.cols[ k ] + 1 );
                const auto xt = xj( P, tq );
                const int NPF[ 3 ][ 2 ] = { { 2, 2 }, { 3, 3 }, { 2, 8 } };
                fprintf( out, "  %-22s truth %-8s unfolded / truth, x_J 0.28-1:", mname[ v ], qname[ qm ] );
                for( int it = 0; it < 3; ++it )
                {
                    const auto xu = xj( P, chain( P, d, NPF[ it ][ 0 ], NPF[ it ][ 1 ] ) );
                    std::vector< double > rat( 7 ); for( int k = 0; k < 7; ++k ) rat[ k ] = xt[ k ] > 0 ? xu[ k ] / xt[ k ] : 0;
                    std::vector< double > s1( 7, 0 ), s2( 7, 0 );
                    if( it == 0 )
                    {
                        const int NTOY = 200;
                        for( int ty = 0; ty < NTOY; ++ty )
                        {
                            std::vector< double > dt( d ); for( int a = 0; a < m; ++a ) dt[ a ] += rng.Gaus( 0, de[ a ] );
                            const auto h = xj( P, chain( P, dt, 2, 2 ) ); for( int k = 0; k < 7; ++k ) { const double y = xt[ k ] > 0 ? h[ k ] / xt[ k ] : 0; s1[ k ] += y; s2[ k ] += y * y; }
                        }
                        RAT[ v ][ qm ] = rat; RATe[ v ][ qm ].resize( 7 );
                        for( int k = 0; k < 7; ++k ) RATe[ v ][ qm ][ k ] = std::sqrt( std::max( 0.0, s2[ k ] / NTOY - std::pow( s1[ k ] / NTOY, 2 ) ) );
                    }
                    fprintf( out, " | %d+%d", NPF[ it ][ 0 ], NPF[ it ][ 1 ] );
                    for( int k = 0; k < 7; ++k ) { if( it == 0 ) fprintf( out, " %.3f(%.3f)", rat[ k ], RATe[ v ][ qm ][ k ] ); else fprintf( out, " %.3f", rat[ k ] ); }
                }
                fprintf( out, "\n" );
            }
        }
        // plot: unfolded / truth at 2+2
        auto * cv = new TCanvas( Form( "c_l22_%d", c ), "", 500, 500 );
        auto * fr = cv -> DrawFrame( 0.28, 0.5, 1.0, 1.8, ";x_{J};unfolded / truth" ); fr -> GetYaxis() -> SetNdivisions( 505 );
        TLine one; one.SetLineStyle( 2 ); one.SetLineColor( kGray + 2 ); one.DrawLine( 0.28, 1, 1.0, 1 );
        auto * lg = new TLegend( 0.20, 0.64, 0.92, 0.75 ); lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextSize( 0.033 );
        const int col[ 4 ] = { kRed + 1, kRed + 1, kAzure + 2, kAzure + 2 }, mk[ 4 ] = { 21, 25, 20, 24 };
        const char * lab[ 4 ] = { "mirrored response", "mirrored response, quenched truth", "nominal construction", "nominal construction, quenched truth" };
        int n = 0;
        for( int v : { 0, 2 } ) for( int qm = 0; qm < 2; ++qm )
        {
            if( qm == 1 ) { ++n; continue; }   // v3: simulation truth only
            auto * g = new TGraphErrors();
            for( int k = 0; k < 7; ++k ) { g -> SetPoint( k, 0.5 * ( xje[ k ] + xje[ k + 1 ] ) + ( n - 1.5 ) * 0.006, RAT[ v ][ qm ][ k ] ); g -> SetPointError( k, 0, RATe[ v ][ qm ][ k ] ); }
            g -> SetMarkerStyle( mk[ n ] ); g -> SetMarkerColor( col[ n ] ); g -> SetLineColor( col[ n ] ); g -> Draw( "P SAME" ); lg -> AddEntry( g, lab[ n ], "P" ); ++n;
        }
        lg -> Draw();
        TLatex l; l.SetNDC(); l.SetTextSize( 0.045 ); l.DrawLatex( 0.20, 0.88, "#it{#bf{sPHENIX}} Simulation" ); l.SetTextSize( 0.035 );
        l.DrawLatex( 0.20, 0.83, Form( "PYTHIA 8 + HIJING Au+Au, %s", cname[ c ] ) );
        l.DrawLatex( 0.20, 0.785, "independent halves, simulation truth, 2+2 iterations" );
        cv -> RedrawAxis();
        cv -> SaveAs( Form( "%s/l22_mirror_closure_cent%d.pdf", outdir, c ) );
    }
    fclose( out );
    std::cout << "Wrote " << outdir << "/l22_mirror_closure.txt" << std::endl;
    return 0;
}
#endif
