#ifndef _MASK_EFF_INCLEX_V1_C_
#define _MASK_EFF_INCLEX_V1_C_
// mask_eff_inclex_v1.C (2026-12-28): data-driven test of the sub-leading (masking) efficiency without a Poisson model.
// For every reco cell (i = leading bin, j = sub-leading bin) of one class it repeats the combinatoric subtraction of
// makeUnfoldingHists_v3.C (window 7pi/8-pi, level from the 0.8-2.5 sideband mean, shape 1 + 2 a2 cos2x + 2 a3 cos3x with
// a2 / a3 fixed to the values the data stage logged) on the exclusive pairs (the two hardest jets) AND on the inclusive
// pairs (the leading jet with every other accepted jet) of the stored preload file. S_ex / S_in estimates the probability
// that the correlated partner in bin j is the second hardest jet of the event (the masking efficiency), assuming that the
// inclusive subtraction removes every uncorrelated pair and that every correlated away-side jet in bin j is the partner
// (third correlated jets bias the ratio low; the size is taken from simulation, mask_eff_fill_v1.C).
// Statistics: exclusive pairs are a subset of the inclusive pairs; S_ex and S_rest = S_in - S_ex are built from disjoint
// pair sets, B = r x (sideband count) with the same r for both, so Var(S_ex) = W_ex + r^2 SB_ex and
// Var(S_rest) = (W_in - W_ex) + r^2 (SB_in - SB_ex); R = S_ex / (S_ex + S_rest).
// Inputs: preload file, the data-stage log of the class (a2, a3 and the EFF_PER_PAIR line per cell), the config (trend
// covariance for the shape variation). Output: text table and a ROOT file with TH2s of R, its error and the factor
// F = (efficiency-corrected exclusive signal of the data stage) / S_in.
// Run: root -l -b -q 'mask_eff_inclex_v1.C("preload.root","datastage_cent0.log","binning_AA.config",0,"out_prefix")'

#include <TEnv.h>
#include <TFile.h>
#include <TH1.h>
#include <TH2.h>
#include <TMath.h>

#include <cmath>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>

int mask_eff_inclex_v1( const std::string & preload = "unfolding_hists_preload_AA_cent_0_r03_nominal.root",
                        const std::string & logfile = "datastage_cent0.log",
                        const std::string & config  = "binning_AA.config",
                        int cls                     = 0,
                        const std::string & outpre  = "mask_eff_inclex_c0" )
{
    auto * f = TFile::Open( preload.c_str() );
    if( !f || f -> IsZombie() ) { std::cout << "cannot open " << preload << std::endl; return 1; }

    // logged values per cell
    std::map< std::pair< int, int >, double > a2m, a3m, rawc, sigf, wex, wexw, bk, mw;
    {
        std::ifstream in( logfile );
        std::string line;
        while( std::getline( in, line ) )
        {
            int i = 0, j = 0; double x = 0, y = 0, w = 0, ww = 0, b = 0, m = 0;
            if( sscanf( line.c_str(), "FLOW_A2_TREND bin %d,%d: a2 fixed to %lf", &i, &j, &x ) == 3 ) a2m[ { i, j } ] = x;
            else if( sscanf( line.c_str(), "FLOW_A3_TREND bin %d,%d: a3 fixed to %lf", &i, &j, &x ) == 3 ) a3m[ { i, j } ] = x;
            else if( sscanf( line.c_str(), "EFF_PER_PAIR bin %d,%d: signal %lf -> %lf (window %lf, weighted %lf, background %lf x %lf)", &i, &j, &x, &y, &w, &ww, &b, &m ) == 8 )
            {
                rawc[ { i, j } ] = x; sigf[ { i, j } ] = y; wex[ { i, j } ] = w; wexw[ { i, j } ] = ww; bk[ { i, j } ] = b; mw[ { i, j } ] = m;
            }
        }
    }
    TEnv env( config.c_str() );
    double c2[ 3 ] = { 0, 0, 0 }, c3[ 3 ] = { 0, 0, 0 };
    sscanf( env.GetValue( Form( "FLOW_A2_TREND_COV_C%d", cls ), "0:0:0" ), "%lf:%lf:%lf", &c2[ 0 ], &c2[ 1 ], &c2[ 2 ] );
    sscanf( env.GetValue( Form( "FLOW_A3_TREND_COV_C%d", cls ), "0:0:0" ), "%lf:%lf:%lf", &c3[ 0 ], &c3[ 1 ], &c3[ 2 ] );
    const double a2max = env.GetValue( Form( "FLOW_A2_TREND_MAX_C%d", cls ), 1e9 );
    const double a3max = env.GetValue( Form( "FLOW_A3_TREND_MAX_C%d", cls ), 1e9 );

    const double edges[] = { 0, 8.4, 10.1, 12.1, 14.5, 17.4, 20.9, 25, 30, 36, 43.2, 51.8, 62.2 };
    const double dphicut = 7.0 * TMath::Pi() / 8.0, sbl = 0.8, sbh = 2.5;
    const double nbins_diff = ( TMath::Pi() - dphicut ) / ( TMath::Pi() / 32. );

    // ratio of the window background to the sideband COUNT for a given shape
    auto r_of = [&]( TH1 * h, double a2, double a3 ) -> double
    {
        auto g = [&]( double x1, double x2 ) { return ( x2 - x1 ) + a2 * ( std::sin( 2 * x2 ) - std::sin( 2 * x1 ) ) + ( 2.0 / 3.0 ) * a3 * ( std::sin( 3 * x2 ) - std::sin( 3 * x1 ) ); };
        const int b1 = h -> FindBin( sbl ), b2 = h -> FindBin( sbh );
        const double nb = b2 - b1 + 1;
        // B = nbins_diff * (SB/nb) * [g_win/(pi-dphicut)] / [g_sb/(sbh-sbl)]
        return nbins_diff / nb * ( g( dphicut, TMath::Pi() ) / ( TMath::Pi() - dphicut ) ) / ( g( sbl, sbh ) / ( sbh - sbl ) );
    };

    TFile fo( ( outpre + ".root" ).c_str(), "RECREATE" );
    auto * hR   = new TH2D( "h_R",     ";p_{T,1} [GeV];p_{T,2} [GeV]", 12, edges, 12, edges );
    auto * hRe  = new TH2D( "h_R_err", ";p_{T,1} [GeV];p_{T,2} [GeV]", 12, edges, 12, edges );
    auto * hRs  = new TH2D( "h_R_shape", "shape variation (max |dR|);p_{T,1} [GeV];p_{T,2} [GeV]", 12, edges, 12, edges );
    auto * hF   = new TH2D( "h_F",     "corrected exclusive / S_{in};p_{T,1} [GeV];p_{T,2} [GeV]", 12, edges, 12, edges );
    auto * hFe  = new TH2D( "h_F_err", ";p_{T,1} [GeV];p_{T,2} [GeV]", 12, edges, 12, edges );
    auto * hEp  = new TH2D( "h_effP",  "Poisson efficiency (bin average from the data stage);p_{T,1} [GeV];p_{T,2} [GeV]", 12, edges, 12, edges );
    auto * hSin = new TH2D( "h_Sin",   ";p_{T,1} [GeV];p_{T,2} [GeV]", 12, edges, 12, edges );
    auto * hSine= new TH2D( "h_Sin_err", ";p_{T,1} [GeV];p_{T,2} [GeV]", 12, edges, 12, edges );

    std::ofstream txt( outpre + ".txt" );
    txt << "# class " << cls << "  i j  W_ex SB_ex B_ex(calc) B_ex(log)  S_ex  W_in SB_in B_in S_in +- err  R +- stat (shape)  effP(bin)  F=sig_fine/S_in +- err\n";
    for( int i = 7; i <= 10; ++i )
    {
        for( int j = 1; j <= 6 && j < i; ++j )
        {
            auto * hx = (TH1 *) f -> Get( Form( "h_dphi_exclusive_%d_%d", i, j ) );
            auto * hi = (TH1 *) f -> Get( Form( "h_dphi_inclusive_%d_%d", i, j ) );
            if( !hx || !hi || !a2m.count( { i, j } ) ) continue;
            const double a2 = a2m[ { i, j } ], a3 = a3m[ { i, j } ];
            const int w1 = hx -> FindBin( dphicut ), s1 = hx -> FindBin( sbl ), s2 = hx -> FindBin( sbh );
            const double Wx = hx -> Integral( w1, -1 ), SBx = hx -> Integral( s1, s2 );
            const double Wi = hi -> Integral( w1, -1 ), SBi = hi -> Integral( s1, s2 );
            const double r = r_of( hx, a2, a3 );
            const double Bx = r * SBx, Bi = r * SBi;
            const double Sx = Wx - Bx, Si = Wi - Bi;
            const double vx = Wx + r * r * SBx, vrest = ( Wi - Wx ) + r * r * ( SBi - SBx );
            const double Srest = Si - Sx;
            const double R = Sx / Si;
            const double eR = std::sqrt( Srest * Srest * vx + Sx * Sx * vrest ) / ( Si * Si );
            // shape variation: a2 and a3 by the trend errors, a2 up with a3 down and the reverse (as the data stage's error shift)
            const double ptc2 = std::min( 0.5 * ( edges[ j ] + edges[ j + 1 ] ), a2max ), ptc3 = std::min( 0.5 * ( edges[ j ] + edges[ j + 1 ] ), a3max );
            const double e2 = std::sqrt( std::max( 0.0, c2[ 0 ] + 2 * ptc2 * c2[ 1 ] + ptc2 * ptc2 * c2[ 2 ] ) );
            const double e3 = std::sqrt( std::max( 0.0, c3[ 0 ] + 2 * ptc3 * c3[ 1 ] + ptc3 * ptc3 * c3[ 2 ] ) );
            double dRs = 0;
            for( int s : { -1, 1 } )
            {
                const double rr = r_of( hx, std::max( 0.0, a2 + s * e2 ), std::max( 0.0, a3 - s * e3 ) );
                const double Rv = ( Wx - rr * SBx ) / ( Wi - rr * SBi );
                dRs = std::max( dRs, std::fabs( Rv - R ) );
            }
            const double effP = ( wex[ { i, j } ] - bk[ { i, j } ] ) / rawc[ { i, j } ];
            const double F = sigf[ { i, j } ] / Si;
            // error of F: sig_fine and S_in share the exclusive pairs; approximate with S_in error and the weighted-window error
            const double eSi = std::sqrt( Wi + r * r * SBi );
            const double eF = F * std::sqrt( std::pow( eSi / Si, 2 ) + wexw[ { i, j } ] * mw[ { i, j } ] / std::pow( sigf[ { i, j } ], 2 ) );
            txt << i << " " << j << "  " << Wx << " " << SBx << " " << Bx << " " << bk[ { i, j } ] << "  " << Sx << "  "
                << Wi << " " << SBi << " " << Bi << " " << Si << " +- " << eSi << "  " << R << " +- " << eR << " (" << dRs << ")  "
                << effP << "  " << F << " +- " << eF << "\n";
            hR -> SetBinContent( i + 1, j + 1, R ); hRe -> SetBinContent( i + 1, j + 1, eR ); hRs -> SetBinContent( i + 1, j + 1, dRs );
            hF -> SetBinContent( i + 1, j + 1, F ); hFe -> SetBinContent( i + 1, j + 1, eF ); hEp -> SetBinContent( i + 1, j + 1, effP );
            hSin -> SetBinContent( i + 1, j + 1, Si ); hSine -> SetBinContent( i + 1, j + 1, eSi );
        }
    }
    fo.Write();
    fo.Close();
    std::cout << "Wrote " << outpre << ".txt and .root" << std::endl;
    return 0;
}
#endif
