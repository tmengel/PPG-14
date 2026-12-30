// make_model_curves_nagle_v3.C: the content of models_nagle_20261218.root (make_model_curves_nagle_v1.C, copied object by object,
// unchanged) plus Hybrid-C with kappa_sc = 0.60 (J. Nagle's runs ProjectHybridC/ppg14_dec18/out/hc14k060_<cls>, same output format and the
// same five variants in every event as hc14_<cls>: vacuum, Tc 145 / 170 x no wake / wake). The k060 histograms are filled exactly as v1 fills
// hc14: selection 30 <= pT1 < 43.2 GeV, pT2 >= 10.1 GeV, |dphi| >= 7 pi / 8, direct x_J and (pT1, pT2) cell projection, unit area over
// 0.28-1, vacuum = variant 0 of the same runs per class, band = envelope of the four medium variants.
// New objects: h_hybridc_k060_<variant>_<cls>_{direct,proj}, h_hybridc_k060_vacuum_all_{direct,proj}, g_hybridc_k060_band_<cls>_{direct,proj}.
// Run: root -l -b -q 'make_model_curves_nagle_v3.C+("models_nagle_20261218.root","models_nagle_20261229b.root")'
// Header of v1:
// make_model_curves_nagle_v1.C (header kept as a record)
//
// Purpose: truth-level x_J of the model calculations J. Nagle showed in his PPG-14 review (2026-12-18 / 12-21):
//          Hybrid-C, X-SCAPE (MATTER+LBT) and JEWEL 2.6.0, written as histograms on the result binning so the
//          result figures can overlay them like JEWEL_xj_centrality.root and XJ_YIELDS.root.
//          The review PDF holds only raster images of the figures, so nothing is extracted from it: the pair-level
//          outputs of the calculations are read (read only) from his tg01 area and refilled here.
//
// Inputs (below nagledir = /sphenix/tg/tg01/jets/nagle):
//   ProjectHybridC/ppg14_dec18/out/hc14_<cls>/*.txt.gz   lines "D var wgt pTHat pt1 eta1 phi1 pt2 eta2 phi2 dphi pt3 hard"
//                                                        var 0 vacuum, 1 / 2 Tc 145 no wake / wake, 3 / 4 Tc 170 no wake / wake
//   ProjectXSCAPE/ppg14_dec18/out/{pp_wv4_<k>,aa_c<cls>v4}/*.root   tree dj, hEvWin, sigmaGen_lastwin, ncoll
//                                                        (weights as in his scripts/merge_xj_v4.C)
//   ProjectJEWEL/Output/root/ppg14_{pp_norecoil,auau_<lo>_<hi>_<variant>}_s*.root   trees plain, 4momsub, cs (ipair 0)
//
// Output: <outfile> with, per model, variant and class,
//           h_<model>_<variant>_<cls>_direct   pT2 / pT1 filled directly (what the corrected data correspond to)
//           h_<model>_<variant>_<cls>_proj     the (pT1, pT2) cell projection of the analysis (the form on his slides)
//         both per pair and per unit x_J with unit area over 0.28-1, errors from the sum of squared weights, and
//           g_<model>_band_<cls>_{direct,proj} band as on the slides: Hybrid-C = envelope of the four Tc / wake variants,
//           JEWEL = no recoils to recoils with 4MomSub, X-SCAPE = statistical error.
//         <outfile minus .root>.txt: <x_J> and pair counts of every histogram.
//
// Selection as the result: 30 <= pT1 < 43.2 GeV, pT2 >= 10.1 GeV, |dphi| >= 7 pi / 8, leading two jets in acceptance.
// rounded_edges = true uses his x_J edges (0.28, 0.34, 0.40, 0.48, 0.58, 0.70, 0.83, 1) to check against his tables;
// the product uses the edges of the result.
//
// Run: root -l -b -q 'make_model_curves_nagle_v1.C("out.root")'

#ifndef _MAKE_MODEL_CURVES_NAGLE_V3_C_
#define _MAKE_MODEL_CURVES_NAGLE_V3_C_

#include <TFile.h>
#include <TGraphAsymmErrors.h>
#include <TH1D.h>
#include <TList.h>
#include <TMath.h>
#include <TParameter.h>
#include <TSystem.h>
#include <TSystemDirectory.h>
#include <TTree.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

int make_model_curves_nagle_v3( const std::string & infile,
                                const std::string & outfile,
                                const bool rounded_edges   = false,
                                const std::string & nagledir = "/sphenix/tg/tg01/jets/nagle" )
{
    const int k_nb = 7;
    const double k_xe_result[ k_nb + 1 ] = { 0.28, 0.336, 0.403, 0.483, 0.579, 0.695, 0.834, 1.0 };
    const double k_xe_round[ k_nb + 1 ] = { 0.28, 0.34, 0.40, 0.48, 0.58, 0.70, 0.83, 1.0 };
    const double * k_xe = rounded_edges ? k_xe_round : k_xe_result;
    const int k_np = 10;
    const double k_pe[ k_np + 1 ] = { 8.4, 10.1, 12.1, 14.5, 17.4, 20.9, 25.0, 30.0, 36.0, 43.2, 51.8 };
    const double k_dphi_min = 7.0 * TMath::Pi() / 8.0;
    const int k_ncls = 4;
    const char * k_cls[ k_ncls ] = { "0_10", "10_30", "30_50", "50_90" };
    const char * k_cls_dash[ k_ncls ] = { "0-10", "10-30", "30-50", "50-90" };

    // accumulator of one sample: direct x_J and the (pT1, pT2) cells
    struct Acc
    {
        double d[ 7 ] = { 0 }, d2[ 7 ] = { 0 };
        double c[ 10 ][ 10 ] = { { 0 } }, c2[ 10 ][ 10 ] = { { 0 } };
        double n = 0, sw = 0, sw2 = 0;
    };
    auto ptbin = [ & ]( const double x ) { for ( int i = 0; i < k_np; ++i ) if ( x >= k_pe[ i ] && x < k_pe[ i + 1 ] ) return i; return -1; };
    auto xjbin = [ & ]( const double x ) { for ( int i = 0; i < k_nb; ++i ) if ( ( x >= k_xe[ i ] && x < k_xe[ i + 1 ] ) || ( i == k_nb - 1 && x == 1.0 ) ) return i; return -1; };
    auto add = [ & ]( Acc & a, const double pt1, const double pt2, const double dphi, const double w )
    {
        if ( std::fabs( dphi ) < k_dphi_min ) return;
        const int i = ptbin( pt1 ), j = ptbin( pt2 );
        if ( i >= 0 && j >= 0 ) { a.c[ i ][ j ] += w; a.c2[ i ][ j ] += w * w; }
        if ( pt1 >= 30.0 && pt1 < 43.2 && pt2 >= 10.1 )
        {
            a.n += 1; a.sw += w; a.sw2 += w * w;
            const int k = xjbin( pt2 / pt1 );
            if ( k >= 0 ) { a.d[ k ] += w; a.d2[ k ] += w * w; }
        }
    };

    auto * fout = TFile::Open( outfile.c_str(), "RECREATE" );
    if ( !fout || fout -> IsZombie() ) { std::cout << "make_model_curves_nagle_v3 - cannot open " << outfile << std::endl; return 1; }
    {
        auto * fin = TFile::Open( infile.c_str() );
        if ( !fin || fin -> IsZombie() ) { std::cout << "make_model_curves_nagle_v3 - cannot open " << infile << std::endl; return 1; }
        int ncopy = 0;
        for ( auto * k : *fin -> GetListOfKeys() )
        {
            auto * o = fin -> Get( k -> GetName() );
            if ( !o ) continue;
            fout -> cd(); o -> Write( k -> GetName() ); ++ncopy;
        }
        fin -> Close();
        std::cout << "copied " << ncopy << " objects from " << infile << std::endl;
    }
    std::string txtname = outfile; txtname.replace( txtname.rfind( ".root" ), 5, ".txt" );
    FILE * txt = fopen( txtname.c_str(), "w" );
    fprintf( txt, "# make_model_curves_nagle_v3 (k060 part; the v1 part is the .txt of the input): x_J edges %s; per pair per unit x_J, unit area over 0.28-1\n", rounded_edges ? "rounded (Nagle)" : "of the result" );
    fprintf( txt, "# name  pairs_in_window  n_eff  <x_J>  values[7]  errors[7]\n" );

    // histograms of one accumulator; returns { direct, proj }
    auto finish = [ & ]( const Acc & a, const std::string & name ) -> std::pair< TH1D *, TH1D * >
    {
        double y[ 7 ] = { 0 }, e2[ 7 ] = { 0 };
        for ( int ix = 7; ix <= 8; ++ix )
        {
            for ( int iy = 1; iy <= ix; ++iy )
            {
                const int dd = ix - iy;
                if ( dd == 0 ) { y[ 6 ] += a.c[ ix ][ iy ]; e2[ 6 ] += a.c2[ ix ][ iy ]; }
                else
                {
                    for ( int b : { 7 - dd, 6 - dd } )
                    {
                        if ( b >= 0 && b <= 6 ) { y[ b ] += a.c[ ix ][ iy ] / 2; e2[ b ] += a.c2[ ix ][ iy ] / 4; }
                    }
                }
            }
        }
        auto make = [ & ]( const double * v, const double * v2, const std::string & tag ) -> TH1D *
        {
            fout -> cd();
            auto * h = new TH1D( Form( "h_%s_%s", name.c_str(), tag.c_str() ), ";x_{J};#frac{1}{N_{pair}} #frac{dN_{pair}}{dx_{J}}", k_nb, k_xe );
            double s = 0, mean = 0;
            for ( int i = 0; i < k_nb; ++i ) s += v[ i ];
            for ( int i = 0; i < k_nb; ++i )
            {
                const double wd = k_xe[ i + 1 ] - k_xe[ i ];
                h -> SetBinContent( i + 1, s > 0 ? v[ i ] / s / wd : 0 );
                h -> SetBinError( i + 1, s > 0 ? std::sqrt( v2[ i ] ) / s / wd : 0 );
                mean += s > 0 ? v[ i ] / s * 0.5 * ( k_xe[ i ] + k_xe[ i + 1 ] ) : 0;
            }
            h -> Write();
            fprintf( txt, "%-44s %8.0f %8.0f %.4f ", h -> GetName(), a.n, a.sw2 > 0 ? a.sw * a.sw / a.sw2 : 0.0, mean );
            for ( int i = 0; i < k_nb; ++i ) fprintf( txt, " %.4f", h -> GetBinContent( i + 1 ) );
            fprintf( txt, " |" );
            for ( int i = 0; i < k_nb; ++i ) fprintf( txt, " %.4f", h -> GetBinError( i + 1 ) );
            fprintf( txt, "\n" );
            return h;
        };
        return { make( a.d, a.d2, "direct" ), make( y, e2, "proj" ) };
    };
    // band between a set of histograms (envelope including their errors if with_err)
    auto band = [ & ]( const std::vector< TH1D * > & hs, const std::string & name, const bool with_err )
    {
        auto * g = new TGraphAsymmErrors( k_nb );
        g -> SetName( name.c_str() );
        for ( int i = 0; i < k_nb; ++i )
        {
            double lo = 1e9, hi = -1e9;
            for ( auto * h : hs )
            {
                const double e = with_err ? h -> GetBinError( i + 1 ) : 0;
                lo = std::min( lo, h -> GetBinContent( i + 1 ) - e );
                hi = std::max( hi, h -> GetBinContent( i + 1 ) + e );
            }
            const double xc = 0.5 * ( k_xe[ i ] + k_xe[ i + 1 ] ), mid = 0.5 * ( lo + hi );
            g -> SetPoint( i, xc, mid );
            g -> SetPointError( i, xc - k_xe[ i ], k_xe[ i + 1 ] - xc, mid - lo, hi - mid );
        }
        fout -> cd();
        g -> Write();
    };
    // ---------------- Hybrid-C, kappa_sc = 0.60 ----------------
    {
        const char * k_var[ 5 ] = { "vacuum", "tc145_nowake", "tc145_wake", "tc170_nowake", "tc170_wake" };
        Acc vac_all;
        for ( int c = 0; c < k_ncls; ++c )
        {
            Acc a[ 5 ];
            const std::string cmd = Form( "cat %s/ProjectHybridC/ppg14_dec18/out/hc14k060_%s/*.txt.gz | gzip -dc", nagledir.c_str(), k_cls_dash[ c ] );
            FILE * p = gSystem -> OpenPipe( cmd.c_str(), "r" );
            if ( !p ) { std::cout << "make_model_curves_nagle_v3 - cannot read Hybrid-C " << k_cls_dash[ c ] << std::endl; return 1; }
            char line[ 512 ];
            long nline = 0;
            while ( fgets( line, sizeof( line ), p ) )
            {
                if ( line[ 0 ] != 'D' ) continue;
                int v = -1; double w, pthat, pt1, eta1, phi1, pt2, eta2, phi2, dphi;
                if ( sscanf( line + 1, "%d %lf %lf %lf %lf %lf %lf %lf %lf %lf", &v, &w, &pthat, &pt1, &eta1, &phi1, &pt2, &eta2, &phi2, &dphi ) != 10 ) continue;
                if ( v < 0 || v > 4 ) continue;
                add( a[ v ], pt1, pt2, dphi, w );
                if ( v == 0 ) add( vac_all, pt1, pt2, dphi, w );
                ++nline;
            }
            gSystem -> ClosePipe( p );
            std::cout << "Hybrid-C kappa_sc 0.60 " << k_cls_dash[ c ] << ": " << nline << " dijet lines" << std::endl;
            std::vector< TH1D * > hd, hp;
            for ( int v = 0; v < 5; ++v )
            {
                const auto h = finish( a[ v ], Form( "hybridc_k060_%s_%s", k_var[ v ], k_cls[ c ] ) );
                if ( v > 0 ) { hd.push_back( h.first ); hp.push_back( h.second ); }
            }
            band( hd, Form( "g_hybridc_k060_band_%s_direct", k_cls[ c ] ), false );
            band( hp, Form( "g_hybridc_k060_band_%s_proj", k_cls[ c ] ), false );
        }
        finish( vac_all, "hybridc_k060_vacuum_all" );
    }

    fclose( txt );
    fout -> Close();
    std::cout << "Wrote " << outfile << std::endl;
    std::cout << "Wrote " << txtname << std::endl;
    return 0;
}

#endif
