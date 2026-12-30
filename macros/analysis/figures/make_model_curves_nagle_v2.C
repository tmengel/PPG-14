// make_model_curves_nagle_v2.C: as v1 with the X-SCAPE MATTER+LBT production that J. Nagle shows in his figures of 2026-12-23: medium
// aa_c<class>v5b against the vacuum pp_wv6_<k> (v1: medium v4 against vacuum wv4, the same card with other seeds). Test files
// (_s999*) are not read. Hybrid-C and JEWEL as v1. Header of v1:
// make_model_curves_nagle_v2.C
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
// Run: root -l -b -q 'make_model_curves_nagle_v2.C("out.root")'

#ifndef _MAKE_MODEL_CURVES_NAGLE_V2_C_
#define _MAKE_MODEL_CURVES_NAGLE_V2_C_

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

int make_model_curves_nagle_v2( const std::string & outfile,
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
    const char * k_cls_xs[ k_ncls ] = { "c0010v5b", "c1030v5b", "c3050v5b", "c5090v5b" };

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
    if ( !fout || fout -> IsZombie() ) { std::cout << "make_model_curves_nagle_v2 - cannot open " << outfile << std::endl; return 1; }
    std::string txtname = outfile; txtname.replace( txtname.rfind( ".root" ), 5, ".txt" );
    FILE * txt = fopen( txtname.c_str(), "w" );
    fprintf( txt, "# make_model_curves_nagle_v2: x_J edges %s; per pair per unit x_J, unit area over 0.28-1\n", rounded_edges ? "rounded (Nagle)" : "of the result" );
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
    auto rootfiles = []( const std::string & dir, const std::string & prefix ) -> std::vector< std::string >
    {
        std::vector< std::string > v;
        TSystemDirectory d( "d", dir.c_str() );
        auto * l = d.GetListOfFiles();
        if ( !l ) return v;
        for ( auto * o : *l )
        {
            const std::string n = o -> GetName();
            if ( n.size() > 5 && n.substr( n.size() - 5 ) == ".root" && n.compare( 0, prefix.size(), prefix ) == 0 && n.find( "_s999" ) == std::string::npos ) v.push_back( dir + "/" + n );
        }
        std::sort( v.begin(), v.end() );
        return v;
    };

    // ---------------- Hybrid-C ----------------
    {
        const char * k_var[ 5 ] = { "vacuum", "tc145_nowake", "tc145_wake", "tc170_nowake", "tc170_wake" };
        Acc vac_all;
        for ( int c = 0; c < k_ncls; ++c )
        {
            Acc a[ 5 ];
            const std::string cmd = Form( "cat %s/ProjectHybridC/ppg14_dec18/out/hc14_%s/*.txt.gz | gzip -dc", nagledir.c_str(), k_cls_dash[ c ] );
            FILE * p = gSystem -> OpenPipe( cmd.c_str(), "r" );
            if ( !p ) { std::cout << "make_model_curves_nagle_v2 - cannot read Hybrid-C " << k_cls_dash[ c ] << std::endl; return 1; }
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
            std::cout << "Hybrid-C " << k_cls_dash[ c ] << ": " << nline << " dijet lines" << std::endl;
            std::vector< TH1D * > hd, hp;
            for ( int v = 0; v < 5; ++v )
            {
                const auto h = finish( a[ v ], Form( "hybridc_%s_%s", k_var[ v ], k_cls[ c ] ) );
                if ( v > 0 ) { hd.push_back( h.first ); hp.push_back( h.second ); }
            }
            band( hd, Form( "g_hybridc_band_%s_direct", k_cls[ c ] ), false );
            band( hp, Form( "g_hybridc_band_%s_proj", k_cls[ c ] ), false );
        }
        finish( vac_all, "hybridc_vacuum_all" );
    }

    // ---------------- X-SCAPE (weights as merge_xj_v4.C) ----------------
    {
        const int nwin = 4;
        const std::string base = nagledir + "/ProjectXSCAPE/ppg14_dec18/out";
        std::vector< double > sig( nwin, 0 ), nf( nwin, 0 ), npp( nwin, 0 );
        std::vector< std::vector< std::string > > ppfiles( nwin );
        for ( int k = 0; k < nwin; ++k )
        {
            ppfiles[ k ] = rootfiles( Form( "%s/pp_wv6_%d", base.c_str(), k ), "" );
            for ( const auto & f : ppfiles[ k ] )
            {
                TFile in( f.c_str() );
                auto * p = dynamic_cast< TParameter< double > * >( in.Get( "sigmaGen_lastwin" ) );
                auto * h = dynamic_cast< TH1D * >( in.Get( "hEvWin" ) );
                if ( !p || !h ) continue;
                sig[ k ] += p -> GetVal(); nf[ k ] += 1; npp[ k ] += h -> GetBinContent( 1 );
            }
            if ( nf[ k ] > 0 ) sig[ k ] /= nf[ k ];
        }
        auto fill = [ & ]( const std::string & tag, const bool is_aa, const std::string & name )
        {
            Acc a;
            std::vector< std::pair< std::string, int > > fl;
            if ( is_aa ) for ( const auto & f : rootfiles( base + "/aa_" + tag, "" ) ) fl.push_back( { f, -1 } );
            else for ( int k = 0; k < nwin; ++k ) for ( const auto & f : ppfiles[ k ] ) fl.push_back( { f, k } );
            int nfiles = 0;
            for ( const auto & fk : fl )
            {
                TFile in( fk.first.c_str() );
                auto * t = dynamic_cast< TTree * >( in.Get( "dj" ) );
                auto * he = dynamic_cast< TH1D * >( in.Get( "hEvWin" ) );
                if ( !t || !he ) continue;
                double nc = 1;
                if ( is_aa )
                {
                    auto * p = dynamic_cast< TParameter< double > * >( in.Get( "ncoll" ) );
                    nc = p ? p -> GetVal() : -1;
                    if ( nc <= 0 || he -> GetNbinsX() != nwin ) continue;
                }
                std::vector< double > wk( nwin );
                for ( int k = 0; k < nwin; ++k )
                {
                    const double n = is_aa ? he -> GetBinContent( k + 1 ) : npp[ k ];
                    wk[ k ] = n > 0 ? nc * sig[ k ] / n : 0;
                }
                int win = 0; float pt1 = 0, pt2 = 0, dphi = 0;
                t -> SetBranchStatus( "*", 0 );
                for ( const char * b : { "win", "pt1", "pt2", "dphi" } ) t -> SetBranchStatus( b, 1 );
                t -> SetBranchAddress( "win", &win ); t -> SetBranchAddress( "pt1", &pt1 );
                t -> SetBranchAddress( "pt2", &pt2 ); t -> SetBranchAddress( "dphi", &dphi );
                for ( Long64_t i = 0; i < t -> GetEntries(); ++i )
                {
                    t -> GetEntry( i );
                    if ( pt1 >= 51.8 || pt2 <= 0 ) continue;
                    add( a, pt1, pt2, dphi, wk[ is_aa ? win : fk.second ] );
                }
                ++nfiles;
            }
            std::cout << "X-SCAPE " << name << ": " << nfiles << " files, " << a.n << " pairs" << std::endl;
            const auto h = finish( a, name );
            if ( is_aa )
            {
                const std::string cls = name.substr( name.find( "medium_" ) + 7 );
                band( { h.first }, "g_xscape_band_" + cls + "_direct", true );
                band( { h.second }, "g_xscape_band_" + cls + "_proj", true );
            }
        };
        fill( "", false, "xscape_vacuum" );
        for ( int c = 0; c < k_ncls; ++c ) fill( k_cls_xs[ c ], true, Form( "xscape_medium_%s", k_cls[ c ] ) );
    }

    // ---------------- JEWEL 2.6.0 ----------------
    {
        const std::string dir = nagledir + "/ProjectJEWEL/Output/root";
        auto fill = [ & ]( const std::string & prefix, const std::string & tree, const std::string & name ) -> std::pair< TH1D *, TH1D * >
        {
            Acc a;
            int nfiles = 0;
            for ( const auto & f : rootfiles( dir, prefix ) )
            {
                TFile in( f.c_str() );
                auto * t = dynamic_cast< TTree * >( in.Get( tree.c_str() ) );
                if ( !t ) continue;
                double w = 0, pt1 = 0, pt2 = 0, dphi = 0; int ipair = 0;
                t -> SetBranchStatus( "*", 0 );
                for ( const char * b : { "w", "pt1", "pt2", "dphi", "ipair" } ) t -> SetBranchStatus( b, 1 );
                t -> SetBranchAddress( "w", &w ); t -> SetBranchAddress( "pt1", &pt1 ); t -> SetBranchAddress( "pt2", &pt2 );
                t -> SetBranchAddress( "dphi", &dphi ); t -> SetBranchAddress( "ipair", &ipair );
                for ( Long64_t i = 0; i < t -> GetEntries(); ++i )
                {
                    t -> GetEntry( i );
                    if ( ipair != 0 ) continue;
                    add( a, pt1, pt2, dphi, w );
                }
                ++nfiles;
            }
            std::cout << "JEWEL " << name << ": " << nfiles << " files, " << a.n << " pairs" << std::endl;
            return finish( a, name );
        };
        fill( "ppg14_pp_norecoil_s", "plain", "jewel_vacuum" );
        for ( int c = 0; c < k_ncls; ++c )
        {
            const std::string pre = Form( "ppg14_auau_%s_", k_cls[ c ] );
            const auto nr = fill( pre + "norecoil_s", "plain", Form( "jewel_norecoil_%s", k_cls[ c ] ) );
            const auto r4 = fill( pre + "recoil_s", "4momsub", Form( "jewel_recoil_4momsub_%s", k_cls[ c ] ) );
            fill( pre + "recoil_s", "cs", Form( "jewel_recoil_cs_%s", k_cls[ c ] ) );
            fill( pre + "norecoil_ti40_s", "plain", Form( "jewel_norecoil_ti40_%s", k_cls[ c ] ) );
            fill( pre + "norecoil_ti45_s", "plain", Form( "jewel_norecoil_ti45_%s", k_cls[ c ] ) );
            band( { nr.first, r4.first }, Form( "g_jewel_band_%s_direct", k_cls[ c ] ), false );
            band( { nr.second, r4.second }, Form( "g_jewel_band_%s_proj", k_cls[ c ] ), false );
        }
    }

    fclose( txt );
    fout -> Close();
    std::cout << "Wrote " << outfile << std::endl;
    std::cout << "Wrote " << txtname << std::endl;
    return 0;
}

#endif
