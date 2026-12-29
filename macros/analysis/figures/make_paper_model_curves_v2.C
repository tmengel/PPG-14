// make_paper_model_curves_v2.C (2026-12-29 evening): v1 with J. Nagle's points of 12-29 (Slack):
//   - JEWEL band = envelope of the three direct-x_J variants at an initial temperature of 0.35 GeV (no recoils, recoils with 4MomSub,
//     recoils with constituent subtraction). The no-recoil runs at 0.40 / 0.45 GeV are out of the band (he has them only in the cell
//     projection; v1 filled their direct x_J from his event files).
//   - the calculation is called "Hybrid-C" in every label.
//   - Fig. 5 JEWEL box from his numbers: charged-hadron R_AA at 7-14 GeV 0.344 +- 0.013 (stat), Delta<x_J> from no recoils (-0.113) to
//     4MomSub (-0.130). The other Fig. 5 entries stay digitized.
// Header of v1:
// make_paper_model_curves_v2.C (2026-12-29, T. Mengel: "have the model figures saved as a .root file so they can be updated without
// changing the plotting macros. Add in switches for the models included, as well as the old Hybrid models (with and without
// wake/moliere), and JEWEL w/ 4SubMom in the ratios too").
// Writes every model curve of the paper figures into one ROOT file; the plotting macros (paper_f123_drafts_v10.C,
// paper_dxj_vs_raa_v5.C) read only this file and draw the keys given in their model-list argument.
// Inputs:
//   - modelfile   models_nagle_20261218.root (make_model_curves_nagle_v1.C): Hybrid-C, X-SCAPE, JEWEL 2.6 per class, result binning,
//                 unit area over x_J 0.28-1, direct x_J. Hybrid-C is not cleared for public figures (J. Nagle, 2026-12-21).
//   - hybridfile  XJ_YIELDS.root: the previous Hybrid calculation, 0-10 % ONLY, four variants (with / without Moliere elastic
//                 scattering, with / without wake) and its own vacuum_pp, as received from the authors (selection not remade for
//                 the final one). Its first bin (0.233-0.28) is dropped and the rest renormalized over 0.28-1.
//   - Fig. 5 (Delta<x_J> against R_AA^h): Hybrid kappa_sc scan, kappa_sc = 0.404 / 0.60, X-SCAPE and JEWEL regions and the PHENIX pi0
//                 R_AA are DIGITIZED from J. Nagle's image (paper/dxj_vs_raa_rhic_nagle_20261223.png, about +-0.005); typed below.
// Output objects (key k, class c = 0..3 for 0-10, 10-30, 30-50, 50-90 %):
//   TNamed keys / keys_raa           comma-separated list of the keys in the file
//   TNamed label_<k>, source_<k>     legend text and provenance
//   (a label "Group: entry" is drawn by the plotting macros as a header row "Group:" with the entry indented below it)
//   TParameter<int> color_<k>, draw_<k> (0 band, 1 line, 2 box), lstyle_<k>
//   TGraphAsymmErrors g_ratio_<k>_c<c>   medium / own vacuum per x_J bin (x = bin center, ex = half width; y = center, ey = band)
//   TGraphAsymmErrors g_dmean_<k>        Delta<x_J> = <x_J>(medium) - <x_J>(vacuum) per class (x = class index)
//   TGraphAsymmErrors g_raa_<k> (one point, box = errors), TGraph g_raa_<k> for the scan curve; g_raa_phenix = PHENIX pi0 R_AA
// Band convention as paper_f123_drafts_v9.C: several variants -> envelope of the central values (center = midpoint); one variant ->
// center +- stat. A line-type key carries its center and stat.
//   root -l -b -q 'make_paper_model_curves_v2.C+("models_nagle_20261218.root","XJ_YIELDS.root","out/paper_model_curves_v2.root")'

#ifndef _MAKE_PAPER_MODEL_CURVES_V2_C_
#define _MAKE_PAPER_MODEL_CURVES_V2_C_

#include <TFile.h>
#include <TGraph.h>
#include <TGraphAsymmErrors.h>
#include <TH1D.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TSystem.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>
#include <vector>

int make_paper_model_curves_v2( const std::string & modelfile  = "/sphenix/user/tmengel/PPG-14/output/unfolding/inputs/model_truth/models_nagle_20261218.root",
                                const std::string & hybridfile = "/sphenix/user/tmengel/PPG-14/output/unfolding/inputs/model_truth/XJ_YIELDS.root",
                                const std::string & outfile    = "/sphenix/user/tmengel/ppg14/output/paper_build/figs_remake_20261229/paper_model_curves_v2.root" )
{
    const int k_nb = 7;
    const double k_xe[ k_nb + 1 ] = { 0.28, 0.336, 0.403, 0.483, 0.579, 0.695, 0.834, 1.0 };
    const char * k_cn[ 4 ] = { "0_10", "10_30", "30_50", "50_90" };
    double xc[ k_nb ], xw[ k_nb ];
    for ( int m = 0; m < k_nb; ++m ) { xc[ m ] = 0.5 * ( k_xe[ m ] + k_xe[ m + 1 ] ); xw[ m ] = k_xe[ m + 1 ] - k_xe[ m ]; }

    auto * fm = TFile::Open( modelfile.c_str() );
    auto * fh = TFile::Open( hybridfile.c_str() );
    if ( !fm || fm -> IsZombie() || !fh || fh -> IsZombie() )
    {
        std::cout << "make_paper_model_curves_v2 - cannot open " << modelfile << " or " << hybridfile << std::endl;
        return 1;
    }

    // histogram -> values per result bin, normalized to unit area over 0.28-1 (bins outside dropped)
    auto get_h = [ & ]( TFile * f, const std::string & n, std::vector< double > & v, std::vector< double > & e ) -> bool
    {
        auto * h = dynamic_cast< TH1 * >( f -> Get( n.c_str() ) );
        if ( !h ) { std::cout << "make_paper_model_curves_v2 - missing " << n << std::endl; return false; }
        v.assign( k_nb, 0 ); e.assign( k_nb, 0 );
        double area = 0;
        for ( int m = 0; m < k_nb; ++m )
        {
            const int b = h -> FindBin( xc[ m ] );
            if ( std::fabs( h -> GetBinLowEdge( b ) - k_xe[ m ] ) > 0.002 || std::fabs( h -> GetBinWidth( b ) - xw[ m ] ) > 0.003 )
            {
                std::cout << "make_paper_model_curves_v2 - " << n << ": bin " << b << " [" << h -> GetBinLowEdge( b ) << ", +" << h -> GetBinWidth( b ) << "] is not a result bin" << std::endl;
                return false;
            }
            v[ m ] = h -> GetBinContent( b ); e[ m ] = h -> GetBinError( b ); area += v[ m ] * xw[ m ];
        }
        if ( area <= 0 ) return false;
        for ( int m = 0; m < k_nb; ++m ) { v[ m ] /= area; e[ m ] /= area; }
        return true;
    };
    auto mean = [ & ]( const std::vector< double > & v )
    {
        double s = 0, sx = 0;
        for ( int b = 0; b < k_nb; ++b ) { const double w = v[ b ] * xw[ b ]; s += w; sx += w * xc[ b ]; }
        return s > 0 ? sx / s : -1.0;
    };
    auto mean_err = [ & ]( const std::vector< double > & v, const std::vector< double > & e )
    {
        double s = 0; for ( int b = 0; b < k_nb; ++b ) s += v[ b ] * xw[ b ];
        const double mu = mean( v ); double q = 0;
        for ( int b = 0; b < k_nb; ++b ) q += std::pow( xw[ b ] * ( xc[ b ] - mu ) / s * e[ b ], 2 );
        return std::sqrt( q );
    };

    // ---- model table: key, label, source, color, draw (0 band, 1 line), line style, file, vacuum name per class, medium names per class
    struct Key
    {
        std::string key, label, source; int col, draw, lsty; TFile * f;
        std::vector< std::string > vac;                  // per class ("" = class not available)
        std::vector< std::vector< std::string > > med;   // per class, the variants
    };
    const std::string src_nagle = "models_nagle_20261218.root (make_model_curves_nagle_v1.C), direct x_J";
    const std::string src_old = "XJ_YIELDS.root, previous Hybrid calculation as received, 0-10 % only, renormalized over 0.28-1";
    auto per_class = [ & ]( const std::string & fmt ) { std::vector< std::string > r; for ( int c = 0; c < 4; ++c ) r.push_back( Form( fmt.c_str(), k_cn[ c ] ) ); return r; };
    auto variants = [ & ]( const std::string & fmt, const std::vector< std::string > & vs )
    {
        std::vector< std::vector< std::string > > r( 4 );
        for ( int c = 0; c < 4; ++c ) for ( const auto & s : vs ) r[ c ].push_back( Form( fmt.c_str(), s.c_str(), k_cn[ c ] ) );
        return r;
    };
    auto only_0_10 = [ ]( const std::string & n ) { return std::vector< std::string >{ n, "", "", "" }; };
    auto only_0_10_med = [ ]( const std::vector< std::string > & ns ) { return std::vector< std::vector< std::string > >{ ns, { }, { }, { } }; };
    const std::vector< std::string > hyb_c = { "tc145_nowake", "tc145_wake", "tc170_nowake", "tc170_wake" };
    const std::vector< std::string > jwl = { "norecoil", "recoil_4momsub", "recoil_cs" };
    const std::vector< Key > K = {
        { "hybridc", "Hybrid-C (envelope)", src_nagle + "; envelope of Tc 145 / 170 x wake / no wake; NOT cleared for public figures (J. Nagle 2026-12-21)",
          kAzure + 2, 0, 1, fm, per_class( "h_hybridc_vacuum_%s_direct" ), variants( "h_hybridc_%s_%s_direct", hyb_c ) },
        { "xscape", "X-SCAPE (stat.)", src_nagle + "; MATTER+LBT, center +- stat",
          kGreen + 3, 0, 1, fm, { "h_xscape_vacuum_direct", "h_xscape_vacuum_direct", "h_xscape_vacuum_direct", "h_xscape_vacuum_direct" },
          variants( "h_xscape_%s_%s_direct", { "medium" } ) },
        { "jewel", "JEWEL (envelope)", src_nagle + "; JEWEL 2.6.0, envelope of no recoils, recoils 4MomSub, recoils CS (ti 0.35)",
          kRed + 1, 0, 1, fm, { "h_jewel_vacuum_direct", "h_jewel_vacuum_direct", "h_jewel_vacuum_direct", "h_jewel_vacuum_direct" },
          variants( "h_jewel_%s_%s_direct", jwl ) },
        { "jewel_4momsub", "JEWEL 4MomSub (stat.)", src_nagle + "; JEWEL 2.6.0 with recoils, 4MomSub subtraction, center +- stat",
          kOrange + 7, 0, 1, fm, { "h_jewel_vacuum_direct", "h_jewel_vacuum_direct", "h_jewel_vacuum_direct", "h_jewel_vacuum_direct" },
          variants( "h_jewel_%s_%s_direct", { "recoil_4momsub" } ) },
        { "jewel_norecoil", "JEWEL, no recoils (stat.)", src_nagle + "; JEWEL 2.6.0 without recoils, center +- stat",
          kMagenta + 1, 0, 1, fm, { "h_jewel_vacuum_direct", "h_jewel_vacuum_direct", "h_jewel_vacuum_direct", "h_jewel_vacuum_direct" },
          variants( "h_jewel_%s_%s_direct", { "norecoil" } ) },
        { "hybrid_old", "Hybrid, previous: envelope", src_old + "; envelope of the four variants",
          kViolet - 1, 0, 1, fh, only_0_10( "vacuum_pp" ), only_0_10_med( { "no_elastic_no_wake", "no_elastic_with_wake", "with_elastic_no_wake", "with_elastic_with_wake" } ) },
        { "hybrid_old_nomol_nowake", "Hybrid, previous: no Moli#grave{e}re, no wake", src_old + "; no_elastic_no_wake, center +- stat",
          kViolet - 1, 1, 1, fh, only_0_10( "vacuum_pp" ), only_0_10_med( { "no_elastic_no_wake" } ) },
        { "hybrid_old_nomol_wake", "Hybrid, previous: no Moli#grave{e}re, wake", src_old + "; no_elastic_with_wake, center +- stat",
          kViolet - 1, 1, 7, fh, only_0_10( "vacuum_pp" ), only_0_10_med( { "no_elastic_with_wake" } ) },
        { "hybrid_old_mol_nowake", "Hybrid, previous: Moli#grave{e}re, no wake", src_old + "; with_elastic_no_wake, center +- stat",
          kTeal + 3, 1, 1, fh, only_0_10( "vacuum_pp" ), only_0_10_med( { "with_elastic_no_wake" } ) },
        { "hybrid_old_mol_wake", "Hybrid, previous: Moli#grave{e}re, wake", src_old + "; with_elastic_with_wake, center +- stat",
          kTeal + 3, 1, 7, fh, only_0_10( "vacuum_pp" ), only_0_10_med( { "with_elastic_with_wake" } ) } };

    gSystem -> Exec( Form( "mkdir -p %s", gSystem -> DirName( outfile.c_str() ) ) );
    auto * fo = TFile::Open( outfile.c_str(), "RECREATE" );
    if ( !fo || fo -> IsZombie() ) { std::cout << "make_paper_model_curves_v2 - cannot write " << outfile << std::endl; return 1; }
    auto meta = [ & ]( const std::string & k, const std::string & lab, const std::string & src, int col, int draw, int lsty )
    {
        fo -> cd();
        TNamed( ( "label_" + k ).c_str(), lab.c_str() ).Write();
        TNamed( ( "source_" + k ).c_str(), src.c_str() ).Write();
        TParameter< int >( ( "color_" + k ).c_str(), col ).Write();
        TParameter< int >( ( "draw_" + k ).c_str(), draw ).Write();
        TParameter< int >( ( "lstyle_" + k ).c_str(), lsty ).Write();
    };

    std::string keys;
    for ( const auto & k : K )
    {
        auto * gd = new TGraphAsymmErrors();
        gd -> SetName( ( "g_dmean_" + k.key ).c_str() );
        for ( int c = 0; c < 4; ++c )
        {
            if ( k.vac[ c ].empty() ) continue;
            std::vector< double > vv, ve;
            if ( !get_h( k.f, k.vac[ c ], vv, ve ) ) return 1;
            const double mv = mean( vv ), mve = mean_err( vv, ve );
            const bool single = k.med[ c ].size() == 1;
            std::vector< double > lo( k_nb, 1e9 ), hi( k_nb, -1e9 ), ce( k_nb, 0 );
            double dlo = 1e9, dhi = -1e9, dce = 0;
            for ( const auto & mn : k.med[ c ] )
            {
                std::vector< double > mv_, me_;
                if ( !get_h( k.f, mn, mv_, me_ ) ) return 1;
                const double d = mean( mv_ ) - mv, de = std::hypot( mean_err( mv_, me_ ), mve );
                if ( single ) { dlo = d - de; dhi = d + de; dce = d; }
                else { dlo = std::min( dlo, d ); dhi = std::max( dhi, d ); }
                for ( int m = 0; m < k_nb; ++m )
                {
                    const double q = vv[ m ] > 0 ? mv_[ m ] / vv[ m ] : 0;
                    const double qe = q * std::hypot( me_[ m ] / std::max( 1e-9, mv_[ m ] ), ve[ m ] / std::max( 1e-9, vv[ m ] ) );
                    if ( single ) { lo[ m ] = q - qe; hi[ m ] = q + qe; ce[ m ] = q; }
                    else { lo[ m ] = std::min( lo[ m ], q ); hi[ m ] = std::max( hi[ m ], q ); }
                }
            }
            if ( !single ) { dce = 0.5 * ( dlo + dhi ); for ( int m = 0; m < k_nb; ++m ) ce[ m ] = 0.5 * ( lo[ m ] + hi[ m ] ); }
            auto * gr = new TGraphAsymmErrors();
            gr -> SetName( Form( "g_ratio_%s_c%d", k.key.c_str(), c ) );
            for ( int m = 0; m < k_nb; ++m )
            {
                gr -> SetPoint( m, xc[ m ], ce[ m ] );
                gr -> SetPointError( m, 0.5 * xw[ m ], 0.5 * xw[ m ], ce[ m ] - lo[ m ], hi[ m ] - ce[ m ] );
            }
            const int n = gd -> GetN();
            gd -> SetPoint( n, c, dce ); gd -> SetPointError( n, 0, 0, dce - dlo, dhi - dce );
            fo -> cd(); gr -> Write();
            std::printf( "%-24s c%d  Delta<x_J> %+.4f to %+.4f  ratio lo:", k.key.c_str(), c, dlo, dhi );
            for ( int m = 0; m < k_nb; ++m ) std::printf( " %.3f", lo[ m ] );
            std::printf( "  hi:" );
            for ( int m = 0; m < k_nb; ++m ) std::printf( " %.3f", hi[ m ] );
            std::printf( "\n" );
        }
        fo -> cd(); gd -> Write();
        meta( k.key, k.label, k.source, k.col, k.draw, k.lsty );
        keys += ( keys.empty() ? "" : "," ) + k.key;
    }

    // ---- Fig. 5: Delta<x_J> (0-10 %) against R_AA^h, DIGITIZED from J. Nagle's image
    const std::string src_dig = "DIGITIZED from J. Nagle's image paper/dxj_vs_raa_rhic_nagle_20261223.png (about +-0.005 in both coordinates)";
    struct Box { std::string key, label; int col; double x1, x2, y1, y2; };
    const std::vector< Box > B = {
        { "raa_hybrid_k404", "Hybrid-C: #kappa_{sc} = 0.404", kAzure + 2, 0.320, 0.417, -0.114, -0.072 },
        { "raa_hybrid_k600", "Hybrid-C: #kappa_{sc} = 0.60", kAzure - 4, 0.167, 0.246, -0.135, -0.115 },
        { "raa_xscape", "X-SCAPE (MATTER+LBT)", kGreen + 3, 0.178, 0.237, -0.103, -0.093 },
        { "raa_jewel", "JEWEL", kRed + 1, 0.331, 0.357, -0.130, -0.113 } };
    std::string keys_raa = "raa_hybrid_scan";
    {
        auto * g = new TGraph();
        g -> SetName( "g_raa_raa_hybrid_scan" );
        const double hx[] = { 0.20, 0.39, 0.50, 0.75, 1.00 }, hy[] = { -0.13, -0.10, -0.045, -0.03, 0.0 };
        for ( int i = 0; i < 5; ++i ) g -> SetPoint( i, hx[ i ], hy[ i ] );
        fo -> cd(); g -> Write();
        meta( "raa_hybrid_scan", "Hybrid-C: #kappa_{sc} = 0 - 0.60", src_dig + "; Hybrid-C kappa_sc scan", kAzure + 2, 1, 7 );
    }
    for ( const auto & b : B )
    {
        auto * g = new TGraphAsymmErrors( 1 );
        g -> SetName( ( "g_raa_" + b.key ).c_str() );
        const double x = 0.5 * ( b.x1 + b.x2 ), y = 0.5 * ( b.y1 + b.y2 );
        g -> SetPoint( 0, x, y ); g -> SetPointError( 0, x - b.x1, b.x2 - x, y - b.y1, b.y2 - y );
        fo -> cd(); g -> Write();
        meta( b.key, b.label, src_dig, b.col, 2, 1 );
        keys_raa += "," + b.key;
    }
    {
        auto * g = new TGraphAsymmErrors( 1 );
        g -> SetName( "g_raa_phenix" );
        g -> SetPoint( 0, 0.201, 0.0 ); g -> SetPointError( 0, 0.201 - 0.166, 0.237 - 0.201, 0, 0 );
        fo -> cd(); g -> Write();
        TNamed( "source_phenix", ( "PHENIX pi0 R_AA 0-10 %, 7 < pT < 14 GeV, x = value, ex = uncertainty; " + src_dig ).c_str() ).Write();
    }

    fo -> cd();
    TNamed( "keys", keys.c_str() ).Write();
    TNamed( "keys_raa", keys_raa.c_str() ).Write();
    TNamed( "readme", "make_paper_model_curves_v2.C; classes c0..c3 = 0-10, 10-30, 30-50, 50-90 %; ratio = medium / own vacuum, unit area over x_J 0.28-1; a label \"Group: entry\" is drawn as a header row \"Group:\" with the entry below it" ).Write();
    fo -> Close();
    std::cout << "keys: " << keys << "\nkeys_raa: " << keys_raa << "\nWrote " << outfile << std::endl;
    return 0;
}

#endif
