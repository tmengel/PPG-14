#ifndef _PAPER_F123_DRAFTS_V3_C_
#define _PAPER_F123_DRAFTS_V3_C_
// paper_f123_drafts_v3.C (2026-12-28): v2 with a fourth argument <corrfile> = sys_signed_cov_v2.root: the systematic boxes of the Au+Au / p+p
// ratio (F1, F2) and of Delta<x_J> (F3) are taken with the JES and JER correlated between the two systems (h_ratio_tot_corr_cent<c>,
// h_dmean_sys_corr), symmetric. Without <corrfile>: v2 exactly. Header of v2:
// paper_f123_drafts_v2.C (2026-12-22, T. Mengel: "reverse the order of figure 2, make the points span the whole bin width, make the theory
// curves in figure 5 actual bands, not points"): v1 with (F1, F2) the panels ordered central to peripheral, 0-10, 10-30, 30-50, 50-90 %;
// (F1) Au+Au and p+p points at the bin center with horizontal bars and systematic boxes over the whole x_J bin; (F3) each model drawn as a
// filled band through the four classes (class order of F3 as v1, peripheral to central). Numbers as v1. Header of v1:
// paper_f123_drafts_v1.C (2026-12-22): DRAFTS of the figures J. Nagle proposed in his final review (F1-F3), drawn from the candidate
// result "final_v2" (recipe v9, proj_correction_v9.C) and his model curves (make_model_curves_nagle_v1.C).
//   F1 xj_aa_pp_four_panel.pdf    : four panels 50-90, 30-50, 10-30, 0-10 % on shared axes; top Au+Au (closed, stat bars, sys boxes) with
//                                   p+p (open, its asymmetric boxes) in every panel; bottom Au+Au / p+p, stat bars, boxes = Au+Au and p+p
//                                   sys in quadrature taken as UNCORRELATED (the common parts, e.g. the JES scale, are not cancelled).
//   F2 xj_models_ratio.pdf        : data Au+Au / p+p (as F1) with each model as medium over ITS OWN vacuum. Bands: Hybrid-C = envelope of the
//                                   four Tc / wake variants, JEWEL = envelope of the five medium variants of the file (no recoils, recoils
//                                   4MomSub, recoils CS, no recoils tau_i 0.40 / 0.45) over its one vacuum (no recoils), X-SCAPE = the one
//                                   medium histogram over its vacuum, band = stat. of both. Envelopes use the central values only.
//   F3 mean_xj_delta_vs_cent.pdf  : Delta<x_J> = <x_J>(Au+Au) - <x_J>(p+p) per class; data with stat bars (quadrature) and sys boxes (Au+Au
//                                   sys (+) p+p sys per side: the upper box takes the p+p DOWN side, the lower box the UP side); models as
//                                   medium - own vacuum, same band definitions as F2 (X-SCAPE: stat).
// Ratio axes of F1 and F2 are logarithmic (0.1-30): the 0-10 % ratio reaches 7 at low x_J and 0.3 at x_J ~ 0.9.
// <x_J> of data and models: the definition of proj_correction_v9.C, sum over the seven x_J bins of density x width x bin centre over
// sum of density x width (0.28-1). The data <x_J> and its uncertainties are the TParameters of the result files (not recomputed);
// the macro checks that its own mean of h_xj_cent<c> / the p+p histogram reproduces them.
// Inputs : datadir    proj_correction_v9 output: unfold_sys_v3_projcorr.root (h_xj_cent<c>, g_stat_cent<c>, g_sys_cent<c>,
//                     mean{,_stat,_sys}_cent<c>), pp_final_hists_aajes_projcorr.root (h_final_xj_pp_unfold_range_1_iter_1,
//                     g_final_xj_pp_systematics_range_1_iter_1, mean_pp, mean_stat_pp, mean_sys_{low,high}_pp)
//          modelfile  models_nagle_20261218.root, the *_direct histograms (the data are corrected to the direct x_J)
// Outputs: <outdir>/xj_aa_pp_four_panel.pdf, xj_models_ratio.pdf, mean_xj_delta_vs_cent.pdf, f123_values.txt (every plotted number)
//   root -l -b -q 'paper_f123_drafts_v3.C+("<datadir>","<modelfile>","<outdir>")'
#include <sPhenixStyle.C>

#include <TBox.h>
#include <TCanvas.h>
#include <TFile.h>
#include <TGraphAsymmErrors.h>
#include <TH1D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TParameter.h>
#include <TSystem.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <iostream>
#include <string>
#include <vector>

int paper_f123_drafts_v3( const std::string & datadir   = "/sphenix/user/tmengel/ppg14/slides/nagle_review_ceo_20261221/plots/final_v2/proj_correction_v9",
                          const std::string & modelfile = "/sphenix/user/tmengel/PPG-14/output/unfolding/inputs/model_truth/models_nagle_20261218.root",
                          const std::string & outdir    = "/sphenix/user/tmengel/ppg14/slides/nagle_review_ceo_20261221/plots/final_v2/f123_drafts_v1",
                          const std::string & corrfile  = "" )
{
    SetsPhenixStyle();
    gSystem -> Exec( ( "mkdir -p " + outdir ).c_str() );

    const int k_nb = 7;
    const double k_xe[ k_nb + 1 ] = { 0.28, 0.336, 0.403, 0.483, 0.579, 0.695, 0.834, 1.0 };
    const char * k_cl[ 4 ] = { "0-10 %", "10-30 %", "30-50 %", "50-90 %" };
    const char * k_cn[ 4 ] = { "0_10", "10_30", "30_50", "50_90" };
    const int k_order[ 4 ] = { 0, 1, 2, 3 };   // panel -> class, central to peripheral (F1, F2)
    const int k_order3[ 4 ] = { 3, 2, 1, 0 };  // F3: peripheral to central
    double xc[ k_nb ], xw[ k_nb ];
    for ( int m = 0; m < k_nb; ++m ) { xc[ m ] = 0.5 * ( k_xe[ m ] + k_xe[ m + 1 ] ); xw[ m ] = k_xe[ m + 1 ] - k_xe[ m ]; }

    // <x_J> as proj_correction_v9.C (v = density per unit x_J) and its stat. error from independent bin errors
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
    auto near = [ ]( TGraphAsymmErrors * g, double x, bool hi ) -> double
    {
        for ( int q = 0; q < g -> GetN(); ++q ) if ( std::fabs( g -> GetX()[ q ] - x ) < 0.02 ) return hi ? g -> GetEYhigh()[ q ] : g -> GetEYlow()[ q ];
        std::cout << "paper_f123_drafts_v3 - no graph point at x_J " << x << std::endl;
        return 0.0;
    };
    auto par = [ ]( TFile * f, const std::string & n ) -> double
    {
        auto * p = dynamic_cast< TParameter< double > * >( f -> Get( n.c_str() ) );
        if ( !p ) { std::cout << "paper_f123_drafts_v3 - missing " << n << std::endl; return -999; }
        return p -> GetVal();
    };

    // ---- data
    struct Ser { std::vector< double > y, st, sl, sh; double mu { 0 }, mst { 0 }, msl { 0 }, msh { 0 }; };
    auto * fa = TFile::Open( ( datadir + "/unfold_sys_v3_projcorr.root" ).c_str() );
    auto * fp = TFile::Open( ( datadir + "/pp_final_hists_aajes_projcorr.root" ).c_str() );
    auto * fm = TFile::Open( modelfile.c_str() );
    if ( !fa || fa -> IsZombie() || !fp || fp -> IsZombie() || !fm || fm -> IsZombie() )
    {
        std::cout << "paper_f123_drafts_v3 - cannot open an input in " << datadir << " or " << modelfile << std::endl;
        return 1;
    }
    std::vector< Ser > aa( 4 );
    for ( int c = 0; c < 4; ++c )
    {
        auto * h = dynamic_cast< TH1D * >( fa -> Get( Form( "h_xj_cent%d", c ) ) );
        auto * gt = dynamic_cast< TGraphAsymmErrors * >( fa -> Get( Form( "g_stat_cent%d", c ) ) );
        auto * gs = dynamic_cast< TGraphAsymmErrors * >( fa -> Get( Form( "g_sys_cent%d", c ) ) );
        if ( !h || !gt || !gs ) { std::cout << "paper_f123_drafts_v3 - missing class " << c << std::endl; return 1; }
        for ( int m = 0; m < k_nb; ++m )
        {
            aa[ c ].y.push_back( h -> GetBinContent( h -> FindBin( xc[ m ] ) ) );
            aa[ c ].st.push_back( near( gt, xc[ m ], true ) );
            aa[ c ].sl.push_back( near( gs, xc[ m ], false ) );
            aa[ c ].sh.push_back( near( gs, xc[ m ], true ) );
        }
        aa[ c ].mu = par( fa, Form( "mean_cent%d", c ) ); aa[ c ].mst = par( fa, Form( "mean_stat_cent%d", c ) );
        aa[ c ].msl = aa[ c ].msh = par( fa, Form( "mean_sys_cent%d", c ) );
    }
    Ser pp;
    double pp_area = 0;
    {
        auto * h = dynamic_cast< TH1D * >( fp -> Get( "h_final_xj_pp_unfold_range_1_iter_1" ) );
        auto * g = dynamic_cast< TGraphAsymmErrors * >( fp -> Get( "g_final_xj_pp_systematics_range_1_iter_1" ) );
        if ( !h || !g ) { std::cout << "paper_f123_drafts_v3 - missing p+p objects" << std::endl; return 1; }
        for ( int m = 0; m < k_nb; ++m )
        {
            const int b = h -> FindBin( xc[ m ] );
            if ( std::fabs( h -> GetBinLowEdge( b ) - k_xe[ m ] ) > 0.002 ) { std::cout << "paper_f123_drafts_v3 - p+p bin edge " << h -> GetBinLowEdge( b ) << std::endl; return 1; }
            pp_area += h -> GetBinContent( b ) * h -> GetBinWidth( b );
        }
        for ( int m = 0; m < k_nb; ++m )
        {
            const int b = h -> FindBin( xc[ m ] );
            pp.y.push_back( h -> GetBinContent( b ) / pp_area ); pp.st.push_back( h -> GetBinError( b ) / pp_area );
            pp.sl.push_back( near( g, h -> GetBinCenter( b ), false ) / pp_area ); pp.sh.push_back( near( g, h -> GetBinCenter( b ), true ) / pp_area );
        }
        pp.mu = par( fp, "mean_pp" ); pp.mst = par( fp, "mean_stat_pp" ); pp.msl = par( fp, "mean_sys_low_pp" ); pp.msh = par( fp, "mean_sys_high_pp" );
    }
    // check: own mean of the plotted histograms against the stored <x_J>
    bool ok = std::fabs( pp_area - 1 ) < 0.01;
    for ( int c = 0; c < 4; ++c ) ok = ok && std::fabs( mean( aa[ c ].y ) - aa[ c ].mu ) < 5e-4;
    ok = ok && std::fabs( mean( pp.y ) - pp.mu ) < 5e-4;
    if ( !ok )
    {
        std::cout << "paper_f123_drafts_v3 - stored and recomputed <x_J> differ (p+p area " << pp_area << ")" << std::endl;
        return 1;
    }

    // ---- models: per class the medium variants and the own vacuum (direct x_J)
    struct Mod { std::string name; int col; std::vector< std::string > med; std::vector< std::string > lab; std::string vac; bool per_class_vac; };
    const std::vector< Mod > M = {
        { "Hybrid", kAzure + 2, { "tc145_nowake", "tc145_wake", "tc170_nowake", "tc170_wake" }, { "Tc 145 no wake", "Tc 145 wake", "Tc 170 no wake", "Tc 170 wake" }, "h_hybridc_vacuum_%s_direct", true },
        { "X-SCAPE", kGreen + 3, { "medium" }, { "MATTER+LBT" }, "h_xscape_vacuum_direct", false },
        { "JEWEL", kRed + 1, { "norecoil", "recoil_4momsub", "recoil_cs", "norecoil_ti40", "norecoil_ti45" }, { "no recoils", "recoils 4MomSub", "recoils CS", "no recoils ti 0.40", "no recoils ti 0.45" }, "h_jewel_vacuum_direct", false } };
    auto get_h = [ & ]( const std::string & n, std::vector< double > & v, std::vector< double > & e ) -> bool
    {
        auto * h = dynamic_cast< TH1D * >( fm -> Get( n.c_str() ) );
        if ( !h ) { std::cout << "paper_f123_drafts_v3 - missing model " << n << std::endl; return false; }
        v.assign( k_nb, 0 ); e.assign( k_nb, 0 );
        for ( int m = 0; m < k_nb; ++m ) { const int b = h -> FindBin( xc[ m ] ); v[ m ] = h -> GetBinContent( b ); e[ m ] = h -> GetBinError( b ); }
        return true;
    };
    // per model and class: ratio band (lo, hi, centre per bin), Delta<x_J> band
    struct MRes { std::vector< double > rlo, rhi; double dlo { 1e9 }, dhi { -1e9 }; std::vector< std::string > txt; };
    std::vector< std::vector< MRes > > MR( M.size(), std::vector< MRes >( 4 ) );
    for ( size_t k = 0; k < M.size(); ++k )
    {
        for ( int c = 0; c < 4; ++c )
        {
            auto & r = MR[ k ][ c ];
            r.rlo.assign( k_nb, 1e9 ); r.rhi.assign( k_nb, -1e9 );
            std::vector< double > vv, ve;
            const std::string vn = M[ k ].per_class_vac ? Form( M[ k ].vac.c_str(), k_cn[ c ] ) : M[ k ].vac;
            if ( !get_h( vn, vv, ve ) ) return 1;
            const double mv = mean( vv ), mve = mean_err( vv, ve );
            r.txt.push_back( Form( "    vacuum %-38s <x_J> %.4f +- %.4f", vn.c_str(), mv, mve ) );
            for ( size_t j = 0; j < M[ k ].med.size(); ++j )
            {
                const std::string mn = M[ k ].name == "X-SCAPE" ? Form( "h_xscape_medium_%s_direct", k_cn[ c ] )
                                     : Form( "h_%s_%s_%s_direct", M[ k ].name == "Hybrid" ? "hybridc" : "jewel", M[ k ].med[ j ].c_str(), k_cn[ c ] );
                std::vector< double > mv_, me_;
                if ( !get_h( mn, mv_, me_ ) ) return 1;
                const double mm = mean( mv_ ), mme = mean_err( mv_, me_ ), d = mm - mv, de = std::hypot( mme, mve );
                std::string line = Form( "    medium %-38s <x_J> %.4f +- %.4f  Delta %+.4f +- %.4f (stat)  ratio:", mn.c_str(), mm, mme, d, de );
                const bool stat_band = M[ k ].med.size() == 1;
                if ( stat_band ) { r.dlo = d - de; r.dhi = d + de; }
                else { r.dlo = std::min( r.dlo, d ); r.dhi = std::max( r.dhi, d ); }
                for ( int m = 0; m < k_nb; ++m )
                {
                    const double q = vv[ m ] > 0 ? mv_[ m ] / vv[ m ] : 0, qe = q * std::hypot( me_[ m ] / std::max( 1e-9, mv_[ m ] ), ve[ m ] / std::max( 1e-9, vv[ m ] ) );
                    line += Form( " %.3f(%.3f)", q, qe );
                    if ( stat_band ) { r.rlo[ m ] = q - qe; r.rhi[ m ] = q + qe; }
                    else { r.rlo[ m ] = std::min( r.rlo[ m ], q ); r.rhi[ m ] = std::max( r.rhi[ m ], q ); }
                }
                r.txt.push_back( line );
            }
        }
    }

    // ---- data ratio and Delta<x_J>
    struct Rat { std::vector< double > r, st, sl, sh; };
    std::vector< Rat > RA( 4 );
    for ( int c = 0; c < 4; ++c )
    {
        for ( int m = 0; m < k_nb; ++m )
        {
            const double a = aa[ c ].y[ m ], p = pp.y[ m ], r = a / p, ra = aa[ c ].sl[ m ] / a;
            RA[ c ].r.push_back( r );
            RA[ c ].st.push_back( r * std::hypot( aa[ c ].st[ m ] / a, pp.st[ m ] / p ) );
            // ratio up when p+p goes down: upper box with the p+p low side
            RA[ c ].sh.push_back( r * std::hypot( ra, pp.sl[ m ] / p ) );
            RA[ c ].sl.push_back( r * std::hypot( ra, pp.sh[ m ] / p ) );
        }
    }
    double dd[ 4 ], dst[ 4 ], dsh[ 4 ], dsl[ 4 ];
    for ( int c = 0; c < 4; ++c )
    {
        dd[ c ] = aa[ c ].mu - pp.mu; dst[ c ] = std::hypot( aa[ c ].mst, pp.mst );
        dsh[ c ] = std::hypot( aa[ c ].msh, pp.msl ); dsl[ c ] = std::hypot( aa[ c ].msl, pp.msh );
    }

    if ( !corrfile.empty() )
    {
        auto * fcr = TFile::Open( corrfile.c_str() );
        auto * hd = fcr && !fcr -> IsZombie() ? dynamic_cast< TH1 * >( fcr -> Get( "h_dmean_sys_corr" ) ) : nullptr;
        if ( !hd ) { std::cerr << "ERROR: no h_dmean_sys_corr in " << corrfile << std::endl; return 1; }
        for ( int c = 0; c < 4; ++c )
        {
            auto * hr = dynamic_cast< TH1 * >( fcr -> Get( Form( "h_ratio_tot_corr_cent%d", c ) ) );
            if ( !hr ) { std::cerr << "ERROR: no h_ratio_tot_corr_cent" << c << std::endl; return 1; }
            for ( int m = 0; m < k_nb; ++m ) RA[ c ].sh[ m ] = RA[ c ].sl[ m ] = RA[ c ].r[ m ] * hr -> GetBinContent( m + 1 ) / 100.0;
            std::cout << "class " << c << ": Delta<x_J> sys uncorrelated +" << dsh[ c ] << " -" << dsl[ c ] << ", correlated " << hd -> GetBinContent( c + 1 ) << std::endl;
            dsh[ c ] = dsl[ c ] = hd -> GetBinContent( c + 1 );
        }
    }

    // ---- values file
    FILE * txt = fopen( ( outdir + "/f123_values.txt" ).c_str(), "w" );
    fprintf( txt, "# paper_f123_drafts_v3: data %s, models %s\n# x_J per unit x_J, unit area over 0.28-1 (p+p area before renormalisation %.5f)\n", datadir.c_str(), modelfile.c_str(), pp_area );
    fprintf( txt, corrfile.empty() ? "# ratio boxes: Au+Au sys (+) p+p sys, uncorrelated; upper box uses the p+p low side\n" : "# ratio boxes and Delta<x_J> boxes: JES and JER correlated between Au+Au and p+p (sys_signed_cov_v2.C), symmetric\n" );
    fprintf( txt, "\n## F1 xj_aa_pp_four_panel\np+p: <x_J> %.4f +- %.4f (stat) +%.4f -%.4f (sys)\n  x_J      value    stat     sys-     sys+\n", pp.mu, pp.mst, pp.msh, pp.msl );
    for ( int m = 0; m < k_nb; ++m ) fprintf( txt, "  %.3f    %.4f   %.4f   %.4f   %.4f\n", xc[ m ], pp.y[ m ], pp.st[ m ], pp.sl[ m ], pp.sh[ m ] );
    for ( int c = 0; c < 4; ++c )
    {
        fprintf( txt, "Au+Au %s: <x_J> %.4f +- %.4f (stat) +- %.4f (sys)\n  x_J      value    stat     sys     | AA/pp    stat     sys-     sys+\n", k_cl[ c ], aa[ c ].mu, aa[ c ].mst, aa[ c ].msl );
        for ( int m = 0; m < k_nb; ++m )
            fprintf( txt, "  %.3f    %.4f   %.4f   %.4f  | %.4f   %.4f   %.4f   %.4f\n", xc[ m ], aa[ c ].y[ m ], aa[ c ].st[ m ], aa[ c ].sl[ m ], RA[ c ].r[ m ], RA[ c ].st[ m ], RA[ c ].sl[ m ], RA[ c ].sh[ m ] );
    }
    fprintf( txt, "\n## F2 xj_models_ratio: medium / own vacuum, band lo-hi per x_J bin (values per variant with stat in the F3 block)\n" );
    for ( size_t k = 0; k < M.size(); ++k )
        for ( int c = 0; c < 4; ++c )
        {
            fprintf( txt, "%-8s %-8s lo:", M[ k ].name.c_str(), k_cl[ c ] ); for ( int m = 0; m < k_nb; ++m ) fprintf( txt, " %.3f", MR[ k ][ c ].rlo[ m ] );
            fprintf( txt, "  hi:" ); for ( int m = 0; m < k_nb; ++m ) fprintf( txt, " %.3f", MR[ k ][ c ].rhi[ m ] ); fprintf( txt, "\n" );
        }
    fprintf( txt, "\n## F3 mean_xj_delta_vs_cent: Delta<x_J> = <x_J>(Au+Au) - <x_J>(p+p)\n" );
    for ( int c = 0; c < 4; ++c ) fprintf( txt, "data %-8s %+.4f +- %.4f (stat) +%.4f -%.4f (sys)\n", k_cl[ c ], dd[ c ], dst[ c ], dsh[ c ], dsl[ c ] );
    for ( size_t k = 0; k < M.size(); ++k )
        for ( int c = 0; c < 4; ++c )
        {
            fprintf( txt, "%-8s %-8s band %+.4f to %+.4f%s\n", M[ k ].name.c_str(), k_cl[ c ], MR[ k ][ c ].dlo, MR[ k ][ c ].dhi, M[ k ].med.size() == 1 ? " (centre +- stat)" : " (envelope of the variants, central values)" );
            for ( const auto & l : MR[ k ][ c ].txt ) fprintf( txt, "%s\n", l.c_str() );
        }
    fclose( txt );

    // ---- drawing helpers (pixel fonts so that all panels have the same text size)
    const int k_font = 43;
    auto fbox = [ ]( double x1, double y1, double x2, double y2, int col, double alpha )
    {
        TBox b( x1, y1, x2, y2 ); b.SetFillColorAlpha( col, alpha ); b.SetFillStyle( 1001 ); b.SetLineWidth( 0 ); b.DrawClone();
    };
    auto style_frame = [ & ]( TH1 * fr, int lab, int tit, double xoff, double yoff )
    {
        for ( auto * ax : { fr -> GetXaxis(), fr -> GetYaxis() } ) { ax -> SetLabelFont( k_font ); ax -> SetTitleFont( k_font ); ax -> SetLabelSize( lab ); ax -> SetTitleSize( tit ); }
        fr -> GetXaxis() -> SetTitleOffset( xoff ); fr -> GetYaxis() -> SetTitleOffset( yoff );
        fr -> GetXaxis() -> SetNdivisions( 504 ); fr -> GetYaxis() -> SetNdivisions( 505 );
    };
    auto text = [ & ]( double x, double y, const char * s, int sz, int align = 11, int col = kBlack )
    {
        TLatex l; l.SetNDC(); l.SetTextFont( k_font ); l.SetTextSize( sz ); l.SetTextAlign( align ); l.SetTextColor( col ); l.DrawLatex( x, y, s );
    };
    // panel x layout (canvas NDC): left margin L, right margin R, four equal frames
    const double k_L = 0.085, k_R = 0.012, k_f = ( 1 - k_L - k_R ) / 4;
    auto pad_x = [ & ]( int i, double & x0, double & x1, double & lm, double & rm )
    {
        x0 = i == 0 ? 0 : k_L + i * k_f; x1 = i == 3 ? 1 : k_L + ( i + 1 ) * k_f;
        lm = i == 0 ? k_L / ( x1 - x0 ) : 0; rm = i == 3 ? k_R / ( x1 - x0 ) : 0;
    };
    const double k_xlo = 0.26, k_xhi = 1.04, k_dx = 0.008, k_bw = 0.0065;
    const double k_rlo = 0.1, k_rhi = 30.0;   // log ratio axis: 0-10 % reaches 7, peripheral stays readable
    auto draw_ratio_data = [ & ]( int c )
    {
        for ( int m = 0; m < k_nb; ++m ) fbox( k_xe[ m ], std::max( k_rlo, RA[ c ].r[ m ] - RA[ c ].sl[ m ] ), k_xe[ m + 1 ], std::min( k_rhi, RA[ c ].r[ m ] + RA[ c ].sh[ m ] ), kGray + 1, 0.6 );
        auto * g = new TGraphAsymmErrors();
        for ( int m = 0; m < k_nb; ++m ) { g -> SetPoint( m, xc[ m ], RA[ c ].r[ m ] ); g -> SetPointError( m, 0.5 * xw[ m ], 0.5 * xw[ m ], RA[ c ].st[ m ], RA[ c ].st[ m ] ); }
        g -> SetMarkerStyle( 20 ); g -> SetMarkerSize( 1.1 ); g -> SetMarkerColor( kBlack ); g -> SetLineColor( kBlack ); g -> Draw( "P SAME" );
        return g;
    };
    const char * k_ytop = "1/N_{pair} dN_{pair}/dx_{J}";

    // ===== F1
    {
        auto * cv = new TCanvas( "c_xj_aa_pp_four_panel", "", 1500, 800 );
        const double B = 0.13, HR = 0.27, T = 0.03, YB = B + HR;
        const double ytop = 4.9;
        TGraphAsymmErrors * g_a = nullptr, * g_p = nullptr;
        for ( int i = 0; i < 4; ++i )
        {
            const int c = k_order[ i ];
            double x0, x1, lm, rm; pad_x( i, x0, x1, lm, rm );
            cv -> cd();
            auto * pu = new TPad( Form( "pu%d", i ), "", x0, YB, x1, 1 ); pu -> SetLeftMargin( lm ); pu -> SetRightMargin( rm ); pu -> SetTopMargin( T / ( 1 - YB ) ); pu -> SetBottomMargin( 0 ); pu -> SetFillStyle( 4000 ); pu -> Draw();
            cv -> cd();
            auto * pl = new TPad( Form( "pl%d", i ), "", x0, 0, x1, YB ); pl -> SetLeftMargin( lm ); pl -> SetRightMargin( rm ); pl -> SetTopMargin( 0 ); pl -> SetBottomMargin( B / YB ); pl -> SetFillStyle( 4000 ); pl -> Draw();
            pu -> cd();
            auto * fr = pu -> DrawFrame( k_xlo, 0.001, k_xhi, ytop, Form( ";;%s", i == 0 ? k_ytop : "" ) );
            style_frame( fr, 22, 26, 1.0, 2.1 ); fr -> GetXaxis() -> SetLabelSize( 0 );
            if ( i > 0 ) fr -> GetYaxis() -> SetLabelSize( 0 );
            for ( int m = 0; m < k_nb; ++m )
            {
                fbox( k_xe[ m ], aa[ c ].y[ m ] - aa[ c ].sl[ m ], k_xe[ m + 1 ], aa[ c ].y[ m ] + aa[ c ].sh[ m ], kGray + 1, 0.45 );
                fbox( k_xe[ m ], pp.y[ m ] - pp.sl[ m ], k_xe[ m + 1 ], pp.y[ m ] + pp.sh[ m ], kRed - 9, 0.45 );
            }
            auto * ga = new TGraphAsymmErrors(), * gp = new TGraphAsymmErrors();
            for ( int m = 0; m < k_nb; ++m )
            {
                ga -> SetPoint( m, xc[ m ], aa[ c ].y[ m ] ); ga -> SetPointError( m, 0.5 * xw[ m ], 0.5 * xw[ m ], aa[ c ].st[ m ], aa[ c ].st[ m ] );
                gp -> SetPoint( m, xc[ m ], pp.y[ m ] ); gp -> SetPointError( m, 0.5 * xw[ m ], 0.5 * xw[ m ], pp.st[ m ], pp.st[ m ] );
            }
            gp -> SetMarkerStyle( 24 ); gp -> SetMarkerSize( 1.1 ); gp -> SetMarkerColor( kRed + 1 ); gp -> SetLineColor( kRed + 1 ); gp -> Draw( "P SAME" );
            ga -> SetMarkerStyle( 20 ); ga -> SetMarkerSize( 1.1 ); ga -> SetMarkerColor( kBlack ); ga -> SetLineColor( kBlack ); ga -> Draw( "P SAME" );
            g_a = ga; g_p = gp;
            const double xl = i == 0 ? lm + 0.05 : 0.05;
            text( 1 - rm - 0.03, 0.90, k_cl[ c ], 24, 31 );
            if ( i == 2 )   // v2: label stack and legend in the two peripheral panels, where the low-x_J region is free
            {
                text( xl, 0.90, "#it{#bf{sPHENIX}} Internal", 24 );
                text( xl, 0.83, "anti-k_{t} R = 0.3", 20 );
                text( xl, 0.77, "30 < p_{T,1} < 43.2 GeV", 20 );
                text( xl, 0.71, "p_{T,2} > 10.1 GeV, |#Delta#phi| > 7#pi/8", 20 );
            }
            if ( i == 3 )
            {
                auto * lg = new TLegend( xl, 0.62, 0.95, 0.86 ); lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextFont( k_font ); lg -> SetTextSize( 20 );
                lg -> AddEntry( g_a, "Au+Au #sqrt{s_{NN}} = 200 GeV", "PE" ); lg -> AddEntry( g_p, "p+p #sqrt{s} = 200 GeV", "PE" );
                lg -> AddEntry( (TObject *) nullptr, "bars stat., boxes sys.", "" ); lg -> Draw();
            }
            pu -> RedrawAxis();
            pl -> cd(); pl -> SetLogy();
            auto * f2 = pl -> DrawFrame( k_xlo, k_rlo, k_xhi, k_rhi - 0.001, Form( ";x_{J};%s", i == 0 ? "Au+Au / p+p" : "" ) );
            style_frame( f2, 22, 26, 1.25, 2.1 ); f2 -> GetYaxis() -> SetMoreLogLabels(); f2 -> GetYaxis() -> SetNoExponent();
            if ( i > 0 ) f2 -> GetYaxis() -> SetLabelSize( 0 );
            TLine one; one.SetLineStyle( 2 ); one.SetLineColor( kGray + 2 ); one.DrawLine( k_xlo, 1, k_xhi, 1 );
            draw_ratio_data( c );
            if ( i == 3 ) text( xl, 0.86, "boxes: Au+Au #oplus p+p sys.", 18 );
            pl -> RedrawAxis();
        }
        cv -> SaveAs( ( outdir + "/xj_aa_pp_four_panel.pdf" ).c_str() );
    }

    // ===== F2
    {
        auto * cv = new TCanvas( "c_xj_models_ratio", "", 1500, 560 );
        const double B = 0.17, T = 0.04;
        std::vector< TH1D * > leg_h( M.size(), nullptr ); TGraphAsymmErrors * g_d = nullptr;
        for ( int i = 0; i < 4; ++i )
        {
            const int c = k_order[ i ];
            double x0, x1, lm, rm; pad_x( i, x0, x1, lm, rm );
            cv -> cd();
            auto * p = new TPad( Form( "pm%d", i ), "", x0, 0, x1, 1 ); p -> SetLeftMargin( lm ); p -> SetRightMargin( rm ); p -> SetTopMargin( T ); p -> SetBottomMargin( B ); p -> SetFillStyle( 4000 ); p -> Draw();
            p -> cd(); p -> SetLogy();
            auto * fr = p -> DrawFrame( k_xlo, k_rlo, k_xhi, k_rhi, Form( ";x_{J};%s", i == 0 ? "Au+Au / p+p, model: medium / vacuum" : "" ) );
            style_frame( fr, 22, 26, 1.05, 2.1 ); fr -> GetYaxis() -> SetMoreLogLabels(); fr -> GetYaxis() -> SetNoExponent();
            if ( i > 0 ) fr -> GetYaxis() -> SetLabelSize( 0 );
            TLine one; one.SetLineStyle( 2 ); one.SetLineColor( kGray + 2 ); one.DrawLine( k_xlo, 1, k_xhi, 1 );
            for ( size_t k = 0; k < M.size(); ++k )
            {
                for ( int m = 0; m < k_nb; ++m ) fbox( k_xe[ m ], std::max( k_rlo, MR[ k ][ c ].rlo[ m ] ), k_xe[ m + 1 ], std::min( k_rhi, MR[ k ][ c ].rhi[ m ] ), M[ k ].col, 0.30 );
                auto * hl = new TH1D( Form( "h_leg_%zu_%d", k, i ), "", 1, 0, 1 ); hl -> SetDirectory( nullptr ); hl -> SetFillColorAlpha( M[ k ].col, 0.30 ); hl -> SetLineWidth( 0 ); leg_h[ k ] = hl;
            }
            g_d = draw_ratio_data( c );
            const double xl = i == 0 ? lm + 0.05 : 0.05;
            text( xl, B + 0.04, k_cl[ c ], 24, 11 );   // bottom left: free in every panel on the log axis
            if ( i == 0 )
            {
                text( xl, 0.89, "#it{#bf{sPHENIX}} Internal", 24 );
                text( xl, 0.82, "Au+Au #sqrt{s_{NN}} = 200 GeV / p+p", 20 );
                text( xl, 0.76, "anti-k_{t} R = 0.3, 30 < p_{T,1} < 43.2 GeV", 20 );
                text( xl, 0.70, "p_{T,2} > 10.1 GeV, |#Delta#phi| > 7#pi/8", 20 );
                text( xl, 0.64, "data boxes: Au+Au #oplus p+p sys.", 18 );
            }
            if ( i == 1 )
            {
                auto * lg = new TLegend( 0.30, 0.66, 0.96, 0.94 ); lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextFont( k_font ); lg -> SetTextSize( 20 );
                lg -> AddEntry( g_d, "data", "PE" );
                lg -> AddEntry( leg_h[ 0 ], "Hybrid (envelope)", "F" );
                lg -> AddEntry( leg_h[ 1 ], "X-SCAPE (stat.)", "F" );
                lg -> AddEntry( leg_h[ 2 ], "JEWEL (envelope)", "F" );
                lg -> Draw();
            }
            p -> RedrawAxis();
        }
        cv -> SaveAs( ( outdir + "/xj_models_ratio.pdf" ).c_str() );
    }

    // ===== F3
    {
        auto * cv = new TCanvas( "c_mean_xj_delta_vs_cent", "", 600, 500 );
        cv -> SetLeftMargin( 0.18 );
        auto * fr = new TH1D( "h_frame_delta", ";centrality class;#LTx_{J}#GT_{Au+Au} #minus #LTx_{J}#GT_{p+p}", 4, 0, 4 ); fr -> SetDirectory( nullptr );
        for ( int i = 0; i < 4; ++i ) fr -> GetXaxis() -> SetBinLabel( i + 1, k_cl[ k_order3[ i ] ] );
        fr -> GetXaxis() -> SetLabelSize( 0.055 ); fr -> GetXaxis() -> SetTitleOffset( 1.25 );
        fr -> SetMinimum( -0.30 ); fr -> SetMaximum( 0.10 ); fr -> GetYaxis() -> SetNdivisions( 505 ); fr -> GetYaxis() -> SetTitleOffset( 1.6 ); fr -> Draw( "AXIS" );
        TLine zero; zero.SetLineStyle( 2 ); zero.SetLineColor( kGray + 2 ); zero.DrawLine( 0, 0, 4, 0 );
        std::vector< TGraph * > gm( M.size() );
        for ( size_t k = 0; k < M.size(); ++k )
        {
            // band through the four classes: lower edge left to right, upper edge back
            auto * g = new TGraph();
            for ( int i = 0; i < 4; ++i ) g -> SetPoint( i, i + 0.5, MR[ k ][ k_order3[ i ] ].dlo );
            for ( int i = 0; i < 4; ++i ) g -> SetPoint( 4 + i, 3.5 - i, MR[ k ][ k_order3[ 3 - i ] ].dhi );
            g -> SetFillColorAlpha( M[ k ].col, 0.40 ); g -> SetLineColor( M[ k ].col ); g -> SetLineWidth( 1 );
            g -> Draw( "F SAME" );
            gm[ k ] = g;
        }
        for ( int i = 0; i < 4; ++i )
        {
            const int c = k_order3[ i ];
            fbox( i + 0.5 - 0.07, dd[ c ] - dsl[ c ], i + 0.5 + 0.07, dd[ c ] + dsh[ c ], kGray + 1, 0.6 );
        }
        auto * gd = new TGraphAsymmErrors();
        for ( int i = 0; i < 4; ++i ) { const int c = k_order3[ i ]; gd -> SetPoint( i, i + 0.5, dd[ c ] ); gd -> SetPointError( i, 0, 0, dst[ c ], dst[ c ] ); }
        gd -> SetMarkerStyle( 20 ); gd -> SetMarkerColor( kBlack ); gd -> SetLineColor( kBlack ); gd -> Draw( "P SAME" );
        TLatex l; l.SetNDC(); l.SetTextSize( 0.045 ); l.DrawLatex( 0.22, 0.88, "#it{#bf{sPHENIX}} Internal" );
        l.SetTextSize( 0.033 ); l.DrawLatex( 0.22, 0.83, "Au+Au #sqrt{s_{NN}} = 200 GeV, p+p #sqrt{s} = 200 GeV" );
        l.DrawLatex( 0.22, 0.79, "anti-k_{t} R = 0.3, 30 < p_{T,1} < 43.2 GeV, p_{T,2} > 10.1 GeV" );
        auto * lg = new TLegend( 0.22, 0.20, 0.62, 0.40 ); lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextSize( 0.032 );
        lg -> AddEntry( gd, "data (box: sys.)", "PE" );
        lg -> AddEntry( gm[ 0 ], "Hybrid (Tc, wake envelope)", "F" );
        lg -> AddEntry( gm[ 1 ], "X-SCAPE (stat.)", "F" );
        lg -> AddEntry( gm[ 2 ], "JEWEL (variant envelope)", "F" );
        lg -> Draw();
        cv -> RedrawAxis();
        cv -> SaveAs( ( outdir + "/mean_xj_delta_vs_cent.pdf" ).c_str() );
    }
    std::cout << "Wrote " << outdir << "/{xj_aa_pp_four_panel,xj_models_ratio,mean_xj_delta_vs_cent}.pdf, f123_values.txt" << std::endl;
    return 0;
}
#endif
