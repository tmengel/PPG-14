// paper_f123_drafts_v7.C (2026-12-29, T. Mengel: "revert to the black red colors"): v6 with the Au+Au points and boxes of Fig. 2
//   back to black / grey (as v5); p+p red. All other v6 changes (ranges, margins) kept. Header of v6:
// paper_f123_drafts_v6.C (2026-12-29, Tanner's third round): v5 with
//   - Fig. 2: Au+Au points and boxes in kAzure+2 (blue), p+p stays red; ratio points stay black (as the "Data" of Fig. 3);
//     top y range 5.3 -> 4.6, ratio range 0.1-20 -> 0.15-15;
//   - Fig. 3: y range 0.1-100 -> 0.15-100, smaller bottom margin;
//   - Fig. 4: smaller left / right / top / bottom margins, y range -0.29 to 0.13, text stack moved up with the frame.
// Less white space in every figure; tick lengths and fonts as v5. Header of v5:
#ifndef _PAPER_F123_DRAFTS_V7_C_
#define _PAPER_F123_DRAFTS_V7_C_
// paper_f123_drafts_v6.C (2026-12-29, T. Mengel's second round of figure comments): numbers and inputs as v4, drawing only.
// Tick lengths at the sPhenixStyle default (the ratio-pad override of v4 removed); overlaps fixed by moving text. One font size for
// every text of a figure (sPhenixStyle uses one size for labels and titles): 28 px on the 1500-px canvases (F1, F2), 16 px on F3.
// F1: narrower left margin, tag stack with even spacing. F2: y title "Au+Au / p+p", panel labels top left (were on the x ticks),
// tag in (a), legend in (b), selection in (c); log axis kept (0-10 % spans 0.3-7). F3: y range to 0.15 and the text stack moved up so
// it clears the zero line. Outputs carry the suffix _v5. Header of v4:
// paper_f123_drafts_v4.C (2026-12-29, T. Mengel's figure comments of 12-29): v3 numbers and inputs unchanged, drawing redone for the
// paper. All text in pixel fonts (font 43; bold 63 for the panel labels), sizes matched to the paper's text size; tag always
// "sPHENIX Internal". F1: panel labels "(a) 0-10%" ... bold at the top left, tag stack in (a), selection in (b), legend in (d), no text in
// the ratio pads, y range 0-5.3. F2: y axis = ratio of the per-pair distributions, legend in (a), selection in (c), tag in (d), panel
// labels bottom left, model bands smooth (cubic spline of log(lo), log(hi) through the bin centres; the band covers the centres
// 0.308-0.917 only), range 0.1-100. F3: layout of v3, model labels as F2, axis titles Delta<x_J> and "Au+Au centrality class".
// Outputs carry the suffix _v4. Header of v3:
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
//   root -l -b -q 'paper_f123_drafts_v7.C+("<datadir>","<modelfile>","<outdir>","<corrfile>")'
#include <sPhenixStyle.C>

#include <TAxis.h>
#include <TBox.h>
#include <TCanvas.h>
#include <TFile.h>
#include <TGraphAsymmErrors.h>
#include <TH1D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TSpline.h>
#include <TParameter.h>
#include <TSystem.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <iostream>
#include <string>
#include <vector>

int paper_f123_drafts_v7( const std::string & datadir   = "/sphenix/user/tmengel/ppg14/slides/nagle_review_ceo_20261221/plots/final_v2/proj_correction_v9",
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
        std::cout << "paper_f123_drafts_v7 - no graph point at x_J " << x << std::endl;
        return 0.0;
    };
    auto par = [ ]( TFile * f, const std::string & n ) -> double
    {
        auto * p = dynamic_cast< TParameter< double > * >( f -> Get( n.c_str() ) );
        if ( !p ) { std::cout << "paper_f123_drafts_v7 - missing " << n << std::endl; return -999; }
        return p -> GetVal();
    };

    // ---- data
    struct Ser { std::vector< double > y, st, sl, sh; double mu { 0 }, mst { 0 }, msl { 0 }, msh { 0 }; };
    auto * fa = TFile::Open( ( datadir + "/unfold_sys_v3_projcorr.root" ).c_str() );
    auto * fp = TFile::Open( ( datadir + "/pp_final_hists_aajes_projcorr.root" ).c_str() );
    auto * fm = TFile::Open( modelfile.c_str() );
    if ( !fa || fa -> IsZombie() || !fp || fp -> IsZombie() || !fm || fm -> IsZombie() )
    {
        std::cout << "paper_f123_drafts_v7 - cannot open an input in " << datadir << " or " << modelfile << std::endl;
        return 1;
    }
    std::vector< Ser > aa( 4 );
    for ( int c = 0; c < 4; ++c )
    {
        auto * h = dynamic_cast< TH1D * >( fa -> Get( Form( "h_xj_cent%d", c ) ) );
        auto * gt = dynamic_cast< TGraphAsymmErrors * >( fa -> Get( Form( "g_stat_cent%d", c ) ) );
        auto * gs = dynamic_cast< TGraphAsymmErrors * >( fa -> Get( Form( "g_sys_cent%d", c ) ) );
        if ( !h || !gt || !gs ) { std::cout << "paper_f123_drafts_v7 - missing class " << c << std::endl; return 1; }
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
        if ( !h || !g ) { std::cout << "paper_f123_drafts_v7 - missing p+p objects" << std::endl; return 1; }
        for ( int m = 0; m < k_nb; ++m )
        {
            const int b = h -> FindBin( xc[ m ] );
            if ( std::fabs( h -> GetBinLowEdge( b ) - k_xe[ m ] ) > 0.002 ) { std::cout << "paper_f123_drafts_v7 - p+p bin edge " << h -> GetBinLowEdge( b ) << std::endl; return 1; }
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
        std::cout << "paper_f123_drafts_v7 - stored and recomputed <x_J> differ (p+p area " << pp_area << ")" << std::endl;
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
        if ( !h ) { std::cout << "paper_f123_drafts_v7 - missing model " << n << std::endl; return false; }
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
    fprintf( txt, "# paper_f123_drafts_v6: data %s, models %s\n# x_J per unit x_J, unit area over 0.28-1 (p+p area before renormalisation %.5f)\n", datadir.c_str(), modelfile.c_str(), pp_area );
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


    // ================= drawing (v5): pixel fonts, one tag style for all figures =================
    // 1500-px-wide canvases (figure* at \linewidth, 0.281 pt/px): tag 36, text 30, legend 28, bold panel labels 34,
    // axis titles 36, axis labels 32.  600-px-wide canvas of F3 (0.75 \linewidth, 0.527 pt/px): tag 20, text 17, legend 16,
    // axis titles 20, labels 18; same physical sizes within about 10 %.
    const int k_font = 43, k_bold = 63;
    auto text = [ & ]( double x, double y, const char * s, int sz, int align = 13, int font = 43 )
    {
        TLatex l; l.SetNDC(); l.SetTextFont( font ); l.SetTextSize( sz ); l.SetTextAlign( align ); l.DrawLatex( x, y, s );
    };
    auto fbox = [ ]( double x1, double y1, double x2, double y2, int col, double alpha )
    {
        auto * b = new TBox( x1, y1, x2, y2 ); b -> SetFillColorAlpha( col, alpha ); b -> SetLineWidth( 0 ); b -> Draw();
    };
    auto style_axis = [ & ]( TAxis * a, int lab, int tit, double off, int ndiv )
    {
        a -> SetLabelFont( k_font ); a -> SetLabelSize( lab ); a -> SetTitleFont( k_font ); a -> SetTitleSize( tit );
        a -> SetTitleOffset( off ); a -> SetNdivisions( ndiv );
    };
    // columns of a four-panel canvas: frame widths equal, left margin only in the first pad, right margin only in the last
    auto make_pad = [ ]( const char * n, int i, double kl, double kr, double y0, double y1, double bm, double tm ) -> TPad *
    {
        const double fw = ( 1.0 - kl - kr ) / 4.0;
        const double x0 = i == 0 ? 0.0 : kl + i * fw, x1 = i == 3 ? 1.0 : kl + ( i + 1 ) * fw;
        auto * p = new TPad( n, "", x0, y0, x1, y1 );
        p -> SetLeftMargin( i == 0 ? kl / ( x1 - x0 ) : 0.0 ); p -> SetRightMargin( i == 3 ? kr / ( x1 - x0 ) : 0.0 );
        p -> SetBottomMargin( bm ); p -> SetTopMargin( tm ); p -> SetFillStyle( 0 );
        return p;
    };
    // NDC x of a point at fraction f across the frame of the current pad
    auto fx = [ ]( double f ) { return gPad -> GetLeftMargin() + f * ( 1 - gPad -> GetLeftMargin() - gPad -> GetRightMargin() ); };
    auto fy = [ ]( double f ) { return gPad -> GetBottomMargin() + f * ( 1 - gPad -> GetBottomMargin() - gPad -> GetTopMargin() ); };
    const char * k_tag = "#it{#bf{sPHENIX}} Internal";
    const char * k_pl[ 4 ] = { "(a)", "(b)", "(c)", "(d)" };
    const char * k_clt[ 4 ] = { "0-10%", "10-30%", "30-50%", "50-90%" };
    const double k_xlo = 0.25, k_xhi = 1.05;
    // data ratio Au+Au / p+p: grey box over the whole bin (sys), black point with the bin width as horizontal bar (stat)
    auto draw_ratio_data = [ & ]( int c ) -> TGraphAsymmErrors *
    {
        for ( int m = 0; m < k_nb; ++m ) fbox( k_xe[ m ], RA[ c ].r[ m ] - RA[ c ].sl[ m ], k_xe[ m + 1 ], RA[ c ].r[ m ] + RA[ c ].sh[ m ], kGray + 1, 0.6 );
        auto * g = new TGraphAsymmErrors();
        for ( int m = 0; m < k_nb; ++m ) { g -> SetPoint( m, xc[ m ], RA[ c ].r[ m ] ); g -> SetPointError( m, 0.5 * xw[ m ], 0.5 * xw[ m ], RA[ c ].st[ m ], RA[ c ].st[ m ] ); }
        g -> SetMarkerStyle( 20 ); g -> SetMarkerSize( 1.3 ); g -> SetMarkerColor( kBlack ); g -> SetLineColor( kBlack ); g -> SetLineWidth( 2 );
        g -> SetFillColorAlpha( kGray + 1, 0.6 ); g -> SetFillStyle( 1001 );
        g -> Draw( "PZ SAME" );
        return g;
    };

    // ===== F1 (paper Fig. 2): Au+Au and p+p per class, ratio below
    {
        const int k_sz = 28; const double k_dy = 0.068, k_yoff = 1.25;   // one font size; even line spacing (pad NDC)
        const double kl = 0.085, kr = 0.012, B = 0.11, T = 0.02, yr = B + 0.30 * ( 1 - B - T ), ytop = 4.6;
        auto * cv = new TCanvas( "c_xj_aa_pp_four_panel", "", 1500, 1000 );
        TGraphAsymmErrors * g_aa = nullptr, * g_pp = nullptr;
        for ( int i = 0; i < 4; ++i )
        {
            const int c = k_order[ i ];
            cv -> cd();
            auto * pt = make_pad( Form( "pt%d", i ), i, kl, kr, yr, 1.0, 0.0, T / ( 1 - yr ) );
            pt -> Draw(); pt -> cd();
            auto * fr = pt -> DrawFrame( k_xlo, 0.001, k_xhi, ytop, ";;1/N_{pair} dN_{pair}/dx_{J}" );
            style_axis( fr -> GetXaxis(), 0, 0, 1.0, 505 ); style_axis( fr -> GetYaxis(), i == 0 ? k_sz : 0, k_sz, k_yoff, 506 );
            fr -> GetXaxis() -> SetLabelSize( 0 );
            for ( int m = 0; m < k_nb; ++m ) fbox( k_xe[ m ], pp.y[ m ] - pp.sl[ m ], k_xe[ m + 1 ], pp.y[ m ] + pp.sh[ m ], kRed - 9, 0.45 );
            for ( int m = 0; m < k_nb; ++m ) fbox( k_xe[ m ], aa[ c ].y[ m ] - aa[ c ].sl[ m ], k_xe[ m + 1 ], aa[ c ].y[ m ] + aa[ c ].sh[ m ], kGray + 1, 0.45 );
            auto * gp = new TGraphAsymmErrors(); auto * ga = new TGraphAsymmErrors();
            for ( int m = 0; m < k_nb; ++m )
            {
                gp -> SetPoint( m, xc[ m ], pp.y[ m ] ); gp -> SetPointError( m, 0.5 * xw[ m ], 0.5 * xw[ m ], pp.st[ m ], pp.st[ m ] );
                ga -> SetPoint( m, xc[ m ], aa[ c ].y[ m ] ); ga -> SetPointError( m, 0.5 * xw[ m ], 0.5 * xw[ m ], aa[ c ].st[ m ], aa[ c ].st[ m ] );
            }
            gp -> SetMarkerStyle( 24 ); gp -> SetMarkerSize( 1.3 ); gp -> SetMarkerColor( kRed + 1 ); gp -> SetLineColor( kRed + 1 ); gp -> SetLineWidth( 2 );
            gp -> SetFillColorAlpha( kRed - 9, 0.45 ); gp -> SetFillStyle( 1001 );
            ga -> SetMarkerStyle( 20 ); ga -> SetMarkerSize( 1.3 ); ga -> SetMarkerColor( kBlack ); ga -> SetLineColor( kBlack ); ga -> SetLineWidth( 2 );
            ga -> SetFillColorAlpha( kGray + 1, 0.45 ); ga -> SetFillStyle( 1001 );
            gp -> Draw( "PZ SAME" ); ga -> Draw( "PZ SAME" );
            g_aa = ga; g_pp = gp;
            const double x0 = fx( i == 0 ? 0.05 : 0.07 ), y0 = fy( 0.965 );
            text( x0, y0, Form( "%s %s", k_pl[ i ], k_clt[ c ] ), k_sz, 13, k_bold );
            if ( i == 0 )
            {
                text( x0, y0 - 1 * k_dy, k_tag, k_sz );
                text( x0, y0 - 2 * k_dy, "Au+Au #sqrt{s_{NN}} = 200 GeV", k_sz );
                text( x0, y0 - 3 * k_dy, "p+p #sqrt{s} = 200 GeV", k_sz );
            }
            if ( i == 1 )
            {
                text( x0, y0 - 1 * k_dy, "anti-k_{t} R = 0.3", k_sz );
                text( x0, y0 - 2 * k_dy, "30 < p_{T,1} < 43.2 GeV", k_sz );
                text( x0, y0 - 3 * k_dy, "p_{T,2} > 10.1 GeV", k_sz );
                text( x0, y0 - 4 * k_dy, "|#Delta#phi| > 7#pi/8", k_sz );
            }
            if ( i == 3 )
            {
                auto * lg = new TLegend( x0 - 0.01, y0 - 3 * k_dy, x0 + 0.60, y0 - 1 * k_dy + 0.004 );
                lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextFont( k_font ); lg -> SetTextSize( k_sz );
                lg -> AddEntry( g_aa, "Au+Au", "PEF" ); lg -> AddEntry( g_pp, "p+p", "PEF" ); lg -> Draw();
                text( x0, y0 - 3 * k_dy, "bars: stat., boxes: sys.", k_sz );
            }
            pt -> RedrawAxis();

            cv -> cd();
            auto * pr = make_pad( Form( "pr%d", i ), i, kl, kr, 0.0, yr, B / yr, 0.0 );
            pr -> SetLogy(); pr -> Draw(); pr -> cd();
            auto * frr = pr -> DrawFrame( k_xlo, 0.15, k_xhi, 15, ";x_{J};Au+Au / p+p" );
            style_axis( frr -> GetXaxis(), k_sz, k_sz, 1.15, 505 ); style_axis( frr -> GetYaxis(), i == 0 ? k_sz : 0, k_sz, k_yoff, 505 );
            if ( i == 0 ) frr -> GetYaxis() -> SetMoreLogLabels( false );
            TLine one; one.SetLineStyle( 2 ); one.SetLineColor( kGray + 2 ); one.SetLineWidth( 2 ); one.DrawLine( k_xlo, 1, k_xhi, 1 );
            draw_ratio_data( c );
            pr -> RedrawAxis();
        }
        cv -> SaveAs( ( outdir + "/xj_aa_pp_four_panel_v7.pdf" ).c_str() );
    }

    // ===== F2 (paper Fig. 3): data ratio with the model ratios (medium / own vacuum), smooth bands
    {
        const int k_sz = 28; const double k_dy = 0.066, k_yoff = 1.15;   // one font size; even line spacing (pad NDC)
        const double kl = 0.085, kr = 0.012, B = 0.15, T = 0.025, ylo = 0.15, yhi = 100;
        auto * cv = new TCanvas( "c_xj_models_ratio", "", 1500, 650 );
        std::vector< TGraph * > gm( M.size(), nullptr );
        TGraphAsymmErrors * gdat = nullptr;
        // smooth band: cubic spline of log(lo) and log(hi) through the bin centres, polygon of 120 points
        auto band = [ & ]( const std::vector< double > & lo, const std::vector< double > & hi, int col ) -> TGraph *
        {
            std::vector< double > ll( k_nb ), lh( k_nb );
            for ( int m = 0; m < k_nb; ++m ) { ll[ m ] = std::log( std::max( 1e-3, lo[ m ] ) ); lh[ m ] = std::log( std::max( 1e-3, hi[ m ] ) ); }
            TSpline3 sl( "sl", xc, ll.data(), k_nb ), sh( "sh", xc, lh.data(), k_nb );
            const int np = 120; auto * g = new TGraph( 2 * np );
            for ( int q = 0; q < np; ++q )
            {
                const double x = xc[ 0 ] + ( xc[ k_nb - 1 ] - xc[ 0 ] ) * q / ( np - 1.0 );
                g -> SetPoint( q, x, std::exp( sl.Eval( x ) ) );
                g -> SetPoint( 2 * np - 1 - q, x, std::exp( sh.Eval( x ) ) );
            }
            g -> SetFillColorAlpha( col, 0.40 ); g -> SetFillStyle( 1001 ); g -> SetLineColor( col ); g -> SetLineWidth( 0 );
            return g;
        };
        for ( int i = 0; i < 4; ++i )
        {
            const int c = k_order[ i ];
            cv -> cd();
            auto * p = make_pad( Form( "pm%d", i ), i, kl, kr, 0.0, 1.0, B, T );
            p -> SetLogy(); p -> Draw(); p -> cd();
            auto * fr = p -> DrawFrame( k_xlo, ylo, k_xhi, yhi,
                ";x_{J};Au+Au / p+p" );
            style_axis( fr -> GetXaxis(), k_sz, k_sz, 1.25, 505 ); style_axis( fr -> GetYaxis(), i == 0 ? k_sz : 0, k_sz, k_yoff, 505 );
            TLine one; one.SetLineStyle( 2 ); one.SetLineColor( kGray + 2 ); one.SetLineWidth( 2 ); one.DrawLine( k_xlo, 1, k_xhi, 1 );
            for ( size_t k = 0; k < M.size(); ++k ) { auto * g = band( MR[ k ][ c ].rlo, MR[ k ][ c ].rhi, M[ k ].col ); g -> Draw( "F SAME" ); gm[ k ] = g; }
            gdat = draw_ratio_data( c );
            const double x0 = fx( i == 0 ? 0.05 : 0.07 ), y0 = fy( 0.965 );
            text( x0, y0, Form( "%s %s", k_pl[ i ], k_clt[ c ] ), k_sz, 13, k_bold );
            if ( i == 0 )
            {
                text( x0, y0 - 1 * k_dy, k_tag, k_sz );
                text( x0, y0 - 2 * k_dy, "Au+Au #sqrt{s_{NN}} = 200 GeV", k_sz );
                text( x0, y0 - 3 * k_dy, "p+p #sqrt{s} = 200 GeV", k_sz );
            }
            if ( i == 1 )
            {
                auto * lg = new TLegend( x0 - 0.01, y0 - 5 * k_dy, fx( 0.99 ), y0 - 1 * k_dy + 0.004 );
                lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextFont( k_font ); lg -> SetTextSize( k_sz ); lg -> SetMargin( 0.20 );
                lg -> AddEntry( gdat, "Data", "PEF" );
                lg -> AddEntry( gm[ 0 ], "Hybrid (envelope)", "F" );
                lg -> AddEntry( gm[ 1 ], "X-SCAPE (stat.)", "F" );
                lg -> AddEntry( gm[ 2 ], "JEWEL (envelope)", "F" );
                lg -> Draw();
            }
            if ( i == 2 )
            {
                text( x0, y0 - 1 * k_dy, "anti-k_{t} R = 0.3", k_sz );
                text( x0, y0 - 2 * k_dy, "30 < p_{T,1} < 43.2 GeV", k_sz );
                text( x0, y0 - 3 * k_dy, "p_{T,2} > 10.1 GeV", k_sz );
            }
            p -> RedrawAxis();
        }
        cv -> SaveAs( ( outdir + "/xj_models_ratio_v7.pdf" ).c_str() );
    }

    // ===== F3 (paper Fig. 4): Delta<x_J> per class (layout of v3; labels as Fig. 3)
    {
        auto * cv = new TCanvas( "c_mean_xj_delta_vs_cent", "", 600, 500 );
        cv -> SetLeftMargin( 0.15 ); cv -> SetRightMargin( 0.03 ); cv -> SetTopMargin( 0.03 ); cv -> SetBottomMargin( 0.13 );
        auto * fr = new TH1D( "h_frame_delta", ";Au+Au centrality class;#Delta#LTx_{J}#GT", 4, 0, 4 ); fr -> SetDirectory( nullptr );
        for ( int i = 0; i < 4; ++i ) fr -> GetXaxis() -> SetBinLabel( i + 1, k_clt[ k_order3[ i ] ] );
        const int k_sz = 16;   // one font size for every text of this figure
        style_axis( fr -> GetXaxis(), k_sz, k_sz, 1.4, 505 ); style_axis( fr -> GetYaxis(), k_sz, k_sz, 1.7, 505 );
        fr -> GetXaxis() -> SetLabelOffset( 0.012 );
        fr -> SetMinimum( -0.29 ); fr -> SetMaximum( 0.13 ); fr -> Draw( "AXIS" );
        TLine zero; zero.SetLineStyle( 2 ); zero.SetLineColor( kGray + 2 ); zero.DrawLine( 0, 0, 4, 0 );
        std::vector< TGraph * > gm( M.size() );
        for ( size_t k = 0; k < M.size(); ++k )
        {
            auto * g = new TGraph();
            for ( int i = 0; i < 4; ++i ) g -> SetPoint( i, i + 0.5, MR[ k ][ k_order3[ i ] ].dlo );
            for ( int i = 0; i < 4; ++i ) g -> SetPoint( 4 + i, 3.5 - i, MR[ k ][ k_order3[ 3 - i ] ].dhi );
            g -> SetFillColorAlpha( M[ k ].col, 0.40 ); g -> SetLineColor( M[ k ].col ); g -> SetLineWidth( 0 );
            g -> Draw( "F SAME" );
            gm[ k ] = g;
        }
        for ( int i = 0; i < 4; ++i ) { const int c = k_order3[ i ]; fbox( i + 0.5 - 0.07, dd[ c ] - dsl[ c ], i + 0.5 + 0.07, dd[ c ] + dsh[ c ], kGray + 1, 0.6 ); }
        auto * gd = new TGraphAsymmErrors();
        for ( int i = 0; i < 4; ++i ) { const int c = k_order3[ i ]; gd -> SetPoint( i, i + 0.5, dd[ c ] ); gd -> SetPointError( i, 0, 0, dst[ c ], dst[ c ] ); }
        gd -> SetMarkerStyle( 20 ); gd -> SetMarkerSize( 1.2 ); gd -> SetMarkerColor( kBlack ); gd -> SetLineColor( kBlack ); gd -> SetLineWidth( 2 );
        gd -> SetFillColorAlpha( kGray + 1, 0.6 ); gd -> SetFillStyle( 1001 );
        gd -> Draw( "P SAME" );
        text( 0.19, 0.91, k_tag, k_sz );
        text( 0.19, 0.865, "Au+Au #sqrt{s_{NN}} = 200 GeV, p+p #sqrt{s} = 200 GeV", k_sz );
        text( 0.19, 0.82, "anti-k_{t} R = 0.3, 30 < p_{T,1} < 43.2 GeV, p_{T,2} > 10.1 GeV", k_sz );
        auto * lg = new TLegend( 0.18, 0.17, 0.57, 0.37 ); lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextFont( k_font ); lg -> SetTextSize( k_sz );
        lg -> AddEntry( gd, "Data", "PEF" );
        lg -> AddEntry( gm[ 0 ], "Hybrid (envelope)", "F" );
        lg -> AddEntry( gm[ 1 ], "X-SCAPE (stat.)", "F" );
        lg -> AddEntry( gm[ 2 ], "JEWEL (envelope)", "F" );
        lg -> Draw();
        cv -> RedrawAxis();
        cv -> SaveAs( ( outdir + "/mean_xj_delta_vs_cent_v7.pdf" ).c_str() );
    }
    std::cout << "Wrote " << outdir << "/{xj_aa_pp_four_panel,xj_models_ratio,mean_xj_delta_vs_cent}_v7.pdf, f123_values.txt" << std::endl;
    return 0;
}
#endif
