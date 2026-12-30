// paper_xj_five_panel.C: alternative to paper Fig. 2 in the layout of J. Nagle's Fig. 2 of the draft of 2026-12-23.
//   Five columns (2026-12-29 layout): (a) Au+Au 0-10 %, (b) 10-30 %, (c) 30-50 %, (d) 50-90 %, (e) p+p, with bold panel tags.
//   Top row   : p+p panel = p+p data (closed black, grey boxes) with the models WITHOUT a medium (vacuum, center +- stat as a band);
//               Au+Au panels = Au+Au data (closed black, grey boxes) with the models WITH a medium (bands as in our Fig. 3:
//               envelope of the variants with the midpoint as center, or center +- stat for a single variant). p+p is not repeated.
//   Bottom row: p+p panel = model vacuum / p+p data (stat of model and data in quadrature); Au+Au panels = Au+Au / p+p data, stat
//               bars, boxes with JES and JER correlated between the systems (h_ratio_tot_corr_cent<c> of <corrfile>), plus each model as
//               medium / its own vacuum (same envelope logic as make_paper_model_curves.C).
// Model curves are straight segments between the bin centers (no smoothing). Au+Au panels: band fill with its two edges drawn as
// lines (J. Nagle's style); p+p panel: center line with the stat band. Ratio axis 0.2-12 (log).
// Models are computed here from <modelfile> with the same keys and band logic as make_paper_model_curves.C; if <curvefile> is given
// the medium / vacuum bands are compared with its g_ratio_<k>_c<c> and the largest difference is printed (must be < 1e-4).
// Vacuum shown in the p+p panel: Hybrid-C h_hybridc_vacuum_all_direct (its per-class vacuums are used for the ratios), X-SCAPE
// h_xscape_vacuum_direct, JEWEL h_jewel_vacuum_direct. Every model histogram is normalized to unit area over x_J 0.28-1.
// Systematic boxes are half the bin width, centered on the bin (as J. Nagle's Fig. 2). Labels: panel (a) sPHENIX Internal, jet and pT
// selection; panel (b) collision energy and Delta phi; one legend (Data, models) in panel (e); ratio labels at the upper right; one
// x_J title at the right end. The top-row y range is set so the label stack of panel (a) clears the 0-10 % data (printed).
// Canvas 1800 x 950 with 28-px text: printed 17 cm wide the text is about 7.5 pt.
// Inputs : aafile     unfold_sys_v3_projcorr.root (h_xj_cent<c>, g_stat_cent<c>, g_sys_cent<c>, mean_cent<c>)
//          ppfile     pp_final_hists_aajes_projcorr.root (h_final_xj_pp_unfold_range_1_iter_1, g_final_xj_pp_systematics_range_1_iter_1, mean_pp)
//          modelfile  models_nagle_<date>.root (h_<model>_<variant>_<class>_direct, h_<model>_vacuum[_<class>]_direct)
//          corrfile   sys_corr_update_v1.root (h_ratio_tot_corr_cent<c>, percent per x_J bin)
//          curvefile  optional, paper_model_curves.root for the cross check of the ratios
// ROOT places the canvas on a larger PDF page: crop with pdfcrop --margins 2 before use.
// Outputs: <outdir>/xj_five_panel.pdf, xj_five_panel.png, xj_five_panel_values.txt (every plotted number)
//   root -l -b -q 'paper_xj_five_panel.C+("<aafile>","<ppfile>","<modelfile>","<corrfile>","<outdir>","<curvefile>")'

#ifndef _PAPER_XJ_FIVE_PANEL_C_
#define _PAPER_XJ_FIVE_PANEL_C_

#include <sPhenixStyle.C>

#include <TAxis.h>
#include <TBox.h>
#include <TCanvas.h>
#include <TFile.h>
#include <TGraphAsymmErrors.h>
#include <TH1D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLegendEntry.h>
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

int paper_xj_five_panel( const std::string & aafile,
                         const std::string & ppfile,
                         const std::string & modelfile,
                         const std::string & corrfile,
                         const std::string & outdir,
                         const std::string & curvefile = "" )
{
    SetsPhenixStyle();
    gSystem -> Exec( ( "mkdir -p " + outdir ).c_str() );

    const int k_nb = 7;
    const double k_xe[ k_nb + 1 ] = { 0.28, 0.336, 0.403, 0.483, 0.579, 0.695, 0.834, 1.0 };
    const char * k_cn[ 4 ] = { "0_10", "10_30", "30_50", "50_90" };
    const char * k_clt[ 4 ] = { "0-10%", "10-30%", "30-50%", "50-90%" };
    double xc[ k_nb ], xw[ k_nb ];
    for ( int m = 0; m < k_nb; ++m ) { xc[ m ] = 0.5 * ( k_xe[ m ] + k_xe[ m + 1 ] ); xw[ m ] = k_xe[ m + 1 ] - k_xe[ m ]; }

    auto mean = [ & ]( const std::vector< double > & v )
    {
        double s = 0, sx = 0;
        for ( int b = 0; b < k_nb; ++b ) { const double w = v[ b ] * xw[ b ]; s += w; sx += w * xc[ b ]; }
        return s > 0 ? sx / s : -1.0;
    };
    auto near = [ ]( TGraphAsymmErrors * g, double x, bool hi ) -> double
    {
        for ( int q = 0; q < g -> GetN(); ++q ) if ( std::fabs( g -> GetX()[ q ] - x ) < 0.02 ) return hi ? g -> GetEYhigh()[ q ] : g -> GetEYlow()[ q ];
        std::cout << "paper_xj_five_panel - no graph point at x_J " << x << std::endl;
        return 0.0;
    };
    auto par = [ ]( TFile * f, const std::string & n ) -> double
    {
        auto * p = dynamic_cast< TParameter< double > * >( f -> Get( n.c_str() ) );
        if ( !p ) { std::cout << "paper_xj_five_panel - missing " << n << std::endl; return -999; }
        return p -> GetVal();
    };

    // ---- data
    struct Ser { std::vector< double > y, st, sl, sh; double mu { 0 }; };
    auto * fa = TFile::Open( aafile.c_str() );
    auto * fp = TFile::Open( ppfile.c_str() );
    auto * fm = TFile::Open( modelfile.c_str() );
    auto * fc = TFile::Open( corrfile.c_str() );
    if ( !fa || fa -> IsZombie() || !fp || fp -> IsZombie() || !fm || fm -> IsZombie() || !fc || fc -> IsZombie() )
    {
        std::cout << "paper_xj_five_panel - cannot open an input" << std::endl;
        return 1;
    }
    std::vector< Ser > aa( 4 );
    for ( int c = 0; c < 4; ++c )
    {
        auto * h = dynamic_cast< TH1D * >( fa -> Get( Form( "h_xj_cent%d", c ) ) );
        auto * gt = dynamic_cast< TGraphAsymmErrors * >( fa -> Get( Form( "g_stat_cent%d", c ) ) );
        auto * gs = dynamic_cast< TGraphAsymmErrors * >( fa -> Get( Form( "g_sys_cent%d", c ) ) );
        if ( !h || !gt || !gs ) { std::cout << "paper_xj_five_panel - missing class " << c << std::endl; return 1; }
        for ( int m = 0; m < k_nb; ++m )
        {
            aa[ c ].y.push_back( h -> GetBinContent( h -> FindBin( xc[ m ] ) ) );
            aa[ c ].st.push_back( near( gt, xc[ m ], true ) );
            aa[ c ].sl.push_back( near( gs, xc[ m ], false ) );
            aa[ c ].sh.push_back( near( gs, xc[ m ], true ) );
        }
        aa[ c ].mu = par( fa, Form( "mean_cent%d", c ) );
    }
    Ser pp;
    double pp_area = 0;
    {
        auto * h = dynamic_cast< TH1D * >( fp -> Get( "h_final_xj_pp_unfold_range_1_iter_1" ) );
        auto * g = dynamic_cast< TGraphAsymmErrors * >( fp -> Get( "g_final_xj_pp_systematics_range_1_iter_1" ) );
        if ( !h || !g ) { std::cout << "paper_xj_five_panel - missing p+p objects" << std::endl; return 1; }
        for ( int m = 0; m < k_nb; ++m )
        {
            const int b = h -> FindBin( xc[ m ] );
            if ( std::fabs( h -> GetBinLowEdge( b ) - k_xe[ m ] ) > 0.002 ) { std::cout << "paper_xj_five_panel - p+p bin edge " << h -> GetBinLowEdge( b ) << std::endl; return 1; }
            pp_area += h -> GetBinContent( b ) * h -> GetBinWidth( b );
        }
        for ( int m = 0; m < k_nb; ++m )
        {
            const int b = h -> FindBin( xc[ m ] );
            pp.y.push_back( h -> GetBinContent( b ) / pp_area ); pp.st.push_back( h -> GetBinError( b ) / pp_area );
            pp.sl.push_back( near( g, h -> GetBinCenter( b ), false ) / pp_area ); pp.sh.push_back( near( g, h -> GetBinCenter( b ), true ) / pp_area );
        }
        pp.mu = par( fp, "mean_pp" );
    }
    bool ok = std::fabs( pp_area - 1 ) < 0.01 && std::fabs( mean( pp.y ) - pp.mu ) < 5e-4;
    for ( int c = 0; c < 4; ++c ) ok = ok && std::fabs( mean( aa[ c ].y ) - aa[ c ].mu ) < 5e-4;
    if ( !ok ) { std::cout << "paper_xj_five_panel - stored and recomputed <x_J> differ (p+p area " << pp_area << ")" << std::endl; return 1; }

    // data ratio Au+Au / p+p, boxes with JES and JER correlated
    struct Band { std::vector< double > lo, ce, hi; };
    std::vector< Band > RA( 4 ), RAst( 4 );
    for ( int c = 0; c < 4; ++c )
    {
        auto * hr = dynamic_cast< TH1 * >( fc -> Get( Form( "h_ratio_tot_corr_cent%d", c ) ) );
        if ( !hr ) { std::cout << "paper_xj_five_panel - no h_ratio_tot_corr_cent" << c << " in " << corrfile << std::endl; return 1; }
        for ( int m = 0; m < k_nb; ++m )
        {
            const double a = aa[ c ].y[ m ], p = pp.y[ m ], r = a / p;
            const double st = r * std::hypot( aa[ c ].st[ m ] / a, pp.st[ m ] / p ), sy = r * hr -> GetBinContent( m + 1 ) / 100.0;
            RA[ c ].ce.push_back( r ); RA[ c ].lo.push_back( r - sy ); RA[ c ].hi.push_back( r + sy );
            RAst[ c ].ce.push_back( r ); RAst[ c ].lo.push_back( r - st ); RAst[ c ].hi.push_back( r + st );
        }
    }

    // ---- models (keys and band logic of make_paper_model_curves.C)
    auto get_h = [ & ]( const std::string & n, std::vector< double > & v, std::vector< double > & e ) -> bool
    {
        auto * h = dynamic_cast< TH1 * >( fm -> Get( n.c_str() ) );
        if ( !h ) { std::cout << "paper_xj_five_panel - missing " << n << " in " << modelfile << std::endl; return false; }
        v.assign( k_nb, 0 ); e.assign( k_nb, 0 );
        double area = 0;
        for ( int m = 0; m < k_nb; ++m )
        {
            const int b = h -> FindBin( xc[ m ] );
            if ( std::fabs( h -> GetBinLowEdge( b ) - k_xe[ m ] ) > 0.002 || std::fabs( h -> GetBinWidth( b ) - xw[ m ] ) > 0.003 )
            {
                std::cout << "paper_xj_five_panel - " << n << ": bin " << b << " is not a result bin" << std::endl;
                return false;
            }
            v[ m ] = h -> GetBinContent( b ); e[ m ] = h -> GetBinError( b ); area += v[ m ] * xw[ m ];
        }
        if ( area <= 0 ) return false;
        for ( int m = 0; m < k_nb; ++m ) { v[ m ] /= area; e[ m ] /= area; }
        return true;
    };
    struct Mdl
    {
        std::string key, label; int col;
        std::string vac_pp; std::vector< std::string > vac; std::vector< std::string > var;   // var: "%s" = class
        Band vacb;                // p+p panel: vacuum center +- stat
        Band vrat;                // vacuum / p+p data
        Band med[ 4 ], rat[ 4 ];  // medium band and medium / own vacuum per class
    };
    std::vector< Mdl > M = {
        { "hybridc", "Hybrid-C", kAzure + 2, "h_hybridc_vacuum_all_direct",
          { "h_hybridc_vacuum_0_10_direct", "h_hybridc_vacuum_10_30_direct", "h_hybridc_vacuum_30_50_direct", "h_hybridc_vacuum_50_90_direct" },
          { "h_hybridc_tc145_nowake_%s_direct", "h_hybridc_tc145_wake_%s_direct", "h_hybridc_tc170_nowake_%s_direct", "h_hybridc_tc170_wake_%s_direct" },
          { }, { }, { }, { } },
        { "xscape", "X-SCAPE", kGreen + 3, "h_xscape_vacuum_direct",
          { "h_xscape_vacuum_direct", "h_xscape_vacuum_direct", "h_xscape_vacuum_direct", "h_xscape_vacuum_direct" },
          { "h_xscape_medium_%s_direct" }, { }, { }, { }, { } },
        { "jewel", "JEWEL", kRed + 1, "h_jewel_vacuum_direct",
          { "h_jewel_vacuum_direct", "h_jewel_vacuum_direct", "h_jewel_vacuum_direct", "h_jewel_vacuum_direct" },
          { "h_jewel_norecoil_%s_direct", "h_jewel_recoil_4momsub_%s_direct", "h_jewel_recoil_cs_%s_direct" }, { }, { }, { }, { } } };
    for ( auto & d : M )
    {
        std::vector< double > v, e;
        if ( !get_h( d.vac_pp, v, e ) ) return 1;
        for ( int m = 0; m < k_nb; ++m )
        {
            d.vacb.ce.push_back( v[ m ] ); d.vacb.lo.push_back( v[ m ] - e[ m ] ); d.vacb.hi.push_back( v[ m ] + e[ m ] );
            const double q = v[ m ] / pp.y[ m ], qe = q * std::hypot( e[ m ] / v[ m ], pp.st[ m ] / pp.y[ m ] );
            d.vrat.ce.push_back( q ); d.vrat.lo.push_back( q - qe ); d.vrat.hi.push_back( q + qe );
        }
        for ( int c = 0; c < 4; ++c )
        {
            std::vector< double > vv, ve;
            if ( !get_h( d.vac[ c ], vv, ve ) ) return 1;
            const bool single = d.var.size() == 1;
            d.med[ c ].lo.assign( k_nb, 1e9 ); d.med[ c ].hi.assign( k_nb, -1e9 ); d.med[ c ].ce.assign( k_nb, 0 );
            d.rat[ c ].lo.assign( k_nb, 1e9 ); d.rat[ c ].hi.assign( k_nb, -1e9 ); d.rat[ c ].ce.assign( k_nb, 0 );
            for ( const auto & fmt : d.var )
            {
                std::vector< double > mv, me;
                if ( !get_h( Form( fmt.c_str(), k_cn[ c ] ), mv, me ) ) return 1;
                for ( int m = 0; m < k_nb; ++m )
                {
                    const double q = vv[ m ] > 0 ? mv[ m ] / vv[ m ] : 0;
                    const double qe = q * std::hypot( me[ m ] / std::max( 1e-9, mv[ m ] ), ve[ m ] / std::max( 1e-9, vv[ m ] ) );
                    if ( single )
                    {
                        d.med[ c ].ce[ m ] = mv[ m ]; d.med[ c ].lo[ m ] = mv[ m ] - me[ m ]; d.med[ c ].hi[ m ] = mv[ m ] + me[ m ];
                        d.rat[ c ].ce[ m ] = q; d.rat[ c ].lo[ m ] = q - qe; d.rat[ c ].hi[ m ] = q + qe;
                    }
                    else
                    {
                        d.med[ c ].lo[ m ] = std::min( d.med[ c ].lo[ m ], mv[ m ] ); d.med[ c ].hi[ m ] = std::max( d.med[ c ].hi[ m ], mv[ m ] );
                        d.rat[ c ].lo[ m ] = std::min( d.rat[ c ].lo[ m ], q ); d.rat[ c ].hi[ m ] = std::max( d.rat[ c ].hi[ m ], q );
                    }
                }
            }
            if ( !single )
                for ( int m = 0; m < k_nb; ++m )
                {
                    d.med[ c ].ce[ m ] = 0.5 * ( d.med[ c ].lo[ m ] + d.med[ c ].hi[ m ] );
                    d.rat[ c ].ce[ m ] = 0.5 * ( d.rat[ c ].lo[ m ] + d.rat[ c ].hi[ m ] );
                }
        }
    }
    // cross check with the curve file of the paper figures
    if ( !curvefile.empty() )
    {
        auto * fk = TFile::Open( curvefile.c_str() );
        if ( !fk || fk -> IsZombie() ) { std::cout << "paper_xj_five_panel - cannot open " << curvefile << std::endl; return 1; }
        double dmax = 0;
        for ( const auto & d : M )
            for ( int c = 0; c < 4; ++c )
            {
                auto * g = dynamic_cast< TGraphAsymmErrors * >( fk -> Get( Form( "g_ratio_%s_c%d", d.key.c_str(), c ) ) );
                if ( !g || g -> GetN() != k_nb ) { std::cout << "paper_xj_five_panel - no g_ratio_" << d.key << "_c" << c << " in " << curvefile << std::endl; return 1; }
                for ( int m = 0; m < k_nb; ++m )
                {
                    dmax = std::max( dmax, std::fabs( g -> GetY()[ m ] - g -> GetEYlow()[ m ] - d.rat[ c ].lo[ m ] ) );
                    dmax = std::max( dmax, std::fabs( g -> GetY()[ m ] + g -> GetEYhigh()[ m ] - d.rat[ c ].hi[ m ] ) );
                }
            }
        std::cout << "paper_xj_five_panel - largest difference of the medium / vacuum bands to " << curvefile << ": " << dmax << std::endl;
        if ( dmax > 1e-4 ) { std::cout << "paper_xj_five_panel - model bands differ from the paper curve file" << std::endl; return 1; }
    }

    // ---- values file
    FILE * txt = fopen( ( outdir + "/xj_five_panel_values.txt" ).c_str(), "w" );
    if ( !txt ) { std::cout << "paper_xj_five_panel - cannot write the values file" << std::endl; return 1; }
    fprintf( txt, "# paper_xj_five_panel\n# Au+Au %s\n# p+p   %s (area over 0.28-1 before renormalization %.5f)\n# models %s\n# ratio boxes %s (JES, JER correlated)\n",
             aafile.c_str(), ppfile.c_str(), pp_area, modelfile.c_str(), corrfile.c_str() );
    fprintf( txt, "\np+p data: <x_J> %.4f\n  x_J      value    stat     sys-     sys+\n", pp.mu );
    for ( int m = 0; m < k_nb; ++m ) fprintf( txt, "  %.3f    %.4f   %.4f   %.4f   %.4f\n", xc[ m ], pp.y[ m ], pp.st[ m ], pp.sl[ m ], pp.sh[ m ] );
    for ( int c = 3; c >= 0; --c )
    {
        fprintf( txt, "Au+Au %s: <x_J> %.4f\n  x_J      value    stat     sys-     sys+    | AA/pp    stat     sys\n", k_clt[ c ], aa[ c ].mu );
        for ( int m = 0; m < k_nb; ++m )
            fprintf( txt, "  %.3f    %.4f   %.4f   %.4f   %.4f  | %.4f   %.4f   %.4f\n", xc[ m ], aa[ c ].y[ m ], aa[ c ].st[ m ], aa[ c ].sl[ m ], aa[ c ].sh[ m ],
                     RA[ c ].ce[ m ], RAst[ c ].hi[ m ] - RA[ c ].ce[ m ], RA[ c ].hi[ m ] - RA[ c ].ce[ m ] );
    }
    auto pband = [ & ]( const char * what, const Band & b )
    {
        fprintf( txt, "  %-22s lo:", what ); for ( int m = 0; m < k_nb; ++m ) fprintf( txt, " %.4f", b.lo[ m ] );
        fprintf( txt, "\n  %-22s ce:", "" ); for ( int m = 0; m < k_nb; ++m ) fprintf( txt, " %.4f", b.ce[ m ] );
        fprintf( txt, "\n  %-22s hi:", "" ); for ( int m = 0; m < k_nb; ++m ) fprintf( txt, " %.4f", b.hi[ m ] );
        fprintf( txt, "\n" );
    };
    for ( const auto & d : M )
    {
        fprintf( txt, "\n## %s (vacuum in the p+p panel: %s)\n", d.label.c_str(), d.vac_pp.c_str() );
        pband( "vacuum", d.vacb ); pband( "vacuum / p+p data", d.vrat );
        for ( int c = 3; c >= 0; --c )
        {
            pband( Form( "medium %s", k_clt[ c ] ), d.med[ c ] );
            pband( Form( "medium/vacuum %s", k_clt[ c ] ), d.rat[ c ] );
        }
    }
    fclose( txt );

    // ================= drawing =================
    // Panels (a)-(d) Au+Au 0-10 ... 50-90 %, (e) p+p; one font (43, bold tags 63), one text size, left edges of every text block on
    // the same frame fraction. Panel (a) carries the label stack, (b) the collision energy and Delta phi, (e) the only legend.
    const int k_font = 43, k_bold = 63, k_sz = 28, k_asz = 28;
    const double k_alpha = 0.45, k_malpha = 0.35, k_dy = 0.058, k_bw = 0.25;   // k_bw: box half-width in units of the bin width
    const double kl = 0.072, kr = 0.012, B = 0.115, T = 0.02, yr = B + 0.36 * ( 1 - B - T );
    const double k_xlo = 0.25, k_xhi = 1.03, k_rlo = 0.2, k_rhi = 12;
    const double k_tx = 0.05, k_ty = 0.965;                                     // tag position (frame fractions)
    const int k_np = 5;
    const int k_cls[ k_np ] = { 0, 1, 2, 3, -1 };                               // panel -> class (-1 = p+p)
    const char * k_tag[ k_np ] = { "(a) Au+Au 0-10%", "(b) Au+Au 10-30%", "(c) Au+Au 30-50%", "(d) Au+Au 50-90%", "(e) p+p #sqrt{s} = 200 GeV" };
    // y range of the top row: the label stack of panel (a) (tag + 4 lines) must stay above the 0-10 % data, boxes and model bands
    const double tm_top = T / ( 1 - yr );
    const double f_stack = ( ( 1 - tm_top ) * k_ty - 4.85 * k_dy ) / ( 1 - tm_top );   // frame fraction of the bottom of the stack
    double ymax_a = 0, ymax_all = 0;
    for ( int m = 0; m < k_nb; ++m )
    {
        ymax_a = std::max( ymax_a, aa[ 0 ].y[ m ] + std::max( aa[ 0 ].sh[ m ], aa[ 0 ].st[ m ] ) );
        for ( const auto & d : M ) ymax_a = std::max( ymax_a, d.med[ 0 ].hi[ m ] );
        for ( int c = 0; c < 4; ++c ) ymax_all = std::max( ymax_all, aa[ c ].y[ m ] + std::max( aa[ c ].sh[ m ], aa[ c ].st[ m ] ) );
        ymax_all = std::max( ymax_all, pp.y[ m ] + std::max( pp.sh[ m ], pp.st[ m ] ) );
    }
    const double k_ytop = std::max( 1.12 * ymax_all, ymax_a / ( f_stack - 0.05 ) );
    std::cout << "paper_xj_five_panel - top-row y max " << k_ytop << " (0-10 % highest point " << ymax_a << ", label stack bottom at "
              << f_stack * k_ytop << ")" << std::endl;
    auto text = [ & ]( double x, double y, const char * s, int sz, int align = 13, int font = 43 )
    {
        TLatex l; l.SetNDC(); l.SetTextFont( font ); l.SetTextSize( sz ); l.SetTextAlign( align ); l.DrawLatex( x, y, s );
    };
    auto fbox = [ ]( double x1, double y1, double x2, double y2, int col, double alpha )
    {
        gPad -> Update();
        const double fx1 = gPad -> GetUxmin(), fx2 = gPad -> GetUxmax();
        const double fy1 = gPad -> GetLogy() ? std::pow( 10., gPad -> GetUymin() ) : gPad -> GetUymin(), fy2 = gPad -> GetLogy() ? std::pow( 10., gPad -> GetUymax() ) : gPad -> GetUymax();
        x1 = std::max( x1, fx1 ); x2 = std::min( x2, fx2 ); y1 = std::max( y1, fy1 ); y2 = std::min( y2, fy2 );
        if ( x2 <= x1 || y2 <= y1 ) return;
        auto * b = new TBox( x1, y1, x2, y2 ); b -> SetFillColorAlpha( col, alpha ); b -> SetLineWidth( 0 ); b -> Draw();
    };
    auto style_axis = [ & ]( TAxis * a, int lab, int tit, double off, int ndiv )
    {
        a -> SetLabelFont( k_font ); a -> SetLabelSize( lab ); a -> SetTitleFont( k_font ); a -> SetTitleSize( tit );
        a -> SetTitleOffset( off ); a -> SetNdivisions( ndiv );
    };
    auto make_pad = [ & ]( const char * n, int i, double y0, double y1, double bm, double tm ) -> TPad *
    {
        const double fw = ( 1.0 - kl - kr ) / k_np;
        const double x0 = i == 0 ? 0.0 : kl + i * fw, x1 = i == k_np - 1 ? 1.0 : kl + ( i + 1 ) * fw;
        auto * p = new TPad( n, "", x0, y0, x1, y1 );
        p -> SetLeftMargin( i == 0 ? kl / ( x1 - x0 ) : 0.0 ); p -> SetRightMargin( i == k_np - 1 ? kr / ( x1 - x0 ) : 0.0 );
        p -> SetBottomMargin( bm ); p -> SetTopMargin( tm ); p -> SetFillStyle( 0 );
        return p;
    };
    auto fx = [ ]( double f ) { return gPad -> GetLeftMargin() + f * ( 1 - gPad -> GetLeftMargin() - gPad -> GetRightMargin() ); };
    auto fy = [ ]( double f ) { return gPad -> GetBottomMargin() + f * ( 1 - gPad -> GetBottomMargin() - gPad -> GetTopMargin() ); };
    // model band: straight segments between the bin centers (as J. Nagle's Fig. 2; no smoothing). edges = true draws the two band
    // edges as lines (variant envelopes, his style); edges = false draws the center line (a single calculation with its stat band)
    auto draw_band = [ & ]( const Band & b, int col, bool edges )
    {
        auto * g = new TGraph( 2 * k_nb );
        for ( int m = 0; m < k_nb; ++m ) { g -> SetPoint( m, xc[ m ], b.lo[ m ] ); g -> SetPoint( 2 * k_nb - 1 - m, xc[ m ], b.hi[ m ] ); }
        g -> SetFillColorAlpha( col, k_malpha ); g -> SetFillStyle( 1001 ); g -> SetLineWidth( 0 ); g -> Draw( "F SAME" );
        std::vector< const std::vector< double > * > lines;
        if ( edges ) { lines.push_back( &b.lo ); lines.push_back( &b.hi ); }
        else lines.push_back( &b.ce );
        for ( const auto * v : lines )
        {
            auto * l = new TGraph( k_nb );
            for ( int m = 0; m < k_nb; ++m ) l -> SetPoint( m, xc[ m ], ( *v )[ m ] );
            l -> SetLineColor( col ); l -> SetLineWidth( 2 ); l -> Draw( "L SAME" );
        }
    };
    // data: boxes of half the bin width centered on the bin (J. Nagle's Fig. 2), stat bars, closed markers
    auto draw_data = [ & ]( const std::vector< double > & y, const std::vector< double > & st, const std::vector< double > & sl,
                            const std::vector< double > & sh, int col, int fcol, int mst )
    {
        for ( int m = 0; m < k_nb; ++m ) fbox( xc[ m ] - k_bw * xw[ m ], y[ m ] - sl[ m ], xc[ m ] + k_bw * xw[ m ], y[ m ] + sh[ m ], fcol, k_alpha );
        auto * g = new TGraphAsymmErrors();
        for ( int m = 0; m < k_nb; ++m ) { g -> SetPoint( m, xc[ m ], y[ m ] ); g -> SetPointError( m, 0, 0, st[ m ], st[ m ] ); }
        g -> SetMarkerStyle( mst ); g -> SetMarkerSize( 1.4 ); g -> SetMarkerColor( col ); g -> SetLineColor( col ); g -> SetLineWidth( 3 );
        g -> Draw( "PZ SAME" );
    };
    auto legend = [ & ]( double x1, double y1, double x2, double y2 ) -> TLegend *
    {
        auto * lg = new TLegend( x1, y1, x2, y2 ); lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextFont( k_font ); lg -> SetTextSize( k_sz );
        return lg;
    };
    auto data_handle = [ & ]( int col, int fcol, int mst ) -> TGraphAsymmErrors *
    {
        auto * g = new TGraphAsymmErrors( 1 ); g -> SetPoint( 0, -10, -10 );
        g -> SetMarkerStyle( mst ); g -> SetMarkerSize( 1.4 ); g -> SetMarkerColor( col ); g -> SetLineColor( col ); g -> SetLineWidth( 3 );
        g -> SetFillColorAlpha( fcol, k_alpha ); g -> SetFillStyle( 1001 );
        return g;
    };
    // "PEF" entries become a fill-only box with the marker and stat bar drawn on top by a label-less overlay legend
    auto draw_legend = [ & ]( TLegend * lg )
    {
        auto * ov = legend( lg -> GetX1(), lg -> GetY1(), lg -> GetX2(), lg -> GetY2() );
        ov -> SetMargin( lg -> GetMargin() );
        TIter next( lg -> GetListOfPrimitives() );
        while ( auto * e = static_cast< TLegendEntry * >( next() ) )
        {
            if ( TString( e -> GetOption() ) == "PEF" )
            {
                auto * g = static_cast< TGraphAsymmErrors * >( e -> GetObject() );
                auto * f = new TGraph(); f -> SetFillColor( g -> GetFillColor() ); f -> SetFillStyle( 1001 ); f -> SetLineWidth( 0 );
                e -> SetObject( f ); e -> SetOption( "F" );
                ov -> AddEntry( g, " ", "PE" );
            }
            else ov -> AddEntry( static_cast< TObject * >( nullptr ), " ", "" );
        }
        lg -> Draw(); ov -> Draw();
    };

    auto * cv = new TCanvas( "c_xj_five_panel", "", 1800, 950 );
    for ( int i = 0; i < k_np; ++i )
    {
        const int c = k_cls[ i ];
        // ---- top row
        cv -> cd();
        auto * pt = make_pad( Form( "pt%d", i ), i, yr, 1.0, 0.0, tm_top );
        pt -> Draw(); pt -> cd();
        auto * fr = pt -> DrawFrame( k_xlo, 0.001, k_xhi, k_ytop, ";;1/N_{pair} dN_{pair}/dx_{J}" );
        style_axis( fr -> GetXaxis(), 0, 0, 1.0, 505 ); style_axis( fr -> GetYaxis(), i == 0 ? k_asz : 0, i == 0 ? k_asz : 0, 1.35, 505 );
        for ( const auto & d : M ) draw_band( c < 0 ? d.vacb : d.med[ c ], d.col, c >= 0 );
        if ( c < 0 ) draw_data( pp.y, pp.st, pp.sl, pp.sh, kBlack, kGray + 1, 20 );
        else draw_data( aa[ c ].y, aa[ c ].st, aa[ c ].sl, aa[ c ].sh, kBlack, kGray + 1, 20 );
        const double xl = fx( k_tx ), y0 = fy( k_ty );
        text( xl, y0, k_tag[ i ], k_sz, 13, k_bold );
        if ( i == 0 )
        {
            text( xl, y0 - 1 * k_dy, "#it{#bf{sPHENIX}} Internal", k_sz );
            text( xl, y0 - 2 * k_dy, "R = 0.3 anti-k_{t}", k_sz );
            text( xl, y0 - 3 * k_dy, "30 < p_{T,1} < 43.2 GeV", k_sz );
            text( xl, y0 - 4 * k_dy, "p_{T,2} > 10.1 GeV", k_sz );
        }
        if ( i == 1 )
        {
            text( xl, y0 - 1 * k_dy, "#sqrt{s_{NN}} = 200 GeV", k_sz );
            text( xl, y0 - 2 * k_dy, "#Delta#phi #geq 7#pi/8", k_sz );
        }
        if ( i == k_np - 1 )
        {
            auto * lg = legend( xl - 0.015, y0 - 5.0 * k_dy, fx( 0.62 ), y0 - 1.0 * k_dy );
            lg -> SetMargin( 0.32 );
            lg -> AddEntry( data_handle( kBlack, kGray + 1, 20 ), "Data", "PEF" );
            for ( const auto & d : M )
            {
                auto * h = new TGraph(); h -> SetPoint( 0, -1, -1 );
                h -> SetFillColorAlpha( d.col, k_malpha ); h -> SetFillStyle( 1001 ); h -> SetLineColor( d.col ); h -> SetLineWidth( 2 );
                lg -> AddEntry( h, d.label.c_str(), "LF" );
            }
            draw_legend( lg );
        }
        pt -> RedrawAxis();

        // ---- ratio row: label at the upper right, where no panel has a curve near the top
        cv -> cd();
        auto * pr = make_pad( Form( "pr%d", i ), i, 0.0, yr, B / yr, 0.0 );
        pr -> SetLogy(); pr -> Draw(); pr -> cd();
        auto * frr = pr -> DrawFrame( k_xlo, k_rlo, k_xhi, k_rhi, i == k_np - 1 ? ";x_{J};Ratio" : ";;Ratio" );
        style_axis( frr -> GetXaxis(), k_asz, i == k_np - 1 ? k_asz : 0, 1.1, 505 );
        style_axis( frr -> GetYaxis(), i == 0 ? k_asz : 0, i == 0 ? k_asz : 0, 1.35, 505 );
        if ( i == 0 ) frr -> GetYaxis() -> SetMoreLogLabels( false );
        TLine one; one.SetLineStyle( 2 ); one.SetLineColor( kGray + 2 ); one.SetLineWidth( 2 ); one.DrawLine( k_xlo, 1, k_xhi, 1 );
        for ( const auto & d : M ) draw_band( c < 0 ? d.vrat : d.rat[ c ], d.col, c >= 0 );
        if ( c >= 0 )
        {
            std::vector< double > st( k_nb ), sy( k_nb );
            for ( int m = 0; m < k_nb; ++m ) { st[ m ] = RAst[ c ].hi[ m ] - RA[ c ].ce[ m ]; sy[ m ] = RA[ c ].hi[ m ] - RA[ c ].ce[ m ]; }
            draw_data( RA[ c ].ce, st, sy, sy, kBlack, kGray + 1, 20 );
        }
        text( fx( 0.95 ), fy( 0.93 ), c < 0 ? "vacuum / p+p data" : "Au+Au / p+p", k_sz, 33 );
        pr -> RedrawAxis();
    }
    cv -> SaveAs( ( outdir + "/xj_five_panel.pdf" ).c_str() );
    cv -> SaveAs( ( outdir + "/xj_five_panel.png" ).c_str() );
    std::cout << "Wrote " << outdir << "/xj_five_panel.{pdf,png}, xj_five_panel_values.txt" << std::endl;
    return 0;
}
#endif
