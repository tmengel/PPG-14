// paper_model_comparison.C: paper Figs. 1-3 (four-panel, ratios, Delta<x_J> vs centrality) from the result files and the model-curve file of make_paper_model_curves.C.
//   xj_aa_pp_four_panel.pdf   : four panels 0-10, 10-30, 30-50, 50-90 % on shared axes; top Au+Au (closed, stat bars, sys boxes over the
//                               central half of the x_J bin, as in J. Nagle's draft; 2026-12-29) with p+p (open, its asymmetric boxes); bottom Au+Au / p+p, stat bars, boxes with the JES
//                               and JER correlated between the systems (h_ratio_tot_corr_cent<c> of <corrfile>; without it, Au+Au and p+p
//                               sys in quadrature as uncorrelated).
//   xj_models_ratio.pdf       : data Au+Au / p+p (as above) with each model as medium over its own vacuum (keys of <models>; default
//                               Hybrid-C kappa_sc = 0.404, X-SCAPE, JEWEL, one legend row each, legend in panel (d); kappa_sc = 0.60 is not
//                               shown here since round Q, 12-29: its per-bin statistics are poor, 8-18 % per bin in 0-10 %).
//   mean_xj_delta_vs_cent.pdf : Delta<x_J> = <x_J>(Au+Au) - <x_J>(p+p) per class; data with stat bars and sys boxes (h_dmean_sys_corr of
//                               <corrfile>); models of <models3> (default with Hybrid-C kappa_sc = 0.404 and 0.60) as medium - own
//                               vacuum; layout and fonts of paper_dxj_vs_raa.C (Fig. 5) since 2026-12-29.
// Ratio axes logarithmic (Fig. 2 0.1-20, Fig. 3 0.1 to the text-driven maximum): the 0-10 % ratio reaches 7 at low x_J and 0.3 at x_J ~ 0.9. Every systematic box is clipped to the
// frame of its pad. All text in pixel fonts, one size per figure for tags, selection and legend (28 px; round Q, 2026-12-29), tag
// "sPHENIX Internal"; in Figs. 2 and 3 the label text is split over the panels, at most two lines each. Model curves and bands are
// straight segments between the bin centers (no smoothing).
// <x_J>: sum over the seven x_J bins of density x width x bin center over sum of density x width (0.28-1). The data <x_J> and its
// uncertainties are the TParameters of the result files; the macro checks that its own mean of the histograms reproduces them.
// Inputs : datadir    directory with unfold_sys_v3_projcorr.root (h_xj_cent<c>, g_stat_cent<c>, g_sys_cent<c>, mean{,_stat,_sys}_cent<c>)
//                     and pp_final_hists_aajes_projcorr.root (h_final_xj_pp_unfold_range_1_iter_1, g_final_xj_pp_systematics_range_1_iter_1,
//                     mean_pp, mean_stat_pp, mean_sys_{low,high}_pp)
//          curvefile  output of make_paper_model_curves.C; corrfile sys_corr_update_v1.root; models comma-separated keys (legend order)
//          of Figs. 2-3; models3 the same for Fig. 4
// Outputs: <outdir>/xj_aa_pp_four_panel.pdf, xj_models_ratio.pdf, mean_xj_delta_vs_cent.pdf, f123_values.txt (every plotted number)
//   root -l -b -q 'paper_model_comparison.C+("<datadir>","<curvefile>","<outdir>","<corrfile>"[,"<models>","<models3>"])'

#ifndef _PAPER_MODEL_COMPARISON_C_
#define _PAPER_MODEL_COMPARISON_C_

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
#include <TNamed.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>


int paper_model_comparison( const std::string & datadir   = "plots/final_results/sys",
                            const std::string & curvefile = "plots/final_results/paper/paper_model_curves.root",
                            const std::string & outdir    = "plots/final_results/paper",
                            const std::string & corrfile  = "",
                            const std::string & models    = "hybridc,xscape,jewel",
                            const std::string & models3   = "hybridc,hybridc_k060,xscape,jewel" )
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

    // <x_J> as sys_binning_correction.C (v = density per unit x_J) and its stat. error from independent bin errors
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
        std::cout << "paper_model_comparison - no graph point at x_J " << x << std::endl;
        return 0.0;
    };
    auto par = [ ]( TFile * f, const std::string & n ) -> double
    {
        auto * p = dynamic_cast< TParameter< double > * >( f -> Get( n.c_str() ) );
        if ( !p ) { std::cout << "paper_model_comparison - missing " << n << std::endl; return -999; }
        return p -> GetVal();
    };

    // ---- data
    struct Ser { std::vector< double > y, st, sl, sh; double mu { 0 }, mst { 0 }, msl { 0 }, msh { 0 }; };
    auto * fa = TFile::Open( ( datadir + "/unfold_sys_v3_projcorr.root" ).c_str() );
    auto * fp = TFile::Open( ( datadir + "/pp_final_hists_aajes_projcorr.root" ).c_str() );
    auto * fm = TFile::Open( curvefile.c_str() );
    if ( !fa || fa -> IsZombie() || !fp || fp -> IsZombie() || !fm || fm -> IsZombie() )
    {
        std::cout << "paper_model_comparison - cannot open an input in " << datadir << " or " << curvefile << std::endl;
        return 1;
    }
    std::vector< Ser > aa( 4 );
    for ( int c = 0; c < 4; ++c )
    {
        auto * h = dynamic_cast< TH1D * >( fa -> Get( Form( "h_xj_cent%d", c ) ) );
        auto * gt = dynamic_cast< TGraphAsymmErrors * >( fa -> Get( Form( "g_stat_cent%d", c ) ) );
        auto * gs = dynamic_cast< TGraphAsymmErrors * >( fa -> Get( Form( "g_sys_cent%d", c ) ) );
        if ( !h || !gt || !gs ) { std::cout << "paper_model_comparison - missing class " << c << std::endl; return 1; }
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
        if ( !h || !g ) { std::cout << "paper_model_comparison - missing p+p objects" << std::endl; return 1; }
        for ( int m = 0; m < k_nb; ++m )
        {
            const int b = h -> FindBin( xc[ m ] );
            if ( std::fabs( h -> GetBinLowEdge( b ) - k_xe[ m ] ) > 0.002 ) { std::cout << "paper_model_comparison - p+p bin edge " << h -> GetBinLowEdge( b ) << std::endl; return 1; }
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
        std::cout << "paper_model_comparison - stored and recomputed <x_J> differ (p+p area " << pp_area << ")" << std::endl;
        return 1;
    }

    // ---- models from the curve file
    struct Mdl { std::string key, label; int col { 1 }, draw { 0 }, lsty { 1 }; TGraphAsymmErrors * gr[ 4 ] { nullptr, nullptr, nullptr, nullptr }; TGraphAsymmErrors * gd { nullptr }; };
    // load the models of a comma-separated key list; false if a key is missing
    auto load = [ & ]( const std::string & list, std::vector< Mdl > & out ) -> bool
    {
        std::stringstream ss( list ); std::string k;
        while ( std::getline( ss, k, ',' ) )
        {
            if ( k.empty() ) continue;
            Mdl d; d.key = k;
            auto * lab = dynamic_cast< TNamed * >( fm -> Get( ( "label_" + k ).c_str() ) );
            auto * col = dynamic_cast< TParameter< int > * >( fm -> Get( ( "color_" + k ).c_str() ) );
            auto * drw = dynamic_cast< TParameter< int > * >( fm -> Get( ( "draw_" + k ).c_str() ) );
            auto * lst = dynamic_cast< TParameter< int > * >( fm -> Get( ( "lstyle_" + k ).c_str() ) );
            d.gd = dynamic_cast< TGraphAsymmErrors * >( fm -> Get( ( "g_dmean_" + k ).c_str() ) );
            if ( !lab || !col || !drw || !lst || !d.gd ) { std::cout << "paper_model_comparison - model key " << k << " not in " << curvefile << std::endl; return false; }
            d.label = lab -> GetTitle(); d.col = col -> GetVal(); d.draw = drw -> GetVal(); d.lsty = lst -> GetVal();
            for ( int c = 0; c < 4; ++c )
            {
                d.gr[ c ] = dynamic_cast< TGraphAsymmErrors * >( fm -> Get( Form( "g_ratio_%s_c%d", k.c_str(), c ) ) );
                if ( d.gr[ c ] && d.gr[ c ] -> GetN() != k_nb ) { std::cout << "paper_model_comparison - " << k << " class " << c << " has " << d.gr[ c ] -> GetN() << " points" << std::endl; return false; }
            }
            out.push_back( d );
        }
        return true;
    };
    std::vector< Mdl > M, M3;   // M: Figs. 2-3 (<models>); M3: Fig. 4 (<models3>)
    if ( !load( models, M ) || !load( models3, M3 ) ) return 1;
    // Delta<x_J> of model k in class c: center, lo, hi; false if the class is absent
    auto dmean = [ & ]( const Mdl & d, int c, double & ce, double & lo, double & hi ) -> bool
    {
        for ( int q = 0; q < d.gd -> GetN(); ++q )
            if ( std::fabs( d.gd -> GetX()[ q ] - c ) < 0.01 ) { ce = d.gd -> GetY()[ q ]; lo = ce - d.gd -> GetEYlow()[ q ]; hi = ce + d.gd -> GetEYhigh()[ q ]; return true; }
        return false;
    };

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
    fprintf( txt, "# paper_model_comparison: data %s, models %s (keys %s; Fig. 4 keys %s)\n# x_J per unit x_J, unit area over 0.28-1 (p+p area before renormalization %.5f)\n", datadir.c_str(), curvefile.c_str(), models.c_str(), models3.c_str(), pp_area );
    fprintf( txt, corrfile.empty() ? "# ratio boxes: Au+Au sys (+) p+p sys, uncorrelated; upper box uses the p+p low side\n" : "# ratio boxes and Delta<x_J> boxes: JES and JER correlated between Au+Au and p+p, symmetric\n" );
    fprintf( txt, "\n## F1 xj_aa_pp_four_panel\np+p: <x_J> %.4f +- %.4f (stat) +%.4f -%.4f (sys)\n  x_J      value    stat     sys-     sys+\n", pp.mu, pp.mst, pp.msh, pp.msl );
    for ( int m = 0; m < k_nb; ++m ) fprintf( txt, "  %.3f    %.4f   %.4f   %.4f   %.4f\n", xc[ m ], pp.y[ m ], pp.st[ m ], pp.sl[ m ], pp.sh[ m ] );
    for ( int c = 0; c < 4; ++c )
    {
        fprintf( txt, "Au+Au %s: <x_J> %.4f +- %.4f (stat) +- %.4f (sys)\n  x_J      value    stat     sys     | AA/pp    stat     sys-     sys+\n", k_cl[ c ], aa[ c ].mu, aa[ c ].mst, aa[ c ].msl );
        for ( int m = 0; m < k_nb; ++m )
            fprintf( txt, "  %.3f    %.4f   %.4f   %.4f  | %.4f   %.4f   %.4f   %.4f\n", xc[ m ], aa[ c ].y[ m ], aa[ c ].st[ m ], aa[ c ].sl[ m ], RA[ c ].r[ m ], RA[ c ].st[ m ], RA[ c ].sl[ m ], RA[ c ].sh[ m ] );
    }
    fprintf( txt, "\n## F2 xj_models_ratio: medium / own vacuum, lo / center / hi per x_J bin (from the curve file)\n" );
    for ( const auto & d : M )
        for ( int c = 0; c < 4; ++c )
        {
            if ( !d.gr[ c ] ) { fprintf( txt, "%-26s %-8s (not available)\n", d.key.c_str(), k_cl[ c ] ); continue; }
            const auto * g = d.gr[ c ];
            fprintf( txt, "%-26s %-8s lo:", d.key.c_str(), k_cl[ c ] ); for ( int m = 0; m < k_nb; ++m ) fprintf( txt, " %.3f", g -> GetY()[ m ] - g -> GetEYlow()[ m ] );
            fprintf( txt, "  ce:" ); for ( int m = 0; m < k_nb; ++m ) fprintf( txt, " %.3f", g -> GetY()[ m ] );
            fprintf( txt, "  hi:" ); for ( int m = 0; m < k_nb; ++m ) fprintf( txt, " %.3f", g -> GetY()[ m ] + g -> GetEYhigh()[ m ] ); fprintf( txt, "\n" );
        }
    fprintf( txt, "\n## F3 mean_xj_delta_vs_cent: Delta<x_J> = <x_J>(Au+Au) - <x_J>(p+p)\n" );
    for ( int c = 0; c < 4; ++c ) fprintf( txt, "data %-8s %+.4f +- %.4f (stat) +%.4f -%.4f (sys)\n", k_cl[ c ], dd[ c ], dst[ c ], dsh[ c ], dsl[ c ] );
    for ( const auto & d : M3 )
        for ( int c = 0; c < 4; ++c )
        {
            double ce, lo, hi;
            if ( dmean( d, c, ce, lo, hi ) ) fprintf( txt, "%-26s %-8s %+.4f (band %+.4f to %+.4f)\n", d.key.c_str(), k_cl[ c ], ce, lo, hi );
        }
    fclose( txt );


    // ================= drawing: pixel fonts, one font size per figure =================
    const int k_font = 43, k_bold = 63;
    const double k_alpha = 0.45;   // every systematic box
    const double k_bw = 0.25;      // half width of a systematic box in units of the x_J bin width (box = central 50 % of the bin,
                                   // as measured in the figures of J. Nagle's draft, 2026-12-29)
    auto text = [ & ]( double x, double y, const char * s, int sz, int align = 13, int font = 43 )
    {
        TLatex l; l.SetNDC(); l.SetTextFont( font ); l.SetTextSize( sz ); l.SetTextAlign( align ); l.DrawLatex( x, y, s );
    };
    auto fbox = [ ]( double x1, double y1, double x2, double y2, int col, double alpha )
    {
        // clip to the frame of the current pad (user coordinates; log axes return log10 of the limits)
        gPad -> Update();
        const double fx1 = gPad -> GetLogx() ? std::pow( 10., gPad -> GetUxmin() ) : gPad -> GetUxmin(), fx2 = gPad -> GetLogx() ? std::pow( 10., gPad -> GetUxmax() ) : gPad -> GetUxmax();
        const double fy1 = gPad -> GetLogy() ? std::pow( 10., gPad -> GetUymin() ) : gPad -> GetUymin(), fy2 = gPad -> GetLogy() ? std::pow( 10., gPad -> GetUymax() ) : gPad -> GetUymax();
        x1 = std::max( x1, fx1 ); x2 = std::min( x2, fx2 ); y1 = std::max( y1, fy1 ); y2 = std::min( y2, fy2 );
        if ( x2 <= x1 || y2 <= y1 ) { return; }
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
    auto legend = [ & ]( double x1, double y1, double x2, double y2, int sz ) -> TLegend *
    {
        auto * lg = new TLegend( x1, y1, x2, y2 ); lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextFont( k_font ); lg -> SetTextSize( sz );
        return lg;
    };
    // data handle for legends: point with stat bar and the grey box, no outline around the box
    auto data_handle = [ & ]( int col, int fcol, int mst, int lw ) -> TGraphAsymmErrors *
    {
        auto * g = new TGraphAsymmErrors( 1 ); g -> SetPoint( 0, -10, -10 );
        g -> SetMarkerStyle( mst ); g -> SetMarkerSize( 1.3 ); g -> SetMarkerColor( col ); g -> SetLineColor( col ); g -> SetLineWidth( lw );
        g -> SetFillColorAlpha( fcol, k_alpha ); g -> SetFillStyle( 1001 );
        return g;
    };
    // draw a legend whose "PEF" entries become a fill-only box (no outline) with the marker and stat bar
    // drawn on top by a second, label-less legend at the same place
    auto draw_legend = [ & ]( TLegend * lg )
    {
        auto * ov = legend( lg -> GetX1(), lg -> GetY1(), lg -> GetX2(), lg -> GetY2(), int( lg -> GetTextSize() ) );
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
    // data ratio Au+Au / p+p: grey box over the central half of the bin (sys), black point with the stat bar only
    auto draw_ratio_data = [ & ]( int c ) -> TGraphAsymmErrors *
    {
        for ( int m = 0; m < k_nb; ++m ) fbox( xc[ m ] - k_bw * xw[ m ], RA[ c ].r[ m ] - RA[ c ].sl[ m ], xc[ m ] + k_bw * xw[ m ], RA[ c ].r[ m ] + RA[ c ].sh[ m ], kGray + 1, k_alpha );
        auto * g = new TGraphAsymmErrors();
        for ( int m = 0; m < k_nb; ++m ) { g -> SetPoint( m, xc[ m ], RA[ c ].r[ m ] ); g -> SetPointError( m, 0, 0, RA[ c ].st[ m ], RA[ c ].st[ m ] ); }
        g -> SetMarkerStyle( 20 ); g -> SetMarkerSize( 1.3 ); g -> SetMarkerColor( kBlack ); g -> SetLineColor( kBlack ); g -> SetLineWidth( 3 );
        g -> Draw( "PZ SAME" );
        return g;
    };
    // model label for legends: "Group: entry (band)" -> "Group, entry" on one row; TLatex puts a wide gap between ", " and a Greek
    // letter, so the space is narrowed with #kern; the band definitions "(stat.)", "(envelope)" are in the captions
    auto mlabel = [ ]( std::string s )
    {
        const size_t pp0 = s.find( " (" ); if ( pp0 != std::string::npos ) s.erase( pp0 );
        const size_t cg = s.find( ": " ); if ( cg != std::string::npos ) s.replace( cg, 2, ",#kern[-0.5]{ }" );
        return s;
    };
    struct Row { TObject * obj; std::string lab; std::string opt; };
    auto model_rows = [ & ]( std::vector< Row > & rows, size_t k0, size_t k1, const std::vector< TGraph * > & handle )
    {
        for ( size_t k = k0; k < k1; ++k )
        {
            TObject * obj = handle[ k ] ? static_cast< TObject * >( handle[ k ] ) : new TGraph();
            rows.push_back( { obj, mlabel( M[ k ].label ), M[ k ].draw == 1 ? "L" : "F" } );
        }
    };
    // text of every figure: system lines with the gap before the square root narrowed, jet selection in one wording and order
    const char * k_sys_aa = "Au+Au#kern[0.25]{#sqrt{s_{NN}}} = 200 GeV";
    const char * k_sys_pp = "p+p#kern[0.4]{#sqrt{s}} = 200 GeV";
    // Delta phi: the Symbol-font glyphs print smaller than font 43, so they are scaled up to the same height (one string in all paper macros)
    const char * k_sel[ 4 ] = { "anti-k_{t} R = 0.3", "30 < p_{T,1} < 43.2 GeV", "p_{T,2} > 10.1 GeV",
                                "#scale[1.15]{#Delta#phi}#kern[0.5]{#scale[1.1]{#geq}} 7#scale[1.15]{#pi}/8" };
    const char * k_sys2 = "#sqrt{s_{NN}} = 200 GeV";   // the systems are named in the legend (a panel is too narrow for both)
    // label text per panel of Figs. 2 and 3: (a) tag and systems, (b) jet definition and Delta phi, (c) pT,1 and pT,2, (d) legend
    const std::vector< std::string > k_plines[ 3 ] = { { k_tag, k_sys2 }, { k_sel[ 0 ], k_sel[ 3 ] }, { k_sel[ 1 ], k_sel[ 2 ] } };

    // ===== F1 (paper Fig. 1): Au+Au and p+p per class, ratio below. 1500 x 651 (round Q second pass: top frame 340 px, about the
    // 339-px panel width, i.e. square; ratio frame 183 px); margins and text fixed in pixels: 28 px text, 38 px line spacing, bottom margin
    // 110 px. Label text split over (a)-(c), two lines each, legend in (d); panel tags at the bottom left of the ratio frames. Top y max
    // 5.1: the 0-10 % box at 3.71 stays below the two text lines; ratio 0.1-12 holds the boxes (0.13 to 9.8).
    {
        const int k_sz = 28, k_h = 651; const double k_lpx = 38, k_yoff = 1.25;
        const double kl = 0.085, kr = 0.012, B = 110.0 / k_h, T = 18.0 / k_h, yr = ( 110.0 + 183.0 ) / k_h, ytop = 5.1;
        auto * cv = new TCanvas( "c_xj_aa_pp_four_panel", "", 1500, k_h );
        TGraphAsymmErrors * g_aa = nullptr, * g_pp = nullptr;
        for ( int i = 0; i < 4; ++i )
        {
            const int c = k_order[ i ];
            cv -> cd();
            auto * pt = make_pad( Form( "pt%d", i ), i, kl, kr, yr, 1.0, 0.0, T / ( 1 - yr ) );
            pt -> Draw(); pt -> cd();
            const double k_dy = k_lpx / ( ( 1 - yr ) * k_h );   // pad NDC
            auto * fr = pt -> DrawFrame( k_xlo, 0.001, k_xhi, ytop, ";;1/N_{pair} dN_{pair}/dx_{J}" );
            style_axis( fr -> GetXaxis(), 0, 0, 1.0, 505 ); style_axis( fr -> GetYaxis(), i == 0 ? k_sz : 0, k_sz, k_yoff, 506 );
            fr -> GetXaxis() -> SetLabelSize( 0 );
            for ( int m = 0; m < k_nb; ++m ) fbox( xc[ m ] - k_bw * xw[ m ], pp.y[ m ] - pp.sl[ m ], xc[ m ] + k_bw * xw[ m ], pp.y[ m ] + pp.sh[ m ], kRed - 9, k_alpha );
            for ( int m = 0; m < k_nb; ++m ) fbox( xc[ m ] - k_bw * xw[ m ], aa[ c ].y[ m ] - aa[ c ].sl[ m ], xc[ m ] + k_bw * xw[ m ], aa[ c ].y[ m ] + aa[ c ].sh[ m ], kGray + 1, k_alpha );
            auto * gp = new TGraphAsymmErrors(); auto * ga = new TGraphAsymmErrors();
            for ( int m = 0; m < k_nb; ++m )
            {
                gp -> SetPoint( m, xc[ m ], pp.y[ m ] ); gp -> SetPointError( m, 0, 0, pp.st[ m ], pp.st[ m ] );
                ga -> SetPoint( m, xc[ m ], aa[ c ].y[ m ] ); ga -> SetPointError( m, 0, 0, aa[ c ].st[ m ], aa[ c ].st[ m ] );
            }
            gp -> SetMarkerStyle( 24 ); gp -> SetMarkerSize( 1.3 ); gp -> SetMarkerColor( kRed + 1 ); gp -> SetLineColor( kRed + 1 ); gp -> SetLineWidth( 3 );
            gp -> SetFillColorAlpha( kRed - 9, k_alpha ); gp -> SetFillStyle( 1001 );
            ga -> SetMarkerStyle( 20 ); ga -> SetMarkerSize( 1.3 ); ga -> SetMarkerColor( kBlack ); ga -> SetLineColor( kBlack ); ga -> SetLineWidth( 3 );
            ga -> SetFillColorAlpha( kGray + 1, k_alpha ); ga -> SetFillStyle( 1001 );
            gp -> Draw( "PZ SAME" ); ga -> Draw( "PZ SAME" );
            if ( !g_aa ) { g_aa = data_handle( kBlack, kGray + 1, 20, 3 ); g_pp = data_handle( kRed + 1, kRed - 9, 24, 3 ); }
            const double x0 = fx( i == 0 ? 0.05 : 0.07 ), y0 = fy( 0.955 );
            if ( i < 3 ) for ( size_t q = 0; q < k_plines[ i ].size(); ++q ) text( x0, y0 - q * k_dy, k_plines[ i ][ q ].c_str(), k_sz );
            if ( i == 3 )
            {
                auto * lg = legend( x0 - 0.01, y0 - 2 * k_dy, x0 + 0.60, y0 + 0.004, k_sz );
                lg -> AddEntry( g_aa, "Au+Au", "PEF" ); lg -> AddEntry( g_pp, "p+p", "PEF" ); draw_legend( lg );
            }
            pt -> RedrawAxis();

            cv -> cd();
            auto * pr = make_pad( Form( "pr%d", i ), i, kl, kr, 0.0, yr, B / yr, 0.0 );
            pr -> SetLogy(); pr -> Draw(); pr -> cd();
            auto * frr = pr -> DrawFrame( k_xlo, 0.1, k_xhi, 12, ";x_{J};Au+Au / p+p" );
            style_axis( frr -> GetXaxis(), k_sz, k_sz, 1.15, 505 ); style_axis( frr -> GetYaxis(), i == 0 ? k_sz : 0, k_sz, k_yoff, 505 );
            if ( i == 0 ) frr -> GetYaxis() -> SetMoreLogLabels( false );
            TLine one; one.SetLineStyle( 2 ); one.SetLineColor( kGray + 2 ); one.SetLineWidth( 2 ); one.DrawLine( k_xlo, 1, k_xhi, 1 );
            draw_ratio_data( c );
            text( fx( i == 0 ? 0.05 : 0.07 ), fy( 0.07 ), Form( "%s %s", k_pl[ i ], k_clt[ c ] ), k_sz, 11, k_bold );
            pr -> RedrawAxis();
        }
        cv -> SaveAs( ( outdir + "/xj_aa_pp_four_panel.pdf" ).c_str() );
    }

    // ===== F2 (paper Fig. 2): data ratio with the model ratios (medium / own vacuum)
    {
        const int k_sz = 28; const double k_dy = 38.0 / 650, k_yoff = 1.15;
        const double kl = 0.085, kr = 0.012, B = 0.15, T = 0.025, ylo = 0.1;
        double yhi = 30;   // raised only when the text of a panel needs more room above its data (printed)
        auto * cv = new TCanvas( "c_xj_models_ratio", "", 1500, 650 );
        // model curves: straight segments between the bin centers (no smoothing; round Q)
        auto smooth = [ & ]( const std::vector< double > & y, int np, double * xs, double * ys )
        {
            for ( int q = 0; q < np; ++q ) { xs[ q ] = xc[ q ]; ys[ q ] = y[ q ]; }
        };
        std::vector< TGraph * > handle( M.size(), nullptr );
        TGraphAsymmErrors * hdat = data_handle( kBlack, kGray + 1, 20, 3 );
        for ( size_t k = 0; k < M.size(); ++k ) handle[ k ] = new TGraph();
        // pre-pass: pads, text rows of (a)-(c) and legend rows of (d) (data and every model, one row each), and the y maximum that
        // keeps every panel's text above its data and bands
        std::vector< TPad * > pads( 4, nullptr );
        std::vector< std::vector< Row > > lrows( 4 );
        const double k_mar = 0.15;
        for ( int i = 0; i < 4; ++i )
        {
            cv -> cd();
            pads[ i ] = make_pad( Form( "pm%d", i ), i, kl, kr, 0.0, 1.0, B, T );
            pads[ i ] -> SetLogy(); pads[ i ] -> Draw(); pads[ i ] -> cd();
            if ( i < 3 ) { for ( const auto & l : k_plines[ i ] ) lrows[ i ].push_back( { nullptr, l, "" } ); }
            const size_t k0 = 0, k1 = i == 3 ? M.size() : 0;
            const double x0 = fx( 0.07 ), lx1 = x0 - 0.03, lx2 = fx( 1.0 );
            // a label wider than the space left of the frame edge is split at its last " (" (else at its last ", ", without the comma) onto a second row
            const double k_room = ( lx2 - lx1 ) * ( 1 - k_mar ) - 0.04;
            std::vector< Row > raw;
            if ( i == 3 ) raw.push_back( { hdat, "Data", "PEF" } );
            model_rows( raw, k0, k1, handle );
            for ( const auto & r : raw )
            {
                TLatex t( 0, 0, r.lab.c_str() ); t.SetTextFont( k_font ); t.SetTextSize( k_sz );
                UInt_t tw = 0, th = 0; t.GetBoundingBox( tw, th );
                const double wndc = double( tw ) / ( gPad -> GetWw() * gPad -> GetAbsWNDC() );
                size_t cut = r.lab.rfind( " (" ), keep = cut, skip = cut + 1;
                if ( cut == std::string::npos ) { cut = r.lab.rfind( ", " ); keep = cut; skip = cut + 2; }   // the comma is dropped at the break
                if ( r.obj && wndc > k_room && cut != std::string::npos )
                {
                    lrows[ i ].push_back( { r.obj, r.lab.substr( 0, keep ), r.opt } );
                    lrows[ i ].push_back( { nullptr, r.lab.substr( skip ), "" } );
                }
                else lrows[ i ].push_back( r );
            }
            // highest data box or model band edge in this panel, 5 % head room
            const int c = k_order[ i ];
            double ytop = 0;
            for ( int m = 0; m < k_nb; ++m ) ytop = std::max( ytop, RA[ c ].r[ m ] + std::max( RA[ c ].sh[ m ], RA[ c ].st[ m ] ) );
            for ( const auto & d : M )
                if ( d.gr[ c ] ) for ( int m = 0; m < k_nb; ++m ) ytop = std::max( ytop, d.gr[ c ] -> GetY()[ m ] + d.gr[ c ] -> GetEYhigh()[ m ] );
            ytop *= 1.05;
            // lowest legend row is centered at y0 - ( n + 0.5 ) dy; its text reaches about 0.03 lower
            const double lb = fy( 0.965 ) - ( lrows[ i ].size() - 0.5 ) * k_dy - 0.03;
            const double yneed = ylo * std::exp( ( 1 - B - T ) * std::log( ytop / ylo ) / ( lb - B ) );
            std::cout << "F2: panel " << i << " highest box / band " << ytop / 1.05 << ", y maximum needed " << yneed << std::endl;
            yhi = std::max( yhi, yneed );
        }
        // a decade label in the top 10 % of the frame runs into the y-axis title (right-aligned at the top): give it room
        {
            const double dec = std::pow( 10., std::floor( std::log10( yhi ) ) );
            if ( std::log( dec / ylo ) / std::log( yhi / ylo ) > 0.9 ) yhi = ylo * std::pow( dec / ylo, 1 / 0.9 );
        }
        std::cout << "F2: y maximum " << yhi << std::endl;
        for ( int i = 0; i < 4; ++i )
        {
            const int c = k_order[ i ];
            auto * p = pads[ i ];
            p -> cd();
            auto * fr = p -> DrawFrame( k_xlo, ylo, k_xhi, yhi, ";x_{J};Au+Au / p+p" );
            style_axis( fr -> GetXaxis(), k_sz, k_sz, 1.25, 505 ); style_axis( fr -> GetYaxis(), i == 0 ? k_sz : 0, k_sz, k_yoff, 505 );
            TLine one; one.SetLineStyle( 2 ); one.SetLineColor( kGray + 2 ); one.SetLineWidth( 2 ); one.DrawLine( k_xlo, 1, k_xhi, 1 );
            for ( int pass = 0; pass < 2; ++pass )   // bands first, lines on top
                for ( size_t k = 0; k < M.size(); ++k )
                {
                    const auto & d = M[ k ];
                    if ( ( d.draw == 1 ) != ( pass == 1 ) ) continue;
                    const int np = k_nb;
                    if ( !handle[ k ] -> GetN() )   // style the legend handle once
                    {
                        handle[ k ] -> SetPoint( 0, -1, -1 );
                        handle[ k ] -> SetFillColorAlpha( d.col, 0.40 ); handle[ k ] -> SetFillStyle( 1001 );
                        handle[ k ] -> SetLineColor( d.col ); handle[ k ] -> SetLineStyle( d.lsty ); handle[ k ] -> SetLineWidth( d.draw == 1 ? 3 : 0 );
                    }
                    if ( !d.gr[ c ] ) continue;
                    std::vector< double > ce( k_nb ), lo( k_nb ), hi( k_nb );
                    for ( int m = 0; m < k_nb; ++m ) { ce[ m ] = d.gr[ c ] -> GetY()[ m ]; lo[ m ] = ce[ m ] - d.gr[ c ] -> GetEYlow()[ m ]; hi[ m ] = ce[ m ] + d.gr[ c ] -> GetEYhigh()[ m ]; }
                    std::vector< double > xs( np ), ys( np ), xh( np ), yh( np );
                    if ( d.draw == 1 )
                    {
                        smooth( ce, np, xs.data(), ys.data() );
                        auto * g = new TGraph( np, xs.data(), ys.data() );
                        g -> SetLineColor( d.col ); g -> SetLineStyle( d.lsty ); g -> SetLineWidth( 3 ); g -> Draw( "L SAME" );
                    }
                    else
                    {
                        smooth( lo, np, xs.data(), ys.data() ); smooth( hi, np, xh.data(), yh.data() );
                        auto * g = new TGraph( 2 * np );
                        for ( int q = 0; q < np; ++q ) { g -> SetPoint( q, xs[ q ], ys[ q ] ); g -> SetPoint( 2 * np - 1 - q, xh[ q ], yh[ q ] ); }
                        g -> SetFillColorAlpha( d.col, 0.40 ); g -> SetFillStyle( 1001 ); g -> SetLineWidth( 0 ); g -> Draw( "F SAME" );
                    }
                }
            draw_ratio_data( c );
            const double x0 = fx( i == 0 ? 0.05 : 0.07 ), y0 = fy( 0.965 );
            text( x0, fy( 0.035 ), Form( "%s %s", k_pl[ i ], k_clt[ c ] ), k_sz, 11, k_bold );
            if ( i < 3 ) for ( size_t q = 0; q < k_plines[ i ].size(); ++q ) text( x0, y0 - q * k_dy, k_plines[ i ][ q ].c_str(), k_sz );
            if ( i == 3 && !lrows[ i ].empty() )
            {
                const int n = int( lrows[ i ].size() );
                auto * lg = legend( x0 - 0.03, y0 - n * k_dy, fx( 1.0 ), y0 + 0.004, k_sz ); lg -> SetMargin( k_mar );
                for ( const auto & r : lrows[ i ] ) lg -> AddEntry( r.obj, r.lab.c_str(), r.opt.c_str() );
                draw_legend( lg );
            }
            p -> RedrawAxis();
        }
        cv -> SaveAs( ( outdir + "/xj_models_ratio.pdf" ).c_str() );
    }

    // ===== F3 (paper Fig. 3): Delta<x_J> per class, models of <models3>. 750 x 625 canvas; all text 28 px with 38 px rows (round Q,
    // 2026-12-29): tag and system top left, jet selection right-aligned top right (both above every band and box), legend in one column
    // at the bottom left, clear of the 0-10 % data box at the right. y from -0.28 to +0.10 (text clear of the zero line).
    {
        const int k_sz = 28; const double k_row = 38.0 / 625;
        const double k_ylo = -0.28, k_yhi = 0.10;
        auto * cv = new TCanvas( "c_mean_xj_delta_vs_cent", "", 750, 625 );
        cv -> SetLeftMargin( 0.17 ); cv -> SetRightMargin( 0.03 ); cv -> SetTopMargin( 0.03 ); cv -> SetBottomMargin( 0.15 );
        cv -> SetFrameLineWidth( 2 );
        auto * fr = new TH1D( "h_frame_delta", ";Au+Au centrality class;#Delta#LTx_{J}#GT", 4, 0, 4 ); fr -> SetDirectory( nullptr );
        for ( int i = 0; i < 4; ++i ) fr -> GetXaxis() -> SetBinLabel( i + 1, k_clt[ k_order3[ i ] ] );
        style_axis( fr -> GetXaxis(), k_sz, k_sz, 1.3, 505 ); style_axis( fr -> GetYaxis(), k_sz, k_sz, 1.55, 505 );
        fr -> GetXaxis() -> SetLabelOffset( 0.012 );
        fr -> SetMinimum( k_ylo ); fr -> SetMaximum( k_yhi ); fr -> Draw( "AXIS" );
        TLine zero; zero.SetLineStyle( 2 ); zero.SetLineColor( kGray + 2 ); zero.SetLineWidth( 4 ); zero.DrawLine( 0, 0, 4, 0 );
        std::vector< TGraph * > handle( M3.size(), nullptr );
        for ( size_t k = 0; k < M3.size(); ++k ) handle[ k ] = new TGraph();
        for ( int pass = 0; pass < 2; ++pass )
            for ( size_t k = 0; k < M3.size(); ++k )
            {
                const auto & d = M3[ k ];
                if ( ( d.draw == 1 ) != ( pass == 1 ) ) continue;
                handle[ k ] -> SetFillColorAlpha( d.col, 0.40 ); handle[ k ] -> SetFillStyle( 1001 );
                handle[ k ] -> SetLineColor( d.col ); handle[ k ] -> SetLineStyle( d.lsty ); handle[ k ] -> SetLineWidth( d.draw == 1 ? 6 : 0 );
                double ce[ 4 ], lo[ 4 ], hi[ 4 ]; bool has[ 4 ]; int nhas = 0;
                for ( int i = 0; i < 4; ++i ) { has[ i ] = dmean( d, k_order3[ i ], ce[ i ], lo[ i ], hi[ i ] ); nhas += has[ i ]; }
                if ( d.draw != 1 && nhas == 4 )
                {
                    auto * g = new TGraph();
                    for ( int i = 0; i < 4; ++i ) g -> SetPoint( i, i + 0.5, lo[ i ] );
                    for ( int i = 0; i < 4; ++i ) g -> SetPoint( 4 + i, 3.5 - i, hi[ 3 - i ] );
                    g -> SetFillColorAlpha( d.col, 0.40 ); g -> SetFillStyle( 1001 ); g -> SetLineWidth( 0 ); g -> Draw( "F SAME" );
                    continue;
                }
                for ( int i = 0; i < 4; ++i )   // class by class: box for a band, segment for a line
                {
                    if ( !has[ i ] ) continue;
                    if ( d.draw == 1 ) { TLine l; l.SetLineColor( d.col ); l.SetLineStyle( d.lsty ); l.SetLineWidth( 6 ); l.DrawLine( i + 0.5 - 0.3, ce[ i ], i + 0.5 + 0.3, ce[ i ] ); }
                    else fbox( i + 0.5 - 0.3, lo[ i ], i + 0.5 + 0.3, hi[ i ], d.col, 0.40 );
                }
            }
        for ( int i = 0; i < 4; ++i ) { const int c = k_order3[ i ]; fbox( i + 0.5 - 0.07, dd[ c ] - dsl[ c ], i + 0.5 + 0.07, dd[ c ] + dsh[ c ], kGray + 1, k_alpha ); }
        auto * gd = new TGraphAsymmErrors();
        for ( int i = 0; i < 4; ++i ) { const int c = k_order3[ i ]; gd -> SetPoint( i, i + 0.5, dd[ c ] ); gd -> SetPointError( i, 0, 0, dst[ c ], dst[ c ] ); }
        gd -> SetMarkerStyle( 20 ); gd -> SetMarkerSize( 1.3 ); gd -> SetMarkerColor( kBlack ); gd -> SetLineColor( kBlack ); gd -> SetLineWidth( 6 );
        gd -> Draw( "PZ SAME" );
        // printout: y of the legend top and of the text bottoms, to check against the data and the bands
        const double k_fb = 0.15, k_fh = 0.82;
        auto ydat = [ & ]( double ndc ) { return k_ylo + ( ndc - k_fb ) / k_fh * ( k_yhi - k_ylo ); };
        const double k_ty = 0.94;
        text( 0.205, k_ty, k_tag, k_sz );
        text( 0.205, k_ty - k_row, k_sys_aa, k_sz );
        text( 0.205, k_ty - 2 * k_row, k_sel[ 3 ], k_sz );
        for ( int q = 0; q < 3; ++q ) text( 0.95, k_ty - q * k_row, k_sel[ q ], k_sz, 33 );
        const double x1 = 0.19, x2 = 0.70, y1 = 0.17, y2 = y1 + ( 1 + M3.size() ) * k_row;
        std::cout << "F3: legend top y " << ydat( y2 ) << ", left text bottom y " << ydat( k_ty - 2 * k_row - 0.025 ) << ", right text bottom y "
                  << ydat( k_ty - 2 * k_row - 0.025 ) << std::endl;
        auto * lg = legend( x1, y1, x2, y2, k_sz ); lg -> SetMargin( 0.20 );
        auto * ov = legend( x1, y1, x2, y2, k_sz ); ov -> SetMargin( 0.20 );
        auto blank = [ & ]( TLegend * l ) { l -> AddEntry( static_cast< TObject * >( nullptr ), " ", "" ); };
        auto * fdat = new TGraph(); fdat -> SetFillColorAlpha( kGray + 1, k_alpha ); fdat -> SetFillStyle( 1001 ); fdat -> SetLineWidth( 0 );
        auto * gdat = data_handle( kBlack, kGray + 1, 20, 6 );
        lg -> AddEntry( fdat, "Data", "F" ); ov -> AddEntry( gdat, " ", "PE" );
        for ( size_t k = 0; k < M3.size(); ++k )
        {
            lg -> AddEntry( handle[ k ], mlabel( M3[ k ].label ).c_str(), M3[ k ].draw == 1 ? "L" : "F" );
            blank( ov );
        }
        lg -> Draw(); ov -> Draw();
        cv -> RedrawAxis();
        cv -> SaveAs( ( outdir + "/mean_xj_delta_vs_cent.pdf" ).c_str() );
    }
    std::cout << "Wrote " << outdir << "/{xj_aa_pp_four_panel,xj_models_ratio,mean_xj_delta_vs_cent}.pdf, f123_values.txt" << std::endl;
    return 0;
}
#endif
