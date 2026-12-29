// plot_final_aajes_v8.C (2026-12-29): v7 with the legend entry of h_rel_inclusive_cent<c> renamed "sub-leading efficiency": since recipe v14 that
// histogram holds the direct efficiency term (proj_correction_v14.C), not the inclusive selection. Nothing else changed. Header of v7:
// plot_final_aajes_v8.C (2026-12-22): plot_final_aajes_v6.C plus the component "inclusive selection" (h_rel_inclusive_cent<c> of
// proj_correction_v10.C, recipe v10) in the relative-uncertainty figures; everything else as v6.
#ifndef _PLOT_FINAL_AAJES_V8_C_
#define _PLOT_FINAL_AAJES_V8_C_
// plot_final_aajes_v8.C (2026-12-22): v5 for the unfold_sys_v3_projcorr.root of proj_correction_v7.C: the closure source (h_rel_closure_cent<c>; the
// larger of prior update and closure is in the total) in relunc_cent<c>.pdf, and the iteration label without "+-1" (v7: envelope of the six
// neighbours of (2, 2)). v5 header follows.
// plot_final_aajes_v5.C (2026-12-21): v4 with the two added sources of the recipe of 2026-12-21 in relunc_cent<c>.pdf: method spread of the
// binning correction (h_rel_method_cent<c>) and iterations (h_rel_iterations_cent<c>; final pass 1 or 3 against 2), read from the
// unfold_sys_v3_projcorr.root of proj_correction_v6.C; a source that is not in the file is left out. Else as v4. v4 header follows.
// plot_final_aajes_v4.C (2026-12-19): v3 without the September result in the xj_compare pages and compare_values.txt (removed from the note). v3 header follows.
// plot_final_aajes_v4.C (PPG-14, 2026-12-17): plot_final_aajes_v2.C with the visual fixes of the final review; numbers and the .txt bodies
// are those of v2. old_look = false (default): xj_compare legend names the results by what they are ("this analysis", "unscaled towers,
// no residual JES correction", "2026-12-15 version", "September version", "preliminary (sPH-CONF-JET-2025-05)"); xj_vs_prelim ratio
// range 0-2.5 (0-2 cut the bars of the lowest x_J bins in 30-50 and 50-90 %). old_look = true: the v2 pages. v2 header follows.
//   root -l -b -q 'plot_final_aajes_v4.C+("unfold_sys_v3.root","A1_scaled_perbin_w30.root","NEWTREND_v2_projnone_perbin_w30.root","results","plots",false)'
// plot_final_aajes_v2.C (2026-12-17): final figures of the A2W_AAJES_IS nominal with the FINAL systematic
// recipe (prior uncertainty = the result with vs without the prior update; no JEWEL prior, no mirrored response):
// total = JES (+) JER (+) comb (+) prior update (PRIMER2_nominal vs nominal).
// plot_final_aajes_v1.C reading the output of macros/analysis/unfolding/unfold_sys_v3.C; the relative-uncertainty sources are total,
// stat., prior update, JES, JER, comb (final_plots_v4.C); added: the comparison with the preliminary alone (compare_prelim_v1.C).
// The five-result comparison of v1 is kept.
// Inputs : sysfile   <run base>/sys/unfold_sys_v3.root: h_xj_cent<c> (unit area over x_J 0.28-1), g_stat_cent<c>, g_sys_cent<c>,
//                    h_rel_{jes,jer,comb,prior_update,tot}_cent<c> in %
//          f1215     xjSystematics.C file of the 12-15 nominal (A1_scaled; output/unfolding/comb_trend2_cnn_it2222_20261215/sys/A1_scaled_perbin_w30.root)
//          fa2w      xjSystematics_v2.C file of A2W_JER_SUMW (sys/NEWTREND_v2_projnone_perbin_w30.root of that run)
//          resultsdir results/ of the repository: {september,preliminary}/final_hists/final_hists_AA_cent_<c>_r03.root,
//                    h_final_xj_unfold_range_1_iter_1 and g_final_xj_systematics_range_1_iter_1 (30-43.2 GeV), renormalised to unit
//                    area over 0.28-1 (they are normalised over 0.065-1; 99.6-100 % of the area is above 0.28); sys = mean of the two sides
// Outputs: <outdir>/xj_final_cent<c>.pdf, xj_final_all.pdf (2 x 2, dashed = 50-90 %), relunc_cent<c>.pdf (sources),
//          xj_compare_cent<c>.pdf, xj_compare_all.pdf (ratio to this result, band = its stat (+) sys), final_values.txt, compare_values.txt,
//          xj_vs_prelim_cent<c>.pdf, xj_vs_prelim_all.pdf (this result vs the preliminary; ratio prelim / this, band = this stat (+) sys),
//          xj_vs_prelim.txt (values, ratio, difference in units of the combined uncertainty).
//   root -l -b -q 'plot_final_aajes_v2.C+("unfold_sys_v3.root","A1_scaled_perbin_w30.root","NEWTREND_v2_projnone_perbin_w30.root","results","plots")'
#include <sPhenixStyle.C>

#include <TBox.h>
#include <TCanvas.h>
#include <TFile.h>
#include <TGraph.h>
#include <TGraphAsymmErrors.h>
#include <TH1D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TSystem.h>
#include <TVirtualPad.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <functional>
#include <string>
#include <vector>

int plot_final_aajes_v8( const std::string & sysfile, const std::string & f1215, const std::string & fa2w, const std::string & resultsdir, const std::string & outdir,
                         const bool old_look = false )
{
    SetsPhenixStyle();
    gSystem -> Exec( ( "mkdir -p " + outdir ).c_str() );
    TFile * fs = TFile::Open( sysfile.c_str() );
    if( !fs || fs -> IsZombie() ) { printf( "ERROR: %s\n", sysfile.c_str() ); return 1; }
    const char * cl[ 4 ] = { "0-10 %", "10-30 %", "30-50 %", "50-90 %" };
    const double xe[ 8 ] = { 0.28, 0.336, 0.403, 0.483, 0.579, 0.695, 0.834, 1.0 };
    double xc[ 7 ]; for( int m = 0; m < 7; ++m ) xc[ m ] = 0.5 * ( xe[ m ] + xe[ m + 1 ] );
    struct Res { std::vector< double > y, st, sy; };
    auto val = [ ]( TH1D * h, double x ) { return h ? h -> GetBinContent( h -> FindBin( x ) ) : 0.0; };
    auto near = [ ]( TGraphAsymmErrors * g, double x, bool hi ) { for( int q = 0; q < g -> GetN(); ++q ) if( std::fabs( g -> GetX()[ q ] - x ) < 0.02 ) return hi ? g -> GetEYhigh()[ q ] : 0.5 * ( g -> GetEYlow()[ q ] + g -> GetEYhigh()[ q ] ); return 0.0; };
    // xjSystematics-format file (h_xj, g_stat, g_sys): used for this result and for the 12-15 and A2W_JER_SUMW results
    auto load_xjsys = [ & ]( TFile * f, int c, Res & r ) -> bool
    {
        if( !f || f -> IsZombie() ) return false;
        auto * h = (TH1D *) f -> Get( Form( "h_xj_cent%d", c ) ); auto * gs = (TGraphAsymmErrors *) f -> Get( Form( "g_sys_cent%d", c ) ); auto * gt = (TGraphAsymmErrors *) f -> Get( Form( "g_stat_cent%d", c ) );
        if( !h || !gs || !gt ) return false;
        r.y.assign( 7, 0 ); r.st.assign( 7, 0 ); r.sy.assign( 7, 0 );
        for( int m = 0; m < 7; ++m ) { r.y[ m ] = val( h, xc[ m ] ); r.st[ m ] = near( gt, xc[ m ], true ); r.sy[ m ] = near( gs, xc[ m ], false ); }
        return true;
    };
    std::vector< Res > R( 4 );
    FILE * txt = fopen( ( outdir + "/final_values.txt" ).c_str(), "w" );
    fprintf( txt, "# plot_final_aajes_v8: %s; x_J per unit x_J, unit area over 0.28-1;\n# stat and sys absolute (sys = JES, JER, comb, prior update with / without, symmetric)\n", sysfile.c_str() );
    for( int c = 0; c < 4; ++c )
    {
        if( !load_xjsys( fs, c, R[ c ] ) ) { printf( "ERROR: class %d input\n", c ); return 1; }
        fprintf( txt, "\nclass %s\n  x_J lo   x_J hi   x_J      stat     sys      (stat %%, sys %%)\n", cl[ c ] );
        for( int m = 0; m < 7; ++m )
        {
            const double y = R[ c ].y[ m ];
            fprintf( txt, "  %.3f    %.3f    %.4f   %.4f   %.4f   (%5.1f, %5.1f)\n", xe[ m ], xe[ m + 1 ], y, R[ c ].st[ m ], R[ c ].sy[ m ], y > 0 ? 100 * R[ c ].st[ m ] / y : 0, y > 0 ? 100 * R[ c ].sy[ m ] / y : 0 );
        }
    }
    fclose( txt );
    // sys boxes and stat points
    auto draw_res = [ & ]( const Res & r, int col, int mk, double dx, double boxw ) -> TGraphAsymmErrors *
    {
        auto * b = new TGraphAsymmErrors(); auto * p = new TGraphAsymmErrors();
        for( int m = 0; m < 7; ++m )
        {
            b -> SetPoint( m, xc[ m ] + dx, r.y[ m ] ); b -> SetPointError( m, boxw, boxw, r.sy[ m ], r.sy[ m ] );
            p -> SetPoint( m, xc[ m ] + dx, r.y[ m ] ); p -> SetPointError( m, 0, 0, r.st[ m ], r.st[ m ] );
        }
        b -> SetFillStyle( 0 ); b -> SetLineColor( col ); b -> SetLineWidth( 1 ); b -> Draw( "5 SAME" );
        p -> SetMarkerStyle( mk ); p -> SetMarkerColor( col ); p -> SetLineColor( col ); p -> Draw( "P SAME" );
        return p;
    };
    auto labels = [ & ]( int c, double x0, double y0, double sz, bool full = true )
    {
        TLatex l; l.SetNDC(); l.SetTextSize( sz * 1.15 ); l.DrawLatex( x0, y0, "#it{#bf{sPHENIX}} Internal" ); l.SetTextSize( sz );
        l.DrawLatex( x0, y0 - 1.3 * sz, Form( "Au+Au #sqrt{s_{NN}} = 200 GeV, %s", cl[ c ] ) );
        if( !full ) return;
        l.DrawLatex( x0, y0 - 2.6 * sz, "anti-k_{t} R = 0.3" );
        l.DrawLatex( x0, y0 - 3.9 * sz, "30 < p_{T,1} < 43.2 GeV, p_{T,2} > 10.1 GeV" );
    };
    double ymax[ 4 ];
    for( int c = 0; c < 4; ++c ) { ymax[ c ] = 0; for( int m = 0; m < 7; ++m ) ymax[ c ] = std::max( ymax[ c ], R[ c ].y[ m ] + std::max( R[ c ].sy[ m ], R[ c ].st[ m ] ) ); }
    // 1. per class
    for( int c = 0; c < 4; ++c )
    {
        auto * cv = new TCanvas( Form( "c_xj_final_%d", c ), "", 500, 500 );
        auto * fr = cv -> DrawFrame( 0.28, 0, 1.0, 2.0 * ymax[ c ], ";x_{J};1/N_{pair} dN_{pair}/dx_{J}" ); fr -> GetXaxis() -> SetNdivisions( 505 );
        auto * g = draw_res( R[ c ], kBlack, 20, 0, 0.012 );
        labels( c, 0.20, 0.88, 0.040 );
        auto * lg = new TLegend( 0.20, 0.62, 0.60, 0.69 ); lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextSize( 0.035 );
        lg -> AddEntry( g, "data, unfolded (bars stat., boxes sys.)", "P" ); lg -> Draw();
        cv -> RedrawAxis(); cv -> SaveAs( Form( "%s/xj_final_cent%d.pdf", outdir.c_str(), c ) );
    }
    // 2. 2 x 2 overview
    {
        auto * cv = new TCanvas( "c_xj_final_all", "", 1000, 1000 ); cv -> Divide( 2, 2, 0.001, 0.001 );
        double ym = 0; for( double v : ymax ) ym = std::max( ym, v );
        for( int c = 0; c < 4; ++c )
        {
            cv -> cd( c + 1 ); gPad -> SetLeftMargin( 0.16 ); gPad -> SetBottomMargin( 0.14 );
            auto * fr = gPad -> DrawFrame( 0.28, 0, 1.0, 1.9 * ym, ";x_{J};1/N_{pair} dN_{pair}/dx_{J}" ); fr -> GetXaxis() -> SetNdivisions( 505 );
            draw_res( R[ c ], kBlack, 20, 0, 0.012 );
            if( c != 3 )
            {
                auto * b = new TGraph(); for( int m = 0; m < 7; ++m ) b -> SetPoint( m, xc[ m ], R[ 3 ].y[ m ] );
                b -> SetLineColor( kGray + 2 ); b -> SetLineStyle( 2 ); b -> SetLineWidth( 2 ); b -> Draw( "L SAME" );
            }
            labels( c, 0.20, 0.88, 0.045, false );
            TLatex l; l.SetNDC(); l.SetTextSize( 0.040 );
            if( c != 3 ) { l.SetTextColor( kGray + 2 ); l.DrawLatex( 0.20, 0.77, "dashed: 50-90 %" ); }
            else { l.DrawLatex( 0.20, 0.77, "anti-k_{t} R = 0.3" ); l.DrawLatex( 0.20, 0.72, "30 < p_{T,1} < 43.2 GeV, p_{T,2} > 10.1 GeV" ); }
            gPad -> RedrawAxis();
        }
        cv -> SaveAs( Form( "%s/xj_final_all.pdf", outdir.c_str() ) );
    }
    // 3. relative uncertainties by source
    for( int c = 0; c < 4; ++c )
    {
        auto get = [ & ]( const char * n ) { return (TH1D *) fs -> Get( Form( "h_rel_%s_cent%d", n, c ) ); };
        auto * cv = new TCanvas( Form( "c_relunc_%d", c ), "", 500, 500 );
        double ym = 0; for( int m = 0; m < 7; ++m ) ym = std::max( { ym, val( get( "tot" ), xc[ m ] ), 100 * R[ c ].st[ m ] / std::max( 1e-9, R[ c ].y[ m ] ) } );
        auto * fr = cv -> DrawFrame( 0.28, 0, 1.0, 3.0 * ym, ";x_{J};relative uncertainty [%]" ); fr -> GetXaxis() -> SetNdivisions( 505 );
        struct Src { const char * lab; std::vector< double > v; int col; int sty; };
        std::vector< Src > S;
        auto mk = [ & ]( const char * lab, std::function< double( int ) > f, int col, int sty ) { Src s{ lab, std::vector< double >( 7 ), col, sty }; for( int m = 0; m < 7; ++m ) s.v[ m ] = f( m ); S.push_back( s ); };
        mk( "total sys.", [ & ]( int m ) { return val( get( "tot" ), xc[ m ] ); }, kBlack, 1 );
        mk( "stat.", [ & ]( int m ) { return 100 * R[ c ].st[ m ] / std::max( 1e-9, R[ c ].y[ m ] ); }, kGray + 1, 2 );
        mk( "prior update (with / without)", [ & ]( int m ) { return val( get( "prior_update" ), xc[ m ] ); }, kRed + 1, 1 );
        mk( "JES (#pm2.6 %)", [ & ]( int m ) { return val( get( "jes" ), xc[ m ] ); }, kGreen + 3, 1 );
        mk( "JER", [ & ]( int m ) { return val( get( "jer" ), xc[ m ] ); }, kOrange + 7, 1 );
        mk( "comb. subtraction", [ & ]( int m ) { return val( get( "comb" ), xc[ m ] ); }, kViolet - 1, 1 );
        if( get( "method" ) ) mk( "binning correction (methods)", [ & ]( int m ) { return val( get( "method" ), xc[ m ] ); }, kAzure + 2, 1 );
        if( get( "iterations" ) ) mk( "iterations", [ & ]( int m ) { return val( get( "iterations" ), xc[ m ] ); }, kMagenta + 1, 7 );
        if( get( "closure" ) ) mk( "closure (reweighted truth)", [ & ]( int m ) { return val( get( "closure" ), xc[ m ] ); }, kCyan + 2, 2 );
        if( get( "inclusive" ) ) mk( "sub-leading efficiency", [ & ]( int m ) { return val( get( "inclusive" ), xc[ m ] ); }, kGray + 3, 3 );
        auto * lg = new TLegend( 0.20, 0.42, 0.90, 0.68 ); lg -> SetNColumns( 2 ); lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextSize( 0.030 );
        for( auto & s : S )
        {
            auto * h = new TH1D( Form( "hs_%d_%zu", c, &s - &S[ 0 ] ), "", 7, xe ); h -> SetDirectory( nullptr );
            for( int m = 0; m < 7; ++m ) h -> SetBinContent( m + 1, s.v[ m ] );
            h -> SetLineColor( s.col ); h -> SetLineStyle( s.sty ); h -> SetLineWidth( s.col == kBlack ? 3 : 2 ); h -> Draw( "HIST SAME" ); lg -> AddEntry( h, s.lab, "L" );
        }
        lg -> Draw(); labels( c, 0.20, 0.88, 0.035 ); cv -> RedrawAxis();
        cv -> SaveAs( Form( "%s/relunc_cent%d.pdf", outdir.c_str(), c ) );
    }
    // 4. comparison with the 12-15, A2W_JER_SUMW and preliminary results
    auto load_old = [ & ]( const std::string & ver, int c, Res & o ) -> bool
    {
        TFile * f = TFile::Open( Form( "%s/%s/final_hists/final_hists_AA_cent_%d_r03.root", resultsdir.c_str(), ver.c_str(), c ) ); if( !f || f -> IsZombie() ) return false;
        auto * h = (TH1D *) f -> Get( "h_final_xj_unfold_range_1_iter_1" ); auto * g = (TGraphAsymmErrors *) f -> Get( "g_final_xj_systematics_range_1_iter_1" ); if( !h || !g ) return false;
        o.y.assign( 7, 0 ); o.st.assign( 7, 0 ); o.sy.assign( 7, 0 ); double area = 0;
        for( int m = 0; m < 7; ++m )
        {
            const int b = h -> FindBin( xc[ m ] ); o.y[ m ] = h -> GetBinContent( b ); o.st[ m ] = h -> GetBinError( b ); area += o.y[ m ] * ( xe[ m + 1 ] - xe[ m ] );
            for( int q = 0; q < g -> GetN(); ++q ) if( std::fabs( g -> GetX()[ q ] - h -> GetBinCenter( b ) ) < 1e-3 ) o.sy[ m ] = 0.5 * ( g -> GetEYlow()[ q ] + g -> GetEYhigh()[ q ] );
        }
        for( int m = 0; m < 7; ++m ) { o.y[ m ] /= area; o.st[ m ] /= area; o.sy[ m ] /= area; }
        f -> Close(); return true;
    };
    TFile * fp = TFile::Open( f1215.c_str() ), * fa = TFile::Open( fa2w.c_str() );
    struct Ver { std::string name, lab; int col, mk; double dx; };
    const std::vector< Ver > V = { { "aajes_is", old_look ? "this result (A2W_AAJES_IS)" : "this analysis", kBlack, 20, -0.012 },
                                   { "a2w_jer_sumw", old_look ? "A2W_JER_SUMW (12-17)" : "unscaled towers, no residual JES correction", kViolet - 1, 34, -0.006 },
                                   { "nominal_1215", old_look ? "A1_scaled (12-15)" : "2026-12-15 version", kAzure + 2, 25, 0.0 },
                                   { "preliminary", "preliminary (sPH-CONF-JET-2025-05)", kGreen + 3, 33, 0.006 } };
    FILE * ctx = fopen( ( outdir + "/compare_values.txt" ).c_str(), "w" );
    fprintf( ctx, "# plot_final_aajes_v8: x_J (unit area 0.28-1) with stat / sys of each result, and the ratio to this result\n" );
    std::vector< std::vector< Res > > ALL( 4, std::vector< Res >( V.size() ) ); std::vector< std::vector< bool > > OK( 4, std::vector< bool >( V.size(), false ) );
    for( int c = 0; c < 4; ++c )
    {
        ALL[ c ][ 0 ] = R[ c ]; OK[ c ][ 0 ] = true;
        OK[ c ][ 1 ] = load_xjsys( fa, c, ALL[ c ][ 1 ] ); OK[ c ][ 2 ] = load_xjsys( fp, c, ALL[ c ][ 2 ] );
        OK[ c ][ 3 ] = load_old( "preliminary", c, ALL[ c ][ 3 ] );
        fprintf( ctx, "\nclass %s\n", cl[ c ] );
        for( size_t v = 0; v < V.size(); ++v )
        {
            if( !OK[ c ][ v ] ) { fprintf( ctx, "  %-13s missing\n", V[ v ].name.c_str() ); continue; }
            fprintf( ctx, "  %-13s x_J:", V[ v ].name.c_str() ); for( int m = 0; m < 7; ++m ) fprintf( ctx, " %.3f", ALL[ c ][ v ].y[ m ] );
            fprintf( ctx, " | stat %%:" ); for( int m = 0; m < 7; ++m ) fprintf( ctx, " %.0f", 100 * ALL[ c ][ v ].st[ m ] / std::max( 1e-9, ALL[ c ][ v ].y[ m ] ) );
            fprintf( ctx, " | sys %%:" ); for( int m = 0; m < 7; ++m ) fprintf( ctx, " %.0f", 100 * ALL[ c ][ v ].sy[ m ] / std::max( 1e-9, ALL[ c ][ v ].y[ m ] ) );
            if( v > 0 ) { fprintf( ctx, " | / this:" ); for( int m = 0; m < 7; ++m ) fprintf( ctx, " %.2f", R[ c ].y[ m ] > 0 ? ALL[ c ][ v ].y[ m ] / R[ c ].y[ m ] : 0 ); }
            fprintf( ctx, "\n" );
        }
    }
    fclose( ctx );
    auto cmp_panel = [ & ]( int c, TVirtualPad * pu, TVirtualPad * pl, double lsz, bool legend )
    {
        pu -> cd(); double ym = 0;
        for( size_t v = 0; v < V.size(); ++v ) if( OK[ c ][ v ] ) for( int m = 0; m < 7; ++m ) ym = std::max( ym, ALL[ c ][ v ].y[ m ] + ALL[ c ][ v ].sy[ m ] );
        auto * fr = pu -> DrawFrame( 0.28, 0, 1.0, ( old_look ? 2.1 : 2.6 ) * ym, ";x_{J};1/N_{pair} dN_{pair}/dx_{J}" ); fr -> GetXaxis() -> SetLabelSize( 0 );
        auto * lg = new TLegend( 0.20, 0.43, 0.90, 0.67 ); lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextSize( 0.8 * lsz );
        for( int v = (int) V.size() - 1; v >= 0; --v ) if( OK[ c ][ v ] ) draw_res( ALL[ c ][ v ], V[ v ].col, V[ v ].mk, V[ v ].dx, 0.0028 );
        for( size_t v = 0; v < V.size(); ++v ) if( OK[ c ][ v ] ) { auto * g = new TGraph(); g -> SetMarkerStyle( V[ v ].mk ); g -> SetMarkerColor( V[ v ].col ); g -> SetLineColor( V[ v ].col ); lg -> AddEntry( g, V[ v ].lab.c_str(), "P" ); }
        if( legend ) lg -> Draw();
        labels( c, 0.20, 0.88, lsz ); pu -> RedrawAxis();
        pl -> cd(); auto * f2 = pl -> DrawFrame( 0.28, 0.2, 1.0, 1.95, ";x_{J};ratio to this result" );
        f2 -> GetXaxis() -> SetLabelSize( 0.09 ); f2 -> GetXaxis() -> SetTitleSize( 0.11 ); f2 -> GetYaxis() -> SetLabelSize( 0.09 ); f2 -> GetYaxis() -> SetTitleSize( 0.09 );
        f2 -> GetYaxis() -> SetTitleOffset( 0.75 ); f2 -> GetYaxis() -> SetNdivisions( 505 );
        auto * band = new TGraphAsymmErrors();
        for( int m = 0; m < 7; ++m ) { const double e = std::hypot( R[ c ].sy[ m ], R[ c ].st[ m ] ) / std::max( 1e-9, R[ c ].y[ m ] ); band -> SetPoint( m, xc[ m ], 1 ); band -> SetPointError( m, 0.025, 0.025, e, e ); }
        band -> SetFillColorAlpha( kGray + 1, 0.5 ); band -> SetLineColor( kGray + 1 ); band -> Draw( "2 SAME" );
        TLine one; one.SetLineStyle( 2 ); one.SetLineColor( kGray + 2 ); one.DrawLine( 0.28, 1, 1.0, 1 );
        for( size_t v = 1; v < V.size(); ++v )
        {
            if( !OK[ c ][ v ] ) continue; auto * g = new TGraphAsymmErrors();
            for( int m = 0; m < 7; ++m )
            {
                if( !( R[ c ].y[ m ] > 0 ) ) continue; const double rr = ALL[ c ][ v ].y[ m ] / R[ c ].y[ m ];
                const double e = rr * std::hypot( ALL[ c ][ v ].sy[ m ], ALL[ c ][ v ].st[ m ] ) / std::max( 1e-9, ALL[ c ][ v ].y[ m ] );
                g -> SetPoint( g -> GetN(), xc[ m ] + V[ v ].dx, rr ); g -> SetPointError( g -> GetN() - 1, 0, 0, e, e );
            }
            g -> SetMarkerStyle( V[ v ].mk ); g -> SetMarkerColor( V[ v ].col ); g -> SetLineColor( V[ v ].col ); g -> Draw( "P SAME" );
        }
        if( legend ) { TLatex l2; l2.SetNDC(); l2.SetTextSize( 0.07 ); l2.DrawLatex( 0.20, 0.87, "band / bars: stat. #oplus sys." ); }
        pl -> RedrawAxis();
    };
    for( int c = 0; c < 4; ++c )
    {
        auto * cv = new TCanvas( Form( "c_cmp_%d", c ), "", 500, 700 );
        auto * p1 = new TPad( "p1", "", 0, 0.30, 1, 1 ); p1 -> SetBottomMargin( 0.02 ); p1 -> Draw();
        auto * p2 = new TPad( "p2", "", 0, 0, 1, 0.30 ); p2 -> SetTopMargin( 0.02 ); p2 -> SetBottomMargin( 0.35 ); p2 -> Draw();
        cmp_panel( c, p1, p2, 0.035, true );
        cv -> SaveAs( Form( "%s/xj_compare_cent%d.pdf", outdir.c_str(), c ) );
    }
    {
        auto * cv = new TCanvas( "c_cmp_all", "", 1000, 1400 );
        for( int c = 0; c < 4; ++c )
        {
            const double x0 = ( c % 2 ) * 0.5, y0 = ( c < 2 ) ? 0.5 : 0.0;
            cv -> cd(); auto * p1 = new TPad( Form( "pa%d", c ), "", x0, y0 + 0.15, x0 + 0.5, y0 + 0.5 ); p1 -> SetBottomMargin( 0.02 ); p1 -> Draw();
            cv -> cd(); auto * p2 = new TPad( Form( "pb%d", c ), "", x0, y0, x0 + 0.5, y0 + 0.15 ); p2 -> SetTopMargin( 0.02 ); p2 -> SetBottomMargin( 0.35 ); p2 -> Draw();
            cmp_panel( c, p1, p2, 0.040, c == 0 );
        }
        cv -> SaveAs( Form( "%s/xj_compare_all.pdf", outdir.c_str() ) );
    }
    // 5. this result vs the preliminary alone (compare_prelim_v1.C)
    {
        std::vector< Res > P( 4 ); bool okp = true;
        for( int c = 0; c < 4; ++c ) okp = okp && load_old( "preliminary", c, P[ c ] );
        if( !okp ) { printf( "ERROR: preliminary input in %s\n", resultsdir.c_str() ); return 1; }
        FILE * pt = fopen( ( outdir + "/xj_vs_prelim.txt" ).c_str(), "w" );
        fprintf( pt, "# plot_final_aajes_v8: this analysis %s vs preliminary %s/preliminary; unit area over x_J 0.28-1\n", sysfile.c_str(), resultsdir.c_str() );
        for( int c = 0; c < 4; ++c )
        {
            fprintf( pt, "\nclass %s\n  x_J     | this analysis  stat%%  sys%% | preliminary  stat%%  sys%% | prelim / this | (prelim - this) / sigma_comb\n", cl[ c ] );
            for( int m = 0; m < 7; ++m )
            {
                const double a = R[ c ].y[ m ], p = P[ c ].y[ m ];
                const double sg = std::sqrt( std::pow( R[ c ].st[ m ], 2 ) + std::pow( R[ c ].sy[ m ], 2 ) + std::pow( P[ c ].st[ m ], 2 ) + std::pow( P[ c ].sy[ m ], 2 ) );
                fprintf( pt, "  %.3f   | %.3f         %5.1f %5.1f | %.3f        %5.1f %5.1f | %.2f          | %+.2f\n", xc[ m ], a, 100 * R[ c ].st[ m ] / a, 100 * R[ c ].sy[ m ] / a,
                         p, 100 * P[ c ].st[ m ] / p, 100 * P[ c ].sy[ m ] / p, p / a, sg > 0 ? ( p - a ) / sg : 0 );
            }
        }
        fclose( pt );
        // sys boxes drawn as filled TBoxes (hollow TGraph "5" boxes rendered black in some bins of the PDF)
        auto fbox = [ ]( double x1, double y1, double x2, double y2, int col ) { TBox b( x1, y1, x2, y2 ); b.SetFillColor( col ); b.SetFillStyle( 1001 ); b.SetLineWidth( 0 ); b.DrawClone(); };
        auto draw_vp = [ & ]( int c, TVirtualPad * top, TVirtualPad * bot, double ts )
        {
            const double dx = 0.008, bw = 0.0065;
            top -> cd(); double ym = 0; for( int m = 0; m < 7; ++m ) ym = std::max( { ym, R[ c ].y[ m ] + R[ c ].sy[ m ], P[ c ].y[ m ] + P[ c ].sy[ m ] } );
            auto * fr = top -> DrawFrame( 0.28, 0, 1.0, 1.75 * ym, ";;1/N_{pair} dN_{pair}/dx_{J}" ); fr -> GetXaxis() -> SetLabelSize( 0 );
            fr -> GetYaxis() -> SetTitleSize( ts ); fr -> GetYaxis() -> SetLabelSize( ts * 0.9 );
            auto * ga = new TGraphAsymmErrors(), * gp = new TGraphAsymmErrors();
            for( int m = 0; m < 7; ++m )
            {
                fbox( xc[ m ] - dx - bw, R[ c ].y[ m ] - R[ c ].sy[ m ], xc[ m ] - dx + bw, R[ c ].y[ m ] + R[ c ].sy[ m ], kGray );
                fbox( xc[ m ] + dx - bw, P[ c ].y[ m ] - P[ c ].sy[ m ], xc[ m ] + dx + bw, P[ c ].y[ m ] + P[ c ].sy[ m ], kRed - 9 );
                ga -> SetPoint( m, xc[ m ] - dx, R[ c ].y[ m ] ); ga -> SetPointError( m, 0, 0, R[ c ].st[ m ], R[ c ].st[ m ] );
                gp -> SetPoint( m, xc[ m ] + dx, P[ c ].y[ m ] ); gp -> SetPointError( m, 0, 0, P[ c ].st[ m ], P[ c ].st[ m ] );
            }
            ga -> SetMarkerStyle( 20 ); ga -> SetMarkerColor( kBlack ); ga -> SetLineColor( kBlack ); ga -> Draw( "P SAME" );
            gp -> SetMarkerStyle( 25 ); gp -> SetMarkerColor( kRed + 1 ); gp -> SetLineColor( kRed + 1 ); gp -> Draw( "P SAME" );
            TLatex t; t.SetNDC(); t.SetTextFont( 42 ); t.SetTextSize( ts * 1.05 ); t.DrawLatex( 0.20, 0.87, "#it{#bf{sPHENIX}} Internal" );
            t.SetTextSize( ts * 0.85 ); t.DrawLatex( 0.20, 0.87 - ts * 1.25, Form( "Au+Au #sqrt{s_{NN}} = 200 GeV, %s", cl[ c ] ) );
            t.DrawLatex( 0.20, 0.87 - ts * 2.35, "anti-k_{t} R = 0.3, 30 < p_{T,1} < 43.2 GeV" );
            auto * lg = new TLegend( 0.20, 0.87 - ts * 4.9, 0.90, 0.87 - ts * 2.9 ); lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextSize( ts * 0.8 );
            lg -> AddEntry( ga, "this analysis (box: sys.)", "PE" ); lg -> AddEntry( gp, "preliminary, sPH-CONF-JET-2025-05", "PE" ); lg -> Draw();
            top -> RedrawAxis();
            bot -> cd(); auto * f2 = bot -> DrawFrame( 0.28, 0.0, 1.0, old_look ? 2.0 : 2.8, ";x_{J};prelim. / this" );
            f2 -> GetXaxis() -> SetLabelSize( ts * 2.0 ); f2 -> GetYaxis() -> SetLabelSize( ts * 2.0 ); f2 -> GetXaxis() -> SetTitleSize( ts * 2.4 ); f2 -> GetYaxis() -> SetTitleSize( ts * 2.0 );
            f2 -> GetYaxis() -> SetTitleOffset( 0.75 ); f2 -> GetYaxis() -> SetNdivisions( 505 );
            auto * gr = new TGraphAsymmErrors();
            for( int m = 0; m < 7; ++m )
            {
                const double a = R[ c ].y[ m ]; if( !( a > 0 ) ) continue; const double ra = std::hypot( R[ c ].st[ m ], R[ c ].sy[ m ] ) / a;
                fbox( xe[ m ] + 0.004, 1 - ra, xe[ m + 1 ] - 0.004, 1 + ra, kGray );
            }
            TLine l; l.SetLineStyle( 2 ); l.SetLineColor( kGray + 2 ); l.DrawLine( 0.28, 1, 1, 1 );
            for( int m = 0; m < 7; ++m )
            {
                const double a = R[ c ].y[ m ]; if( !( a > 0 ) ) continue; const double r = P[ c ].y[ m ] / a;
                fbox( xc[ m ] - bw, std::max( 0.0, r - P[ c ].sy[ m ] / a ), xc[ m ] + bw, std::min( 2.0, r + P[ c ].sy[ m ] / a ), kRed - 9 );
                gr -> SetPoint( gr -> GetN(), xc[ m ], r ); gr -> SetPointError( gr -> GetN() - 1, 0, 0, P[ c ].st[ m ] / a, P[ c ].st[ m ] / a );
            }
            gr -> SetMarkerStyle( 25 ); gr -> SetMarkerColor( kRed + 1 ); gr -> SetLineColor( kRed + 1 ); gr -> Draw( "P SAME" );
            bot -> RedrawAxis();
        };
        for( int c = 0; c < 4; ++c )
        {
            auto * cv = new TCanvas( Form( "c_xj_prelim_%d", c ), "", 500, 700 );
            auto * p1 = new TPad( Form( "vp1_%d", c ), "", 0, 0.30, 1, 1 ); p1 -> SetBottomMargin( 0.02 ); p1 -> Draw();
            auto * p2 = new TPad( Form( "vp2_%d", c ), "", 0, 0, 1, 0.30 ); p2 -> SetTopMargin( 0.02 ); p2 -> SetBottomMargin( 0.35 ); p2 -> Draw();
            draw_vp( c, p1, p2, 0.045 );
            cv -> SaveAs( Form( "%s/xj_vs_prelim_cent%d.pdf", outdir.c_str(), c ) );
        }
        auto * ca = new TCanvas( "c_xj_prelim_all", "", 1000, 1400 );
        for( int c = 0; c < 4; ++c )
        {
            const double x0 = ( c % 2 ) * 0.5, y0 = ( c < 2 ) ? 0.5 : 0.0;
            ca -> cd(); auto * p1 = new TPad( Form( "va1_%d", c ), "", x0, y0 + 0.15, x0 + 0.5, y0 + 0.5 ); p1 -> SetBottomMargin( 0.02 ); p1 -> Draw();
            ca -> cd(); auto * p2 = new TPad( Form( "va2_%d", c ), "", x0, y0, x0 + 0.5, y0 + 0.15 ); p2 -> SetTopMargin( 0.02 ); p2 -> SetBottomMargin( 0.35 ); p2 -> Draw();
            draw_vp( c, p1, p2, 0.045 );
        }
        ca -> SaveAs( ( outdir + "/xj_vs_prelim_all.pdf" ).c_str() );
    }
    printf( "Wrote %s\n", outdir.c_str() );
    return 0;
}
#endif
