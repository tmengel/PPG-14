#ifndef _PAPER_XJ_AAJES_V2_C_
#define _PAPER_XJ_AAJES_V2_C_
// paper_xj_aajes_v2.C (2026-12-17, ppg14 CEO): v1 with the p+p reference given by ppfile in the same object names; used with
// pp_final_hists_aajes.root of note_pp_compare_aajes_v1.C (p+p re-unfolded with pp_unfold_v2.sh; boxes = JER only). Text of v1:
// paper_xj_aajes_v2.C (2026-12-17, ppg14 worker 4): x_J figures of the paper draft (paper/body.tex, Figs. xj_result,
// jewel_result, hybrid_result) remade with the final result A2W_AAJES_IS. Layout and content follow the old figures
// (D. Lis, drawFinalUnfold_AA.C, Sept. 2025): same series, colours, markers, theory curves and legends; only the data changed.
// Differences to the old figures:
//   - x_J range 0.28-1 (the result is defined and normalised over 0.28-1; the old figures had a 0.233-0.28 bin with ~0 content)
//   - p+p (September final_hists) and the model curves are renormalised to unit area over 0.28-1 as the Au+Au result
//     (0.4 % of the p+p and 0.4-0.6 % of the model area lie below 0.28)
//   - label "#it{#bf{sPHENIX}} Internal"; y maxima raised so that labels and legends sit above all points, boxes and curves
//   - Hybrid legend split in two blocks, model entries under a "Hybrid model" header (same five curves)
//   - 600 x 500 canvases (wider than the standard 500 x 500 so that the label stack and the legend fit side by side)
// Inputs : sysfile    <run>/sys/unfold_sys_v3.root for the published figures (plotting/make_paper_figures.sh):
//                     h_xj_cent<c>, g_stat_cent<c>, g_sys_cent<c> (symmetric sys)
//          ppfile     the p+p file passed by plotting/make_paper_figures.sh (re-unfolded p+p with JER and JES boxes):
//                     h_final_xj_pp_unfold_range_1_iter_1, g_final_xj_pp_systematics_range_1_iter_1 (asymmetric sys)
//          jewelfile  JEWEL_xj_centrality.root (= JEWEL_for_Dan_Update.root): h1_vacuum, h1_medium_<lo>_<hi>
//          hybridfile XJ_YIELDS.root: vacuum_pp, {no,with}_elastic_{no,with}_wake
// Outputs: <outdir>/h_final_xj_unfolded_AA_cent_all_r03_range_1<suffix>.pdf, h_final_jewel_xj_unfolded_AA_cent_<c>_r03_range_1<suffix>.pdf,
//          h_final_hybrid_xj_unfolded_AA_cent_0_r03_range_1<suffix>.pdf, paper_xj_values<suffix>.txt
//   root -l -b -q 'paper_xj_aajes_v2.C("unfold_sys_v2.root","final_hists_AA_cent_0_r03.root","JEWEL_xj_centrality.root","XJ_YIELDS.root","out","_aajes_20261217")'
#include <sPhenixStyle.C>

#include <TCanvas.h>
#include <TFile.h>
#include <TGraphAsymmErrors.h>
#include <TH1D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TSystem.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

int paper_xj_aajes_v2( const std::string & sysfile, const std::string & ppfile, const std::string & jewelfile,
                       const std::string & hybridfile, const std::string & outdir, const std::string & suffix = "_aajes_20261217" )
{
    SetsPhenixStyle();
    gSystem -> Exec( ( "mkdir -p " + outdir ).c_str() );

    const int k_nb = 7;
    const double k_xe[ k_nb + 1 ] = { 0.28, 0.336, 0.403, 0.483, 0.579, 0.695, 0.834, 1.0 };
    const char * k_cl[ 4 ] = { "0-10 %", "10-30 %", "30-50 %", "50-90 %" };
    const char * k_jw[ 4 ] = { "0_10", "10_30", "30_50", "50_90" };
    double xc[ k_nb ];
    for ( int m = 0; m < k_nb; ++m ) xc[ m ] = 0.5 * ( k_xe[ m ] + k_xe[ m + 1 ] );

    struct Ser
    {
        std::vector< double > y, st, sl, sh;   // value, stat, sys low, sys high
    };
    auto * fs = TFile::Open( sysfile.c_str() );
    auto * fp = TFile::Open( ppfile.c_str() );
    auto * fj = TFile::Open( jewelfile.c_str() );
    auto * fh = TFile::Open( hybridfile.c_str() );
    if ( !fs || fs -> IsZombie() || !fp || fp -> IsZombie() )
    {
        std::cout << "paper_xj_aajes_v2 - cannot open " << sysfile << " or " << ppfile << std::endl;
        return 1;
    }
    const bool have_jewel = fj && !fj -> IsZombie();
    const bool have_hybrid = fh && !fh -> IsZombie();
    if ( !have_jewel ) std::cout << "paper_xj_aajes_v2 - no JEWEL file, JEWEL curves left out" << std::endl;
    if ( !have_hybrid ) std::cout << "paper_xj_aajes_v2 - no Hybrid file, Hybrid curves left out" << std::endl;

    auto near = []( TGraphAsymmErrors * g, double x, int which ) -> double
    {
        for ( int q = 0; q < g -> GetN(); ++q )
        {
            if ( std::fabs( g -> GetX()[ q ] - x ) < 0.02 ) return which == 0 ? g -> GetEYlow()[ q ] : g -> GetEYhigh()[ q ];
        }
        std::cout << "paper_xj_aajes_v2 - no graph point at x_J " << x << std::endl;
        return 0.0;
    };

    // Au+Au result
    std::vector< Ser > aa( 4 );
    for ( int c = 0; c < 4; ++c )
    {
        auto * h = dynamic_cast< TH1D * >( fs -> Get( Form( "h_xj_cent%d", c ) ) );
        auto * gt = dynamic_cast< TGraphAsymmErrors * >( fs -> Get( Form( "g_stat_cent%d", c ) ) );
        auto * gs = dynamic_cast< TGraphAsymmErrors * >( fs -> Get( Form( "g_sys_cent%d", c ) ) );
        if ( !h || !gt || !gs )
        {
            std::cout << "paper_xj_aajes_v2 - missing class " << c << " in " << sysfile << std::endl;
            return 1;
        }
        for ( int m = 0; m < k_nb; ++m )
        {
            aa[ c ].y.push_back( h -> GetBinContent( h -> FindBin( xc[ m ] ) ) );
            aa[ c ].st.push_back( near( gt, xc[ m ], 1 ) );
            aa[ c ].sl.push_back( near( gs, xc[ m ], 0 ) );
            aa[ c ].sh.push_back( near( gs, xc[ m ], 1 ) );
        }
    }

    // p+p reference, renormalised to unit area over 0.28-1
    Ser pp;
    {
        auto * h = dynamic_cast< TH1D * >( fp -> Get( "h_final_xj_pp_unfold_range_1_iter_1" ) );
        auto * g = dynamic_cast< TGraphAsymmErrors * >( fp -> Get( "g_final_xj_pp_systematics_range_1_iter_1" ) );
        if ( !h || !g )
        {
            std::cout << "paper_xj_aajes_v2 - missing p+p in " << ppfile << std::endl;
            return 1;
        }
        double area = 0;
        for ( int m = 0; m < k_nb; ++m )
        {
            const int b = h -> FindBin( xc[ m ] );
            if ( std::fabs( h -> GetBinLowEdge( b ) - k_xe[ m ] ) > 0.002 ) std::cout << "paper_xj_aajes_v2 - p+p bin edge " << h -> GetBinLowEdge( b ) << " vs " << k_xe[ m ] << std::endl;
            area += h -> GetBinContent( b ) * h -> GetBinWidth( b );
        }
        std::cout << "p+p area over 0.28-1 before renormalisation: " << area << std::endl;
        for ( int m = 0; m < k_nb; ++m )
        {
            const int b = h -> FindBin( xc[ m ] );
            pp.y.push_back( h -> GetBinContent( b ) / area );
            pp.st.push_back( h -> GetBinError( b ) / area );
            pp.sl.push_back( near( g, h -> GetBinCenter( b ), 0 ) / area );
            pp.sh.push_back( near( g, h -> GetBinCenter( b ), 1 ) / area );
        }
    }

    // model curve on the result binning, unit area over 0.28-1
    auto model = [ & ]( TFile * f, const std::string & name ) -> TH1D *
    {
        auto * h = f ? dynamic_cast< TH1D * >( f -> Get( name.c_str() ) ) : nullptr;
        if ( !h )
        {
            std::cout << "paper_xj_aajes_v2 - missing model " << name << std::endl;
            return nullptr;
        }
        auto * o = new TH1D( Form( "m_%s_%s", f == fj ? "jewel" : "hybrid", name.c_str() ), "", k_nb, k_xe );
        double area = 0;
        for ( int m = 0; m < k_nb; ++m )
        {
            const int b = h -> FindBin( xc[ m ] );
            if ( std::fabs( h -> GetBinLowEdge( b ) - k_xe[ m ] ) > 0.002 ) std::cout << "paper_xj_aajes_v2 - " << name << " bin edge " << h -> GetBinLowEdge( b ) << " vs " << k_xe[ m ] << std::endl;
            o -> SetBinContent( m + 1, h -> GetBinContent( b ) );
            o -> SetBinError( m + 1, h -> GetBinError( b ) );
            area += h -> GetBinContent( b ) * h -> GetBinWidth( b );
        }
        if ( area > 0 ) o -> Scale( 1.0 / area );
        o -> SetDirectory( nullptr );
        return o;
    };
    auto hmax = []( TH1D * h ) { double v = 0; if ( h ) for ( int b = 1; b <= h -> GetNbinsX(); ++b ) v = std::max( v, h -> GetBinContent( b ) + h -> GetBinError( b ) ); return v; };
    auto smax = [ & ]( const Ser & s ) { double v = 0; for ( int m = 0; m < k_nb; ++m ) v = std::max( v, s.y[ m ] + std::max( s.sh[ m ], s.st[ m ] ) ); return v; };

    // values file: the Au+Au points as drawn (to be compared with final_values.txt) and the renormalised p+p
    FILE * txt = fopen( Form( "%s/paper_xj_values%s.txt", outdir.c_str(), suffix.c_str() ), "w" );
    fprintf( txt, "# paper_xj_aajes_v2: %s; x_J per unit x_J, unit area over 0.28-1; stat, sys absolute\n", sysfile.c_str() );
    for ( int c = 0; c < 4; ++c )
    {
        fprintf( txt, "\nclass %s\n", k_cl[ c ] );
        for ( int m = 0; m < k_nb; ++m ) fprintf( txt, "  %.3f    %.3f    %.4f   %.4f   %.4f\n", k_xe[ m ], k_xe[ m + 1 ], aa[ c ].y[ m ], aa[ c ].st[ m ], 0.5 * ( aa[ c ].sl[ m ] + aa[ c ].sh[ m ] ) );
    }
    fprintf( txt, "\np+p (ppfile, renormalised over 0.28-1): x_J lo, hi, value, stat, sys low, sys high\n" );
    for ( int m = 0; m < k_nb; ++m ) fprintf( txt, "  %.3f    %.3f    %.4f   %.4f   %.4f   %.4f\n", k_xe[ m ], k_xe[ m + 1 ], pp.y[ m ], pp.st[ m ], pp.sl[ m ], pp.sh[ m ] );
    fclose( txt );

    // data series: filled translucent sys boxes, stat bars
    auto draw_ser = [ & ]( const Ser & s, int col, int mk, double msize, double dx, double bw, int boxcol, double alpha ) -> TGraphAsymmErrors *
    {
        auto * b = new TGraphAsymmErrors();
        auto * p = new TGraphAsymmErrors();
        for ( int m = 0; m < k_nb; ++m )
        {
            b -> SetPoint( m, xc[ m ] + dx, s.y[ m ] );
            b -> SetPointError( m, bw, bw, s.sl[ m ], s.sh[ m ] );
            p -> SetPoint( m, xc[ m ] + dx, s.y[ m ] );
            p -> SetPointError( m, 0, 0, s.st[ m ], s.st[ m ] );
        }
        b -> SetFillColorAlpha( boxcol, alpha );
        b -> SetLineWidth( 0 );
        b -> Draw( "2 SAME" );
        p -> SetMarkerStyle( mk );
        p -> SetMarkerSize( msize );
        p -> SetMarkerColor( col );
        p -> SetLineColor( col );
        p -> SetLineWidth( 2 );
        p -> Draw( "PZ SAME" );
        return p;
    };
    const double k_lx = 0.19, k_ly = 0.885, k_ls = 0.042, k_dy = 0.048;
    auto labels = [ & ]( int nlines_extra, const char * extra )
    {
        TLatex l;
        l.SetNDC();
        l.SetTextFont( 42 );
        l.SetTextSize( k_ls * 1.1 );
        l.DrawLatex( k_lx, k_ly, "#it{#bf{sPHENIX}} Internal" );
        l.SetTextSize( k_ls * 0.88 );
        l.DrawLatex( k_lx, k_ly - 1 * k_dy, "Au+Au #sqrt{s_{NN}} = 200 GeV" );
        l.DrawLatex( k_lx, k_ly - 2 * k_dy, "anti-k_{t} R = 0.3" );
        l.DrawLatex( k_lx, k_ly - 3 * k_dy, "30.0 #leq p_{T,1} < 43.2 GeV" );
        l.DrawLatex( k_lx, k_ly - 4 * k_dy, "p_{T,2} #geq 10.1 GeV" );
        l.DrawLatex( k_lx, k_ly - 5 * k_dy, "#Delta#phi #geq 7#pi/8" );
        if ( nlines_extra > 0 ) l.DrawLatex( k_lx, k_ly - 6 * k_dy, extra );
    };
    // the label stack ends at NDC ~0.62; the frame spans 0.16-0.95, so data must stay below (0.60-0.16)/0.79 = 0.56 of the frame
    const double k_free = 0.54;
    auto frame = [ & ]( TCanvas * cv, double ymax )
    {
        auto * fr = cv -> DrawFrame( 0.28, 0, 1.0, ymax, ";x_{J};#frac{1}{N_{pair}} #frac{dN_{pair}}{dx_{J}}" );
        fr -> GetXaxis() -> SetNdivisions( 505 );
        fr -> GetYaxis() -> SetNdivisions( 505 );
        fr -> GetYaxis() -> SetTitleOffset( 1.35 );
        return fr;
    };

    // 1. all classes with p+p
    {
        auto * cv = new TCanvas( "c_xj_all", "", 600, 500 );
        double ym = smax( pp );
        for ( int c = 0; c < 4; ++c ) ym = std::max( ym, smax( aa[ c ] ) );
        frame( cv, ym / k_free );
        const int col[ 4 ] = { kRed + 1, kAzure + 2, kGreen + 3, kViolet - 1 };
        const int mk[ 4 ] = { 20, 21, 33, 34 };
        const double ms[ 4 ] = { 1.1, 1.0, 1.5, 1.2 };
        const double dx[ 4 ] = { -0.012, -0.004, 0.004, 0.012 };
        auto * gpp = draw_ser( pp, kBlack, 24, 1.1, 0.0, 0.010, kGray + 1, 0.45 );
        std::vector< TGraphAsymmErrors * > g( 4 );
        for ( int c = 0; c < 4; ++c ) g[ c ] = draw_ser( aa[ c ], col[ c ], mk[ c ], ms[ c ], dx[ c ], 0.005, col[ c ], 0.40 );
        labels( 0, "" );
        auto * lg = new TLegend( 0.66, 0.66, 0.93, 0.91 );
        lg -> SetBorderSize( 0 );
        lg -> SetFillStyle( 0 );
        lg -> SetTextSize( 0.036 );
        for ( int c = 0; c < 4; ++c ) lg -> AddEntry( g[ c ], Form( "Au+Au %s", k_cl[ c ] ), "P" );
        lg -> AddEntry( gpp, "#it{p}+#it{p}", "P" );
        lg -> Draw();
        cv -> RedrawAxis();
        const std::string out = Form( "%s/h_final_xj_unfolded_AA_cent_all_r03_range_1%s.pdf", outdir.c_str(), suffix.c_str() );
        cv -> SaveAs( out.c_str() );
        std::cout << "Wrote " << out << std::endl;
    }

    // 2. JEWEL, one figure per class
    TH1D * jw_vac = have_jewel ? model( fj, "h1_vacuum" ) : nullptr;
    for ( int c = 0; c < 4; ++c )
    {
        TH1D * jw_med = have_jewel ? model( fj, Form( "h1_medium_%s", k_jw[ c ] ) ) : nullptr;
        auto * cv = new TCanvas( Form( "c_xj_jewel_%d", c ), "", 600, 500 );
        const double ym = std::max( { smax( aa[ c ] ), smax( pp ), hmax( jw_vac ), hmax( jw_med ) } );
        frame( cv, ym / k_free );
        auto * gpp = draw_ser( pp, kBlack, 33, 1.5, 0.0, 0.014, kGray + 1, 0.55 );
        auto * gaa = draw_ser( aa[ c ], kRed + 1, 20, 1.1, 0.0, 0.014, kRed - 7, 0.45 );
        if ( jw_vac )
        {
            jw_vac -> SetLineColor( kGray + 2 );
            jw_vac -> SetLineWidth( 3 );
            jw_vac -> Draw( "hist C SAME" );
        }
        if ( jw_med )
        {
            jw_med -> SetLineColor( kCyan - 3 );
            jw_med -> SetLineWidth( 3 );
            jw_med -> Draw( "hist C SAME" );
        }
        labels( 0, "" );
        auto * lg = new TLegend( 0.60, 0.70, 0.93, 0.91 );
        lg -> SetBorderSize( 0 );
        lg -> SetFillStyle( 0 );
        lg -> SetTextSize( 0.034 );
        lg -> SetHeader( k_cl[ c ] );
        lg -> AddEntry( gaa, "Au+Au data", "P" );
        lg -> AddEntry( gpp, "#it{p}+#it{p} data", "P" );
        if ( jw_vac ) lg -> AddEntry( jw_vac, "JEWEL + PYTHIA-6", "L" );
        if ( jw_med ) lg -> AddEntry( jw_med, "JEWEL w/ 4MomSub", "L" );
        lg -> Draw();
        cv -> RedrawAxis();
        const std::string out = Form( "%s/h_final_jewel_xj_unfolded_AA_cent_%d_r03_range_1%s.pdf", outdir.c_str(), c, suffix.c_str() );
        cv -> SaveAs( out.c_str() );
        std::cout << "Wrote " << out << std::endl;
    }

    // 3. Hybrid, 0-10 %
    {
        const int c = 0;
        TH1D * hv = have_hybrid ? model( fh, "vacuum_pp" ) : nullptr;
        const char * vn[ 4 ] = { "no_elastic_no_wake", "no_elastic_with_wake", "with_elastic_no_wake", "with_elastic_with_wake" };
        const char * vl[ 4 ] = { "no elastic, no wake", "no elastic, w/ wake", "w/ elastic, no wake", "w/ elastic, w/ wake" };
        const int vc[ 4 ] = { kCyan - 9, kMagenta - 9, kViolet - 8, kGreen - 9 };
        std::vector< TH1D * > hm( 4, nullptr );
        double ym = std::max( { smax( aa[ c ] ), smax( pp ), hmax( hv ) } );
        for ( int v = 0; v < 4; ++v )
        {
            hm[ v ] = have_hybrid ? model( fh, vn[ v ] ) : nullptr;
            ym = std::max( ym, hmax( hm[ v ] ) );
        }
        auto * cv = new TCanvas( "c_xj_hybrid", "", 600, 500 );
        frame( cv, ym / 0.42 );   // the two legends reach down to NDC 0.50 on the right
        for ( int v = 0; v < 4; ++v )
        {
            if ( !hm[ v ] ) continue;
            hm[ v ] -> SetFillColorAlpha( vc[ v ], 0.6 );
            hm[ v ] -> SetLineColor( vc[ v ] );
            hm[ v ] -> SetMarkerSize( 0 );
            hm[ v ] -> Draw( "E3 SAME" );
        }
        if ( hv )
        {
            hv -> SetLineColor( kOrange - 2 );
            hv -> SetLineWidth( 3 );
            hv -> Draw( "hist C SAME" );
        }
        auto * gpp = draw_ser( pp, kBlack, 33, 1.5, 0.0, 0.014, kGray + 1, 0.55 );
        auto * gaa = draw_ser( aa[ c ], kRed + 1, 20, 1.1, 0.0, 0.014, kRed - 7, 0.45 );
        labels( 0, "" );
        auto * lg = new TLegend( 0.60, 0.775, 0.93, 0.91 );
        lg -> SetBorderSize( 0 );
        lg -> SetFillStyle( 0 );
        lg -> SetTextSize( 0.034 );
        lg -> SetHeader( k_cl[ c ] );
        lg -> AddEntry( gaa, "Au+Au data", "P" );
        lg -> AddEntry( gpp, "#it{p}+#it{p} data", "P" );
        lg -> Draw();
        auto * lh = new TLegend( 0.60, 0.50, 0.93, 0.765 );
        lh -> SetBorderSize( 0 );
        lh -> SetFillStyle( 0 );
        lh -> SetTextSize( 0.034 );
        lh -> SetHeader( "Hybrid model" );
        if ( hv ) lh -> AddEntry( hv, "vacuum", "L" );
        for ( int v = 0; v < 4; ++v ) if ( hm[ v ] ) lh -> AddEntry( hm[ v ], vl[ v ], "F" );
        lh -> Draw();
        cv -> RedrawAxis();
        const std::string out = Form( "%s/h_final_hybrid_xj_unfolded_AA_cent_0_r03_range_1%s.pdf", outdir.c_str(), suffix.c_str() );
        cv -> SaveAs( out.c_str() );
        std::cout << "Wrote " << out << std::endl;
    }
    return 0;
}

#endif
