#ifndef _PLOT_CENTCALIB_V2_C_
#define _PLOT_CENTCALIB_V2_C_

// plot_centcalib_v2.C (PPG-14, 2026-12-17): plot_centcalib.C with the ratio panel of nlead_per_mb_event / npair_per_mb_event
// widened to contain every bar (0.7-1.3 cut the 50-90 % bars of the note figure update_20261215/nlead_per_mb_event.pdf); the range
// is the 0.7-1.3 of v1 extended to the extreme bar ends in steps of 0.1. old_ratio = true keeps 0.7-1.3. All other pages as v1.
// Run: root -l -b -q 'plot_centcalib_v2.C("centcalib_derive.root","centcalib_scales.txt","plots",false)'

// plot_centcalib.C (ppg14 lead 24, 2026-12-13). Plots of centcalib_derive.C: the MBD charge of the nine recovered runs
// against their run-number neighbours before and after our own scale, the centrality distributions with the official, our
// own and the nearest neighbour's calibration, mean sum E_T versus centrality and leading-jet events and dijet pairs per MB
// event per analysis class, the fitted scales per run and the closure of the method on the neighbours.
// Run: root -l -b -q 'plot_centcalib.C("centcalib_derive.root","centcalib_scales.txt","plots")'

#include <sPhenixStyle.C>

#include <TCanvas.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TProfile.h>
#include <TSystem.h>

#include <cmath>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

int plot_centcalib_v2( const std::string & infile = "centcalib_derive.root",
                       const std::string & txtfile = "centcalib_scales.txt",
                       const std::string & outdir = "plots",
                       const bool old_ratio = false )
{
    SetsPhenixStyle();
    auto * f = TFile::Open( infile.c_str() );
    if( !f || f -> IsZombie() ) { return 1;
}
    gSystem -> Exec( Form( "mkdir -p %s", outdir.c_str() ) );
    const std::vector< int > k_col = { kBlack, kAzure + 2, kRed + 1, kGreen + 3, kViolet - 1, kOrange + 7 };

    auto label = [ & ]( double x, double y, const std::vector< std::string > & extra )
    {
        TLatex l;
        l.SetNDC();
        l.SetTextSize( 0.045 );
        l.DrawLatex( x, y, "#it{#bf{sPHENIX}} Internal" );
        l.SetTextSize( 0.036 );
        l.DrawLatex( x, y - 0.05, "Au+Au #sqrt{s_{NN}} = 200 GeV, MB, |z| < 60 cm" );
        for( size_t i = 0; i < extra.size(); i++ ) { l.DrawLatex( x, y - 0.05 * ( i + 2 ), extra[ i ].c_str() );
}
    };
    auto get = [ & ]( const std::string & n ) { return static_cast< TH1D * >( f -> Get( n.c_str() ) ); };
    auto style = [ & ]( TH1 * h, int i, int m )
    {
        h -> SetLineColor( k_col[ i ] ); h -> SetMarkerColor( k_col[ i ] ); h -> SetMarkerStyle( m ); h -> SetMarkerSize( 0.8 );
    };
    auto save = [ & ]( TCanvas * c, const std::string & n )
    {
        const std::string p = outdir + "/" + n + ".pdf";
        c -> SaveAs( p.c_str() );
        c -> SaveAs( ( outdir + "/" + n + ".png" ).c_str() );  // PNG for the deck
        std::cout << "Wrote " << p << std::endl;
    };
    // overlay with ratio to the first histogram (all normalised to unit area)
    auto ratio_plot = [ & ]( const std::string & name, const std::vector< TH1D * > & hs, const std::vector< std::string > & leg,
                             const std::vector< std::string > & lab, bool logy, double xmin, double xmax, double rmin, double rmax,
                             const std::string & ytitle, const std::string & rtitle )
    {
        auto * c = new TCanvas( Form( "c_%s", name.c_str() ), "", 500, 700 );
        auto * p1 = new TPad( "p1", "", 0, 0.30, 1, 1 );
        auto * p2 = new TPad( "p2", "", 0, 0, 1, 0.30 );
        p1 -> SetBottomMargin( 0.02 ); p2 -> SetTopMargin( 0.02 ); p2 -> SetBottomMargin( 0.35 );
        p1 -> Draw(); p2 -> Draw();
        p1 -> cd(); p1 -> SetLogy( logy );
        double ymax = 0;
        double ymin = 1e30;
        for( auto * h : hs )
        {
            for( int b = h -> FindBin( xmin ); b <= h -> FindBin( xmax - 1e-6 ); b++ )
            {
                if( h -> GetBinContent( b ) > 0 ) { ymax = std::max( ymax, h -> GetBinContent( b ) ); ymin = std::min( ymin, h -> GetBinContent( b ) ); }
            }
        }
        auto * fr = p1 -> DrawFrame( xmin, logy ? ymin * 0.5 : 0, xmax, logy ? ymax * 2000 : ymax * 2.2 );
        fr -> GetYaxis() -> SetTitle( ytitle.c_str() ); fr -> GetXaxis() -> SetLabelSize( 0 );
        // legend below the label stack (the second label line runs across the pad)
        const double ytop = 0.88 - 0.05 * ( lab.size() + 1 ) - 0.03;
        auto * lg = new TLegend( 0.45, ytop - 0.05 * hs.size(), 0.93, ytop );
        lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextSize( 0.035 );
        for( size_t i = 0; i < hs.size(); i++ ) { hs[ i ] -> Draw( "PE SAME" ); lg -> AddEntry( hs[ i ], leg[ i ].c_str(), "pe" ); }
        lg -> Draw();
        label( 0.19, 0.88, lab );
        p1 -> RedrawAxis();
        p2 -> cd();
        auto * fr2 = p2 -> DrawFrame( xmin, rmin, xmax, rmax );
        fr2 -> GetXaxis() -> SetTitle( hs[ 0 ] -> GetXaxis() -> GetTitle() ); fr2 -> GetYaxis() -> SetTitle( rtitle.c_str() );
        fr2 -> GetXaxis() -> SetLabelSize( 0.09 ); fr2 -> GetXaxis() -> SetTitleSize( 0.11 ); fr2 -> GetXaxis() -> SetTitleOffset( 1.2 );
        fr2 -> GetYaxis() -> SetLabelSize( 0.09 ); fr2 -> GetYaxis() -> SetTitleSize( 0.10 ); fr2 -> GetYaxis() -> SetTitleOffset( 0.7 );
        fr2 -> GetYaxis() -> SetNdivisions( 505 ); fr2 -> GetXaxis() -> SetNdivisions( 505 );
        auto * one = new TLine( xmin, 1, xmax, 1 ); one -> SetLineStyle( 2 ); one -> SetLineColor( kGray + 2 ); one -> Draw();
        for( size_t i = 1; i < hs.size(); i++ )
        {
            auto * r = static_cast< TH1D * >( hs[ i ] -> Clone( Form( "%s_r%zu", name.c_str(), i ) ) );
            r -> Divide( hs[ 0 ] );
            r -> Draw( "PE SAME" );
        }
        p2 -> RedrawAxis();
        save( c, name );
    };
    auto norm = [ & ]( const std::string & n, int i, int m, double scale_to = 1 )
    {
        auto * h = static_cast< TH1D * >( get( n ) -> Clone( ( n + "_n" ).c_str() ) );
        h -> Sumw2();
        if( h -> Integral() > 0 ) { h -> Scale( scale_to / h -> Integral() );
}
        style( h, i, m );
        return h;
    };

    // 1. MBD charge before and after the scale
    {
        auto * a = norm( "h_q_nb", 0, 20 ); a -> Rebin( 2 ); a -> Scale( 0.5 );
        auto * b = norm( "h_q_nine", 2, 24 ); b -> Rebin( 2 ); b -> Scale( 0.5 );
        auto * bs = norm( "h_qs_nine", 1, 21 ); bs -> Rebin( 2 ); bs -> Scale( 0.5 );
        a -> GetXaxis() -> SetTitle( "Q_{MBD} = q_{S} + q_{N}" );
        ratio_plot( "mbdq_nine_vs_neighbours", { a, b, bs }, { "7 neighbours", "nine, Q", "nine, s_{own} #times Q" },
                    { "bunch classes main, #pm5 ns" }, true, 0, 2400, 0.6, 1.4, "fraction of events / 20", "nine / neighbours" );
    }
    // 2. centrality distributions
    {
        auto * nb = norm( "h_cent_nb_off", 0, 20, 100 );
        auto * off = norm( "h_cent_nine_off", 2, 24, 100 );
        auto * own = norm( "h_cent_nine_own", 1, 21, 100 );
        auto * nn = norm( "h_cent_nine_nn", 3, 25, 100 );
        nb -> GetXaxis() -> SetTitle( "centrality [%]" );
        ratio_plot( "cent_nine_methods", { nb, off, own, nn },
                    { "7 neighbours, official", "nine, official", "nine, own scale", "nine, neighbour table" },
                    { "class c = (c-1, c] %" }, false, 0, 100, 0.7, 1.3, "events / 1 % (#times 100 / N)", "nine / neighbours" );
        auto * nbz = norm( "h_cent_nb_off", 0, 20, 100 );
        auto * offz = norm( "h_cent_nine_off", 2, 24, 100 );
        auto * ownz = norm( "h_cent_nine_own", 1, 21, 100 );
        auto * nnz = norm( "h_cent_nine_nn", 3, 25, 100 );
        nbz -> GetXaxis() -> SetTitle( "centrality [%]" );
        ratio_plot( "cent_nine_methods_0_20", { nbz, offz, ownz, nnz },
                    { "7 neighbours, official", "nine, official", "nine, own scale", "nine, neighbour table" },
                    { "class c = (c-1, c] %" }, false, 0, 20, 0.5, 1.5, "events / 1 % (#times 100 / N)", "nine / neighbours" );
        auto * r118 = norm( "h_cent_r118_off", 0, 20, 100 );
        auto * nbo = norm( "h_cent_nb_off", 1, 21, 100 );
        auto * nbown = norm( "h_cent_nb_own", 2, 24, 100 );
        auto * r118own = norm( "h_cent_r118_own", 3, 25, 100 );
        r118 -> GetXaxis() -> SetTitle( "centrality [%]" );
        ratio_plot( "cent_closure", { r118, nbo, nbown, r118own },
                    { "118, official", "neighbours, official", "neighbours, own (leave-one-out)", "118, own" },
                    { "method closure" }, false, 0, 100, 0.7, 1.3, "events / 1 % (#times 100 / N)", "/ 118 official" );
    }
    // 3. per-run centrality of the nine, own scale
    {
        auto * c = new TCanvas( "c_cent_nine_per_run_own", "", 500, 500 );
        auto * fr = c -> DrawFrame( 0, 0.4, 100, 2.6 );
        fr -> GetXaxis() -> SetTitle( "centrality [%]" ); fr -> GetYaxis() -> SetTitle( "events / 1 % (#times 100 / N)" );
        auto * lg = new TLegend( 0.45, 0.52, 0.93, 0.74 );
        lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextSize( 0.03 ); lg -> SetNColumns( 2 );
        const std::vector< int > runs = { 54677, 54684, 54689, 54693, 54697, 54754, 54768, 54794, 54798 };
        const std::vector< int > cols = { kBlack, kAzure + 2, kRed + 1, kGreen + 3, kViolet - 1, kOrange + 7, kCyan + 2, kMagenta + 1, kGray + 2 };
        for( size_t i = 0; i < runs.size(); i++ )
        {
            auto * h = static_cast< TH1D * >( get( Form( "h_cent_own_%d", runs[ i ] ) ) -> Clone() );
            h -> Rebin( 5 );
            if( h -> Integral() > 0 ) { h -> Scale( 20.0 / h -> Integral() );
}
            h -> SetLineColor( cols[ i ] ); h -> SetMarkerColor( cols[ i ] ); h -> SetMarkerStyle( 20 ); h -> SetMarkerSize( 0.7 );
            h -> Draw( "PE SAME" );
            lg -> AddEntry( h, Form( "%d", runs[ i ] ), "pe" );
        }
        auto * one = new TLine( 0, 1, 100, 1 ); one -> SetLineStyle( 2 ); one -> SetLineColor( kGray + 2 ); one -> Draw();
        lg -> Draw();
        label( 0.19, 0.88, { "nine runs, own scale, 5 % bins" } );
        save( c, "cent_nine_per_run_own" );
    }
    // 4. mean sum E_T versus centrality
    {
        std::vector< TH1D * > hs;
        const std::vector< std::string > n = { "p_sumet_r118_off", "p_sumet_nine_off", "p_sumet_nine_own", "p_sumet_nine_nn" };
        const std::vector< int > m = { 20, 24, 21, 25 };
        for( size_t i = 0; i < n.size(); i++ )
        {
            auto * p = static_cast< TProfile * >( f -> Get( n[ i ].c_str() ) );
            auto * h = p -> ProjectionX( ( n[ i ] + "_px" ).c_str() );
            style( h, i, m[ i ] );
            hs.push_back( h );
        }
        hs[ 0 ] -> GetXaxis() -> SetTitle( "centrality [%]" );
        ratio_plot( "sumet_vs_cent", hs, { "118, official", "nine, official", "nine, own scale", "nine, neighbour table" },
                    { "#Sigma E_{T} = EMCal + IHCal + OHCal" }, true, 0, 100, 0.85, 1.15, "#LT#Sigma E_{T}#GT [GeV]", "nine / 118" );
    }
    // 5. leading-jet events and pairs per MB event per class
    {
        const std::vector< std::string > what = { "nlead", "npair" };
        const std::vector< std::string > ytit = { "leading-jet events / MB event", "dijet pairs / MB event" };
        for( size_t w = 0; w < what.size(); w++ )
        {
            auto * c = new TCanvas( Form( "c_%s_per_mb", what[ w ].c_str() ), "", 500, 700 );
            auto * p1 = new TPad( "p1", "", 0, 0.30, 1, 1 );
            auto * p2 = new TPad( "p2", "", 0, 0, 1, 0.30 );
            p1 -> SetBottomMargin( 0.02 ); p2 -> SetTopMargin( 0.02 ); p2 -> SetBottomMargin( 0.35 );
            p1 -> Draw(); p2 -> Draw();
            const std::vector< std::string > keys = { "r118_off", "nb_off", "nine_off", "nine_own", "nine_nn" };
            const std::vector< std::string > legs = { "118, official", "neighbours, official", "nine, official", "nine, own scale", "nine, neighbour table" };
            const std::vector< int > m = { 20, 21, 24, 33, 25 };
            std::vector< TH1D * > hs;
            double ymax = 0;
            double ymin = 1;
            for( size_t i = 0; i < keys.size(); i++ )
            {
                auto * h = static_cast< TH1D * >( get( "h_" + what[ w ] + "_" + keys[ i ] ) -> Clone() );
                h -> Sumw2();
                h -> Divide( h, get( "h_nmb_" + keys[ i ] ), 1, 1, "B" );
                style( h, i, m[ i ] );
                // offset in x so that the points do not overlap
                auto * g = h;
                hs.push_back( g );
                for( int b = 1; b <= 4; b++ ) { if( h -> GetBinContent( b ) > 0 ) { ymax = std::max( ymax, h -> GetBinContent( b ) ); ymin = std::min( ymin, h -> GetBinContent( b ) ); } }
            }
            p1 -> cd(); p1 -> SetLogy();
            auto * fr = p1 -> DrawFrame( 0, ymin * 0.3, 4, ymax * 3000 );
            fr -> GetYaxis() -> SetTitle( ytit[ w ].c_str() ); fr -> GetXaxis() -> SetLabelSize( 0 );
            auto * lg = new TLegend( 0.45, 0.47, 0.93, 0.74 );
            lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextSize( 0.033 );
            std::vector< TGraphErrors * > gs;
            for( size_t i = 0; i < hs.size(); i++ )
            {
                auto * g = new TGraphErrors();
                for( int b = 1; b <= 4; b++ )
                {
                    g -> SetPoint( b - 1, b - 0.5 + 0.08 * ( i - 2.0 ), hs[ i ] -> GetBinContent( b ) );
                    g -> SetPointError( b - 1, 0, hs[ i ] -> GetBinError( b ) );
                }
                g -> SetLineColor( k_col[ i ] ); g -> SetMarkerColor( k_col[ i ] ); g -> SetMarkerStyle( m[ i ] );
                g -> Draw( "PE SAME" );
                lg -> AddEntry( g, legs[ i ].c_str(), "pe" );
                gs.push_back( g );
            }
            lg -> Draw();
            label( 0.19, 0.88, { w == 0 ? "p_{T,1} > 25 GeV, R = 0.3" : "30 < p_{T,1} < 62, p_{T,2} > 10 GeV, #Delta#phi > 7#pi/8" } );
            p1 -> RedrawAxis();
            p2 -> cd();
            double rlo = 0.7;
            double rhi = 1.3;
            if( !old_ratio )
            {
                for( size_t i = 1; i < hs.size(); i++ )
                {
                    for( int b = 1; b <= 4; b++ )
                    {
                        const double r0 = hs[ 0 ] -> GetBinContent( b );
                        if( !( r0 > 0 ) || !( hs[ i ] -> GetBinContent( b ) > 0 ) ) { continue; }
                        const double v = hs[ i ] -> GetBinContent( b ) / r0;
                        const double e = hs[ i ] -> GetBinError( b ) / r0;
                        rlo = std::min( rlo, std::floor( 10 * ( v - e ) - 0.5 ) / 10 );
                        rhi = std::max( rhi, std::ceil( 10 * ( v + e ) + 0.5 ) / 10 );
                    }
                }
                rlo = std::max( rlo, 0.0 );
            }
            auto * fr2 = p2 -> DrawFrame( 0, rlo, 4, rhi );
            fr2 -> GetYaxis() -> SetTitle( "/ 118" );
            fr2 -> GetXaxis() -> SetNdivisions( 4 );
            fr2 -> GetXaxis() -> SetLabelSize( 0 );
            fr2 -> GetYaxis() -> SetLabelSize( 0.09 ); fr2 -> GetYaxis() -> SetTitleSize( 0.10 ); fr2 -> GetYaxis() -> SetTitleOffset( 0.7 );
            fr2 -> GetYaxis() -> SetNdivisions( 505 );
            auto * one = new TLine( 0, 1, 4, 1 ); one -> SetLineStyle( 2 ); one -> SetLineColor( kGray + 2 ); one -> Draw();
            for( size_t i = 1; i < hs.size(); i++ )
            {
                auto * g = new TGraphErrors();
                for( int b = 1; b <= 4; b++ )
                {
                    const double r0 = hs[ 0 ] -> GetBinContent( b );
                    const double v = r0 > 0 ? hs[ i ] -> GetBinContent( b ) / r0 : 0;
                    g -> SetPoint( b - 1, b - 0.5 + 0.08 * ( i - 2.0 ), v );
                    g -> SetPointError( b - 1, 0, r0 > 0 ? hs[ i ] -> GetBinError( b ) / r0 : 0 );
                }
                g -> SetLineColor( k_col[ i ] ); g -> SetMarkerColor( k_col[ i ] ); g -> SetMarkerStyle( m[ i ] );
                g -> Draw( "PE SAME" );
            }
            TLatex t;
            t.SetTextSize( 0.10 ); t.SetTextAlign( 23 );
            const std::vector< std::string > cl = { "0-10 %", "10-30 %", "30-50 %", "50-90 %" };
            // class names below the ratio frame: 0.66 is 0.04 below the v1 frame (0.7-1.3); scale the offset with the range
            const double ylab = old_ratio ? 0.66 : rlo - 0.04 / 0.6 * ( rhi - rlo );
            for( int b = 0; b < 4; b++ ) { t.DrawLatex( b + 0.5, ylab, cl[ b ].c_str() );
}
            p2 -> RedrawAxis();
            save( c, what[ w ] + "_per_mb_event" );
        }
    }
    // 6. fitted scales per run
    {
        std::ifstream in( txtfile );
        std::string line;
        std::map< std::string, TGraphErrors * > g;
        for( const auto & k : { "118", "neighbour", "nine" } ) { g[ k ] = new TGraphErrors();
}
        while( std::getline( in, line ) )
        {
            if( line.empty() || line[ 0 ] == '#' ) { continue;
}
            std::istringstream ss( line );
            int r = 0;
            int ndf = 0;
            int nn = 0;
            std::string grp;
            double s = 0;
            double e = 0;
            double c2 = 0;
            ss >> r >> grp >> s >> e >> c2 >> ndf >> nn;
            auto * gg = g[ grp ];
            const int i = gg -> GetN();
            gg -> SetPoint( i, r, s );
            gg -> SetPointError( i, 0, e > 0 ? e : 0 );
        }
        auto * c = new TCanvas( "c_scale_per_run", "", 700, 500 );
        c -> SetLeftMargin( 0.14 );
        auto * fr = c -> DrawFrame( 53860, 0.94, 54980, 1.08 );
        fr -> GetXaxis() -> SetTitle( "run" ); fr -> GetYaxis() -> SetTitle( "s (Q relative to the 7 neighbours)" );
        fr -> GetXaxis() -> SetNdivisions( 505 );
        auto * one = new TLine( 53860, 1, 54980, 1 ); one -> SetLineStyle( 2 ); one -> SetLineColor( kGray + 2 ); one -> Draw();
        auto * lg = new TLegend( 0.18, 0.15, 0.55, 0.32 );
        lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextSize( 0.035 );
        const std::vector< std::string > k = { "118", "neighbour", "nine" };
        const std::vector< std::string > l = { "118 sample", "neighbours (leave-one-out)", "nine" };
        const std::vector< int > col = { kGray + 2, kAzure + 2, kRed + 1 };
        const std::vector< int > mk = { 24, 21, 20 };
        for( size_t i = 0; i < k.size(); i++ )
        {
            g[ k[ i ] ] -> SetMarkerColor( col[ i ] ); g[ k[ i ] ] -> SetLineColor( col[ i ] ); g[ k[ i ] ] -> SetMarkerStyle( mk[ i ] );
            g[ k[ i ] ] -> SetMarkerSize( 0.9 );
            g[ k[ i ] ] -> Draw( "PE SAME" );
            lg -> AddEntry( g[ k[ i ] ], l[ i ].c_str(), "pe" );
        }
        lg -> Draw();
        label( 0.17, 0.88, { "fit of the 0-60 % charge shape, 12 z bins" } );
        save( c, "scale_per_run" );
    }
    // 7. closure: own (leave-one-out) versus official class on the neighbours
    {
        auto * h = static_cast< TH2D * >( f -> Get( "h_closure_nb" ) );
        auto * c = new TCanvas( "c_closure_nb", "", 500, 500 );
        c -> SetRightMargin( 0.16 ); c -> SetLogz();
        h -> Draw( "COLZ" );
        label( 0.19, 0.88, { "neighbours" } );
        save( c, "closure_class_neighbours" );
    }
    return 0;
}

#endif
