// note_prelim_comp.C
// Appendix figures fig:prelimcomp (current unfolded x_J against the preliminary, sPH-CONF-JET-2025-05, and optionally the
// September result; lower panel current / preliminary) and fig:sysprelimcomp (relative systematic uncertainty per source of the
// current result against the total of the preliminary and of the September result), one PDF each per class.
// Inputs : the result file of note_sys_variations.C (note_xj_result.root: h_xj_cent<c>_range<r>, h_sys_*, h_stat_*, h_src_<SRC>_*);
//          the preliminary final_hists directory (results/preliminary/final_hists: final_hists_AA_cent_<c>_r03.root with
//          h_final_xj_unfold_range_<r>_iter_<i>, g_final_xj_systematics_range_<r>_iter_<i>);
//          optional September final_hists directory (septdir, "" = none), same layout.
// Outputs: <outdir>/xj_comp_to_prelim_AA_cent_<c>_r03_range_<r>.pdf, <outdir>/compare_systematics_AA_cent_<c>_r03_range_<r>.pdf.
// Choices: preliminary and September at the iteration index of their own result (refiter, default 1 = 2 iterations, both READMEs);
//          their relative systematic is the upper error of g_final_xj_systematics over the value (symmetric to < 1 %).
//          The preliminary file holds no per-source split, so only its total is compared.
//   root -l -b -q 'note_prelim_comp.C+("note_xj_result.root","results/preliminary/final_hists","out","results/september/final_hists")'
#ifndef _NOTE_PRELIM_COMP_C_
#define _NOTE_PRELIM_COMP_C_

#include <sPhenixStyle.C>

#include <TCanvas.h>
#include <TFile.h>
#include <TGraphAsymmErrors.h>
#include <TH1D.h>
#include <TH1F.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TSystem.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>
#include <vector>

int note_prelim_comp( const std::string & resfile = "plots/systematics/note_xj_result.root",
                      const std::string & prelimdir = "results/preliminary/final_hists",
                      const std::string & outdir = "plots/prelim_comp",
                      const std::string & septdir = "",
                      const int range = 1,
                      const int refiter = 1,
                      const std::string & status = "Internal" )
{
    SetsPhenixStyle();
    gStyle -> SetErrorX( 0 );
    auto * f = TFile::Open( resfile.c_str() );
    if ( !f || f -> IsZombie() )
    {
        std::cout << "note_prelim_comp - cannot open " << resfile << std::endl;
        return 1;
    }
    gSystem -> Exec( Form( "mkdir -p %s", outdir.c_str() ) );

    const int k_ce[5] = { 0, 10, 30, 50, 90 };
    const double k_xmin = 0.281;
    const std::vector< std::string > k_src = { "JES", "JER", "COMB", "PRIOR" };
    const std::vector< std::string > k_src_title = { "JES", "JER", "Combinatoric", "Prior" };
    const int k_col[4] = { kAzure + 2, kRed + 1, kGreen + 3, kViolet - 1 };

    // reference (preliminary or September): x_J histogram and relative total systematic (percent) per bin
    auto load_ref = [&]( const std::string & dir, int c, TH1D *& h, TH1D *& hs ) -> bool
    {
        h = nullptr;
        hs = nullptr;
        if ( dir.empty() )
        {
            return false;
        }
        auto * fr = TFile::Open( Form( "%s/final_hists_AA_cent_%d_r03.root", dir.c_str(), c ) );
        if ( !fr || fr -> IsZombie() )
        {
            std::cout << "note_prelim_comp - no final_hists for class " << c << " in " << dir << std::endl;
            return false;
        }
        auto * hh = dynamic_cast< TH1D * >( fr -> Get( Form( "h_final_xj_unfold_range_%d_iter_%d", range, refiter ) ) );
        auto * g = dynamic_cast< TGraphAsymmErrors * >( fr -> Get( Form( "g_final_xj_systematics_range_%d_iter_%d", range, refiter ) ) );
        if ( !hh || !g )
        {
            std::cout << "note_prelim_comp - missing histograms in " << dir << " class " << c << std::endl;
            return false;
        }
        h = dynamic_cast< TH1D * >( hh -> Clone( Form( "ref_%s_%d", dir.c_str(), c ) ) );
        h -> SetDirectory( nullptr );
        hs = dynamic_cast< TH1D * >( hh -> Clone( Form( "refs_%s_%d", dir.c_str(), c ) ) );
        hs -> SetDirectory( nullptr );
        hs -> Reset();
        for ( int b = 1; b <= h -> GetNbinsX(); ++b )
        {
            for ( int i = 0; i < g -> GetN(); ++i )
            {
                if ( std::fabs( g -> GetX()[i] - h -> GetBinCenter( b ) ) < 0.5 * h -> GetBinWidth( b ) && g -> GetY()[i] > 0 )
                {
                    hs -> SetBinContent( b, 100. * g -> GetEYhigh()[i] / g -> GetY()[i] );
                }
            }
        }
        fr -> Close();
        return true;
    };

    auto graphs = [&]( TH1D * h, TH1D * hs, int col, int mrk, double dx, TGraphAsymmErrors *& gst, TGraphAsymmErrors *& gsy )
    {
        gst = new TGraphAsymmErrors();
        gsy = new TGraphAsymmErrors();
        for ( int b = 1; b <= h -> GetNbinsX(); ++b )
        {
            const double x = h -> GetBinCenter( b ), y = h -> GetBinContent( b );
            if ( x < k_xmin || !( y > 0 ) )
            {
                continue;
            }
            const int k = gst -> GetN();
            const double sy = y * hs -> GetBinContent( b ) / 100.;
            gst -> SetPoint( k, x + dx, y );
            gst -> SetPointError( k, 0, 0, h -> GetBinError( b ), h -> GetBinError( b ) );
            gsy -> SetPoint( k, x + dx, y );
            gsy -> SetPointError( k, 0.012, 0.012, sy, sy );
        }
        gst -> SetMarkerStyle( mrk );
        gst -> SetMarkerColor( col );
        gst -> SetLineColor( col );
        gst -> SetLineWidth( 2 );
        gsy -> SetFillColorAlpha( col, 0.25 );
        gsy -> SetLineColor( col );
        gsy -> SetLineWidth( 1 );
    };

    auto labels = [&]( int c, double y0 )
    {
        TLatex l;
        l.SetNDC();
        l.SetTextSize( 0.050 );
        l.DrawLatex( 0.19, y0, Form( "#it{#bf{sPHENIX}} %s", status.c_str() ) );
        l.SetTextSize( 0.040 );
        l.DrawLatex( 0.19, y0 - 0.05, Form( "Au+Au #sqrt{s_{NN}} = 200 GeV, %d#minus%d%%", k_ce[c], k_ce[c + 1] ) );
        l.DrawLatex( 0.19, y0 - 0.10, "anti-#it{k}_{t} #it{R} = 0.3, 30.0 < #it{p}_{T,1} < 43.2 GeV" );
    };

    int nwritten = 0;
    for ( int c = 0; c < 4; ++c )
    {
        auto * h = dynamic_cast< TH1D * >( f -> Get( Form( "h_xj_cent%d_range%d", c, range ) ) );
        auto * hs = dynamic_cast< TH1D * >( f -> Get( Form( "h_sys_cent%d_range%d", c, range ) ) );
        auto * hst = dynamic_cast< TH1D * >( f -> Get( Form( "h_stat_cent%d_range%d", c, range ) ) );
        if ( !h || !hs || !hst )
        {
            std::cout << "note_prelim_comp - no result for class " << c << " in " << resfile << std::endl;
            continue;
        }
        TH1D * hp = nullptr, * hps = nullptr, * hse = nullptr, * hses = nullptr;
        if ( !load_ref( prelimdir, c, hp, hps ) )
        {
            return 1;
        }
        load_ref( septdir, c, hse, hses );

        // --- x_J comparison
        TGraphAsymmErrors * g0st, * g0sy, * g1st, * g1sy, * g2st = nullptr, * g2sy = nullptr;
        graphs( h, hs, kBlack, 20, 0, g0st, g0sy );
        graphs( hp, hps, kRed + 1, 24, 0.010, g1st, g1sy );
        if ( hse )
        {
            graphs( hse, hses, kAzure + 2, 25, -0.010, g2st, g2sy );
        }
        double ymax = 0;
        for ( auto * g : { g0sy, g1sy, g2sy } )
        {
            for ( int i = 0; g && i < g -> GetN(); ++i )
            {
                ymax = std::max( ymax, g -> GetY()[i] + g -> GetEYhigh()[i] );
            }
        }
        auto * cv = new TCanvas( Form( "c_prelim_comp_%d", c ), "", 500, 700 );
        auto * p1 = new TPad( "p1", "", 0, 0.30, 1, 1 );
        p1 -> SetBottomMargin( 0.02 );
        p1 -> Draw();
        auto * p2 = new TPad( "p2", "", 0, 0, 1, 0.30 );
        p2 -> SetTopMargin( 0.02 );
        p2 -> SetBottomMargin( 0.35 );
        p2 -> Draw();
        p1 -> cd();
        auto * fr = p1 -> DrawFrame( 0.25, 0, 1.0, 1.9 * ymax );
        fr -> GetXaxis() -> SetLabelSize( 0 );
        fr -> SetYTitle( "(1/#it{N}_{pair}) d#it{N}_{pair}/d#it{x}_{J}" );
        for ( auto * g : { g2sy, g1sy, g0sy } )
        {
            if ( g )
            {
                g -> Draw( "5 same" );
            }
        }
        for ( auto * g : { g2st, g1st, g0st } )
        {
            if ( g )
            {
                g -> Draw( "PZ same" );
            }
        }
        labels( c, 0.88 );
        auto * lg = new TLegend( 0.19, 0.56, 0.60, 0.72 );
        lg -> SetBorderSize( 0 );
        lg -> SetFillStyle( 0 );
        lg -> SetTextSize( 0.038 );
        lg -> AddEntry( g0st, "This analysis", "p" );
        lg -> AddEntry( g1st, "sPH-CONF-JET-2025-05", "p" );
        if ( g2st )
        {
            lg -> AddEntry( g2st, "September 2026", "p" );
        }
        lg -> Draw();
        p1 -> RedrawAxis();
        p2 -> cd();
        auto * fr2 = p2 -> DrawFrame( 0.25, 0, 1.0, 2.2 );
        fr2 -> SetXTitle( "#it{x}_{J}" );
        fr2 -> SetYTitle( "This / prelim." );
        fr2 -> GetYaxis() -> SetNdivisions( 505 );
        fr2 -> GetXaxis() -> SetLabelSize( 0.11 );
        fr2 -> GetXaxis() -> SetTitleSize( 0.12 );
        fr2 -> GetYaxis() -> SetLabelSize( 0.11 );
        fr2 -> GetYaxis() -> SetTitleSize( 0.10 );
        fr2 -> GetYaxis() -> SetTitleOffset( 0.75 );
        fr2 -> GetXaxis() -> SetTitleOffset( 1.2 );
        // ratio: statistical error of the current result only; band = the two systematics in quadrature
        auto * grs = new TGraphAsymmErrors();
        auto * grsy = new TGraphAsymmErrors();
        for ( int b = 1; b <= h -> GetNbinsX(); ++b )
        {
            const double x = h -> GetBinCenter( b ), y = h -> GetBinContent( b ), yp = hp -> GetBinContent( b );
            if ( x < k_xmin || !( y > 0 ) || !( yp > 0 ) )
            {
                continue;
            }
            const int k = grs -> GetN();
            const double r = y / yp;
            const double sr = r * std::hypot( hs -> GetBinContent( b ), hps -> GetBinContent( b ) ) / 100.;
            grs -> SetPoint( k, x, r );
            grs -> SetPointError( k, 0, 0, r * h -> GetBinError( b ) / y, r * h -> GetBinError( b ) / y );
            grsy -> SetPoint( k, x, r );
            grsy -> SetPointError( k, 0.012, 0.012, sr, sr );
        }
        grsy -> SetFillColorAlpha( kGray + 1, 0.5 );
        grsy -> SetLineColor( kGray + 2 );
        grsy -> Draw( "5 same" );
        grs -> SetMarkerStyle( 20 );
        grs -> Draw( "PZ same" );
        TLine one( 0.25, 1, 1.0, 1 );
        one.SetLineStyle( 2 );
        one.SetLineColor( kGray + 2 );
        one.Draw();
        p2 -> RedrawAxis();
        std::string out = Form( "%s/xj_comp_to_prelim_AA_cent_%d_r03_range_%d.pdf", outdir.c_str(), c, range );
        cv -> SaveAs( out.c_str() );
        std::cout << "Wrote " << out << std::endl;

        // --- systematics comparison (percent)
        auto mk = [&]( TH1D * src, const char * name ) -> TH1D *
        {
            auto * r = dynamic_cast< TH1D * >( src -> Clone( name ) );
            r -> SetDirectory( nullptr );
            for ( int b = 1; b <= r -> GetNbinsX(); ++b )
            {
                if ( r -> GetBinCenter( b ) < k_xmin )
                {
                    r -> SetBinContent( b, -1 );
                }
                r -> SetBinError( b, 0 );
            }
            return r;
        };
        std::vector< TH1D * > hsrc;
        double smax = 0;
        for ( size_t k = 0; k < k_src.size(); ++k )
        {
            auto * x = dynamic_cast< TH1D * >( f -> Get( Form( "h_src_%s_cent%d_range%d", k_src[k].c_str(), c, range ) ) );
            if ( !x )
            {
                hsrc.push_back( nullptr );
                continue;
            }
            auto * r = mk( x, Form( "src_%zu_%d", k, c ) );
            r -> SetLineColor( k_col[k] );
            r -> SetLineWidth( 2 );
            hsrc.push_back( r );
            smax = std::max( smax, r -> GetMaximum() );
        }
        auto * htot = mk( hs, Form( "tot_%d", c ) );
        htot -> SetLineColor( kBlack );
        htot -> SetLineWidth( 4 );
        auto * hpt = mk( hps, Form( "ptot_%d", c ) );
        hpt -> SetLineColor( kRed + 1 );
        hpt -> SetLineStyle( 2 );
        hpt -> SetLineWidth( 3 );
        TH1D * hst2 = hses ? mk( hses, Form( "stot_%d", c ) ) : nullptr;
        if ( hst2 )
        {
            hst2 -> SetLineColor( kAzure + 2 );
            hst2 -> SetLineStyle( 3 );
            hst2 -> SetLineWidth( 3 );
        }
        for ( auto * x : { htot, hpt, hst2 } )
        {
            if ( x )
            {
                smax = std::max( smax, x -> GetMaximum() );
            }
        }
        const bool logy = smax > 60;
        auto * cs = new TCanvas( Form( "c_sys_comp_%d", c ), "", 500, 500 );
        if ( logy )
        {
            cs -> SetLogy();
        }
        auto * frs = cs -> DrawFrame( 0.25, logy ? 0.3 : 0, 1.0, logy ? smax * 3000 : 2.4 * smax );
        frs -> SetXTitle( "#it{x}_{J}" );
        frs -> SetYTitle( "Relative systematic uncertainty [%]" );
        for ( auto * x : hsrc )
        {
            if ( x )
            {
                x -> Draw( "HIST same" );
            }
        }
        htot -> Draw( "HIST same" );
        hpt -> Draw( "HIST same" );
        if ( hst2 )
        {
            hst2 -> Draw( "HIST same" );
        }
        labels( c, 0.88 );
        auto * ls = new TLegend( 0.19, 0.50, 0.85, 0.72 );
        ls -> SetBorderSize( 0 );
        ls -> SetFillStyle( 0 );
        ls -> SetTextSize( 0.034 );
        ls -> SetNColumns( 2 );
        for ( size_t k = 0; k < hsrc.size(); ++k )
        {
            if ( hsrc[k] )
            {
                ls -> AddEntry( hsrc[k], k_src_title[k].c_str(), "l" );
            }
        }
        ls -> AddEntry( htot, "Total (this analysis)", "l" );
        ls -> AddEntry( hpt, "Total (sPH-CONF-JET-2025-05)", "l" );
        if ( hst2 )
        {
            ls -> AddEntry( hst2, "Total (September)", "l" );
        }
        ls -> Draw();
        cs -> RedrawAxis();
        out = Form( "%s/compare_systematics_AA_cent_%d_r03_range_%d.pdf", outdir.c_str(), c, range );
        cs -> SaveAs( out.c_str() );
        std::cout << "Wrote " << out << std::endl;
        nwritten += 2;
    }
    return nwritten > 0 ? 0 : 1;
}

#endif
