// overview_plots_lead26_v2.C (ppg14 lead 26, 2026-12-15; v2 = v1 with more head room so that no legend or label lies on the points (Tanner, 12-15), shorter legend entries; Tanner's order of 12-15 for the full analysis overview deck).
// Comparison figures that did not exist:
//   xj_compare_cent<c>.pdf   final x_J (2 / 2 / 2 / 2, stat bars + sys boxes) with the September result and the preliminary result
//   mean_compare.pdf         <x_J> against class for the three results and our p+p (same bins, x_J > 0.28, for all)
//   pp_compare.pdf           our p+p (D. Lis's trees through this chain) against the September and the preliminary p+p
//   sys_source_cent<c>.pdf   relative systematic uncertainty per source and side: final | September, preliminary total (only the
//                            total exists as a file for the preliminary result)
//   closure_<FULL|HALF>_cent<c>.pdf  unfolded simulation against its truth with the ratio (closure_lead26_v1.sh outputs)
//   xj_hybrid_cent0.pdf      final 0-10 % with the Hybrid curves of the September model file (XJ_YIELDS.root)
//   jer_added.pdf            smearing added to the simulation against truth pT: flat term (+) UE term x k_cal / pT per class
// Inputs: window_sys_v2.C output of the final result; results/{september,preliminary}/final_hists; September per-source files;
// the preliminary totals are read in place from D. Lis's area (read only, nothing copied); p+p x_J from the text table of
// fiveidx_unfold_compare_v3.C. September per-source files hold varied / nominal; per side here: up = max(0, d+, d-),
// down = max(0, -d+, -d-), the form of the final result. Result iteration index 1 for September and preliminary.
// Run interpreted from $DIJET_ANA with macros/analysis/unfolding in ROOT_INCLUDE_PATH:
//   root -l -b -q 'macros/analysis/crosschecks/overview_plots_lead26_v2.C("<outdir>","<12-15 sys/A1_scaled_perbin_w30.root>","<config>","<closure dir>","<p+p compare.txt>","<preliminary uncertainties dir>")'
#ifndef _OVERVIEW_PLOTS_LEAD26_V2_C_
#define _OVERVIEW_PLOTS_LEAD26_V2_C_

#include "read_binning.h"
#include "histo_opps.h"

#include <sPhenixStyle.C>

#include <TBox.h>
#include <TCanvas.h>
#include <TF1.h>
#include <TFile.h>
#include <TGraphAsymmErrors.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TParameter.h>
#include <TSystem.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

int overview_plots_lead26_v2( const std::string & outdir = "plots",
                              const std::string & finalfile = "",
                              const std::string & config = "",
                              const std::string & closuredir = "",
                              const std::string & pptable = "",
                              const std::string & prelimsys = "" )
{
    SetsPhenixStyle();
    gSystem -> Exec( Form( "mkdir -p %s", outdir.c_str() ) );
    auto * ff = TFile::Open( finalfile.c_str() ); if ( !ff || ff -> IsZombie() ) { std::cout << "cannot open " << finalfile << std::endl; return 1; }
    const char * k_cls[4] = { "0-10%", "10-30%", "30-50%", "50-90%" }; const double k_xmin = 0.281;
    const int k_col_sep = kRed + 1, k_col_pre = kGreen + 3, k_col_fin = kBlack;
    int id = 0;
    auto get = [&]( const std::string & file, const std::string & name ) -> TObject *
    {
        auto * f = TFile::Open( file.c_str() ); if ( !f || f -> IsZombie() ) { std::cout << "missing " << file << std::endl; return nullptr; }
        auto * o = f -> Get( name.c_str() ); if ( !o ) { std::cout << "missing " << name << " in " << file << std::endl; return nullptr; }
        if ( o -> InheritsFrom( "TH1" ) ) { ( (TH1 *) o ) -> SetDirectory( 0 ); f -> Close(); }
        return o;
    };
    auto par = [&]( const char * n ) { auto * p = (TParameter< double > *) ff -> Get( n ); return p ? p -> GetVal() : 0.0; };
    auto head = [&]( const std::string & l2, const std::string & l3 = "", double x = 0.20 )
    {
        TLatex l; l.SetNDC(); l.SetTextFont( 42 ); l.SetTextSize( 0.05 ); l.DrawLatex( x, 0.88, "#it{#bf{sPHENIX}} Internal" );
        l.SetTextSize( 0.036 ); l.DrawLatex( x, 0.83, l2.c_str() ); l.DrawLatex( x, 0.785, "anti-k_{t} R = 0.3, 30.0 < p_{T,1} < 43.2 GeV" );
        if ( !l3.empty() ) l.DrawLatex( x, 0.74, l3.c_str() );
    };
    // points of a histogram above k_xmin, shifted by dx; mean and its uncorrelated stat error
    auto points = [&]( TH1 * h, double dx, int col, int mk ) -> TGraphAsymmErrors *
    {
        auto * g = new TGraphAsymmErrors();
        for ( int b = 1; b <= h -> GetNbinsX(); ++b )
        {
            if ( h -> GetBinCenter( b ) < k_xmin || h -> GetBinContent( b ) <= 0 ) continue;
            const int n = g -> GetN(); g -> SetPoint( n, h -> GetBinCenter( b ) + dx, h -> GetBinContent( b ) ); g -> SetPointError( n, 0, 0, h -> GetBinError( b ), h -> GetBinError( b ) );
        }
        g -> SetMarkerStyle( mk ); g -> SetMarkerColor( col ); g -> SetLineColor( col ); g -> SetLineWidth( 2 ); g -> SetMarkerSize( 1.1 ); return g;
    };
    auto mean = [&]( TH1 * h, double & err ) -> double
    {
        double sw = 0, sx = 0; for ( int b = 1; b <= h -> GetNbinsX(); ++b ) { if ( h -> GetBinCenter( b ) < k_xmin ) continue; const double w = h -> GetBinContent( b ) * h -> GetBinWidth( b ); sw += w; sx += w * h -> GetBinCenter( b ); }
        const double m = sw > 0 ? sx / sw : 0; double v = 0;
        for ( int b = 1; b <= h -> GetNbinsX(); ++b ) { if ( h -> GetBinCenter( b ) < k_xmin ) continue; const double d = ( h -> GetBinCenter( b ) - m ) * h -> GetBinError( b ) * h -> GetBinWidth( b ) / ( sw > 0 ? sw : 1 ); v += d * d; }
        err = std::sqrt( v ); return m;
    };
    auto boxes = [&]( TGraphAsymmErrors * gs, double dx, double hw, int col, bool fill ) -> TBox *
    {
        TBox * last = nullptr;
        for ( int k = 0; k < gs -> GetN(); ++k )
        {
            if ( gs -> GetPointX( k ) < k_xmin || gs -> GetPointY( k ) <= 0 ) continue;
            auto * bx = new TBox( gs -> GetPointX( k ) + dx - hw, gs -> GetPointY( k ) - gs -> GetErrorYlow( k ), gs -> GetPointX( k ) + dx + hw, gs -> GetPointY( k ) + gs -> GetErrorYhigh( k ) );
            if ( fill ) bx -> SetFillColorAlpha( col, 0.30 ); else bx -> SetFillStyle( 0 );
            bx -> SetLineColor( col ); bx -> Draw( "l" ); last = bx;
        }
        return last;
    };
    std::ofstream txt( outdir + "/overview_numbers.txt" );
    txt << "# overview_plots_lead26_v2.C: <x_J> over the bins above x_J = 0.28 (bin centres), stat error uncorrelated between bins" << std::endl;

    // ---- final against September and preliminary, per class; <x_J> against class
    double m_fin[4], e_fin[4], m_sep[4], e_sep[4], m_pre[4], e_pre[4];
    for ( int c = 0; c < 4; ++c )
    {
        auto * h = (TH1D *) ff -> Get( Form( "h_xj_cent%d", c ) ); auto * gs = (TGraphAsymmErrors *) ff -> Get( Form( "g_sys_cent%d", c ) ); if ( !h || !gs ) return 1;
        TH1 * hs = (TH1 *) get( Form( "results/september/final_hists/final_hists_AA_cent_%d_r03.root", c ), "h_final_xj_unfold_range_1_iter_1" );
        TH1 * hp = (TH1 *) get( Form( "results/preliminary/final_hists/final_hists_AA_cent_%d_r03.root", c ), "h_final_xj_unfold_range_1_iter_1" );
        auto * gss = (TGraphAsymmErrors *) get( Form( "results/september/final_hists/final_hists_AA_cent_%d_r03.root", c ), "g_final_xj_systematics_range_1_iter_1" );
        auto * gsp = (TGraphAsymmErrors *) get( Form( "results/preliminary/final_hists/final_hists_AA_cent_%d_r03.root", c ), "g_final_xj_systematics_range_1_iter_1" );
        if ( !hs || !hp || !gss || !gsp ) return 1;
        m_fin[c] = mean( h, e_fin[c] ); m_sep[c] = mean( hs, e_sep[c] ); m_pre[c] = mean( hp, e_pre[c] );
        txt << "class " << k_cls[c] << " <x_J> final " << m_fin[c] << " (file " << par( Form( "mean_cent%d", c ) ) << ") September " << m_sep[c] << " +- " << e_sep[c] << " preliminary " << m_pre[c] << " +- " << e_pre[c] << std::endl;
        auto * cv = new TCanvas( Form( "c_xj_compare_%d", c ), "", 500, 500 );
        double ymax = 0; for ( TH1 * hh : { (TH1 *) h, hs, hp } ) for ( int b = 1; b <= hh -> GetNbinsX(); ++b ) if ( hh -> GetBinCenter( b ) > k_xmin ) ymax = std::max( ymax, hh -> GetBinContent( b ) );
        auto * fr = cv -> DrawFrame( 0.25, 0, 1.0, 2.9 * ymax, ";x_{J};(1/#it{N}_{pair}) d#it{N}_{pair}/d#it{x}_{J}" ); fr -> GetXaxis() -> SetNdivisions( 505 );
        boxes( gsp, -0.012, 0.010, k_col_pre, false ); boxes( gss, 0.012, 0.010, k_col_sep, false ); auto * bl = boxes( gs, 0.0, 0.016, kAzure + 2, true );
        auto * gp = points( hp, -0.012, k_col_pre, 24 ); auto * gse = points( hs, 0.012, k_col_sep, 25 ); auto * gf = points( h, 0.0, k_col_fin, 20 );
        gp -> Draw( "P same" ); gse -> Draw( "P same" ); gf -> Draw( "P same" );
        head( Form( "Au+Au #sqrt{s_{NN}} = 200 GeV, %s", k_cls[c] ) );
        auto * lg = new TLegend( 0.20, 0.56, 0.80, 0.73 ); lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextSize( 0.030 );
        lg -> AddEntry( gf, Form( "final, #LTx_{J}#GT = %.3f", m_fin[c] ), "pe" ); if ( bl ) lg -> AddEntry( bl, "sys. uncertainty (boxes, all)", "f" );
        lg -> AddEntry( gse, Form( "September, #LTx_{J}#GT = %.3f", m_sep[c] ), "pe" ); lg -> AddEntry( gp, Form( "preliminary (CONF-JET-2025-05), %.3f", m_pre[c] ), "pe" ); lg -> Draw();
        cv -> RedrawAxis(); cv -> SaveAs( Form( "%s/xj_compare_cent%d.pdf", outdir.c_str(), c ) ); std::cout << "Wrote " << outdir << "/xj_compare_cent" << c << ".pdf" << std::endl;
    }

    // ---- p+p: ours from the text table, September, preliminary
    TH1 * hpp_s = (TH1 *) get( "results/september/final_hists/final_hists_AA_cent_0_r03.root", "h_final_xj_pp_unfold_range_1_iter_1" );
    TH1 * hpp_p = (TH1 *) get( "results/preliminary/final_hists/final_hists_AA_cent_0_r03.root", "h_final_xj_pp_unfold_range_1_iter_1" );
    auto * gpp_s = (TGraphAsymmErrors *) get( "results/september/final_hists/final_hists_AA_cent_0_r03.root", "g_final_xj_pp_systematics_range_1_iter_1" );
    auto * gpp_p = (TGraphAsymmErrors *) get( "results/preliminary/final_hists/final_hists_AA_cent_0_r03.root", "g_final_xj_pp_systematics_range_1_iter_1" );
    auto * hfin0 = (TH1D *) ff -> Get( "h_xj_cent0" ); TH1D * hpp_o = (TH1D *) hfin0 -> Clone( "hpp_ours" ); hpp_o -> Reset();
    {
        std::ifstream in( pptable ); std::string line; bool done = false;
        while ( std::getline( in, line ) && !done )
        {
            if ( line.find( "| p+p |" ) == std::string::npos ) continue;
            const size_t p0 = line.find( "xJ:" ); if ( p0 == std::string::npos ) continue; std::istringstream ss( line.substr( p0 + 3 ) ); std::string a, v;
            while ( ss >> a >> v ) { double lo = 0, y = 0, e = 0; if ( sscanf( a.c_str(), "[%lf]", &lo ) != 1 || sscanf( v.c_str(), "%lf+-%lf", &y, &e ) != 2 ) continue; const int b = hpp_o -> FindBin( lo + 0.01 ); hpp_o -> SetBinContent( b, y ); hpp_o -> SetBinError( b, e ); }
            done = true;
        }
    }
    double m_ppo = 0, e_ppo = 0, m_pps = 0, e_pps = 0, m_ppp = 0, e_ppp = 0;
    if ( hpp_s && hpp_p && gpp_s && gpp_p )
    {
        m_ppo = mean( hpp_o, e_ppo ); m_pps = mean( hpp_s, e_pps ); m_ppp = mean( hpp_p, e_ppp );
        txt << "p+p <x_J> ours " << m_ppo << " +- " << e_ppo << " (integral " << hpp_o -> Integral( "width" ) << ") September " << m_pps << " +- " << e_pps << " preliminary " << m_ppp << " +- " << e_ppp << std::endl;
        auto * cv = new TCanvas( "c_pp_compare", "", 500, 700 );
        auto * p1 = new TPad( "p1", "", 0, 0.30, 1, 1 ); p1 -> SetBottomMargin( 0.02 ); p1 -> Draw(); auto * p2 = new TPad( "p2", "", 0, 0, 1, 0.30 ); p2 -> SetTopMargin( 0.02 ); p2 -> SetBottomMargin( 0.35 ); p2 -> Draw();
        p1 -> cd(); auto * fr = p1 -> DrawFrame( 0.25, 0, 1.0, 6.6, ";x_{J};(1/#it{N}_{pair}) d#it{N}_{pair}/d#it{x}_{J}" ); fr -> GetXaxis() -> SetLabelSize( 0 ); fr -> GetXaxis() -> SetNdivisions( 505 );
        boxes( gpp_p, -0.012, 0.010, k_col_pre, false ); boxes( gpp_s, 0.012, 0.010, k_col_sep, false );
        auto * g1 = points( hpp_p, -0.012, k_col_pre, 24 ); auto * g2 = points( hpp_s, 0.012, k_col_sep, 25 ); auto * g0 = points( hpp_o, 0.0, k_col_fin, 20 ); g1 -> Draw( "P same" ); g2 -> Draw( "P same" ); g0 -> Draw( "P same" );
        head( "p+p #sqrt{s} = 200 GeV", "", 0.20 );
        auto * lg = new TLegend( 0.20, 0.58, 0.93, 0.76 ); lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextSize( 0.032 );
        lg -> AddEntry( g0, Form( "this chain (stat. only), %.3f", m_ppo ), "pe" ); lg -> AddEntry( g2, Form( "September p+p, %.3f", m_pps ), "pe" ); lg -> AddEntry( g1, Form( "preliminary p+p, %.3f", m_ppp ), "pe" ); lg -> Draw();
        p2 -> cd(); auto * fr2 = p2 -> DrawFrame( 0.25, 0.5, 1.0, 1.5, ";x_{J};ratio to this chain" ); fr2 -> GetXaxis() -> SetNdivisions( 505 ); fr2 -> GetYaxis() -> SetNdivisions( 505 );
        fr2 -> GetXaxis() -> SetLabelSize( 0.11 ); fr2 -> GetXaxis() -> SetTitleSize( 0.12 ); fr2 -> GetYaxis() -> SetLabelSize( 0.10 ); fr2 -> GetYaxis() -> SetTitleSize( 0.10 ); fr2 -> GetYaxis() -> SetTitleOffset( 0.7 );
        auto * un = new TLine( 0.25, 1, 1.0, 1 ); un -> SetLineStyle( 2 ); un -> SetLineColor( kGray + 2 ); un -> Draw();
        for ( int k = 0; k < 2; ++k )
        {
            TH1 * hh = k == 0 ? hpp_p : hpp_s; auto * gr = new TGraphErrors();
            for ( int b = 1; b <= hh -> GetNbinsX(); ++b ) { const double o = hpp_o -> GetBinContent( b ); if ( hh -> GetBinCenter( b ) < k_xmin || o <= 0 ) continue; const int n = gr -> GetN(); gr -> SetPoint( n, hh -> GetBinCenter( b ) + ( k == 0 ? -0.012 : 0.012 ), hh -> GetBinContent( b ) / o ); gr -> SetPointError( n, 0, hh -> GetBinError( b ) / o ); }
            gr -> SetMarkerStyle( k == 0 ? 24 : 25 ); gr -> SetMarkerColor( k == 0 ? k_col_pre : k_col_sep ); gr -> SetLineColor( k == 0 ? k_col_pre : k_col_sep ); gr -> Draw( "P same" );
        }
        cv -> SaveAs( Form( "%s/pp_compare.pdf", outdir.c_str() ) ); std::cout << "Wrote " << outdir << "/pp_compare.pdf" << std::endl;
    }

    // ---- <x_J> against class
    {
        auto * cv = new TCanvas( "c_mean_compare", "", 500, 500 ); auto * fr = cv -> DrawFrame( -0.5, 0.50, 4.5, 1.25, ";;#LTx_{J}#GT (x_{J} > 0.28)" );
        const char * lab[5] = { "0-10%", "10-30%", "30-50%", "50-90%", "p+p" }; fr -> GetXaxis() -> SetNdivisions( 5 ); fr -> GetXaxis() -> SetLabelSize( 0 );
        TLatex tl; tl.SetTextFont( 42 ); tl.SetTextSize( 0.04 ); tl.SetTextAlign( 23 ); for ( int i = 0; i < 5; ++i ) tl.DrawLatex( i, 0.49, lab[i] );
        auto * gf = new TGraphAsymmErrors(), * gfs = new TGraphAsymmErrors(); auto * gs = new TGraphErrors(), * gp = new TGraphErrors();
        for ( int c = 0; c < 4; ++c )
        {
            const double m = par( Form( "mean_cent%d", c ) ), st = par( Form( "mean_stat_cent%d", c ) );
            gf -> SetPoint( c, c, m ); gf -> SetPointError( c, 0, 0, st, st ); gfs -> SetPoint( c, c, m ); gfs -> SetPointError( c, 0.12, 0.12, par( Form( "mean_sysdn_cent%d", c ) ), par( Form( "mean_sysup_cent%d", c ) ) );
            gs -> SetPoint( c, c + 0.2, m_sep[c] ); gs -> SetPointError( c, 0, e_sep[c] ); gp -> SetPoint( c, c - 0.2, m_pre[c] ); gp -> SetPointError( c, 0, e_pre[c] );
        }
        gf -> SetPoint( 4, 4, m_ppo ); gf -> SetPointError( 4, 0, 0, e_ppo, e_ppo ); gs -> SetPoint( 4, 4.2, m_pps ); gs -> SetPointError( 4, 0, e_pps ); gp -> SetPoint( 4, 3.8, m_ppp ); gp -> SetPointError( 4, 0, e_ppp );
        gfs -> SetFillColorAlpha( kAzure + 2, 0.30 ); gfs -> SetLineColor( kAzure + 2 ); gfs -> Draw( "2 same" );
        gf -> SetMarkerStyle( 20 ); gf -> Draw( "P same" ); gs -> SetMarkerStyle( 25 ); gs -> SetMarkerColor( k_col_sep ); gs -> SetLineColor( k_col_sep ); gs -> Draw( "P same" ); gp -> SetMarkerStyle( 24 ); gp -> SetMarkerColor( k_col_pre ); gp -> SetLineColor( k_col_pre ); gp -> Draw( "P same" );
        head( "Au+Au #sqrt{s_{NN}} = 200 GeV and p+p", "September, preliminary: stat. only" );
        auto * lg = new TLegend( 0.20, 0.57, 0.93, 0.71 ); lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextSize( 0.032 );
        lg -> AddEntry( gf, "final; p+p: this chain", "pe" ); lg -> AddEntry( gs, "September", "pe" ); lg -> AddEntry( gp, "preliminary (CONF-JET-2025-05)", "pe" ); lg -> Draw();
        cv -> SaveAs( Form( "%s/mean_compare.pdf", outdir.c_str() ) ); std::cout << "Wrote " << outdir << "/mean_compare.pdf" << std::endl;
    }

    // ---- systematics by source and side: final | September + preliminary total
    for ( int c = 0; c < 4; ++c )
    {
        auto * cv = new TCanvas( Form( "c_sys_source_%d", c ), "", 1000, 500 ); cv -> Divide( 2, 1, 0.001, 0.001 );
        const std::string sf = Form( "results/september/uncertainties/systematics_AA_cent_%d_r03.root", c ), pf = Form( "%s/systematics_AA_cent_%d_r03.root", prelimsys.c_str(), c );
        auto side = [&]( TH1 * a, TH1 * b, int sign, const char * n ) -> TH1D *
        {
            if ( !a ) return nullptr; TH1D * o = (TH1D *) a -> Clone( n ); o -> Reset(); o -> SetDirectory( 0 );
            for ( int i = 1; i <= o -> GetNbinsX(); ++i ) { if ( a -> GetBinContent( i ) <= 0 ) continue; const double d1 = a -> GetBinContent( i ) - 1, d2 = b ? b -> GetBinContent( i ) - 1 : -d1; o -> SetBinContent( i, sign * 100 * std::max( 0.0, std::max( sign * d1, sign * d2 ) ) ); }
            return o;
        };
        auto scaled = [&]( TH1 * a, double s, const char * n ) -> TH1D * { if ( !a ) return nullptr; TH1D * o = (TH1D *) a -> Clone( n ); o -> SetDirectory( 0 ); for ( int i = 1; i <= o -> GetNbinsX(); ++i ) { o -> SetBinContent( i, s * std::fabs( a -> GetBinContent( i ) ) ); o -> SetBinError( i, 0 ); } return o; };
        const char * src[4] = { "jes", "jer", "prior", "comb" }; const char * sname[4] = { "JES", "JER", "prior", "comb. subtraction" }; const int scol[4] = { kAzure + 2, kRed + 1, kGreen + 3, kViolet - 1 };
        for ( int pad = 1; pad <= 2; ++pad )
        {
            cv -> cd( pad ); gPad -> SetLeftMargin( 0.16 ); gPad -> SetRightMargin( 0.04 );
            auto * fr = gPad -> DrawFrame( 0.28, -110, 1.0, 290, ";x_{J};relative systematic uncertainty [%]" ); fr -> GetXaxis() -> SetNdivisions( 505 );
            auto * zl = new TLine( 0.28, 0, 1.0, 0 ); zl -> SetLineStyle( 2 ); zl -> SetLineColor( kGray + 2 ); zl -> Draw();
            auto * lg = new TLegend( 0.20, 0.60, 0.93, 0.78 ); lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextSize( 0.034 ); lg -> SetNColumns( 2 );
            for ( int s = 0; s < 4; ++s ) for ( int sg = 1; sg >= -1; sg -= 2 )
            {
                TH1D * h = nullptr; ++id;
                if ( pad == 1 )
                {
                    const std::string n = s < 2 ? Form( "h_rel_%s_%s_cent%d", src[s], sg > 0 ? "up" : "dn", c ) : Form( "h_rel_%s_cent%d", src[s], c );
                    h = scaled( (TH1 *) ff -> Get( n.c_str() ), sg, Form( "hs_%d", id ) );
                }
                else
                {
                    TH1 * a = nullptr, * b = nullptr;
                    if ( s == 0 ) { a = (TH1 *) get( sf, "h_sys_posJES_range_1_iter_1" ); b = (TH1 *) get( sf, "h_sys_negJES_range_1_iter_1" ); }
                    if ( s == 1 ) { a = (TH1 *) get( sf, "h_sys_posJER_range_1_iter_1" ); b = (TH1 *) get( sf, "h_sys_negJER_range_1_iter_1" ); }
                    if ( s == 2 ) a = (TH1 *) get( sf, "h_sys_PRIOR_range_1_iter_1" ); if ( s == 3 ) a = (TH1 *) get( sf, "h_sys_COMB_range_1_iter_1" );
                    if ( a && s >= 2 ) { h = (TH1D *) a -> Clone( Form( "hs_%d", id ) ); h -> SetDirectory( 0 ); for ( int i = 1; i <= h -> GetNbinsX(); ++i ) { h -> SetBinContent( i, a -> GetBinContent( i ) > 0 ? sg * 100 * std::fabs( a -> GetBinContent( i ) - 1 ) : 0 ); h -> SetBinError( i, 0 ); } }
                    else h = side( a, b, sg, Form( "hs_%d", id ) );
                }
                if ( !h ) continue; h -> SetMinimum( -1111 ); h -> SetMaximum( -1111 ); h -> SetLineColor( scol[s] ); h -> SetLineWidth( 2 ); h -> GetXaxis() -> SetRangeUser( 0.281, 0.999 ); h -> Draw( "hist same" ); if ( sg > 0 ) lg -> AddEntry( h, sname[s], "l" );
            }
            for ( int sg = 1; sg >= -1; sg -= 2 )
            {
                ++id; TH1D * ht = pad == 1 ? scaled( (TH1 *) ff -> Get( Form( "h_rel_tot_%s_cent%d", sg > 0 ? "up" : "dn", c ) ), sg, Form( "ht_%d", id ) ) : scaled( (TH1 *) get( sf, sg > 0 ? "h_total_sys_range_1_iter_1" : "h_total_sys_neg_range_1_iter_1" ), 100 * sg, Form( "ht_%d", id ) );
                if ( ht ) { ht -> SetMinimum( -1111 ); ht -> SetMaximum( -1111 ); ht -> SetLineColor( kBlack ); ht -> SetLineWidth( 3 ); ht -> GetXaxis() -> SetRangeUser( 0.281, 0.999 ); ht -> Draw( "hist same" ); if ( sg > 0 ) lg -> AddEntry( ht, "total", "l" ); }
                if ( pad == 2 )
                {
                    ++id; TH1D * hp = scaled( (TH1 *) get( pf, sg > 0 ? "h_total_sys_range_1_iter_1" : "h_total_sys_neg_range_1_iter_1" ), 100 * sg, Form( "hp_%d", id ) );
                    if ( hp ) { hp -> SetMinimum( -1111 ); hp -> SetMaximum( -1111 ); hp -> SetLineColor( kOrange + 7 ); hp -> SetLineWidth( 3 ); hp -> SetLineStyle( 7 ); hp -> GetXaxis() -> SetRangeUser( 0.281, 0.999 ); hp -> Draw( "hist same" ); if ( sg > 0 ) lg -> AddEntry( hp, "preliminary total", "l" ); }
                }
            }
            lg -> Draw();
            TLatex l; l.SetNDC(); l.SetTextFont( 42 ); l.SetTextSize( 0.05 ); l.DrawLatex( 0.20, 0.88, "#it{#bf{sPHENIX}} Internal" ); l.SetTextSize( 0.036 );
            l.DrawLatex( 0.20, 0.83, Form( "Au+Au %s, %s", k_cls[c], pad == 1 ? "final (2 / 2 / 2 / 2)" : "September; preliminary total only" ) ); l.DrawLatex( 0.20, 0.20, "up variations positive, down negative" );
            gPad -> RedrawAxis();
        }
        cv -> SaveAs( Form( "%s/sys_source_cent%d.pdf", outdir.c_str(), c ) ); std::cout << "Wrote " << outdir << "/sys_source_cent" << c << ".pdf" << std::endl;
    }

    // ---- closure: unfolded (index 1 = 2 iterations) against truth
    read_binning rb( config.c_str() ); const int nb = rb.get_nbins(); float fpt[64], fxj[64]; rb.get_pt_bins( fpt ); rb.get_xj_bins( fxj );
    std::vector< double > ptb( nb + 1 ), xjb( nb + 1 ); for ( int i = 0; i <= nb; ++i ) { ptb[i] = fpt[i]; xjb[i] = fxj[i]; }
    const int sub_bin = rb.get_measure_subleading_bin(), l0 = rb.get_measure_region( 1 ), l1 = rb.get_measure_region( 2 );
    auto get_xj = [&]( TFile * f, const char * hist ) -> TH1D *
    {
        TH1D * hf = (TH1D *) f -> Get( hist ); if ( !hf ) return nullptr; ++id;
        TH2D * h2 = new TH2D( Form( "h2_%d", id ), "", nb, ptb.data(), nb, ptb.data() ); h2 -> SetDirectory( 0 );
        for ( int ib = 0; ib < nb * nb; ++ib ) h2 -> SetBinContent( h2 -> GetBin( ib / nb + 1, ib % nb + 1 ), hf -> GetBinContent( ib + 1 ) );
        TH1D * hx = new TH1D( Form( "hx_%d", id ), "", nb, xjb.data() ); hx -> SetDirectory( 0 ); histo_opps::project_xj( h2, hx, nb, l0, l1, sub_bin, nb - 2 ); delete h2;
        double n = 0; for ( int b = 1; b <= nb; ++b ) n += hx -> GetBinContent( b );
        for ( int b = 1; b <= nb; ++b ) { hx -> SetBinContent( b, n > 0 ? hx -> GetBinContent( b ) / n / hx -> GetBinWidth( b ) : 0 ); hx -> SetBinError( b, 0 ); }
        return hx;
    };
    for ( const char * kind : { "FULL", "HALF" } ) for ( int c = 0; c < 4; ++c )
    {
        auto * f = TFile::Open( Form( "%s/cent%d/response_matrices/response_matrix_AA_cent_%d_r03_%s_nominal.root", closuredir.c_str(), c, c, kind ) ); if ( !f || f -> IsZombie() ) { std::cout << "no closure file " << kind << " " << c << std::endl; continue; }
        TH1D * ht = get_xj( f, "h_truth_flat_pt1pt2" ), * hu = get_xj( f, "h_flat_unfold_pt1pt2_1" ); if ( !ht || !hu ) { std::cout << "closure histograms missing " << kind << " " << c << std::endl; continue; }
        auto * cv = new TCanvas( Form( "c_closure_%s_%d", kind, c ), "", 500, 700 );
        auto * p1 = new TPad( "p1", "", 0, 0.30, 1, 1 ); p1 -> SetBottomMargin( 0.02 ); p1 -> Draw(); auto * p2 = new TPad( "p2", "", 0, 0, 1, 0.30 ); p2 -> SetTopMargin( 0.02 ); p2 -> SetBottomMargin( 0.35 ); p2 -> Draw();
        p1 -> cd(); double ymax = 0; for ( int b = 1; b <= nb; ++b ) if ( ht -> GetBinCenter( b ) > k_xmin ) ymax = std::max( ymax, std::max( ht -> GetBinContent( b ), hu -> GetBinContent( b ) ) );
        auto * fr = p1 -> DrawFrame( 0.25, 0, 1.0, 1.9 * ymax, ";x_{J};(1/#it{N}_{pair}) d#it{N}_{pair}/d#it{x}_{J}" ); fr -> GetXaxis() -> SetLabelSize( 0 ); fr -> GetXaxis() -> SetNdivisions( 505 );
        ht -> SetLineColor( kAzure + 2 ); ht -> SetFillColorAlpha( kAzure + 2, 0.35 ); ht -> GetXaxis() -> SetRangeUser( 0.281, 0.999 ); ht -> Draw( "hist same" );
        auto * gu = points( hu, 0.0, kBlack, 24 ); gu -> Draw( "P same" );
        head( Form( "PYTHIA 8 + HIJING / embedding, %s", k_cls[c] ), Form( "%s closure, 2 iterations", std::string( kind ) == "FULL" ? "full" : "half" ) );
        auto * lg = new TLegend( 0.20, 0.60, 0.93, 0.71 ); lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextSize( 0.036 ); lg -> AddEntry( ht, "truth", "f" ); lg -> AddEntry( gu, "unfolded simulation", "p" ); lg -> Draw();
        p2 -> cd(); auto * fr2 = p2 -> DrawFrame( 0.25, 0.7, 1.0, 1.3, ";x_{J};unfolded / truth" ); fr2 -> GetXaxis() -> SetNdivisions( 505 ); fr2 -> GetYaxis() -> SetNdivisions( 505 );
        fr2 -> GetXaxis() -> SetLabelSize( 0.11 ); fr2 -> GetXaxis() -> SetTitleSize( 0.12 ); fr2 -> GetYaxis() -> SetLabelSize( 0.10 ); fr2 -> GetYaxis() -> SetTitleSize( 0.10 ); fr2 -> GetYaxis() -> SetTitleOffset( 0.7 );
        auto * un = new TLine( 0.25, 1, 1.0, 1 ); un -> SetLineStyle( 2 ); un -> SetLineColor( kGray + 2 ); un -> Draw();
        auto * gr = new TGraph(); txt << "closure " << kind << " " << k_cls[c] << " unfolded / truth:";
        for ( int b = 1; b <= nb; ++b ) { const double t = ht -> GetBinContent( b ); if ( ht -> GetBinCenter( b ) < k_xmin || t <= 0 ) continue; gr -> SetPoint( gr -> GetN(), ht -> GetBinCenter( b ), hu -> GetBinContent( b ) / t ); txt << " " << Form( "%.3f", hu -> GetBinContent( b ) / t ); }
        txt << std::endl; gr -> SetMarkerStyle( 24 ); gr -> Draw( "P same" );
        cv -> SaveAs( Form( "%s/closure_%s_cent%d.pdf", outdir.c_str(), kind, c ) ); std::cout << "Wrote " << outdir << "/closure_" << kind << "_cent" << c << ".pdf" << std::endl; f -> Close();
    }

    // ---- smearing added to the simulation: flat 6.0 % of the truth pT (+) UE term x k_cal (A1_scaled, min bias, negatives set to 0)
    {
        const double ue[4] = { 0.000, 0.923, 0.558, 0.000 }, kcal = 1.3; const int col[4] = { kBlack, kAzure + 2, kRed + 1, kGreen + 3 }; const int sty[4] = { 1, 1, 1, 2 };
        auto * cv = new TCanvas( "c_jer_added", "", 500, 500 ); auto * fr = cv -> DrawFrame( 8, 0, 60, 0.26, ";p_{T}^{truth} [GeV];added smearing #sigma / p_{T}^{truth}" ); fr -> GetXaxis() -> SetNdivisions( 505 );
        auto * lg = new TLegend( 0.42, 0.50, 0.90, 0.72 ); lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextSize( 0.034 );
        for ( int c = 0; c < 4; ++c )
        {
            auto * fn = new TF1( Form( "f_jer_%d", c ), "sqrt( [0]*[0] + [1]*[1]/(x*x) )", 8, 60 ); fn -> SetParameters( 0.06, ue[c] * kcal ); fn -> SetLineColor( col[c] ); fn -> SetLineStyle( sty[c] ); fn -> SetLineWidth( c == 0 ? 4 : 2 ); fn -> Draw( "same" );
            lg -> AddEntry( fn, Form( "%s: UE term %.2f GeV", k_cls[c], ue[c] ), "l" );
        }
        for ( int k = 0; k < 2; ++k ) { auto * fv = new TF1( Form( "f_var_%d", k ), "[0]", 8, 60 ); fv -> SetParameter( 0, k == 0 ? 0.036 : 0.084 ); fv -> SetLineColor( kGray + 2 ); fv -> SetLineStyle( 2 ); fv -> SetLineWidth( 1 ); fv -> Draw( "same" ); if ( k == 0 ) lg -> AddEntry( fv, "flat term #pm 2.4 points", "l" ); }
        lg -> Draw();
        TLatex l; l.SetNDC(); l.SetTextFont( 42 ); l.SetTextSize( 0.05 ); l.DrawLatex( 0.20, 0.88, "#it{#bf{sPHENIX}} Simulation" ); l.SetTextSize( 0.036 );
        l.DrawLatex( 0.20, 0.83, "PYTHIA 8 in HIJING / embedding, anti-k_{t} R = 0.3" ); l.DrawLatex( 0.20, 0.785, "#sigma = 6.0% p_{T} #oplus 1.3 #times UE term" );
        cv -> SaveAs( Form( "%s/jer_added.pdf", outdir.c_str() ) ); std::cout << "Wrote " << outdir << "/jer_added.pdf" << std::endl;
    }
    // ---- 0-10 %: Hybrid curves of the September model file (XJ_YIELDS.root); the leading window they were made for is not documented
    {
        const std::string mf = "output/unfolding/inputs/model_truth/XJ_YIELDS.root"; auto * h = (TH1D *) ff -> Get( "h_xj_cent0" ); auto * gs = (TGraphAsymmErrors *) ff -> Get( "g_sys_cent0" );
        const char * mn[5] = { "vacuum_pp", "no_elastic_no_wake", "no_elastic_with_wake", "with_elastic_no_wake", "with_elastic_with_wake" };
        const char * ml[5] = { "Hybrid vacuum", "no elastic, no wake", "no elastic, wake", "elastic, no wake", "elastic, wake" }; const int mc[5] = { kGray + 2, kAzure + 2, kRed + 1, kGreen + 3, kViolet - 1 };
        auto * cv = new TCanvas( "c_xj_hybrid_0", "", 500, 500 ); auto * fr = cv -> DrawFrame( 0.25, 0, 1.0, 7.4, ";x_{J};(1/#it{N}_{pair}) d#it{N}_{pair}/d#it{x}_{J}" ); fr -> GetXaxis() -> SetNdivisions( 505 );
        auto * lg = new TLegend( 0.20, 0.50, 0.80, 0.73 ); lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextSize( 0.030 ); lg -> SetNColumns( 2 );
        for ( int k = 0; k < 5; ++k ) { TH1 * hm = (TH1 *) get( mf, mn[k] ); if ( !hm ) continue; hm -> SetMinimum( -1111 ); hm -> SetMaximum( -1111 ); hm -> SetLineColor( mc[k] ); hm -> SetLineWidth( 2 ); hm -> SetLineStyle( k == 0 ? 2 : 1 ); hm -> SetMarkerSize( 0 ); hm -> GetXaxis() -> SetRangeUser( 0.281, 0.999 ); hm -> Draw( "hist same" ); lg -> AddEntry( hm, ml[k], "l" ); }
        boxes( gs, 0.0, 0.016, kAzure + 2, true ); auto * gf = points( h, 0.0, kBlack, 20 ); gf -> Draw( "P same" ); lg -> AddEntry( gf, "final, 0-10%", "pe" ); lg -> Draw();
        head( "Au+Au #sqrt{s_{NN}} = 200 GeV, 0-10%", "Hybrid: September file, window not documented" );
        cv -> RedrawAxis(); cv -> SaveAs( Form( "%s/xj_hybrid_cent0.pdf", outdir.c_str() ) ); std::cout << "Wrote " << outdir << "/xj_hybrid_cent0.pdf" << std::endl;
    }
    txt.close(); std::cout << "Wrote " << outdir << "/overview_numbers.txt" << std::endl;
    return 0;
}

#endif
