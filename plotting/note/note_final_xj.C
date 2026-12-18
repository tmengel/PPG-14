// note_final_xj.C
// Note figures of Sec. "Results": fig:dxjdpair (unfolded (1/N_pair) dN_pair/dx_J per centrality class, statistical bars and
// systematic boxes, optional p+p reference) and fig:dxjdpairall (all four classes in one frame).
// Inputs : the result file of note_sys_variations.C (note_xj_result.root: h_xj_cent<c>_range<r> with statistical errors,
//          h_sys_cent<c>_range<r> relative total systematic in percent);
//          the binning config of the unfolding run (for the pT label);
//          optional p+p reference file (ppfile, "" = none) in the final_hists layout of results/preliminary or
//          results/september (h_final_xj_pp_unfold_range_<r>_iter_<i>, g_final_xj_pp_systematics_range_<r>_iter_<i>).
// Outputs: <outdir>/h_final_xj_unfolded_AA_cent_<c>_r03_range_<r>.pdf, <outdir>/h_final_xj_unfolded_AA_cent_all_r03_range_<r>.pdf.
// Choices: the p+p curve is NOT a result of this re-make (there is no new p+p unfolding); the legend names its source
//          (pplabel) so it cannot be mistaken for a current result. Points below x_J = 0.281 (empty after the pT,2 cut) are
//          not drawn.
//   root -l -b -q 'note_final_xj.C+("note_xj_result.root","binning_AA.config","out","",1)'
#ifndef _NOTE_FINAL_XJ_C_
#define _NOTE_FINAL_XJ_C_

#include <sPhenixStyle.C>

#include "read_binning.h"

#include <TBox.h>
#include <TCanvas.h>
#include <TFile.h>
#include <TGraphAsymmErrors.h>
#include <TH1D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TSystem.h>

#include <iostream>
#include <string>
#include <vector>

int note_final_xj( const std::string & resfile = "plots/systematics/note_xj_result.root",
                   const std::string & config = "archive/configs/unfolding_candidate13/emf_div/binning_AA.config",
                   const std::string & outdir = "plots/results",
                   const std::string & ppfile = "",
                   const int range = 1,
                   const int ppiter = 1,
                   const std::string & pplabel = "#it{p}+#it{p} (sPH-CONF-JET-2025-05)",
                   const std::string & status = "Internal" )
{
    SetsPhenixStyle();
    gStyle -> SetErrorX( 0 );
    auto * f = TFile::Open( resfile.c_str() );
    if ( !f || f -> IsZombie() )
    {
        std::cout << "note_final_xj - cannot open " << resfile << std::endl;
        return 1;
    }
    gSystem -> Exec( Form( "mkdir -p %s", outdir.c_str() ) );

    read_binning rb( config );
    float fpt[64];
    rb.get_pt_bins( fpt );
    const double pt0 = fpt[rb.get_measure_region( range )];
    const double pt1 = fpt[rb.get_measure_region( range + 1 )];
    const double pt2 = fpt[rb.get_measure_subleading_bin()];

    const int k_ncent = 4;
    const int k_ce[k_ncent + 1] = { 0, 10, 30, 50, 90 };
    const int k_col[k_ncent] = { kBlack, kAzure + 2, kRed + 1, kGreen + 3 };
    const int k_mrk[k_ncent] = { 20, 21, 33, 34 };
    const double k_xmin = 0.281;

    // p+p reference (optional)
    TH1D * hpp = nullptr;
    TGraphAsymmErrors * gpp = nullptr;
    if ( !ppfile.empty() )
    {
        auto * fp = TFile::Open( ppfile.c_str() );
        if ( fp && !fp -> IsZombie() )
        {
            hpp = dynamic_cast< TH1D * >( fp -> Get( Form( "h_final_xj_pp_unfold_range_%d_iter_%d", range, ppiter ) ) );
            gpp = dynamic_cast< TGraphAsymmErrors * >( fp -> Get( Form( "g_final_xj_pp_systematics_range_%d_iter_%d", range, ppiter ) ) );
        }
        if ( !hpp || !gpp )
        {
            std::cout << "note_final_xj - WARNING no p+p reference in " << ppfile << "; drawn without it" << std::endl;
            hpp = nullptr;
            gpp = nullptr;
        }
    }

    auto draw_labels = [&]( double x, double y, const char * cent )
    {
        TLatex l;
        l.SetNDC();
        l.SetTextFont( 42 );
        l.SetTextSize( 0.050 );
        l.DrawLatex( x, y, Form( "#it{#bf{sPHENIX}} %s", status.c_str() ) );
        l.SetTextSize( 0.040 );
        l.DrawLatex( x, y - 0.055, Form( "Au+Au #sqrt{s_{NN}} = 200 GeV%s", cent ) );
        l.DrawLatex( x, y - 0.105, "anti-#it{k}_{t} #it{R} = 0.3, unfolded" );
        l.DrawLatex( x, y - 0.155, Form( "%.1f < #it{p}_{T,1} < %.1f GeV, #it{p}_{T,2} > %.1f GeV", pt0, pt1, pt2 ) );
        l.SetTextSize( 0.032 );
        l.DrawLatex( x, y - 0.200, "Bars: statistical, boxes: systematic" );
    };

    // systematic boxes as a graph (half-width 40 % of the bin), statistical bars as a graph
    auto make_graphs = [&]( TH1D * h, TH1D * hs, int col, int mrk, double dx, TGraphAsymmErrors *& gst, TGraphAsymmErrors *& gsy )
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
            const double w = 0.4 * h -> GetBinWidth( b );
            const double sy = hs ? y * hs -> GetBinContent( b ) / 100. : 0;
            gst -> SetPoint( k, x + dx, y );
            gst -> SetPointError( k, 0, 0, h -> GetBinError( b ), h -> GetBinError( b ) );
            gsy -> SetPoint( k, x + dx, y );
            gsy -> SetPointError( k, w, w, sy, sy );
        }
        gst -> SetMarkerStyle( mrk );
        gst -> SetMarkerColor( col );
        gst -> SetLineColor( col );
        gst -> SetLineWidth( 2 );
        gsy -> SetFillColorAlpha( col, 0.25 );
        gsy -> SetLineColor( col );
        gsy -> SetLineWidth( 1 );
    };

    TGraphAsymmErrors * gpp_st = nullptr, * gpp_sy = nullptr;
    if ( hpp )
    {
        gpp_st = new TGraphAsymmErrors();
        gpp_sy = new TGraphAsymmErrors();
        for ( int b = 1; b <= hpp -> GetNbinsX(); ++b )
        {
            const double x = hpp -> GetBinCenter( b ), y = hpp -> GetBinContent( b );
            if ( x < k_xmin || !( y > 0 ) )
            {
                continue;
            }
            int ig = -1;
            for ( int i = 0; i < gpp -> GetN(); ++i )
            {
                if ( std::fabs( gpp -> GetX()[i] - x ) < 0.5 * hpp -> GetBinWidth( b ) )
                {
                    ig = i;
                }
            }
            const int k = gpp_st -> GetN();
            const double w = 0.4 * hpp -> GetBinWidth( b );
            gpp_st -> SetPoint( k, x, y );
            gpp_st -> SetPointError( k, 0, 0, hpp -> GetBinError( b ), hpp -> GetBinError( b ) );
            gpp_sy -> SetPoint( k, x, y );
            gpp_sy -> SetPointError( k, w, w, ig >= 0 ? gpp -> GetEYlow()[ig] : 0, ig >= 0 ? gpp -> GetEYhigh()[ig] : 0 );
        }
        gpp_st -> SetMarkerStyle( 24 );
        gpp_st -> SetMarkerColor( kGray + 2 );
        gpp_st -> SetLineColor( kGray + 2 );
        gpp_st -> SetLineWidth( 2 );
        gpp_sy -> SetFillColorAlpha( kGray + 1, 0.35 );
        gpp_sy -> SetLineColor( kGray + 2 );
        gpp_sy -> SetLineWidth( 1 );
    }

    std::vector< TGraphAsymmErrors * > vst( k_ncent, nullptr ), vsy( k_ncent, nullptr );
    double ymax_all = 0;
    for ( int c = 0; c < k_ncent; ++c )
    {
        auto * h = dynamic_cast< TH1D * >( f -> Get( Form( "h_xj_cent%d_range%d", c, range ) ) );
        auto * hs = dynamic_cast< TH1D * >( f -> Get( Form( "h_sys_cent%d_range%d", c, range ) ) );
        if ( !h || !hs )
        {
            std::cout << "note_final_xj - no h_xj / h_sys for class " << c << " in " << resfile << std::endl;
            continue;
        }
        make_graphs( h, hs, k_col[c], k_mrk[c], 0, vst[c], vsy[c] );
        double ymax = 0;
        for ( int i = 0; i < vsy[c] -> GetN(); ++i )
        {
            ymax = std::max( ymax, vsy[c] -> GetY()[i] + vsy[c] -> GetEYhigh()[i] );
        }
        if ( gpp_sy )
        {
            for ( int i = 0; i < gpp_sy -> GetN(); ++i )
            {
                ymax = std::max( ymax, gpp_sy -> GetY()[i] + gpp_sy -> GetEYhigh()[i] );
            }
        }
        ymax_all = std::max( ymax_all, ymax );

        auto * cv = new TCanvas( Form( "c_final_xj_cent%d", c ), "", 500, 500 );
        auto * fr = cv -> DrawFrame( 0.25, 0, 1.0, 1.9 * ymax );
        fr -> SetXTitle( "#it{x}_{J}" );
        fr -> SetYTitle( "(1/#it{N}_{pair}) d#it{N}_{pair}/d#it{x}_{J}" );
        fr -> GetXaxis() -> SetNdivisions( 505 );
        if ( gpp_sy )
        {
            gpp_sy -> Draw( "5 same" );
            gpp_st -> Draw( "PZ same" );
        }
        vsy[c] -> Draw( "5 same" );
        vst[c] -> Draw( "PZ same" );
        draw_labels( 0.19, 0.88, Form( ", %d#minus%d%%", k_ce[c], k_ce[c + 1] ) );
        auto * lg = new TLegend( 0.19, 0.55, 0.60, 0.65 );
        lg -> SetBorderSize( 0 );
        lg -> SetFillStyle( 0 );
        lg -> SetTextSize( 0.035 );
        lg -> AddEntry( vst[c], Form( "Au+Au %d#minus%d%%", k_ce[c], k_ce[c + 1] ), "p" );
        if ( gpp_st )
        {
            lg -> AddEntry( gpp_st, pplabel.c_str(), "p" );
        }
        lg -> Draw();
        cv -> RedrawAxis();
        const std::string out = Form( "%s/h_final_xj_unfolded_AA_cent_%d_r03_range_%d.pdf", outdir.c_str(), c, range );
        cv -> SaveAs( out.c_str() );
        std::cout << "Wrote " << out << std::endl;
    }

    // all classes in one frame, small x offsets so the boxes do not hide each other
    auto * cv = new TCanvas( "c_final_xj_cent_all", "", 500, 500 );
    auto * fr = cv -> DrawFrame( 0.25, 0, 1.0, 1.9 * ymax_all );
    fr -> SetXTitle( "#it{x}_{J}" );
    fr -> SetYTitle( "(1/#it{N}_{pair}) d#it{N}_{pair}/d#it{x}_{J}" );
    fr -> GetXaxis() -> SetNdivisions( 505 );
    auto * lg = new TLegend( 0.66, 0.45, 0.92, 0.65 );
    lg -> SetBorderSize( 0 );
    lg -> SetFillStyle( 0 );
    lg -> SetTextSize( 0.035 );
    for ( int c = 0; c < k_ncent; ++c )
    {
        if ( !vsy[c] )
        {
            continue;
        }
        const double dx = 0.008 * ( c - 1.5 );
        for ( int i = 0; i < vsy[c] -> GetN(); ++i )
        {
            vsy[c] -> SetPoint( i, vsy[c] -> GetX()[i] + dx, vsy[c] -> GetY()[i] );
            vsy[c] -> SetPointEXlow( i, 0.25 * vsy[c] -> GetEXlow()[i] );
            vsy[c] -> SetPointEXhigh( i, 0.25 * vsy[c] -> GetEXhigh()[i] );
            vst[c] -> SetPoint( i, vst[c] -> GetX()[i] + dx, vst[c] -> GetY()[i] );
        }
        vsy[c] -> Draw( "5 same" );
        vst[c] -> Draw( "PZ same" );
        lg -> AddEntry( vst[c], Form( "%d#minus%d%%", k_ce[c], k_ce[c + 1] ), "p" );
    }
    lg -> Draw();
    draw_labels( 0.19, 0.88, "" );
    cv -> RedrawAxis();
    const std::string out = Form( "%s/h_final_xj_unfolded_AA_cent_all_r03_range_%d.pdf", outdir.c_str(), range );
    cv -> SaveAs( out.c_str() );
    std::cout << "Wrote " << out << std::endl;
    return 0;
}

#endif
