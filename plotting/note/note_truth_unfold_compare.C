// note_truth_unfold_compare.C
// Note figure fig:truthunfoldcompare: truth-level x_J of the simulation before (dashed) and after (solid) the prior
// reweighting, and the unfolded data (points), for one class; optional second selection (inclusive) overlaid.
// Lower panel: inclusive / exclusive series by series when an inclusive run directory is given, otherwise truth / unfolded data.
// Inputs : exclusive unfolding run directory (rundir) with
//            response_matrices/response_matrix_AA_cent_<c>_r03_PRIMER1_nominal.root (h_truth_flat_pt1pt2, unweighted prior),
//            response_matrices/response_matrix_AA_cent_<c>_r03_nominal.root (h_truth_flat_pt1pt2, reweighted prior),
//            unfolding_hists/unfolding_hists_AA_cent_<c>_r03_nominal.root (h_flat_unfold_pt1pt2_<iteration index>);
//          optional inclusive run directory (inclrundir, "" = none) with the same layout;
//          binning config of the run.
// Outputs: <outdir>/truth_unfold_compare_AA_cent_<c>_r03_range_<r>_iter_<it>.pdf (it = iteration index, as in the note name).
// x_J is projected from the flat (pT,1, pT,2) histograms as in xjSystematics.C and normalized over all x_J bins.
// No inclusive unfolding exists for the re-make (INCL_SYS=0); without it the figure shows the exclusive selection only.
//   root -l -b -q 'note_truth_unfold_compare.C+("<run dir>","binning_AA.config","out",0,"2111")'
#ifndef _NOTE_TRUTH_UNFOLD_COMPARE_C_
#define _NOTE_TRUTH_UNFOLD_COMPARE_C_

#include <sPhenixStyle.C>

#include "read_binning.h"
#include "histo_opps.h"

#include <TCanvas.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH1F.h>
#include <TH2D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TSystem.h>

#include <algorithm>
#include <iostream>
#include <string>
#include <vector>

int note_truth_unfold_compare( const std::string & rundir = "archive/output/unfolding/candidate13_v002/emf_div/one_update",
                               const std::string & config = "archive/configs/unfolding_candidate13/emf_div/binning_AA.config",
                               const std::string & outdir = "plots/unfolding",
                               const int cent = 0,
                               const std::string & iters = "2111",
                               const std::string & inclrundir = "",
                               const int range = 1,
                               const std::string & status = "Internal" )
{
    SetsPhenixStyle();
    gStyle -> SetErrorX( 0 );
    if ( iters.size() < 4 || cent < 0 || cent > 3 )
    {
        std::cout << "note_truth_unfold_compare - iters needs four digits and cent 0-3" << std::endl;
        return 1;
    }
    gSystem -> Exec( Form( "mkdir -p %s", outdir.c_str() ) );

    read_binning rb( config );
    const int nbins = rb.get_nbins();
    float fpt[64], fxj[64];
    rb.get_pt_bins( fpt );
    rb.get_xj_bins( fxj );
    std::vector< double > ptb( nbins + 1 ), xjb( nbins + 1 );
    for ( int i = 0; i <= nbins; ++i )
    {
        ptb[i] = fpt[i];
        xjb[i] = fxj[i];
    }
    const int sub_bin = rb.get_measure_subleading_bin();
    const int l0 = rb.get_measure_region( range );
    const int l1 = rb.get_measure_region( range + 1 );
    const int k_ce[5] = { 0, 10, 30, 50, 90 };
    const int it = iters[cent] - '0';
    const double k_xmin = 0.281;

    int id = 0;
    // flat (pT,1, pT,2) -> normalized x_J; statistical errors propagated in quadrature through the projection
    auto get_xj = [&]( const std::string & fn, const std::string & hn ) -> TH1D *
    {
        auto * f = TFile::Open( fn.c_str() );
        if ( !f || f -> IsZombie() )
        {
            std::cout << "note_truth_unfold_compare - cannot open " << fn << std::endl;
            return nullptr;
        }
        auto * hf = dynamic_cast< TH1 * >( f -> Get( hn.c_str() ) );
        if ( !hf )
        {
            std::cout << "note_truth_unfold_compare - no " << hn << " in " << fn << std::endl;
            f -> Close();
            return nullptr;
        }
        ++id;
        auto * h2 = new TH2D( Form( "h2_%d", id ), "", nbins, ptb.data(), nbins, ptb.data() );
        h2 -> SetDirectory( nullptr );
        h2 -> Sumw2();
        for ( int ib = 0; ib < nbins * nbins; ++ib )
        {
            const int gb = h2 -> GetBin( ib / nbins + 1, ib % nbins + 1 );
            h2 -> SetBinContent( gb, hf -> GetBinContent( ib + 1 ) );
            h2 -> SetBinError( gb, hf -> GetBinError( ib + 1 ) );
        }
        auto * hx = new TH1D( Form( "hx_%d", id ), "", nbins, xjb.data() );
        hx -> SetDirectory( nullptr );
        hx -> Sumw2();
        histo_opps::project_xj( h2, hx, nbins, l0, l1, sub_bin, nbins - 2 );
        f -> Close();
        delete h2;
        double s = 0;
        for ( int b = 1; b <= nbins; ++b )
        {
            s += hx -> GetBinContent( b );
        }
        for ( int b = 1; b <= nbins; ++b )
        {
            const double w = s > 0 ? 1. / ( s * hx -> GetBinWidth( b ) ) : 0;
            hx -> SetBinContent( b, hx -> GetBinContent( b ) * w );
            hx -> SetBinError( b, hx -> GetBinError( b ) * w );
        }
        return hx;
    };

    struct series
    {
        TH1D * before, * after, * data;
    };
    auto load = [&]( const std::string & rd ) -> series
    {
        const std::string rm = Form( "%s/response_matrices/response_matrix_AA_cent_%d_r03_", rd.c_str(), cent );
        return { get_xj( rm + "PRIMER1_nominal.root", "h_truth_flat_pt1pt2" ),
                 get_xj( rm + "nominal.root", "h_truth_flat_pt1pt2" ),
                 get_xj( Form( "%s/unfolding_hists/unfolding_hists_AA_cent_%d_r03_nominal.root", rd.c_str(), cent ),
                         Form( "h_flat_unfold_pt1pt2_%d", it ) ) };
    };
    const series ex = load( rundir );
    if ( !ex.before || !ex.after || !ex.data )
    {
        return 1;
    }
    series in = { nullptr, nullptr, nullptr };
    const bool has_incl = !inclrundir.empty();
    if ( has_incl )
    {
        in = load( inclrundir );
        if ( !in.before || !in.after || !in.data )
        {
            return 1;
        }
    }

    auto style = [&]( const series & s, int col, int mrk )
    {
        s.before -> SetLineColor( col );
        s.before -> SetLineStyle( 2 );
        s.before -> SetLineWidth( 2 );
        s.after -> SetLineColor( col );
        s.after -> SetLineWidth( 2 );
        s.data -> SetMarkerStyle( mrk );
        s.data -> SetMarkerColor( col );
        s.data -> SetLineColor( col );
    };
    style( ex, kAzure + 2, 20 );
    if ( has_incl )
    {
        style( in, kRed + 1, 21 );
    }
    // x_J below k_xmin is empty after the pT,2 cut: hide it
    auto mask = [&]( TH1D * h )
    {
        for ( int b = 1; b <= h -> GetNbinsX(); ++b )
        {
            if ( h -> GetBinCenter( b ) < k_xmin )
            {
                h -> SetBinContent( b, -1 );
                h -> SetBinError( b, 0 );
            }
        }
    };
    double ymax = 0;
    for ( auto * h : { ex.before, ex.after, ex.data, in.before, in.after, in.data } )
    {
        if ( h )
        {
            mask( h );
            ymax = std::max( ymax, h -> GetMaximum() );
        }
    }

    auto * cv = new TCanvas( "c_truth_unfold_compare", "", 500, 700 );
    auto * p1 = new TPad( "p1", "", 0, 0.30, 1, 1 );
    p1 -> SetBottomMargin( 0.02 );
    p1 -> Draw();
    auto * p2 = new TPad( "p2", "", 0, 0, 1, 0.30 );
    p2 -> SetTopMargin( 0.02 );
    p2 -> SetBottomMargin( 0.35 );
    p2 -> Draw();

    p1 -> cd();
    auto * fr = p1 -> DrawFrame( 0.25, 0, 1.0, 2.0 * ymax );
    fr -> GetXaxis() -> SetLabelSize( 0 );
    fr -> SetYTitle( "(1/#it{N}_{pair}) d#it{N}_{pair}/d#it{x}_{J}" );
    auto * lg = new TLegend( 0.19, 0.52, 0.70, 0.66 );
    lg -> SetBorderSize( 0 );
    lg -> SetFillStyle( 0 );
    lg -> SetTextSize( 0.036 );
    for ( const series * s : { &ex, static_cast< const series * >( &in ) } )
    {
        if ( !s -> data )
        {
            continue;
        }
        const char * sel = ( s == &ex ) ? "Exclusive" : "Inclusive";
        s -> before -> Draw( "HIST same" );
        s -> after -> Draw( "HIST same" );
        s -> data -> Draw( "PE same" );
        lg -> AddEntry( s -> before, Form( "%s: truth, before reweighting", sel ), "l" );
        lg -> AddEntry( s -> after, Form( "%s: truth, after reweighting", sel ), "l" );
        lg -> AddEntry( s -> data, Form( "%s: unfolded data", sel ), "pe" );
    }
    lg -> SetY1NDC( 0.66 - 0.045 * lg -> GetNRows() );
    lg -> Draw();
    TLatex l;
    l.SetNDC();
    l.SetTextSize( 0.050 );
    l.DrawLatex( 0.19, 0.88, Form( "#it{#bf{sPHENIX}} %s", status.c_str() ) );
    l.SetTextSize( 0.040 );
    l.DrawLatex( 0.19, 0.83, Form( "Au+Au #sqrt{s_{NN}} = 200 GeV, %d#minus%d%%", k_ce[cent], k_ce[cent + 1] ) );
    l.DrawLatex( 0.19, 0.78, Form( "anti-#it{k}_{t} #it{R} = 0.3, %d Bayes iterations", it + 1 ) );
    l.DrawLatex( 0.19, 0.73, Form( "%.1f < #it{p}_{T,1} < %.1f GeV, #it{p}_{T,2} > %.1f GeV", ptb[l0], ptb[l1], ptb[sub_bin] ) );
    p1 -> RedrawAxis();

    p2 -> cd();
    auto * fr2 = p2 -> DrawFrame( 0.25, 0, 1.0, 2 );
    fr2 -> SetXTitle( "#it{x}_{J}" );
    fr2 -> SetYTitle( has_incl ? "Incl. / excl." : "Truth / unfolded" );
    fr2 -> GetYaxis() -> SetNdivisions( 505 );
    fr2 -> GetXaxis() -> SetLabelSize( 0.11 );
    fr2 -> GetXaxis() -> SetTitleSize( 0.12 );
    fr2 -> GetYaxis() -> SetLabelSize( 0.11 );
    fr2 -> GetYaxis() -> SetTitleSize( 0.10 );
    fr2 -> GetYaxis() -> SetTitleOffset( 0.75 );
    fr2 -> GetXaxis() -> SetTitleOffset( 1.2 );
    auto ratio = [&]( TH1D * num, TH1D * den, const char * opt )
    {
        auto * r = dynamic_cast< TH1D * >( num -> Clone( Form( "%s_r", num -> GetName() ) ) );
        r -> Divide( den );
        mask( r );
        r -> Draw( opt );
    };
    if ( has_incl )
    {
        ratio( in.before, ex.before, "HIST same" );
        ratio( in.after, ex.after, "HIST same" );
        ratio( in.data, ex.data, "PE same" );
    }
    else
    {
        ratio( ex.before, ex.data, "HIST same" );
        ratio( ex.after, ex.data, "HIST same" );
    }
    TLine one( 0.25, 1, 1.0, 1 );
    one.SetLineStyle( 2 );
    one.SetLineColor( kGray + 2 );
    one.Draw();
    p2 -> RedrawAxis();

    const std::string out = Form( "%s/truth_unfold_compare_AA_cent_%d_r03_range_%d_iter_%d.pdf", outdir.c_str(), cent, range, it );
    cv -> SaveAs( out.c_str() );
    std::cout << "Wrote " << out << std::endl;
    return 0;
}

#endif
