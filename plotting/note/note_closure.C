// note_closure.C
// Note figures fig:fullclosure and fig:halfclosure: closure of the unfolding in simulation, per centrality class. Upper panel
// truth x_J (line) and unfolded x_J (points), lower panel unfolded / truth. Full closure: the simulation unfolded with its own
// response; half closure: response from one half of the events, applied to the other half.
// Inputs : an unfolding run directory with response_matrices/response_matrix_AA_cent_<c>_r03_<KIND>_nominal.root
//          (KIND = FULL or HALF; h_truth_flat_pt1pt2, h_flat_unfold_pt1pt2_<iteration index>; the format suite_closure.C reads),
//          the binning config of the run.
// Outputs: <outdir>/{full,half}_closure_AA_cent_<c>_r03_range_<r>.pdf (names as in the note).
// x_J projection and normalization as in suite_closure.C; iteration indices from "iters" (default "2111" = 3 / 2 / 2 / 2).
// The re-make (candidate13 one_update) has no FULL / HALF passes yet: closure mode 1 / 2 of createResponse_exclusive_v2_AA.cxx
// has to be run first.
//   root -l -b -q 'note_closure.C+("<run dir>","binning_AA.config","out","FULL")'
#ifndef _NOTE_CLOSURE_C_
#define _NOTE_CLOSURE_C_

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

int note_closure( const std::string & rundir = "archive/output/unfolding/candidate13_v002/emf_div/one_update",
                  const std::string & config = "archive/configs/unfolding_candidate13/emf_div/binning_AA.config",
                  const std::string & outdir = "plots/closure",
                  const std::string & kind = "FULL",
                  const std::string & iters = "2111",
                  const int range = 1,
                  const std::string & status = "Simulation" )
{
    SetsPhenixStyle();
    gStyle -> SetErrorX( 0 );
    if ( ( kind != "FULL" && kind != "HALF" ) || iters.size() < 4 )
    {
        std::cout << "note_closure - kind must be FULL or HALF, iters four digits" << std::endl;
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
    const double k_xmin = 0.281;

    int id = 0;
    auto get_xj = [&]( TFile * f, const std::string & hn ) -> TH1D *
    {
        auto * hf = dynamic_cast< TH1 * >( f -> Get( hn.c_str() ) );
        if ( !hf )
        {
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
        delete h2;
        double s = 0;
        for ( int b = 1; b <= nbins; ++b )
        {
            s += hx -> GetBinContent( b );
        }
        for ( int b = 1; b <= nbins; ++b )
        {
            const double w = s > 0 ? 1. / ( s * hx -> GetBinWidth( b ) ) : 0;
            hx -> SetBinContent( b, hx -> GetBinCenter( b ) < k_xmin ? -1 : hx -> GetBinContent( b ) * w );
            hx -> SetBinError( b, hx -> GetBinCenter( b ) < k_xmin ? 0 : hx -> GetBinError( b ) * w );
        }
        return hx;
    };

    int nwritten = 0;
    for ( int c = 0; c < 4; ++c )
    {
        const std::string fn = Form( "%s/response_matrices/response_matrix_AA_cent_%d_r03_%s_nominal.root", rundir.c_str(), c, kind.c_str() );
        auto * f = TFile::Open( fn.c_str() );
        if ( !f || f -> IsZombie() )
        {
            std::cout << "note_closure - missing " << fn << std::endl;
            continue;
        }
        const int it = iters[c] - '0';
        auto * ht = get_xj( f, "h_truth_flat_pt1pt2" );
        auto * hu = get_xj( f, Form( "h_flat_unfold_pt1pt2_%d", it ) );
        f -> Close();
        if ( !ht || !hu )
        {
            std::cout << "note_closure - histograms missing in " << fn << std::endl;
            continue;
        }
        ht -> SetLineColor( kAzure + 2 );
        ht -> SetLineWidth( 2 );
        ht -> SetFillColorAlpha( kAzure + 2, 0.35 );
        hu -> SetMarkerStyle( 20 );
        hu -> SetMarkerColor( kBlack );
        hu -> SetLineColor( kBlack );
        const double ymax = std::max( ht -> GetMaximum(), hu -> GetMaximum() );

        auto * cv = new TCanvas( Form( "c_closure_%d", c ), "", 500, 700 );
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
        ht -> Draw( "HIST same" );
        hu -> Draw( "PE same" );
        TLatex l;
        l.SetNDC();
        l.SetTextSize( 0.050 );
        l.DrawLatex( 0.19, 0.88, Form( "#it{#bf{sPHENIX}} %s", status.c_str() ) );
        l.SetTextSize( 0.040 );
        l.DrawLatex( 0.19, 0.83, Form( "PYTHIA 8 embedded in HIJING, %d#minus%d%%", k_ce[c], k_ce[c + 1] ) );
        l.DrawLatex( 0.19, 0.78, Form( "anti-#it{k}_{t} #it{R} = 0.3, %s closure, %d iterations", kind == "FULL" ? "full" : "half", it + 1 ) );
        l.DrawLatex( 0.19, 0.73, Form( "%.1f < #it{p}_{T,1} < %.1f GeV, #it{p}_{T,2} > %.1f GeV", ptb[l0], ptb[l1], ptb[sub_bin] ) );
        auto * lg = new TLegend( 0.19, 0.58, 0.55, 0.68 );
        lg -> SetBorderSize( 0 );
        lg -> SetFillStyle( 0 );
        lg -> SetTextSize( 0.040 );
        lg -> AddEntry( ht, "Truth", "lf" );
        lg -> AddEntry( hu, "Unfolded", "pe" );
        lg -> Draw();
        p1 -> RedrawAxis();

        p2 -> cd();
        auto * fr2 = p2 -> DrawFrame( 0.25, 0.5, 1.0, 1.5 );
        fr2 -> SetXTitle( "#it{x}_{J}" );
        fr2 -> SetYTitle( "Unfolded / truth" );
        fr2 -> GetYaxis() -> SetNdivisions( 505 );
        fr2 -> GetXaxis() -> SetLabelSize( 0.11 );
        fr2 -> GetXaxis() -> SetTitleSize( 0.12 );
        fr2 -> GetYaxis() -> SetLabelSize( 0.11 );
        fr2 -> GetYaxis() -> SetTitleSize( 0.10 );
        fr2 -> GetYaxis() -> SetTitleOffset( 0.75 );
        fr2 -> GetXaxis() -> SetTitleOffset( 1.2 );
        auto * r = dynamic_cast< TH1D * >( hu -> Clone( Form( "r_%d", c ) ) );
        r -> Divide( ht );
        for ( int b = 1; b <= r -> GetNbinsX(); ++b )
        {
            if ( r -> GetBinCenter( b ) < k_xmin )
            {
                r -> SetBinContent( b, -1 );
                r -> SetBinError( b, 0 );
            }
        }
        r -> Draw( "PE same" );
        TLine one( 0.25, 1, 1.0, 1 );
        one.SetLineStyle( 2 );
        one.SetLineColor( kGray + 2 );
        one.Draw();
        p2 -> RedrawAxis();

        std::string lk = kind == "FULL" ? "full" : "half";
        const std::string out = Form( "%s/%s_closure_AA_cent_%d_r03_range_%d.pdf", outdir.c_str(), lk.c_str(), c, range );
        cv -> SaveAs( out.c_str() );
        std::cout << "Wrote " << out << std::endl;
        ++nwritten;
    }
    return nwritten > 0 ? 0 : 1;
}

#endif
