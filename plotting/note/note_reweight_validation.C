// note_reweight_validation.C
// Note figure fig:priorreweight: event-level reweighting of the simulation to the data, per centrality class: z_vtx, sum E_T and
// centrality of the dijet-selected events in data, in simulation before and after the reweighting; lower panel simulation / data.
// Inputs : an unfolding run directory with unfolding_hists/reweight_validation_AA_cent_<c>_r03.root
//          (h_{vertex,sumeT,centrality}_{data,sim_before,sim_after}, unit-normalized by the unfolding chain).
// Outputs: <outdir>/reweight_validation_{vertex,sumeT,centrality}_AA_cent_<c>_r03.pdf (names as in the note).
// The histograms are taken as stored (validateReweighting_AA.C), rebinned and re-normalized to unit area. The note shows vertex and
// sum E_T; the centrality panel is extra (only z_vtx and sum E_T are reweighted).
//   root -l -b -q 'note_reweight_validation.C+("<run dir>","out")'
#ifndef _NOTE_REWEIGHT_VALIDATION_C_
#define _NOTE_REWEIGHT_VALIDATION_C_

#include <sPhenixStyle.C>

#include <TCanvas.h>
#include <TFile.h>
#include <TH1D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TSystem.h>

#include <algorithm>
#include <iostream>
#include <string>

int note_reweight_validation( const std::string & rundir = "archive/output/unfolding/candidate13_v002/emf_div/one_update",
                              const std::string & outdir = "plots/unfolding",
                              const std::string & status = "Internal" )
{
    SetsPhenixStyle();
    gSystem -> Exec( Form( "mkdir -p %s", outdir.c_str() ) );

    const int k_ncent = 4;
    const int k_ce[k_ncent + 1] = { 0, 10, 30, 50, 90 };
    struct quantity
    {
        std::string tag, xtitle;
        double xmin, xmax;
        int rebin;
        bool logy;
    };
    const quantity k_q[3] = {
        { "vertex", "#it{z}_{vtx} [cm]", -60, 60, 2, false },
        { "sumeT", "#Sigma#it{E}_{T} [GeV]", 0, 2000, 4, true },
        { "centrality", "Centrality [%]", 0, 100, 1, false } };

    int nwritten = 0;
    for ( int c = 0; c < k_ncent; ++c )
    {
        const std::string fn = Form( "%s/unfolding_hists/reweight_validation_AA_cent_%d_r03.root", rundir.c_str(), c );
        auto * f = TFile::Open( fn.c_str() );
        if ( !f || f -> IsZombie() )
        {
            std::cout << "note_reweight_validation - cannot open " << fn << std::endl;
            return 1;
        }
        for ( const auto & q : k_q )
        {
            auto * hd = dynamic_cast< TH1D * >( f -> Get( Form( "h_%s_data", q.tag.c_str() ) ) );
            auto * hb = dynamic_cast< TH1D * >( f -> Get( Form( "h_%s_sim_before", q.tag.c_str() ) ) );
            auto * ha = dynamic_cast< TH1D * >( f -> Get( Form( "h_%s_sim_after", q.tag.c_str() ) ) );
            if ( !hd || !hb || !ha )
            {
                std::cout << "note_reweight_validation - missing h_" << q.tag << "_* in " << fn << std::endl;
                continue;
            }
            for ( auto * h : { hd, hb, ha } )
            {
                h -> SetDirectory( nullptr );
                h -> Rebin( q.rebin );
                h -> Scale( 1. / std::max( 1e-30, h -> Integral( "width" ) ) );
            }
            hd -> SetMarkerStyle( 20 );
            hd -> SetMarkerColor( kBlack );
            hd -> SetLineColor( kBlack );
            hb -> SetLineColor( kRed + 1 );
            hb -> SetLineStyle( 2 );
            hb -> SetLineWidth( 2 );
            ha -> SetLineColor( kAzure + 2 );
            ha -> SetLineWidth( 2 );
            ha -> SetFillColorAlpha( kAzure + 2, 0.35 );

            // visible range: drop empty edges of the data
            double x0 = q.xmin, x1 = q.xmax;
            if ( q.tag == "sumeT" )
            {
                int last = 1;
                for ( int b = 1; b <= hd -> GetNbinsX(); ++b )
                {
                    if ( hd -> GetBinContent( b ) > 0 || ha -> GetBinContent( b ) > 0 )
                    {
                        last = b;
                    }
                }
                x1 = std::min( q.xmax, hd -> GetXaxis() -> GetBinUpEdge( last ) * 1.1 );
            }
            const double ymax = std::max( { hd -> GetMaximum(), hb -> GetMaximum(), ha -> GetMaximum() } );

            auto * cv = new TCanvas( Form( "c_rw_%s_%d", q.tag.c_str(), c ), "", 500, 700 );
            auto * p1 = new TPad( "p1", "", 0, 0.30, 1, 1 );
            p1 -> SetBottomMargin( 0.02 );
            p1 -> Draw();
            auto * p2 = new TPad( "p2", "", 0, 0, 1, 0.30 );
            p2 -> SetTopMargin( 0.02 );
            p2 -> SetBottomMargin( 0.35 );
            p2 -> Draw();

            p1 -> cd();
            if ( q.logy )
            {
                p1 -> SetLogy();
            }
            double ymin_pos = ymax;
            for ( int b = 1; b <= hd -> GetNbinsX(); ++b )
            {
                if ( hd -> GetBinContent( b ) > 0 )
                {
                    ymin_pos = std::min( ymin_pos, hd -> GetBinContent( b ) );
                }
            }
            auto * fr = p1 -> DrawFrame( x0, q.logy ? 0.5 * ymin_pos : 0, x1, q.logy ? ymax * 5000 : ymax * 1.8 );
            fr -> GetXaxis() -> SetLabelSize( 0 );
            fr -> GetXaxis() -> SetNdivisions( 505 );
            fr -> SetYTitle( "Normalized to unit area" );
            ha -> Draw( "HIST same" );
            hb -> Draw( "HIST same" );
            hd -> Draw( "PE same" );
            TLatex l;
            l.SetNDC();
            l.SetTextSize( 0.050 );
            l.DrawLatex( 0.19, 0.88, Form( "#it{#bf{sPHENIX}} %s", status.c_str() ) );
            l.SetTextSize( 0.040 );
            l.DrawLatex( 0.19, 0.83, Form( "Au+Au #sqrt{s_{NN}} = 200 GeV, %d#minus%d%%", k_ce[c], k_ce[c + 1] ) );
            l.DrawLatex( 0.19, 0.78, "anti-#it{k}_{t} #it{R} = 0.3 dijet events" );
            auto * lg = new TLegend( 0.19, 0.58, 0.60, 0.75 );
            lg -> SetBorderSize( 0 );
            lg -> SetFillStyle( 0 );
            lg -> SetTextSize( 0.040 );
            lg -> AddEntry( hd, "Data", "pe" );
            lg -> AddEntry( hb, "Simulation, before reweighting", "l" );
            lg -> AddEntry( ha, "Simulation, after reweighting", "lf" );
            lg -> Draw();
            p1 -> RedrawAxis();

            p2 -> cd();
            auto * fr2 = p2 -> DrawFrame( x0, 0, x1, 2 );
            fr2 -> SetXTitle( q.xtitle.c_str() );
            fr2 -> SetYTitle( "Sim. / data" );
            fr2 -> GetXaxis() -> SetNdivisions( 505 );
            fr2 -> GetYaxis() -> SetNdivisions( 505 );
            fr2 -> GetXaxis() -> SetLabelSize( 0.11 );
            fr2 -> GetXaxis() -> SetTitleSize( 0.12 );
            fr2 -> GetYaxis() -> SetLabelSize( 0.11 );
            fr2 -> GetYaxis() -> SetTitleSize( 0.11 );
            fr2 -> GetYaxis() -> SetTitleOffset( 0.70 );
            fr2 -> GetXaxis() -> SetTitleOffset( 1.2 );
            for ( auto * h : { hb, ha } )
            {
                auto * r = dynamic_cast< TH1D * >( h -> Clone( Form( "%s_r%d", h -> GetName(), c ) ) );
                r -> Divide( hd );
                r -> SetFillStyle( 0 );
                r -> Draw( "HIST same" );
            }
            TLine one( x0, 1, x1, 1 );
            one.SetLineStyle( 2 );
            one.SetLineColor( kGray + 2 );
            one.Draw();
            p2 -> RedrawAxis();

            const std::string out = Form( "%s/reweight_validation_%s_AA_cent_%d_r03.pdf", outdir.c_str(), q.tag.c_str(), c );
            cv -> SaveAs( out.c_str() );
            std::cout << "Wrote " << out << std::endl;
            ++nwritten;
        }
        f -> Close();
    }
    return nwritten > 0 ? 0 : 1;
}

#endif
