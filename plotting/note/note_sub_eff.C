// note_sub_eff.C
// Note figure fig:sub_eff (Sec. "Subleading jet inefficiency"): left, the minimum-bias inclusive jet pT spectra per event
// for the four centrality classes; right, the sub-leading jet efficiency derived from them (Poisson probability that no
// other jet supersedes the sub-leading jet), with a dashed line at the lowest sub-leading pT,2 of the measurement.
// Inputs : probability_hists_AA_r03_rhonf_<variant>_notube.root of subleading_eff.C
//          (h_jet_spectra_meas_<c>, h_pt2_bin_correction_<c>, h_pt2_bin_log_correction_<c>, c = 0..3).
//          Use the emf_div variant (analysis JES, pT / 0.935); never emf_mul.
// Outputs: <outdir>/probabilities_AA_r03<suffix>.pdf, <outdir>/probabilities_AA_r03_eff<suffix>.pdf
// The efficiency points on the analysis (log) pT bins are the values the unfolding reads; the 1 GeV curve is drawn
// as a line to show the shape between them.
//   root -l -b -q 'note_sub_eff.C+("probability_hists_AA_r03_rhonf_emf_div_notube.root","out")'
#ifndef _NOTE_SUB_EFF_C_
#define _NOTE_SUB_EFF_C_

#include <sPhenixStyle.C>

#include <TCanvas.h>
#include <TFile.h>
#include <TH1D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TSystem.h>

#include <iostream>
#include <string>

int note_sub_eff( const std::string & infile = "probability_hists_AA_r03_rhonf_emf_div_notube.root",
                  const std::string & outdir = "plots/subeff",
                  const std::string & suffix = "",
                  const float pt2_min = 10.1,
                  const std::string & status = "Internal" )
{
    SetsPhenixStyle();
    auto * f = TFile::Open( infile.c_str() );
    if ( !f || f -> IsZombie() )
    {
        std::cout << "note_sub_eff - cannot open " << infile << std::endl;
        return 1;
    }
    gSystem -> Exec( Form( "mkdir -p %s", outdir.c_str() ) );

    const int k_ncent = 4;
    const char * k_cent_label[k_ncent] = { "0#minus10%", "10#minus30%", "30#minus50%", "50#minus90%" };
    const int k_color[k_ncent] = { kBlack, kAzure + 2, kRed + 1, kGreen + 3 };
    const int k_marker[k_ncent] = { 20, 21, 33, 34 };

    auto draw_labels = [&]( double x, double y )
    {
        TLatex l;
        l.SetNDC();
        l.SetTextFont( 42 );
        l.SetTextSize( 0.045 );
        l.DrawLatex( x, y, Form( "#it{#bf{sPHENIX}} %s", status.c_str() ) );
        l.SetTextSize( 0.038 );
        l.DrawLatex( x, y - 0.05, "Au+Au #sqrt{s_{NN}} = 200 GeV, minimum bias" );
        l.DrawLatex( x, y - 0.10, "anti-#it{k}_{t} #it{R} = 0.3, |#eta^{jet}| < 0.7" );
    };

    // left: jet spectra per minimum-bias event
    auto * c_spec = new TCanvas( "c_spec", "", 500, 500 );
    c_spec -> SetLogy();
    auto * frame = c_spec -> DrawFrame( 5, 1e-8, 50, 1e3 );
    frame -> GetXaxis() -> SetTitle( "#it{p}_{T}^{jet} [GeV]" );
    frame -> GetYaxis() -> SetTitle( "1/#it{N}_{evt} d#it{N}_{jet}/d#it{p}_{T} [GeV^{-1}]" );
    auto * leg = new TLegend( 0.62, 0.50, 0.93, 0.72 );
    leg -> SetBorderSize( 0 );
    leg -> SetFillStyle( 0 );
    leg -> SetTextSize( 0.038 );
    int n_found = 0;
    for ( int c = 0; c < k_ncent; ++c )
    {
        auto * h = dynamic_cast< TH1D * >( f -> Get( Form( "h_jet_spectra_meas_%d", c ) ) );
        if ( !h )
        {
            continue;
        }
        ++n_found;
        h -> SetMarkerStyle( k_marker[c] );
        h -> SetMarkerColor( k_color[c] );
        h -> SetLineColor( k_color[c] );
        h -> GetXaxis() -> SetRangeUser( 8, 50 );
        h -> Draw( "PE same" );
        leg -> AddEntry( h, k_cent_label[c], "p" );
    }
    if ( n_found == 0 )
    {
        std::cout << "note_sub_eff - no h_jet_spectra_meas_<c> in " << infile << std::endl;
        return 1;
    }
    leg -> Draw();
    draw_labels( 0.20, 0.88 );
    c_spec -> RedrawAxis();
    const std::string out_spec = outdir + "/probabilities_AA_r03" + suffix + ".pdf";
    c_spec -> SaveAs( out_spec.c_str() );
    std::cout << "Wrote " << out_spec << std::endl;

    // right: efficiency
    auto * c_eff = new TCanvas( "c_eff", "", 500, 500 );
    auto * frame2 = c_eff -> DrawFrame( 5, 0, 50, 1.6 );
    frame2 -> GetXaxis() -> SetTitle( "#it{p}_{T,2} [GeV]" );
    frame2 -> GetYaxis() -> SetTitle( "Sub-leading jet efficiency" );
    auto * leg2 = new TLegend( 0.62, 0.20, 0.93, 0.40 );
    leg2 -> SetBorderSize( 0 );
    leg2 -> SetFillStyle( 0 );
    leg2 -> SetTextSize( 0.038 );
    for ( int c = 0; c < k_ncent; ++c )
    {
        auto * h_lin = dynamic_cast< TH1D * >( f -> Get( Form( "h_pt2_bin_correction_%d", c ) ) );
        auto * h_log = dynamic_cast< TH1D * >( f -> Get( Form( "h_pt2_bin_log_correction_%d", c ) ) );
        if ( h_lin )
        {
            h_lin -> SetLineColor( k_color[c] );
            h_lin -> SetLineWidth( 1 );
            h_lin -> SetLineStyle( 1 );
            h_lin -> Draw( "hist L same" );
        }
        if ( h_log )
        {
            h_log -> SetMarkerStyle( k_marker[c] );
            h_log -> SetMarkerColor( k_color[c] );
            h_log -> SetLineColor( k_color[c] );
            h_log -> Draw( "PE same" );
            leg2 -> AddEntry( h_log, k_cent_label[c], "p" );
        }
    }
    TLine line;
    line.SetLineStyle( 2 );
    line.SetLineColor( kGray + 2 );
    line.DrawLine( pt2_min, 0, pt2_min, 1.0 );
    line.DrawLine( 5, 1, 50, 1 );
    leg2 -> Draw();
    draw_labels( 0.20, 0.88 );
    TLatex note;
    note.SetNDC();
    note.SetTextFont( 42 );
    note.SetTextSize( 0.032 );
    note.DrawLatex( 0.52, 0.44, Form( "dashed: lowest #it{p}_{T,2} = %.1f GeV", pt2_min ) );
    c_eff -> RedrawAxis();
    const std::string out_eff = outdir + "/probabilities_AA_r03_eff" + suffix + ".pdf";
    c_eff -> SaveAs( out_eff.c_str() );
    std::cout << "Wrote " << out_eff << std::endl;

    f -> Close();
    return 0;
}

#endif
