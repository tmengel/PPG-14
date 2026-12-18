// note_control_figs_aajes_v2.C (note worker, 2026-12-17; Tanner: "remake it", "make it", "What is the question?").
// Control figures and numbers of the note for the nominal result A2W_AAJES_IS, read from the stored run directory
// (full-analysis/output/unfolding/aajes_is_20261217/A1_scaled/perbin/one_update_perbin); nothing is recomputed.
//   control_leadpt.pdf : reconstructed leading-jet pT of the dijet pairs, data after the combinatoric subtraction
//                        (h_data_flat_pt1pt2 of unfolding_hists_AA_cent_<c>_r03_nominal.root) against the reco projection of the
//                        response (h_reco_flat_pt1pt2 of response_matrix_AA_cent_<c>_r03_nominal.root), sub-leading above the
//                        measurement cut, unit area, ratio data / simulation below. Same projection as crosschecks/control_reco.C.
//   sumet_weight.pdf   : E'_T of the simulated pairs before and after the in-class weight against the target of the weight, the
//                        signal-like dijets in data (reweight_validation_AA_cent_<c>_r03.root; h_sumeT_data is the target because
//                        the data stage of this run writes data_targets_signal_v1.root:h_sumeTue_signal_c<c> as its h_sumeT).
//   control_numbers.txt: ratio data / simulation per leading-jet bin, fraction of reco pairs without a truth match, and the
//                        fraction of signal-region pairs removed by the combinatoric subtraction (1 - h_pt1_pt2_sub /
//                        h_pt1_pt2_Signal of background_hists_AA_cent_<c>_r03.root) per class and leading-jet window.
// The pT axis is taken from h_pt1_pt2_Signal; lead_bin / sub_bin are the 0-based indices of the first reco leading bin
// (25 GeV) and the first measured sub-leading bin (10.07 GeV) of configs/unfolding_aajes_is.
// v2 (PPG-14 port, 2026-12-17): only the layout of sumet_weight.pdf changes, numbers and histograms are those of v1. With
// old_layout = false (default) the frame is taller (2.6 x maximum instead of 2.0 x) and the legend sits lower and further left, so
// it clears the data in 10-30 % and is not cut at the pad edge; old_layout = true gives the v1 look of the note figure.
//   root -l -b -q 'note_control_figs_aajes_v2.C("<run dir>", "<out dir>")'
#ifndef _NOTE_CONTROL_FIGS_AAJES_V2_C_
#define _NOTE_CONTROL_FIGS_AAJES_V2_C_

#include <sPhenixStyle.C>

#include <TCanvas.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TSystem.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

namespace ControlFigs
{
    const char * k_cent[4] = { "0-10%", "10-30%", "30-50%", "50-90%" };

    void label( double x, double y, const std::string & text, double size = 0.04 )
    {
        TLatex l;
        l.SetNDC();
        l.SetTextFont( 42 );
        l.SetTextSize( size );
        l.DrawLatex( x, y, text.c_str() );
    }
}

int note_control_figs_aajes_v2( const std::string & rundir = "",
                                const std::string & outdir = "plots/control",
                                int lead_bin               = 6,
                                int sub_bin                = 2,
                                bool old_layout            = false )
{
    SetsPhenixStyle();
    gSystem -> Exec( Form( "mkdir -p %s", outdir.c_str() ) );
    std::ofstream txt( Form( "%s/control_numbers.txt", outdir.c_str() ) );
    txt << "# run dir " << rundir << std::endl;

    TH1D * h_dat[4] { nullptr };
    TH1D * h_sim[4] { nullptr };
    TH1D * h_rat[4] { nullptr };
    TH1D * h_et[4][3] { { nullptr } };
    std::vector< double > ptb;

    for ( int c = 0; c < 4; ++c )
    {
        auto * fd = TFile::Open( Form( "%s/unfolding_hists/unfolding_hists_AA_cent_%d_r03_nominal.root", rundir.c_str(), c ) );
        auto * fr = TFile::Open( Form( "%s/response_matrices/response_matrix_AA_cent_%d_r03_nominal.root", rundir.c_str(), c ) );
        auto * fb = TFile::Open( Form( "%s/unfolding_hists/background_hists_AA_cent_%d_r03.root", rundir.c_str(), c ) );
        auto * fw = TFile::Open( Form( "%s/unfolding_hists/reweight_validation_AA_cent_%d_r03.root", rundir.c_str(), c ) );
        if ( !fd || fd -> IsZombie() || !fr || fr -> IsZombie() || !fb || fb -> IsZombie() || !fw || fw -> IsZombie() )
        {
            std::cout << "note_control_figs_aajes_v2 - missing input for class " << c << std::endl;
            return 1;
        }
        auto * h_dflat = (TH1 *) fd -> Get( "h_data_flat_pt1pt2" );
        auto * h_sflat = (TH1 *) fr -> Get( "h_reco_flat_pt1pt2" );
        auto * h_fake  = (TH2 *) fr -> Get( "h_flat_fake_by_truth_pt1pt2" );
        auto * h_sig   = (TH2 *) fb -> Get( "h_pt1_pt2_Signal" );
        auto * h_sub   = (TH2 *) fb -> Get( "h_pt1_pt2_sub" );
        if ( !h_dflat || !h_sflat || !h_fake || !h_sig || !h_sub )
        {
            std::cout << "note_control_figs_aajes_v2 - missing histogram for class " << c << std::endl;
            return 1;
        }
        const int nbins = h_sig -> GetNbinsX();
        if ( ptb.empty() )
        {
            for ( int i = 1; i <= nbins + 1; ++i ) { ptb.push_back( h_sig -> GetXaxis() -> GetBinLowEdge( i ) ); }
        }

        // leading-jet spectrum: flat bin ib -> ( ib / nbins, ib % nbins ), leading = larger index, sub-leading >= sub_bin
        h_dat[c] = new TH1D( Form( "h_leadpt_data_c%d", c ), "", nbins, ptb.data() );
        h_sim[c] = new TH1D( Form( "h_leadpt_sim_c%d", c ), "", nbins, ptb.data() );
        std::vector< double > e2d( nbins, 0. ), e2s( nbins, 0. ), fake( nbins, 0. ), reco( nbins, 0. );
        for ( int ib = 0; ib < nbins * nbins; ++ib )
        {
            const int lo = std::min( ib / nbins, ib % nbins );
            const int hi = std::max( ib / nbins, ib % nbins );
            if ( lo < sub_bin || hi < lead_bin ) { continue; }
            h_dat[c] -> AddBinContent( hi + 1, h_dflat -> GetBinContent( ib + 1 ) );
            h_sim[c] -> AddBinContent( hi + 1, h_sflat -> GetBinContent( ib + 1 ) );
            e2d[hi] += std::pow( h_dflat -> GetBinError( ib + 1 ), 2 );
            e2s[hi] += std::pow( h_sflat -> GetBinError( ib + 1 ), 2 );
            reco[hi] += h_sflat -> GetBinContent( ib + 1 );
            for ( int jy = 1; jy <= h_fake -> GetNbinsY(); ++jy ) { fake[hi] += h_fake -> GetBinContent( ib + 1, jy ); }
        }
        const double nd = h_dat[c] -> Integral();
        const double ns = h_sim[c] -> Integral();
        for ( int b = 1; b <= nbins; ++b )
        {
            const double w = h_dat[c] -> GetBinWidth( b );
            h_dat[c] -> SetBinError( b, std::sqrt( e2d[b - 1] ) / nd / w );
            h_dat[c] -> SetBinContent( b, h_dat[c] -> GetBinContent( b ) / nd / w );
            h_sim[c] -> SetBinError( b, std::sqrt( e2s[b - 1] ) / ns / w );
            h_sim[c] -> SetBinContent( b, h_sim[c] -> GetBinContent( b ) / ns / w );
        }
        h_rat[c] = (TH1D *) h_dat[c] -> Clone( Form( "h_leadpt_ratio_c%d", c ) );
        h_rat[c] -> Divide( h_sim[c] );
        h_dat[c] -> SetDirectory( nullptr );
        h_sim[c] -> SetDirectory( nullptr );
        h_rat[c] -> SetDirectory( nullptr );

        txt << "# class " << ControlFigs::k_cent[c] << ": pT1 bin [GeV], data / simulation (unit area), error, unmatched fraction of the simulated reco pairs, removed combinatoric fraction (sub-leading > " << ptb[sub_bin] << " GeV)" << std::endl;
        for ( int b = lead_bin; b < nbins; ++b )
        {
            if ( h_sim[c] -> GetBinContent( b + 1 ) <= 0 ) { continue; }
            double s = 0., r = 0.;
            for ( int j = sub_bin; j <= b; ++j ) { s += h_sig -> GetBinContent( b + 1, j + 1 ); r += h_sub -> GetBinContent( b + 1, j + 1 ); }
            txt << Form( "%d %.2f-%.2f  %.3f %.3f  %.3f  %.3f", c, ptb[b], ptb[b + 1], h_rat[c] -> GetBinContent( b + 1 ), h_rat[c] -> GetBinError( b + 1 ),
                         reco[b] > 0 ? fake[b] / reco[b] : 0., s > 0 ? 1. - r / s : 0. ) << std::endl;
        }

        const char * et_name[3] = { "h_sumeT_data", "h_sumeT_sim_before", "h_sumeT_sim_after" };
        for ( int k = 0; k < 3; ++k )
        {
            auto * h = (TH1D *) fw -> Get( et_name[k] );
            if ( !h ) { std::cout << "note_control_figs_aajes_v2 - missing " << et_name[k] << std::endl; return 1; }
            h_et[c][k] = (TH1D *) h -> Clone( Form( "h_et_c%d_%d", c, k ) );
            h_et[c][k] -> SetDirectory( nullptr );
            const double mean = h_et[c][k] -> GetMean();
            h_et[c][k] -> Rebin( 4 );
            h_et[c][k] -> Scale( 1. / h_et[c][k] -> Integral( "width" ) );
            txt << "# class " << ControlFigs::k_cent[c] << " " << et_name[k] << " mean " << Form( "%.1f", mean ) << " GeV" << std::endl;
        }
        fd -> Close(); fr -> Close(); fb -> Close(); fw -> Close();
    }
    txt.close();

    // ---- leading-jet pT, 2 x 2 classes with ratio
    auto * c_lead = new TCanvas( "c_control_leadpt", "", 1000, 1200 );
    for ( int c = 0; c < 4; ++c )
    {
        const double x0 = ( c % 2 ) * 0.5, y1 = 1. - ( c / 2 ) * 0.5, y0 = y1 - 0.5;
        c_lead -> cd();
        auto * p_top = new TPad( Form( "p_top_%d", c ), "", x0, y0 + 0.5 * 0.34, x0 + 0.5, y1 );
        p_top -> SetBottomMargin( 0.02 ); p_top -> SetTopMargin( 0.06 ); p_top -> SetLeftMargin( 0.19 ); p_top -> SetRightMargin( 0.04 );
        p_top -> SetLogy();
        p_top -> Draw();
        p_top -> cd();
        auto * fr_top = p_top -> DrawFrame( 25., 2e-7, 75., 300. );
        fr_top -> SetTitle( ";;1/N dN/dp_{T,1}^{reco} [GeV^{-1}]" );
        fr_top -> GetXaxis() -> SetLabelSize( 0. );
        fr_top -> GetYaxis() -> SetTitleSize( 0.065 ); fr_top -> GetYaxis() -> SetLabelSize( 0.06 ); fr_top -> GetYaxis() -> SetTitleOffset( 1.35 );
        h_sim[c] -> SetLineColor( kAzure + 2 ); h_sim[c] -> SetFillColorAlpha( kAzure + 2, 0.35 ); h_sim[c] -> SetLineWidth( 2 );
        h_sim[c] -> GetXaxis() -> SetRangeUser( 25., 74. );
        h_sim[c] -> Draw( "HIST SAME" );
        h_dat[c] -> SetMarkerStyle( 20 ); h_dat[c] -> SetMarkerColor( kBlack ); h_dat[c] -> SetLineColor( kBlack );
        h_dat[c] -> GetXaxis() -> SetRangeUser( 25., 74. );
        h_dat[c] -> Draw( "PE X0 SAME" );
        ControlFigs::label( 0.47, 0.86, "#it{#bf{sPHENIX}} Internal", 0.062 );
        ControlFigs::label( 0.47, 0.79, "Au+Au #sqrt{s_{NN}} = 200 GeV", 0.052 );
        ControlFigs::label( 0.47, 0.72, Form( "anti-k_{t} R = 0.3, %s", ControlFigs::k_cent[c] ), 0.052 );
        auto * leg = new TLegend( 0.47, 0.52, 0.93, 0.67 );
        leg -> SetBorderSize( 0 ); leg -> SetFillStyle( 0 ); leg -> SetTextSize( 0.05 );
        leg -> AddEntry( h_dat[c], "Data, comb. subtracted", "pe" );
        leg -> AddEntry( h_sim[c], "Simulation", "f" );
        leg -> Draw();
        p_top -> RedrawAxis();

        c_lead -> cd();
        auto * p_bot = new TPad( Form( "p_bot_%d", c ), "", x0, y0, x0 + 0.5, y0 + 0.5 * 0.34 );
        p_bot -> SetTopMargin( 0.03 ); p_bot -> SetBottomMargin( 0.38 ); p_bot -> SetLeftMargin( 0.19 ); p_bot -> SetRightMargin( 0.04 );
        p_bot -> Draw();
        p_bot -> cd();
        auto * fr_bot = p_bot -> DrawFrame( 25., 0., 75., 2. );
        fr_bot -> SetTitle( ";p_{T,1}^{reco} [GeV];Data / Sim." );
        fr_bot -> GetXaxis() -> SetTitleSize( 0.13 ); fr_bot -> GetXaxis() -> SetLabelSize( 0.12 ); fr_bot -> GetXaxis() -> SetTitleOffset( 1.2 );
        fr_bot -> GetYaxis() -> SetTitleSize( 0.12 ); fr_bot -> GetYaxis() -> SetLabelSize( 0.11 ); fr_bot -> GetYaxis() -> SetTitleOffset( 0.7 );
        fr_bot -> GetYaxis() -> SetNdivisions( 505 );
        auto * unity = new TLine( 25., 1., 75., 1. );
        unity -> SetLineStyle( 2 ); unity -> SetLineColor( kGray + 2 );
        unity -> Draw();
        h_rat[c] -> SetMarkerStyle( 20 ); h_rat[c] -> SetMarkerColor( kBlack ); h_rat[c] -> SetLineColor( kBlack );
        h_rat[c] -> GetXaxis() -> SetRangeUser( 25., 74. );
        h_rat[c] -> Draw( "PE X0 SAME" );
        p_bot -> RedrawAxis();
    }
    c_lead -> SaveAs( Form( "%s/control_leadpt.pdf", outdir.c_str() ) );
    std::cout << "Wrote " << outdir << "/control_leadpt.pdf" << std::endl;

    // ---- E'_T weight, 2 x 2 classes
    const double et_lo[4] = { 700., 300., 50., 0. };
    const double et_hi[4] = { 1700., 1300., 800., 400. };
    auto * c_et = new TCanvas( "c_sumet_weight", "", 1000, 1000 );
    for ( int c = 0; c < 4; ++c )
    {
        c_et -> cd();
        const double x0 = ( c % 2 ) * 0.5, y1 = 1. - ( c / 2 ) * 0.5;
        auto * pad = new TPad( Form( "p_et_%d", c ), "", x0, y1 - 0.5, x0 + 0.5, y1 );
        pad -> SetLeftMargin( 0.19 ); pad -> SetRightMargin( 0.05 ); pad -> SetTopMargin( 0.05 ); pad -> SetBottomMargin( 0.17 );
        pad -> Draw();
        pad -> cd();
        double ymax = 0.;
        for ( int k = 0; k < 3; ++k )
        {
            h_et[c][k] -> GetXaxis() -> SetRangeUser( et_lo[c], et_hi[c] - 1. );
            ymax = std::max( ymax, h_et[c][k] -> GetMaximum() );
        }
        auto * fr = pad -> DrawFrame( et_lo[c], 0., et_hi[c], ( old_layout ? 2.0 : 2.6 ) * ymax );
        fr -> SetTitle( ";E'_{T} [GeV];Probability density [GeV^{-1}]" );
        fr -> GetXaxis() -> SetNdivisions( 505 );
        fr -> GetYaxis() -> SetTitleOffset( 1.75 ); fr -> GetYaxis() -> SetNdivisions( 505 ); fr -> GetYaxis() -> SetMaxDigits( 2 );
        h_et[c][1] -> SetLineColor( kRed + 1 ); h_et[c][1] -> SetLineStyle( 2 ); h_et[c][1] -> SetLineWidth( 2 );
        h_et[c][2] -> SetLineColor( kAzure + 2 ); h_et[c][2] -> SetFillColorAlpha( kAzure + 2, 0.35 ); h_et[c][2] -> SetLineWidth( 2 );
        h_et[c][0] -> SetMarkerStyle( 20 ); h_et[c][0] -> SetMarkerSize( 0.9 ); h_et[c][0] -> SetMarkerColor( kBlack ); h_et[c][0] -> SetLineColor( kBlack );
        h_et[c][2] -> Draw( "HIST SAME" );
        h_et[c][1] -> Draw( "HIST SAME" );
        h_et[c][0] -> Draw( "PE X0 SAME" );
        ControlFigs::label( 0.23, 0.88, "#it{#bf{sPHENIX}} Internal", 0.05 );
        ControlFigs::label( 0.23, 0.825, "Au+Au #sqrt{s_{NN}} = 200 GeV", 0.04 );
        ControlFigs::label( 0.23, 0.775, Form( "anti-k_{t} R = 0.3 dijets, %s", ControlFigs::k_cent[c] ), 0.04 );
        auto * leg = old_layout ? new TLegend( 0.50, 0.55, 0.94, 0.73 ) : new TLegend( 0.45, 0.56, 0.93, 0.74 );
        leg -> SetBorderSize( 0 ); leg -> SetFillStyle( 0 ); leg -> SetTextSize( old_layout ? 0.036 : 0.034 );
        leg -> AddEntry( h_et[c][0], "Data, signal-like pairs", "pe" );
        leg -> AddEntry( h_et[c][1], "Sim., class and z weight", "l" );
        leg -> AddEntry( h_et[c][2], "Sim., with E'_{T} weight", "f" );
        leg -> Draw();
        pad -> RedrawAxis();
    }
    c_et -> SaveAs( Form( "%s/sumet_weight.pdf", outdir.c_str() ) );
    std::cout << "Wrote " << outdir << "/sumet_weight.pdf" << std::endl;
    return 0;
}

#endif
