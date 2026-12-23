#ifndef _SEPT_TRACKING_PLOTS_V1_C_
#define _SEPT_TRACKING_PLOTS_V1_C_
// sept_tracking_plots_v1.C (2026-12-23): figures for the tracking of the 30-50 % top x_J bin from the September 2026 result to the
// present one. Everything is the unfolded x_J per unit x_J, unit area over 0.28-1, truth leading jet 30-43.2 GeV, BEFORE the binning
// correction of the projection (the September result has none), so the present top bin reads 1.78 here and 2.10 after the correction.
//   xj_sept_vs_present_cent<c>.pdf   September (stored final_hists), present result (rho subtraction), present chain on the
//                                    iteratively subtracted jets, end of the ladder (present chain with the September ingredients)
//   xj_ladder_cent<c>.pdf            ladder steps: present (iterative subtraction), unfolding-level September settings, + no
//                                    residual / in-situ scale, + raw jet pT, + September efficiency; September
//   ladder_topbin.pdf                top bin and <x_J> of 30-50 % per ladder step, September as a line, and the end of the ladder
//                                    times the truth-shape factor 0.77 of the unrepaired truth (measured on 1 M MDC2 jet30 events)
//   truth_official_over_repaired.pdf truth x_J, official 2025-08 truth over repaired truth (values of the September worker, Block 9)
//   timeline_topbin.pdf              the 30-50 % top bin through the stored results (B13 trace of 2026-12-21)
// Inputs: <septdir>/final_hists_AA_cent_<c>_r03.root (h_final_xj_unfold_range_1_iter_1), the unfolding_hists of the runs (projected
// as sept_ladder_readout_v1.C / w2_xchk_xj_v3.C: h_flat_unfold_pt1pt2_<iter-1>, histo_opps::project_xj), <config> for the binning.
//   root -l -b -q 'sept_tracking_plots_v1.C("<config>","<septdir>","<rhonf pattern>","<sub1 pattern>","<ladder dir>","<outdir>")'
#include <sPhenixStyle.C>
#include <dijetana/read_binning.h>
#include <dijetana/histo_opps.h>

#include <TCanvas.h>
#include <TFile.h>
#include <TGraph.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TStyle.h>
#include <TSystem.h>

#include <cmath>
#include <iostream>
#include <string>
#include <vector>

int sept_tracking_plots_v1( const std::string & config, const std::string & septdir, const std::string & rhonf, const std::string & sub1,
                            const std::string & ladder, const std::string & outdir = "plots/sept_tracking_v1" )
{
    SetsPhenixStyle();
    gStyle -> SetErrorX( 0 );
    gSystem -> Exec( ( "mkdir -p " + outdir ).c_str() );
    const char * cname[4] = { "0-10 %", "10-30 %", "30-50 %", "50-90 %" };
    const double k_lo = 0.28, k_hi = 1.0;
    read_binning rb( config.c_str() );
    const int nbins = rb.get_nbins(), it = rb.get_bayes_iterations() - 1;
    float fpt[64], fxj[64]; rb.get_pt_bins( fpt ); rb.get_xj_bins( fxj );
    const int sub_bin = rb.get_measure_subleading_bin(), wlo = rb.get_measure_region( 1 ), whi = rb.get_measure_region( 2 );
    std::vector<double> ptb( nbins + 1 ), xjb( nbins + 1 );
    for ( int i = 0; i <= nbins; ++i ) { ptb[i] = fpt[i]; xjb[i] = fxj[i]; }
    std::vector<double> xe; for ( int b = 0; b <= nbins; ++b ) if ( xjb[b] > k_lo - 0.01 ) xe.push_back( xjb[b] );
    const int nx = xe.size() - 1;
    int hcount = 0;
    // unfolded x_J of a run, unit area over 0.28-1 (nullptr if the file is missing)
    auto run = [&]( const std::string & pattern, int c ) -> TH1D *
    {
        auto * f = TFile::Open( Form( pattern.c_str(), c ) );
        auto * hf = f && !f -> IsZombie() ? (TH1 *) f -> Get( Form( "h_flat_unfold_pt1pt2_%d", it ) ) : nullptr;
        if ( !hf ) { std::cout << "sept_tracking_plots - missing " << Form( pattern.c_str(), c ) << std::endl; return nullptr; }
        TH2D h2( "h2_tmp", "", nbins, ptb.data(), nbins, ptb.data() ); h2.SetDirectory( nullptr );
        for ( int ib = 0; ib < nbins * nbins; ++ib ) h2.SetBinContent( h2.GetBin( ib / nbins + 1, ib % nbins + 1 ), hf -> GetBinContent( ib + 1 ) );
        TH1D hx( "hx_tmp", "", nbins, xjb.data() ); hx.SetDirectory( nullptr );
        histo_opps::project_xj( &h2, &hx, nbins, wlo, whi, sub_bin, nbins - 2 );
        f -> Close();
        auto * h = new TH1D( Form( "h_run_%d", hcount++ ), "", nx, xe.data() ); h -> SetDirectory( nullptr );
        double s = 0; for ( int b = 1; b <= nx; ++b ) { h -> SetBinContent( b, hx.GetBinContent( hx.FindBin( h -> GetBinCenter( b ) ) ) ); s += h -> GetBinContent( b ); }
        for ( int b = 1; b <= nx; ++b ) { h -> SetBinContent( b, h -> GetBinContent( b ) / s / h -> GetBinWidth( b ) ); h -> SetBinError( b, 0. ); }   // no toys for these runs: drawn without errors
        return h;
    };
    auto sept = [&]( int c ) -> TH1D *
    {
        auto * f = TFile::Open( Form( "%s/final_hists_AA_cent_%d_r03.root", septdir.c_str(), c ) );
        auto * h0 = f && !f -> IsZombie() ? (TH1 *) f -> Get( "h_final_xj_unfold_range_1_iter_1" ) : nullptr;
        if ( !h0 ) return nullptr;
        auto * h = new TH1D( Form( "h_sept_%d", c ), "", nx, xe.data() ); h -> SetDirectory( nullptr );
        double s = 0;
        for ( int b = 1; b <= nx; ++b ) { const int k = h0 -> FindBin( h -> GetBinCenter( b ) ); h -> SetBinContent( b, h0 -> GetBinContent( k ) ); h -> SetBinError( b, h0 -> GetBinError( k ) ); s += h0 -> GetBinContent( k ) * h -> GetBinWidth( b ); }
        h -> Scale( 1. / s );
        return h;
    };
    auto meanx = []( const TH1D * h ) { double s = 0, sx = 0; for ( int b = 1; b <= h -> GetNbinsX(); ++b ) { const double w = h -> GetBinContent( b ) * h -> GetBinWidth( b ); s += w; sx += w * h -> GetBinCenter( b ); } return sx / s; };
    struct Ent { TH1D * h; std::string lab; int col, mk; };
    auto draw = [&]( const std::vector<Ent> & E, int c, const std::string & name, const std::string & line3 )
    {
        auto * cv = new TCanvas( Form( "c_%s_%d", name.c_str(), c ), "", 500, 500 );
        double ym = 0; for ( const auto & e : E ) if ( e.h ) ym = std::max( ym, e.h -> GetMaximum() );
        auto * fr = cv -> DrawFrame( k_lo, 0., k_hi, ( E.size() > 4 ? 2.6 : 2.2 ) * ym, ";x_{J};1/N_{pair} dN_{pair}/dx_{J}" ); fr -> GetXaxis() -> SetNdivisions( 505 );
        auto * lg = new TLegend( 0.20, 0.74 - 0.037 * E.size(), 0.93, 0.74 ); lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextSize( 0.029 );
        int k = 0;
        for ( const auto & e : E )
        {
            if ( !e.h ) continue;
            auto * g = new TGraphErrors();
            for ( int b = 1; b <= nx; ++b ) { g -> SetPoint( b - 1, e.h -> GetBinCenter( b ) + 0.006 * ( k - 0.5 * ( E.size() - 1 ) ), e.h -> GetBinContent( b ) ); g -> SetPointError( b - 1, 0, e.h -> GetBinError( b ) ); }
            g -> SetMarkerStyle( e.mk ); g -> SetMarkerColor( e.col ); g -> SetLineColor( e.col ); g -> SetMarkerSize( 1.1 ); g -> Draw( "P SAME" );
            lg -> AddEntry( g, Form( "%s, #LTx_{J}#GT %.3f", e.lab.c_str(), meanx( e.h ) ), "P" ); ++k;
        }
        lg -> Draw();
        TLatex t; t.SetNDC(); t.SetTextFont( 42 ); t.SetTextSize( 0.045 ); t.DrawLatex( 0.20, 0.88, "#it{#bf{sPHENIX}} Internal" );
        t.SetTextSize( 0.033 ); t.DrawLatex( 0.20, 0.83, Form( "Au+Au #sqrt{s_{NN}} = 200 GeV, %s, anti-k_{t} R = 0.3", cname[c] ) );
        t.DrawLatex( 0.20, 0.79, line3.c_str() );
        cv -> RedrawAxis();
        cv -> SaveAs( Form( "%s/%s_cent%d.pdf", outdir.c_str(), name.c_str(), c ) );
    };
    const std::string lp = ladder + "/%s/views/all/unfolding_hists/unfolding_hists_AA_cent_%%d_r03_nominal.root";
    auto step = [&]( const char * s, int c ) { return run( Form( lp.c_str(), s ), c ); };
    const std::string k_sel = "30 < p_{T,1} < 43.2 GeV, before the binning correction";
    std::vector<double> top, mx; std::vector<std::string> labs;
    for ( int c = 0; c < 4; ++c )
    {
        auto * hs = sept( c );
        draw( { { hs, "September result", kGray + 2, 21 }, { run( rhonf, c ), "Present result", kBlack, 20 }, { run( sub1, c ), "Present, iterative subtraction", kAzure + 2, 24 },
                { step( "L10_septeff", c ), "Present chain, September ingredients", kRed + 1, 25 } }, c, "xj_sept_vs_present", k_sel );
        draw( { { run( sub1, c ), "Present (iterative sub.)", kBlack, 20 }, { step( "L5_samples", c ), "+ Sept. unfolding settings", kAzure + 2, 24 }, { step( "L8_noaajes", c ), "+ no resolution, scale corr.", kGreen + 3, 25 },
                { step( "L9_raw", c ), "+ raw jet p_{T}", kOrange + 7, 27 }, { step( "L10_septeff", c ), "+ Sept. efficiency", kRed + 1, 26 }, { hs, "September result", kGray + 2, 21 } }, c, "xj_ladder", k_sel );
        if ( c == 2 )
        {
            const std::vector< std::pair<std::string, std::string> > S = { { "", "present" }, { "L1_veto", "veto" }, { "L2_comb", "comb. fits" }, { "L3_eff0", "eff. binning" }, { "L4_floor", "truth floor" }, { "L5_samples", "3 samples" },
                                                                           { "L6_noue", "no UE term" }, { "L7_nojer", "no JER" }, { "L8_noaajes", "no scale corr." }, { "L9_raw", "raw p_{T}" }, { "L10_septeff", "Sept. eff." } };
            for ( const auto & s : S ) { auto * h = s.first.empty() ? run( sub1, c ) : step( s.first.c_str(), c ); if ( !h ) return 1; top.push_back( h -> GetBinContent( nx ) ); mx.push_back( meanx( h ) ); labs.push_back( s.second ); }
            // ladder summary
            auto * cv = new TCanvas( "c_ladder_topbin", "", 700, 500 ); cv -> SetBottomMargin( 0.24 ); cv -> SetLeftMargin( 0.14 );
            const int n = top.size();
            auto * fr = new TH1D( "h_frame_ladder", ";;Top x_{J} bin, 0.83 < x_{J} < 1", n + 1, 0, n + 1 ); fr -> SetDirectory( nullptr );
            for ( int i = 0; i < n; ++i ) fr -> GetXaxis() -> SetBinLabel( i + 1, labs[i].c_str() ); fr -> GetXaxis() -> SetBinLabel( n + 1, "#times truth 0.77" );
            fr -> GetXaxis() -> LabelsOption( "v" ); fr -> GetXaxis() -> SetLabelSize( 0.045 ); fr -> SetMinimum( 0.6 ); fr -> SetMaximum( 2.6 ); fr -> GetYaxis() -> SetTitleOffset( 1.1 ); fr -> Draw( "AXIS" );
            const double st = hs -> GetBinContent( nx ), se = hs -> GetBinError( nx );
            auto * band = new TGraph(); band -> SetPoint( 0, 0, st - se ); band -> SetPoint( 1, n + 1, st - se ); band -> SetPoint( 2, n + 1, st + se ); band -> SetPoint( 3, 0, st + se ); band -> SetFillColorAlpha( kGray + 1, 0.35 ); band -> Draw( "F SAME" );
            TLine ls; ls.SetLineStyle( 2 ); ls.SetLineColor( kGray + 2 ); ls.DrawLine( 0, st, n + 1, st );
            auto * g = new TGraph(); for ( int i = 0; i < n; ++i ) g -> SetPoint( i, i + 0.5, top[i] ); g -> SetMarkerStyle( 20 ); g -> SetMarkerColor( kBlack ); g -> SetLineColor( kBlack ); g -> Draw( "PL SAME" );
            auto * g2 = new TGraph(); g2 -> SetPoint( 0, n + 0.5, top[n - 1] * 0.77 ); g2 -> SetMarkerStyle( 24 ); g2 -> SetMarkerColor( kRed + 1 ); g2 -> SetMarkerSize( 1.4 ); g2 -> Draw( "P SAME" );
            TLatex t; t.SetNDC(); t.SetTextFont( 42 ); t.SetTextSize( 0.045 ); t.DrawLatex( 0.18, 0.88, "#it{#bf{sPHENIX}} Internal" );
            t.SetTextSize( 0.033 ); t.DrawLatex( 0.18, 0.83, "Au+Au #sqrt{s_{NN}} = 200 GeV, 30-50 %, before the binning correction" );
            auto * lg = new TLegend( 0.18, 0.68, 0.80, 0.81 ); lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextSize( 0.032 );
            lg -> AddEntry( g, "Present chain, September ingredients added one by one", "PL" ); lg -> AddEntry( g2, "Last step #times truth-shape factor of the unrepaired truth", "P" ); lg -> AddEntry( band, "September result (stat.)", "F" ); lg -> Draw();
            cv -> RedrawAxis(); cv -> SaveAs( ( outdir + "/ladder_topbin.pdf" ).c_str() );
        }
    }
    // truth x_J, official over repaired (September worker, Block 9: 1 M MDC2 jet30 events)
    {
        const double r[7] = { 2.06, 1.68, 1.43, 1.30, 1.18, 0.99, 0.77 };
        auto * cv = new TCanvas( "c_truth_official_over_repaired", "", 500, 500 );
        auto * fr = cv -> DrawFrame( k_lo, 0., k_hi, 3.2, ";truth x_{J};Official truth / repaired truth" ); fr -> GetXaxis() -> SetNdivisions( 505 );
        auto * h = new TH1D( "h_truth_ratio", "", nx, xe.data() ); h -> SetDirectory( nullptr ); for ( int b = 1; b <= nx && b <= 7; ++b ) h -> SetBinContent( b, r[b - 1] );
        h -> SetLineColor( kAzure + 2 ); h -> SetLineWidth( 3 ); h -> Draw( "HIST SAME" );
        TLine one; one.SetLineStyle( 2 ); one.SetLineColor( kGray + 2 ); one.DrawLine( k_lo, 1, k_hi, 1 );
        TLatex t; t.SetNDC(); t.SetTextFont( 42 ); t.SetTextSize( 0.045 ); t.DrawLatex( 0.20, 0.88, "#it{#bf{sPHENIX}} Simulation" );
        t.SetTextSize( 0.033 ); t.DrawLatex( 0.20, 0.83, "PYTHIA 8 jet30 in HIJING, anti-k_{t} R = 0.3 truth jets" );
        t.DrawLatex( 0.20, 0.79, "Same events; official 2025-08 truth misses #eta and K^{0}" ); t.DrawLatex( 0.20, 0.75, "#LTx_{J}#GT 0.716 official, 0.764 repaired" );
        cv -> RedrawAxis(); cv -> SaveAs( ( outdir + "/truth_official_over_repaired.pdf" ).c_str() );
    }
    // timeline of the stored results (B13 trace)
    {
        const std::vector< std::pair<std::string, double> > T = { { "Sept.", 1.077 }, { "11-20", 1.60 }, { "11-22", 1.685 }, { "11-24", 1.734 }, { "12-04", 1.926 }, { "12-14", 1.761 }, { "12-17", 1.761 }, { "12-19 corr.", 2.096 }, { "12-22 corr.", 2.120 } };
        auto * cv = new TCanvas( "c_timeline_topbin", "", 700, 500 ); cv -> SetBottomMargin( 0.20 ); cv -> SetLeftMargin( 0.14 );
        const int n = T.size();
        auto * fr = new TH1D( "h_frame_timeline", ";;Top x_{J} bin, 0.83 < x_{J} < 1", n, 0, n ); fr -> SetDirectory( nullptr );
        for ( int i = 0; i < n; ++i ) fr -> GetXaxis() -> SetBinLabel( i + 1, T[i].first.c_str() ); fr -> GetXaxis() -> LabelsOption( "v" ); fr -> GetXaxis() -> SetLabelSize( 0.05 );
        fr -> SetMinimum( 0.6 ); fr -> SetMaximum( 3.0 ); fr -> GetYaxis() -> SetTitleOffset( 1.1 ); fr -> Draw( "AXIS" );
        auto * g = new TGraph(); for ( int i = 0; i < n; ++i ) g -> SetPoint( i, i + 0.5, T[i].second ); g -> SetMarkerStyle( 20 ); g -> SetLineColor( kBlack ); g -> Draw( "PL SAME" );
        TLatex t; t.SetNDC(); t.SetTextFont( 42 ); t.SetTextSize( 0.045 ); t.DrawLatex( 0.18, 0.88, "#it{#bf{sPHENIX}} Internal" );
        t.SetTextSize( 0.033 ); t.DrawLatex( 0.18, 0.83, "Au+Au #sqrt{s_{NN}} = 200 GeV, 30-50 %, stored results by date" ); t.DrawLatex( 0.18, 0.79, "\"corr.\": with the binning correction (factor 1.19)" );
        cv -> RedrawAxis(); cv -> SaveAs( ( outdir + "/timeline_topbin.pdf" ).c_str() );
    }
    std::cout << "Wrote the figures in " << outdir << std::endl;
    return 0;
}
#endif
