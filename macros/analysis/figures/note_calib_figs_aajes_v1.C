// note_calib_figs_aajes_v1.C (ppg14 note worker, 2026-12-17). Note figures of the calibration inputs of the A2W_AAJES_IS nominal:
//   emf_jes_calib_r03.pdf   p+p EM-fraction calibration (CDB JES_Calibration_EMfrac, h2d_jes_calib_r03 = calibrated pT against
//                           reco pT and EM fraction): calibrated / reco pT against reco pT for five EM fractions
//   residual_jes_mu.pdf     Au+Au residual: mean response mu against truth pT per EM-fraction interval and class (g_mu_c<c>_e<e>)
//                           with the fit a + b/pT + c/pT^2 (fm_<c>_<e>)
//   residual_jes_corr.pdf   the residual correction against reco pT per EM-fraction interval and class (h_jes_corr_c<c>),
//                           drawn as applied: held at its value at 25 GeV below 25 GeV
//   jer_smear_r03.pdf       pT-dependent smearing s of the response: nominal, upper, lower (h_jer_smear_r03_EMfracJES_*)
// Inputs are read only. Simulation-derived quantities carry the "Simulation" label; the smearing comes from p+p data and simulation
// and is labelled "Internal".
// Run: root -l -b -q 'note_calib_figs_aajes_v1.C("<emfrac payload>","<aa_residual_jes_v1.root>","<JERSmear file>","<outdir>")'
#ifndef _NOTE_CALIB_FIGS_AAJES_V1_C_
#define _NOTE_CALIB_FIGS_AAJES_V1_C_

#include <sPhenixStyle.C>

#include <TCanvas.h>
#include <TF1.h>
#include <TFile.h>
#include <TGraph.h>
#include <TGraphAsymmErrors.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TSystem.h>

#include <iostream>
#include <string>
#include <vector>

namespace CalibFigs
{
    const int k_col[ 5 ] = { kBlack, kAzure + 2, kRed + 1, kGreen + 3, kViolet - 1 };
    const int k_mk[ 5 ] = { 20, 21, 33, 34, 22 };
    const char * k_emf[ 5 ] = { "0 < f_{EM} < 0.2", "0.2 < f_{EM} < 0.4", "0.4 < f_{EM} < 0.6", "0.6 < f_{EM} < 0.8", "0.8 < f_{EM} < 1.0" };
    const double k_hold = 25.;   // the correction is held at its value at 25 GeV below 25 GeV (as applied)
    const char * k_cent[ 4 ] = { "0-10%", "10-30%", "30-50%", "50-90%" };

    void label( const double x, const double y, const std::string & status, const std::vector< std::string > & lines, const double size = 0.04 )
    {
        TLatex l;
        l.SetNDC();
        l.SetTextFont( 42 );
        l.SetTextSize( size * 1.15 );
        l.DrawLatex( x, y, ( "#it{#bf{sPHENIX}} " + status ).c_str() );
        l.SetTextSize( size );
        double yy = y;
        for( const auto & s : lines ) { yy -= 1.3 * size; l.DrawLatex( x, yy, s.c_str() ); }
    }
}

int note_calib_figs_aajes_v1( const std::string & emf_file = "",
                              const std::string & res_file = "",
                              const std::string & jer_file = "",
                              const std::string & outdir   = "plots/calib" )
{
    SetsPhenixStyle();
    gSystem -> Exec( ( "mkdir -p " + outdir ).c_str() );
    auto * fe = TFile::Open( emf_file.c_str() );
    auto * fr = TFile::Open( res_file.c_str() );
    auto * fj = TFile::Open( jer_file.c_str() );
    if( !fe || fe -> IsZombie() || !fr || fr -> IsZombie() || !fj || fj -> IsZombie() ) { std::cout << "missing input" << std::endl; return 1; }

    // ---- 1. p+p EM-fraction calibration
    {
        auto * h = (TH2D *) fe -> Get( "h2d_jes_calib_r03" );
        if( !h ) { std::cout << "no h2d_jes_calib_r03" << std::endl; return 1; }
        auto * c = new TCanvas( "c_emf_calib", "", 500, 500 );
        auto * fr1 = c -> DrawFrame( 5., 1.0, 80., 1.9 );
        fr1 -> SetTitle( ";p_{T}^{reco} [GeV];p_{T}^{calib} / p_{T}^{reco}" );
        auto * leg = new TLegend( 0.60, 0.52, 0.93, 0.74 );
        leg -> SetBorderSize( 0 ); leg -> SetFillStyle( 0 ); leg -> SetTextSize( 0.035 );
        const double fem[ 5 ] = { 0.1, 0.3, 0.5, 0.7, 0.9 };
        for( int e = 0; e < 5; e++ )
        {
            auto * g = new TGraph();
            const int by = h -> GetYaxis() -> FindBin( fem[ e ] );
            for( int bx = h -> GetXaxis() -> FindBin( 5.01 ); bx <= h -> GetXaxis() -> FindBin( 79.99 ); bx += 4 )
            {
                const double x = h -> GetXaxis() -> GetBinCenter( bx ), y = h -> GetBinContent( bx, by );
                if( y > 0 ) g -> SetPoint( g -> GetN(), x, y / x );
            }
            g -> SetLineColor( CalibFigs::k_col[ e ] ); g -> SetLineWidth( 2 ); g -> SetLineStyle( e == 0 ? 1 : e + 1 );
            g -> Draw( "L SAME" );
            leg -> AddEntry( g, Form( "f_{EM} = %.1f", fem[ e ] ), "l" );
        }
        leg -> Draw();
        CalibFigs::label( 0.36, 0.88, "Simulation", { "PYTHIA 8 p+p #sqrt{s} = 200 GeV", "anti-k_{t} R = 0.3, EM-fraction calibration" }, 0.035 );
        gPad -> RedrawAxis();
        c -> SaveAs( ( outdir + "/emf_jes_calib_r03.pdf" ).c_str() );
        std::cout << "Wrote " << outdir << "/emf_jes_calib_r03.pdf" << std::endl;
    }

    // ---- 2. and 3. residual: mean response and correction, 2 x 2 classes
    for( int what = 0; what < 2; what++ )
    {
        auto * c = new TCanvas( what == 0 ? "c_res_mu" : "c_res_corr", "", 1000, 1000 );
        c -> Divide( 2, 2, 0.001, 0.001 );
        for( int cl = 0; cl < 4; cl++ )
        {
            c -> cd( cl + 1 );
            gPad -> SetTopMargin( 0.04 ); gPad -> SetRightMargin( 0.04 );
            auto * frm = gPad -> DrawFrame( 8., what == 0 ? 0.70 : 0.90, 72., what == 0 ? 1.55 : 1.30 );
            frm -> SetTitle( what == 0 ? ";p_{T}^{truth} [GeV];Mean response #mu" : ";p_{T}^{reco} [GeV];Residual correction c" );
            auto * one = new TLine( 8., 1., 72., 1. );
            one -> SetLineStyle( 2 ); one -> SetLineColor( kGray + 2 ); one -> Draw();
            auto * leg = new TLegend( 0.55, 0.50, 0.93, 0.74 );
            leg -> SetBorderSize( 0 ); leg -> SetFillStyle( 0 ); leg -> SetTextSize( 0.035 );
            for( int e = 0; e < 5; e++ )
            {
                if( what == 0 )
                {
                    auto * g = (TGraphErrors *) fr -> Get( Form( "g_mu_c%d_e%d", cl, e ) );
                    auto * f = (TF1 *) fr -> Get( Form( "fm_%d_%d", cl, e ) );
                    if( !g || !f ) { std::cout << "missing g_mu / fm " << cl << " " << e << std::endl; return 1; }
                    g -> SetMarkerStyle( CalibFigs::k_mk[ e ] ); g -> SetMarkerColor( CalibFigs::k_col[ e ] ); g -> SetLineColor( CalibFigs::k_col[ e ] );
                    g -> SetMarkerSize( 1.0 );
                    f -> SetLineColor( CalibFigs::k_col[ e ] ); f -> SetLineWidth( 1 ); f -> SetRange( 10., 70. );
                    f -> Draw( "SAME" );
                    g -> Draw( "P SAME" );
                    leg -> AddEntry( g, CalibFigs::k_emf[ e ], "p" );
                }
                else
                {
                    auto * h = (TH2D *) fr -> Get( Form( "h_jes_corr_c%d", cl ) );
                    if( !h ) { std::cout << "missing h_jes_corr_c" << cl << std::endl; return 1; }
                    auto * g = new TGraph();
                    for( int bx = 1; bx <= h -> GetNbinsX(); bx++ )
                    {
                        const double x = h -> GetXaxis() -> GetBinCenter( bx );
                        if( x < 10. || x > 70. ) continue;
                        g -> SetPoint( g -> GetN(), x, h -> GetBinContent( h -> GetXaxis() -> FindBin( x < CalibFigs::k_hold ? CalibFigs::k_hold + 0.01 : x ), e + 1 ) );
                    }
                    g -> SetLineColor( CalibFigs::k_col[ e ] ); g -> SetLineWidth( 2 ); g -> SetLineStyle( e == 0 ? 1 : e + 1 );
                    g -> Draw( "L SAME" );
                    leg -> AddEntry( g, CalibFigs::k_emf[ e ], "l" );
                }
            }
            leg -> Draw();
            CalibFigs::label( 0.20, 0.90, "Simulation", { "PYTHIA 8 + HIJING Au+Au #sqrt{s_{NN}} = 200 GeV", Form( "anti-k_{t} R = 0.3, %s", CalibFigs::k_cent[ cl ] ) }, 0.037 );
            gPad -> RedrawAxis();
        }
        const std::string out = outdir + ( what == 0 ? "/residual_jes_mu.pdf" : "/residual_jes_corr.pdf" );
        c -> SaveAs( out.c_str() );
        std::cout << "Wrote " << out << std::endl;
    }

    // ---- 4. pT-dependent smearing
    {
        auto * hn = (TH1D *) fj -> Get( "h_jer_smear_r03_EMfracJES_nominal" );
        auto * hu = (TH1D *) fj -> Get( "h_jer_smear_r03_EMfracJES_sysup" );
        auto * hd = (TH1D *) fj -> Get( "h_jer_smear_r03_EMfracJES_sysdown" );
        if( !hn || !hu || !hd ) { std::cout << "missing smear histograms" << std::endl; return 1; }
        auto * c = new TCanvas( "c_jer_smear", "", 500, 500 );
        auto * frm = c -> DrawFrame( 8., 0., 60., 0.20 );
        frm -> SetTitle( ";p_{T}^{truth} [GeV];Smearing s" );
        frm -> GetYaxis() -> SetNdivisions( 505 );
        auto * band = new TGraphAsymmErrors();
        auto * gn = new TGraph(); auto * gu = new TGraph(); auto * gd = new TGraph();
        for( int b = 1; b <= hn -> GetNbinsX(); b++ )
        {
            const double x = hn -> GetBinCenter( b );
            if( x < 8. || x > 60. ) continue;
            const int n = gn -> GetN();
            gn -> SetPoint( n, x, hn -> GetBinContent( b ) );
            gu -> SetPoint( n, x, hu -> GetBinContent( b ) );
            gd -> SetPoint( n, x, hd -> GetBinContent( b ) );
            band -> SetPoint( n, x, hn -> GetBinContent( b ) );
            band -> SetPointError( n, 0, 0, hn -> GetBinContent( b ) - hd -> GetBinContent( b ), hu -> GetBinContent( b ) - hn -> GetBinContent( b ) );
        }
        band -> SetFillColorAlpha( kAzure + 2, 0.35 ); band -> SetLineWidth( 0 );
        band -> Draw( "3 SAME" );
        gu -> SetLineColor( kAzure + 2 ); gu -> SetLineStyle( 2 ); gu -> SetLineWidth( 2 ); gu -> Draw( "L SAME" );
        gd -> SetLineColor( kAzure + 2 ); gd -> SetLineStyle( 7 ); gd -> SetLineWidth( 2 ); gd -> Draw( "L SAME" );
        gn -> SetLineColor( kBlack ); gn -> SetLineWidth( 2 ); gn -> Draw( "L SAME" );
        auto * leg = new TLegend( 0.55, 0.56, 0.93, 0.72 );
        leg -> SetBorderSize( 0 ); leg -> SetFillStyle( 0 ); leg -> SetTextSize( 0.035 );
        leg -> AddEntry( gn, "Nominal", "l" );
        leg -> AddEntry( gu, "Upper", "l" );
        leg -> AddEntry( gd, "Lower", "l" );
        leg -> Draw();
        CalibFigs::label( 0.36, 0.88, "Internal", { "p+p #sqrt{s} = 200 GeV", "anti-k_{t} R = 0.3, EM-fraction calibration" }, 0.035 );
        gPad -> RedrawAxis();
        c -> SaveAs( ( outdir + "/jer_smear_r03.pdf" ).c_str() );
        std::cout << "Wrote " << outdir << "/jer_smear_r03.pdf" << std::endl;
    }
    return 0;
}
#endif
