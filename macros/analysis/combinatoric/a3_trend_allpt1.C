// cos 3 delta-phi coefficient of the combinatoric shape as a smooth function of the partner pT only (2026-12-01, user request: use the
// smooth a3 function, independent of the leading pT, instead of the per-bin fit value, in every centrality class).
// Sample of the nominal harmonic fit: leading jet with every other accepted jet, |delta eta| > 0.8, fit B (1 + 2 a2 cos 2x + 2 a3 cos 3x)
// on 0-2.5 (likelihood, a2 and a3 in [0, 0.5]); selection as dphi_deta_fits.C. Here all leading bins from lmin up are added before
// the fit, per partner pT bin; then a3 = p0 + p1 * pT2 (bin center) is fitted to the bins with at least minpairs pairs.
// Also printed: a3 per leading bin against the trend (chi2), as a check of the independence of the leading pT.
//   root -l -b -q '$DIJET_ANA/macros/analysis/combinatoric/a3_trend_allpt1.C("$COMB_DIR/trend/a3_allpt1", 7, 300)'      0-10 and 10-30 %
//   root -l -b -q '$DIJET_ANA/macros/analysis/combinatoric/a3_trend_allpt1.C("$COMB_DIR/trend/a3_allpt1_l5", 5, 100)'   30-50 % (and 50-90 %)
// Data input: $AUAU_DATA_FILE. The CONFIG lines of the output text are the FLOW_A3_TREND_C<c> / FLOW_A3_TREND_COV_C<c> keys of the configs.
#ifndef _A3_TREND_ALLPT1_C_
#define _A3_TREND_ALLPT1_C_

#include <sPhenixStyle.C>

#include <TCanvas.h>
#include <TF1.h>
#include <TFile.h>
#include <TFitResult.h>
#include <TFitResultPtr.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TH1F.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TMath.h>
#include <TPad.h>
#include <TString.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TTree.h>
#include <TVector2.h>

#include <cmath>
#include <cstdio>
#include <iostream>
#include <vector>

void a3_trend_allpt1( const char * outdir = ".", int lmin = 7, double minpairs = 300 )
{
    SetsPhenixStyle(); gStyle->SetOptStat( 0 ); gStyle->SetErrorX( 0 ); gStyle->SetEndErrorSize( 0 ); gSystem->mkdir( outdir, true );
    const int nb = 15, ce[5] = { 0, 10, 30, 50, 90 }, S0 = 1, S1 = 7, NL = 4; double ptb[nb + 1]; for ( int i = 0; i <= nb; ++i ) ptb[i] = 7. * TMath::Power( 1.19951, i );
    // h[class][leading group][partner bin]: group 0 = all leading bins >= lmin, 1..3 = leading bins lmin, lmin+1, lmin+2
    TH1D * h[4][NL][nb]; for ( int c = 0; c < 4; ++c ) for ( int g = 0; g < NL; ++g ) for ( int j = S0; j <= S1; ++j ) h[c][g][j] = new TH1D( Form( "h_c%d_g%d_%d", c, g, j ), ";#Delta#phi;pairs", 32, 0, TMath::Pi() );
    TFile * f = TFile::Open( gSystem->Getenv( "AUAU_DATA_FILE" ) ); if ( !f || f->IsZombie() ) { printf( "no data input: source setup.sh (AUAU_DATA_FILE)\n" ); return; } TTree * t = (TTree *) f->Get( "T" );
    int cent, untimed; float z; std::vector< float > * pt = 0, * e = 0, * eu = 0, * phi = 0, * eta = 0; std::vector< int > * acc = 0;
    t->SetBranchStatus( "*", 0 ); for ( auto b : { "cent", "zvrtx", "mbd_untimed", "jet_pT", "jet_E", "jet_unsub_E", "jet_phi", "jet_eta", "jet_accept_eta" } ) t->SetBranchStatus( b, 1 );
    t->SetBranchAddress( "cent", &cent ); t->SetBranchAddress( "zvrtx", &z ); t->SetBranchAddress( "mbd_untimed", &untimed ); t->SetBranchAddress( "jet_pT", &pt ); t->SetBranchAddress( "jet_E", &e ); t->SetBranchAddress( "jet_unsub_E", &eu ); t->SetBranchAddress( "jet_phi", &phi ); t->SetBranchAddress( "jet_eta", &eta ); t->SetBranchAddress( "jet_accept_eta", &acc );
    auto bin = [&]( double p ) { for ( int i = 0; i < nb; ++i ) if ( p >= ptb[i] && p < ptb[i + 1] ) return i; return -1; };
    for ( Long64_t i = 0, n = t->GetEntries(); i < n; ++i )
    {
        t->GetEntry( i ); if ( std::fabs( z ) > 60 || untimed > 0 || cent < 0 || cent >= 90 ) continue; const int c = cent < 10 ? 0 : ( cent < 30 ? 1 : ( cent < 50 ? 2 : 3 ) );
        int i1 = -1, n2 = 0; for ( size_t j = 0; j < pt->size(); ++j ) { if ( pt->at( j ) < ptb[1] || e->at( j ) < 0 || eu->at( j ) < 0 || acc->at( j ) != 1 ) continue; ++n2; if ( i1 < 0 || pt->at( j ) > pt->at( i1 ) ) i1 = j; }
        if ( i1 < 0 || n2 < 2 ) continue; const int l = bin( pt->at( i1 ) ); if ( l < lmin ) continue;
        for ( size_t q = 0; q < pt->size(); ++q )
        {
            if ( (int) q == i1 || pt->at( q ) < ptb[1] || e->at( q ) < 0 || eu->at( q ) < 0 || acc->at( q ) != 1 ) continue; const int jq = bin( pt->at( q ) ); if ( jq < S0 || jq > S1 ) continue;
            if ( std::fabs( eta->at( i1 ) - eta->at( q ) ) <= 0.8 ) continue; const double x = std::fabs( TVector2::Phi_mpi_pi( phi->at( i1 ) - phi->at( q ) ) );
            h[c][0][jq]->Fill( x ); if ( l - lmin < NL - 1 ) h[c][1 + l - lmin][jq]->Fill( x );
        }
    }
    TF1 * ff = new TF1( "ff", "[0] * ( 1 + 2 * [1] * cos( 2 * x ) + 2 * [2] * cos( 3 * x ) )", 0, 2.5 ); ff->SetParLimits( 1, 0, 0.5 ); ff->SetParLimits( 2, 0, 0.5 );
    FILE * txt = fopen( Form( "%s/a3_trend_allpt1.txt", outdir ), "w" );
    if ( !txt ) { std::cerr << "a3_trend_allpt1: cannot write to " << outdir << std::endl; return; }
    fprintf( txt, "a3 of the |delta eta| > 0.8 inclusive pairs, all leading bins from %.1f GeV added; trend a3 = p0 + p1 * pT2 fitted to bins with >= %.0f pairs\n", ptb[lmin], minpairs );
    TFile * fo = TFile::Open( Form( "%s/a3_trend_allpt1.root", outdir ), "RECREATE" );
    TCanvas * cv = new TCanvas( "cv", "", 2000, 620 ); cv->Divide( 4, 1, 0, 0 ); const int col[NL] = { kBlack, kAzure + 2, kRed + 1, kGreen + 2 };
    for ( int c = 0; c < 4; ++c )
    {
        TGraphErrors * g[NL]; double a3v[NL][nb], a3e[NL][nb]; for ( int q = 0; q < NL; ++q ) { g[q] = new TGraphErrors(); for ( int j = 0; j < nb; ++j ) a3v[q][j] = a3e[q][j] = -1; }
        fprintf( txt, "class %d (%d-%d %%)\n", c, ce[c], ce[c + 1] );
        for ( int q = 0; q < NL; ++q )
        {
            fprintf( txt, "%s", q == 0 ? "  all leading:" : Form( "  leading %.0f-%.0f GeV:", ptb[lmin + q - 1], ptb[lmin + q] ) );
            for ( int j = S0; j <= S1; ++j )
            {
                TH1D * hh = h[c][q][j]; const double nfit = hh->Integral( 1, hh->FindBin( 2.5 - 1e-4 ) ); hh->Write(); if ( nfit < ( q == 0 ? minpairs : 100 ) ) continue;
                ff->SetParameters( nfit / 26., 0.05, 0.05 ); hh->Fit( ff, "QLR0" ); a3v[q][j] = ff->GetParameter( 2 ); a3e[q][j] = ff->GetParError( 2 ); const double x = 0.5 * ( ptb[j] + ptb[j + 1] );
                const int k = g[q]->GetN(); g[q]->SetPoint( k, x + 0.25 * ( q - 1.5 ) * ( q > 0 ), a3v[q][j] ); g[q]->SetPointError( k, 0, a3e[q][j] );
                fprintf( txt, "  pT2 %.1f: a3 %.3f+-%.3f a2 %.3f+-%.3f (%.0f)", x, a3v[q][j], a3e[q][j], ff->GetParameter( 1 ), ff->GetParError( 1 ), nfit );
            }
            fprintf( txt, "\n" );
        }
        TF1 * tr = new TF1( Form( "tr%d", c ), "pol1", ptb[S0], ptb[S1 + 1] ); double p0 = 0, p1 = 0, ep0 = 0, ep1 = 0, chi = 0; int ndf = 0; bool ok = false;
        double c01 = 0; if ( g[0]->GetN() >= 3 ) { TFitResultPtr r = g[0]->Fit( tr, "Q0S" ); p0 = tr->GetParameter( 0 ); p1 = tr->GetParameter( 1 ); ep0 = tr->GetParError( 0 ); ep1 = tr->GetParError( 1 ); c01 = r->CovMatrix( 0, 1 ); chi = tr->GetChisquare(); ndf = tr->GetNDF(); ok = true; }
        else if ( g[0]->GetN() >= 1 ) { tr->FixParameter( 1, 0 ); g[0]->Fit( tr, "Q0" ); p0 = tr->GetParameter( 0 ); ep0 = tr->GetParError( 0 ); chi = tr->GetChisquare(); ndf = tr->GetNDF(); ok = true; }
        if ( ok ) fprintf( txt, "  TREND class %d: a3 = %.4f + %.5f * pT2 (errors %.4f, %.5f; chi2 %.1f / %d; %d points%s)\n", c, p0, p1, ep0, ep1, chi, ndf, g[0]->GetN(), g[0]->GetN() < 3 ? ", constant" : "" ); if ( ok ) fprintf( txt, "  CONFIG class %d: FLOW_A3_TREND %.5f:%.6f  FLOW_A3_TREND_COV %.4e:%.4e:%.4e\n", c, p0, p1, ep0 * ep0, c01, ep1 * ep1 ); else fprintf( txt, "  TREND class %d: no fitted bin\n", c );
        // independence of the leading pT: single leading bins against the trend
        for ( int q = 1; q < NL && ok; ++q ) { double x2 = 0; int np = 0; for ( int j = S0; j <= S1; ++j ) if ( a3e[q][j] > 0 ) { const double m = p0 + p1 * 0.5 * ( ptb[j] + ptb[j + 1] ); x2 += TMath::Power( ( a3v[q][j] - m ) / a3e[q][j], 2 ); ++np; } if ( np ) fprintf( txt, "  leading %.0f-%.0f GeV against the trend: chi2 %.1f / %d\n", ptb[lmin + q - 1], ptb[lmin + q], x2, np ); }
        cv->cd( c + 1 ); gPad->SetTicks( 1, 1 ); if ( c == 0 ) gPad->SetLeftMargin( 0.2 ); gPad->SetBottomMargin( 0.17 ); gPad->SetTopMargin( 0.12 ); if ( c == 3 ) gPad->SetRightMargin( 0.03 );
        TH1F * fr = gPad->DrawFrame( 7.5, -0.05, 26, 0.45 ); fr->GetXaxis()->SetTitle( "#it{p}_{T,2} (GeV)" ); fr->GetYaxis()->SetTitle( c == 0 ? "#it{a}_{3}" : "" ); fr->GetXaxis()->SetNdivisions( 505 );
        for ( int q = NL - 1; q >= 0; --q ) { g[q]->SetMarkerColor( col[q] ); g[q]->SetLineColor( col[q] ); g[q]->SetMarkerStyle( q == 0 ? 20 : 24 + q ); g[q]->SetMarkerSize( q == 0 ? 1.6 : 1.2 ); if ( g[q]->GetN() ) g[q]->Draw( "PZ" ); }
        if ( ok ) { tr->SetLineColor( kBlack ); tr->SetLineWidth( 2 ); tr->Draw( "same" ); }
        TLatex tl; tl.SetNDC(); tl.SetTextSize( 0.06 ); tl.DrawLatex( c == 0 ? 0.25 : 0.08, 0.80, Form( "%d#minus%d%%", ce[c], ce[c + 1] ) );
        if ( c == 0 ) { tl.SetTextSize( 0.052 ); tl.DrawLatex( 0.2, 0.93, "#bf{#it{sPHENIX}} Internal  Au+Au 200 GeV  |#Delta#eta| > 0.8 pairs" ); }
        if ( c == 3 ) { TLegend * lg = new TLegend( 0.08, 0.52, 0.95, 0.78 ); lg->SetBorderSize( 0 ); lg->SetFillStyle( 0 ); lg->SetTextSize( 0.05 ); lg->AddEntry( g[0], Form( "all #it{p}_{T,1} > %.0f GeV, with linear fit", ptb[lmin] ), "p" ); for ( int q = 1; q < NL; ++q ) lg->AddEntry( g[q], Form( "%.0f < #it{p}_{T,1} < %.0f GeV", ptb[lmin + q - 1], ptb[lmin + q] ), "p" ); lg->Draw(); }
    }
    fclose( txt ); cv->SaveAs( Form( "%s/fig_a3_trend_allpt1.png", outdir ) ); fo->Close();
}

#endif
