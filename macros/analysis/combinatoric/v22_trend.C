// v22 of the |delta eta| > 0.8 inclusive pairs against pT,2 (2026-12-02, test of a smooth v22, not the nominal). Reads the histograms of
// a3_trend_allpt1.C (0-30 %: leading > 25 GeV; 30-50 %: leading > 17.4 GeV). Fit B (1 + 2 v22 cos 2x + 2 v33 cos 3x) on 0-2.5 with v33
// fixed to its trend; linear trend v22 = q0 + q1 pT2 of the all-leading sample, and the single leading bins against it.
//   root -l -b -q '$DIJET_ANA/macros/analysis/combinatoric/v22_trend.C("$COMB_DIR/trend/v22_trend", "$COMB_DIR/trend", "$AUAU_CONFIG")'
// a3dir holds a3_allpt1/ and a3_allpt1_l5/ (outputs of a3_trend_allpt1.C); the v33 trend is read from FLOW_A3_TREND_C<c> of the config.
// The TREND lines of the output text are the FLOW_A2_TREND_C<c> / FLOW_A2_TREND_COV_C<c> keys of the configs.
#ifndef _V22_TREND_C_
#define _V22_TREND_C_

#include <TEnv.h>
#include <TF1.h>
#include <TFile.h>
#include <TFitResult.h>
#include <TFitResultPtr.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TMath.h>
#include <TString.h>
#include <TSystem.h>

#include <cstdio>
#include <iostream>

void v22_trend( const char * outdir, const char * a3dir, const char * config )
{
    gSystem->mkdir( outdir, true ); const int nb = 15; double e[nb + 1]; for ( int i = 0; i <= nb; ++i ) e[i] = 7.0 * TMath::Power( 1.19951, i );
    double tp0[3] = { 0, 0, 0 }, tp1[3] = { 0, 0, 0 }; const char * B = a3dir; TEnv env( config );
    for ( int c = 0; c < 3; ++c ) { TString s = env.GetValue( Form( "FLOW_A3_TREND_C%d", c ), "" ); if ( sscanf( s.Data(), "%lf:%lf", &tp0[c], &tp1[c] ) != 2 ) { printf( "no FLOW_A3_TREND_C%d in %s\n", c, config ); return; } }
    TFile * f7 = TFile::Open( Form( "%s/a3_allpt1/a3_trend_allpt1.root", B ) ), * f5 = TFile::Open( Form( "%s/a3_allpt1_l5/a3_trend_allpt1.root", B ) );
    TF1 * ff = new TF1( "ff", "[0] * ( 1 + 2 * [1] * cos( 2 * x ) + 2 * [2] * cos( 3 * x ) )", 0, 2.5 ); ff->SetParLimits( 1, 0, 0.5 );
    FILE * txt = fopen( Form( "%s/v22_trend.txt", outdir ), "w" );
    if ( !txt ) { std::cerr << "v22_trend: cannot write to " << outdir << std::endl; return; }
    for ( int c = 0; c < 3; ++c )
    {
        TFile * f = c < 2 ? f7 : f5; const int lmin = c < 2 ? 7 : 5; const double minp = c < 2 ? 300 : 100; double v[4][nb], ev[4][nb]; TGraphErrors * g = new TGraphErrors();
        fprintf( txt, "class %d\n", c );
        for ( int q = 0; q < 4; ++q ) { fprintf( txt, q == 0 ? "  all leading > %.1f GeV:" : "  leading bin %.0f GeV up:", e[lmin + ( q ? q - 1 : 0 )] );
            for ( int j = 1; j <= 7; ++j ) { v[q][j] = ev[q][j] = -1; TH1D * h = (TH1D *) f->Get( Form( "h_c%d_g%d_%d", c, q, j ) ); if ( !h ) continue; const double n = h->Integral( 1, h->FindBin( 2.5 - 1e-4 ) ); if ( n < ( q == 0 ? minp : 100 ) ) continue;
                const double x = 0.5 * ( e[j] + e[j + 1] ); ff->SetParameters( n / 26., 0.1, 0 ); ff->FixParameter( 2, TMath::Max( 0., tp0[c] + tp1[c] * x ) ); h->Fit( ff, "QLR0" ); v[q][j] = ff->GetParameter( 1 ); ev[q][j] = ff->GetParError( 1 );
                fprintf( txt, "  %.1f: %.3f+-%.3f", x, v[q][j], ev[q][j] ); if ( q == 0 ) { const int k = g->GetN(); g->SetPoint( k, x, v[q][j] ); g->SetPointError( k, 0, ev[q][j] ); } }
            fprintf( txt, "\n" ); }
        TF1 * tr = new TF1( "tr", "pol1", 8, 26 ); TFitResultPtr r = g->Fit( tr, "Q0S" ); const double q0 = tr->GetParameter( 0 ), q1 = tr->GetParameter( 1 );
        fprintf( txt, "  TREND class %d: v22 = %.5f + %.6f * pT2 (errors %.4f, %.5f; chi2 %.1f / %d)  COV %.4e:%.4e:%.4e\n", c, q0, q1, tr->GetParError( 0 ), tr->GetParError( 1 ), tr->GetChisquare(), tr->GetNDF(), r->CovMatrix( 0, 0 ), r->CovMatrix( 0, 1 ), r->CovMatrix( 1, 1 ) );
        for ( int q = 1; q < 4; ++q ) { double x2 = 0; int np = 0; for ( int j = 1; j <= 7; ++j ) if ( ev[q][j] > 0 ) { x2 += TMath::Power( ( v[q][j] - q0 - q1 * 0.5 * ( e[j] + e[j + 1] ) ) / ev[q][j], 2 ); ++np; } if ( np ) fprintf( txt, "  leading %.0f-%.0f GeV against the trend: chi2 %.1f / %d\n", e[lmin + q - 1], e[lmin + q], x2, np ); }
    }
    fclose( txt );
}

#endif
