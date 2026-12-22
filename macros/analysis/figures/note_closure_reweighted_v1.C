// note_closure_reweighted_v1.C (PPG-14, 2026-12-21): closure of the unfolding chain on a reweighted truth, from the files written by
// crosschecks/closure_reweighted_run_v1.sh (<dir>/c<c>.root: h_ctrue_<gen>, h_cxj_<gen>_perbin_it<k>, h_cbias_<gen>_perbin).
// J. Nagle's final review, check 2. Per class: unfolded / input per x_J bin for the analysis chain (per-bin prior, one update,
// final pass 2 iterations) and for 4 and 10 iterations of the final pass, for two input truths:
//   xjdata     = simulation truth x the measured x_J shape (the reviewer's test)
//   perbindata = simulation truth x the per-bin (pT1, pT2) weights of the first unfolding pass of the data
// No statistical fluctuations: a deviation from 1 is a bias of the method. Projections (no binning correction).
// Output: <outdir>/closure_reweighted_<gen>.pdf (four pads), <outdir>/closure_reweighted.txt.
//   root -l -b -q 'note_closure_reweighted_v1.C("<dir>","<outdir>")'
#ifndef _NOTE_CLOSURE_REWEIGHTED_V1_C_
#define _NOTE_CLOSURE_REWEIGHTED_V1_C_

#include <sPhenixStyle.C>

#include <TCanvas.h>
#include <TFile.h>
#include <TH1D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TSystem.h>

#include <cmath>
#include <fstream>
#include <iostream>
#include <string>

int note_closure_reweighted_v1( const std::string & dir    = "closure_reweighted"
                              , const std::string & outdir = "plots/closure_reweighted_v1" )
{
    SetsPhenixStyle();
    gSystem -> Exec( ( "mkdir -p " + outdir ).c_str() );
    const int k_ncls = 4, k_first = 9, k_nx = 7, k_ngen = 2, k_nit = 3;   // x_J bins 9-15 of the 15-bin axis = 0.28-1
    const char * cls[k_ncls] = { "0-10 %", "10-30 %", "30-50 %", "50-90 %" };
    const char * gen[k_ngen] = { "xjdata", "perbindata" };
    const char * gtitle[k_ngen] = { "Input: simulation #times measured x_{J} shape", "Input: simulation #times per-bin weights of the data" };
    const int its[k_nit] = { 2, 4, 10 };
    const int col[k_nit] = { kBlack, kAzure + 2, kRed + 1 };
    const int mk[k_nit] = { 20, 25, 27 };
    std::ofstream txt( outdir + "/closure_reweighted.txt" );
    txt << "note_closure_reweighted_v1: " << dir << " (projection; per-bin prior, one update, prior pass 2 iterations; no fluctuations)\n";

    auto label = [ ]( double x, double y, const std::string & s, double size = 0.05 )
    {
        TLatex l; l.SetNDC(); l.SetTextFont( 42 ); l.SetTextSize( size ); l.DrawLatex( x, y, s.c_str() );
    };
    // unit area over 0.28-1, then mean
    auto norm_mean = [ & ]( TH1D * h )
    {
        double s = 0.0, m = 0.0;
        for ( int b = k_first; b < k_first + k_nx; ++b ) { s += h -> GetBinContent( b ) * h -> GetBinWidth( b ); }
        for ( int b = k_first; b < k_first + k_nx; ++b )
        {
            h -> SetBinContent( b, h -> GetBinContent( b ) / s );
            m += h -> GetBinContent( b ) * h -> GetBinWidth( b ) * h -> GetBinCenter( b );
        }
        return m;
    };

    for ( int g = 0; g < k_ngen; ++g )
    {
        auto * c = new TCanvas( Form( "c_closure_reweighted_%s", gen[ g ] ), "", 900, 800 );
        c -> Divide( 2, 2, 0.001, 0.001 );
        txt << "\n" << gen[ g ] << ": unfolded / input per x_J bin (0.28-1), then <x_J> unfolded - input\n";
        for ( int ic = 0; ic < k_ncls; ++ic )
        {
            const std::string fn = dir + Form( "/c%d.root", ic );
            auto * f = TFile::Open( fn.c_str() );
            if ( !f || f -> IsZombie() ) { std::cout << "ERROR: cannot open " << fn << std::endl; return 1; }
            auto * h_true = dynamic_cast< TH1D * >( f -> Get( Form( "h_ctrue_%s", gen[ g ] ) ) );
            if ( !h_true ) { std::cout << "ERROR: no h_ctrue_" << gen[ g ] << " in " << fn << std::endl; return 1; }
            h_true = dynamic_cast< TH1D * >( h_true -> Clone( Form( "h_true_%s_%d", gen[ g ], ic ) ) );
            const double m_true = norm_mean( h_true );
            auto * pad = c -> cd( ic + 1 );
            pad -> SetLeftMargin( 0.15 ); pad -> SetBottomMargin( 0.15 ); pad -> SetTopMargin( 0.04 ); pad -> SetRightMargin( 0.04 );
            auto * fr = pad -> DrawFrame( 0.28, 0.0, 1.0, 2.9, ";x_{J};Unfolded / input" );
            fr -> GetXaxis() -> SetNdivisions( 505 );
            auto * one = new TLine( 0.28, 1.0, 1.0, 1.0 ); one -> SetLineStyle( 2 ); one -> SetLineColor( kGray + 2 ); one -> Draw();
            auto * leg = new TLegend( 0.19, 0.58, 0.60, 0.76 ); leg -> SetBorderSize( 0 ); leg -> SetFillStyle( 0 ); leg -> SetTextSize( 0.042 );
            for ( int k = 0; k < k_nit; ++k )
            {
                auto * h = dynamic_cast< TH1D * >( f -> Get( Form( "h_cxj_%s_perbin_it%d", gen[ g ], its[ k ] ) ) );
                if ( !h ) { std::cout << "ERROR: no h_cxj_" << gen[ g ] << "_perbin_it" << its[ k ] << " in " << fn << std::endl; return 1; }
                h = dynamic_cast< TH1D * >( h -> Clone( Form( "h_r_%s_%d_%d", gen[ g ], ic, k ) ) );
                const double m = norm_mean( h );
                txt << "  " << cls[ ic ] << "  final pass " << its[ k ] << ":";
                for ( int b = k_first; b < k_first + k_nx; ++b )
                {
                    const double r = ( h_true -> GetBinContent( b ) > 0 ? h -> GetBinContent( b ) / h_true -> GetBinContent( b ) : 0.0 );
                    h -> SetBinContent( b, r ); h -> SetBinError( b, 0.0 );
                    txt << Form( " %.3f", r );
                }
                txt << Form( "   d<x_J> %+.4f (input %.4f)\n", m - m_true, m_true );
                h -> GetXaxis() -> SetRange( k_first, k_first + k_nx - 1 );
                h -> SetMarkerStyle( mk[ k ] ); h -> SetMarkerColor( col[ k ] ); h -> SetLineColor( col[ k ] );
                h -> SetMarkerSize( k == 2 ? 1.5 : 1.1 );
                h -> Draw( "P HIST SAME" );
                leg -> AddEntry( h, Form( "final pass %d iterations%s", its[ k ], k == 0 ? " (analysis)" : "" ), "p" );
            }
            leg -> Draw();
            label( 0.19, 0.89, "#it{#bf{sPHENIX}} Simulation" );
            label( 0.19, 0.83, Form( "Au+Au %s, anti-k_{t} R = 0.3", cls[ ic ] ), 0.042 );
            label( 0.19, 0.775, gtitle[ g ], 0.038 );
            pad -> RedrawAxis();
        }
        const std::string out = outdir + Form( "/closure_reweighted_%s.pdf", gen[ g ] );
        c -> SaveAs( out.c_str() );
        std::cout << "Wrote " << out << std::endl;
    }
    txt.close();
    std::cout << "Wrote " << outdir << "/closure_reweighted.txt" << std::endl;
    return 0;
}

#endif
