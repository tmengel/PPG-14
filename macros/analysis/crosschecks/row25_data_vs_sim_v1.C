#ifndef _ROW25_DATA_VS_SIM_V1_C_
#define _ROW25_DATA_VS_SIM_V1_C_
// row25_data_vs_sim_v1.C (2026-12-28): the reconstructed leading-jet row 25-30 GeV (and 30-36 GeV for comparison) in data and in simulation,
// per sub-leading bin and centrality class, for the question why the unfolding of final_v2 does not close in 0-30 %.
//   1. dphi_data_vs_sim_lead<i>_cent<c>.pdf: delta phi of the exclusive pairs in data and in simulation, each normalized to unit area, the
//      truth-matched pairs MM of the simulation as a filled histogram on the simulation's scale.
//   2. dphi_template_lead<i>_cent<c>.pdf: a second estimate of the data signal that does not take the background level from the sideband:
//      linear least-squares fit of the data over 0.8 < delta phi < pi with two components, a x (delta-phi shape of MM in simulation) +
//      b x (1 + 2 v22 cos 2x + 2 v33 cos 3x, trend of the result). S(template) = a x MM-shape in the window, against S(sideband) = window
//      pairs - background with the level from the sideband 0.8-2.5 (the method of the result).
// The MM shape is the simulation's (PYTHIA jets, no quenching); a broader away-side peak in data is not described by it.
// Inputs : datadir  <store>/runs/nominal/unfolding_hists (unfolding_hists_preload_AA_cent_<c>_r03_nominal.root: h_dphi_exclusive_<i>_<j>)
//          simdir   fills of comb_closure_fill_v11.C, one file per sample with the sample weights (h_ex_all_c<c>_<i>_<j>_s0, h_ex_MM_...)
//          config   binning_AA.config of the result (trend constants)
// Outputs: <outdir>/row25_template.txt and the figures above
#include <sPhenixStyle.C>

#include <TCanvas.h>
#include <TEnv.h>
#include <TFile.h>
#include <TH1D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TMath.h>
#include <TSystem.h>
#include <TSystemDirectory.h>

#include <cmath>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

int row25_data_vs_sim_v1( const std::string & datadir, const std::string & simdir, const std::string & config, const std::string & outdir )
{
    SetsPhenixStyle();
    TH1::AddDirectory( kFALSE );
    gSystem -> Exec( ( "mkdir -p " + outdir ).c_str() );
    const double k_pi = TMath::Pi(), k_slo = 0.8, k_shi = 2.5, k_cut = 7 * TMath::Pi() / 8;
    const char * k_cent[ 4 ] = { "0-10%", "10-30%", "30-50%", "50-90%" };
    std::vector< double > ptb( 16 );
    for ( int i = 0; i <= 15; ++i ) ptb[ i ] = 7.0 * std::pow( 1.19951, i );
    TEnv env( config.c_str() );
    std::vector< TFile * > fs;
    {
        TSystemDirectory dir( "d", simdir.c_str() );
        for ( auto * o : *dir.GetListOfFiles() )
        {
            const std::string n = o -> GetName();
            if ( n.size() > 5 && n.substr( n.size() - 5 ) == ".root" ) fs.push_back( TFile::Open( ( simdir + "/" + n ).c_str() ) );
        }
    }
    auto sim = [ & ]( const char * cat, int c, int i, int j ) -> TH1D *
    {
        TH1D * s = nullptr;
        for ( auto * f : fs )
        {
            auto * h = f ? static_cast< TH1D * >( f -> Get( Form( "h_ex_%s_c%d_%d_%d_s0", cat, c, i, j ) ) ) : nullptr;
            if ( !h ) continue;
            if ( !s ) s = static_cast< TH1D * >( h -> Clone( Form( "sim_%s_%d_%d_%d", cat, c, i, j ) ) );
            else s -> Add( h );
        }
        return s;
    };
    auto shape_int = []( double v2, double v3, double a, double b ) { return ( b - a ) + v2 * ( std::sin( 2 * b ) - std::sin( 2 * a ) ) + 2.0 / 3.0 * v3 * ( std::sin( 3 * b ) - std::sin( 3 * a ) ); };
    std::ofstream txt( outdir + "/row25_template.txt" );
    txt << "# row25_data_vs_sim_v1: data signal per reco cell, S(sideband) = window - background with the level from the sideband (result) against\n";
    txt << "# S(template) = fit of the data over 0.8-pi with the simulation's MM delta-phi shape + the trend background; chi2 of the fit over the fitted bins\n";
    for ( int c = 0; c < 2; ++c )
    {
        auto * fd = TFile::Open( ( datadir + Form( "/unfolding_hists_preload_AA_cent_%d_r03_nominal.root", c ) ).c_str() );
        if ( !fd || fd -> IsZombie() ) return 1;
        double a2[ 2 ] {}, a3[ 2 ] {};
        sscanf( env.GetValue( Form( "FLOW_A2_TREND_C%d", c ), "0:0" ), "%lf:%lf", &a2[ 0 ], &a2[ 1 ] );
        sscanf( env.GetValue( Form( "FLOW_A3_TREND_C%d", c ), "0:0" ), "%lf:%lf", &a3[ 0 ], &a3[ 1 ] );
        const double m2 = env.GetValue( Form( "FLOW_A2_TREND_MAX_C%d", c ), 1e9 ), m3 = env.GetValue( Form( "FLOW_A3_TREND_MAX_C%d", c ), 1e9 );
        for ( int i = 7; i <= 8; ++i )
        {
            txt << "\n===== " << k_cent[ c ] << ", reco leading " << Form( "%.0f-%.0f GeV", ptb[ i ], ptb[ i + 1 ] ) << " =====\n";
            txt << "   pT2 bin        window   B(sideband)  S(sideband)  S(template)   template / sideband   chi2 / n (template fit)   chi2 / n (sideband method, 0.8-pi)   MM in sideband / MM in window (sim)\n";
            auto * c1 = new TCanvas( Form( "c_cmp_%d_%d", c, i ), "", 1800, 900 );
            auto * c2 = new TCanvas( Form( "c_tpl_%d_%d", c, i ), "", 1800, 900 );
            c1 -> Divide( 4, 2, 0.001, 0.001 );
            c2 -> Divide( 4, 2, 0.001, 0.001 );
            for ( int j = 1; j <= 7 && j <= i; ++j )
            {
                auto * h = static_cast< TH1D * >( fd -> Get( Form( "h_dphi_exclusive_%d_%d", i, j ) ) );
                auto * sa = sim( "all", c, i, j ), * sm = sim( "MM", c, i, j );
                if ( !h || !sa || !sm ) continue;
                h = static_cast< TH1D * >( h -> Clone( Form( "hd_%d_%d_%d", c, i, j ) ) );
                const double pc = 0.5 * ( ptb[ j ] + ptb[ j + 1 ] );
                const double v2 = std::min( 0.5, std::max( 0.0, a2[ 0 ] + a2[ 1 ] * std::min( pc, m2 ) ) ), v3 = std::min( 0.5, std::max( 0.0, a3[ 0 ] + a3[ 1 ] * std::min( pc, m3 ) ) );
                const int nb = h -> GetNbinsX(), s0 = h -> FindBin( k_slo ), s1 = h -> FindBin( k_shi ), w0 = h -> FindBin( k_cut + 1e-6 );
                const double bw = h -> GetBinWidth( 1 );
                // sideband method
                const double level = h -> Integral( s0, s1 ) / ( s1 - s0 + 1 ) / ( shape_int( v2, v3, k_slo, k_shi ) / ( k_shi - k_slo ) );
                std::vector< double > F( nb + 1 ), T( nb + 1 );
                double tw = 0, tsb = 0;
                for ( int k = 1; k <= nb; ++k )
                {
                    const double a = h -> GetBinLowEdge( k );
                    F[ k ] = shape_int( v2, v3, a, a + bw ) / bw;
                    T[ k ] = std::max( 0.0, sm -> GetBinContent( k ) );
                    if ( k >= w0 ) tw += T[ k ];
                    if ( k >= s0 && k <= s1 ) tsb += T[ k ];
                }
                const double nwin = h -> Integral( w0, nb );
                double bsb = 0;
                for ( int k = w0; k <= nb; ++k ) bsb += level * F[ k ];
                // template fit: data = a T + b F over the bins from 0.8 to pi, weights 1 / N
                double stt = 0, stf = 0, sff = 0, sty = 0, sfy = 0;
                for ( int k = s0; k <= nb; ++k )
                {
                    const double y = h -> GetBinContent( k ), w = y > 0 ? 1.0 / y : 0.0;
                    stt += w * T[ k ] * T[ k ];
                    stf += w * T[ k ] * F[ k ];
                    sff += w * F[ k ] * F[ k ];
                    sty += w * T[ k ] * y;
                    sfy += w * F[ k ] * y;
                }
                const double det = stt * sff - stf * stf;
                const double pa = det != 0 ? ( sty * sff - sfy * stf ) / det : 0.0, pb = det != 0 ? ( sfy * stt - sty * stf ) / det : 0.0;
                double chi_t = 0, chi_s = 0;
                int n = 0;
                for ( int k = s0; k <= nb; ++k )
                {
                    const double y = h -> GetBinContent( k );
                    if ( y <= 0 ) continue;
                    chi_t += std::pow( y - pa * T[ k ] - pb * F[ k ], 2 ) / y;
                    if ( k <= s1 ) chi_s += std::pow( y - level * F[ k ], 2 ) / y;
                    ++n;
                }
                const double s_sb = nwin - bsb, s_t = pa * tw;
                txt << Form( "   %5.1f-%-5.1f %9.0f   %9.1f    %9.1f    %9.1f        %6.2f            %7.1f / %d               %7.1f / %d                        %.3f\n", ptb[ j ], ptb[ j + 1 ], nwin, bsb, s_sb, s_t,
                             s_sb != 0 ? s_t / s_sb : 0.0, chi_t, n - 2, chi_s, s1 - s0 + 1, tw > 0 ? tsb / tw : 0.0 );
                // figure 1: shapes, unit area
                c1 -> cd( j );
                gPad -> SetRightMargin( 0.03 );
                auto * hn = static_cast< TH1D * >( h -> Clone( Form( "hn_%d_%d_%d", c, i, j ) ) );
                hn -> Sumw2();
                hn -> Scale( 1.0 / hn -> Integral() / bw );
                const double ssum = sa -> Integral();
                auto * san = static_cast< TH1D * >( sa -> Clone( Form( "san_%d_%d_%d", c, i, j ) ) ), * smn = static_cast< TH1D * >( sm -> Clone( Form( "smn_%d_%d_%d", c, i, j ) ) );
                san -> Scale( 1.0 / ssum / bw );
                smn -> Scale( 1.0 / ssum / bw );
                auto * fr = gPad -> DrawFrame( 0, 0, k_pi, 2.2 * std::max( hn -> GetMaximum(), san -> GetMaximum() ), ";#Delta#phi [rad];(1/N_{pair}) dN_{pair}/d#Delta#phi" );
                fr -> GetYaxis() -> SetTitleOffset( 1.5 );
                smn -> SetFillColorAlpha( kViolet - 1, 0.35 );
                smn -> SetLineColor( kViolet - 1 );
                smn -> Draw( "HIST SAME" );
                san -> SetLineColor( kAzure + 2 );
                san -> SetLineWidth( 2 );
                san -> Draw( "HIST SAME" );
                hn -> SetMarkerStyle( 20 );
                hn -> SetMarkerSize( 0.8 );
                hn -> Draw( "PE SAME" );
                TLatex lx;
                lx.SetNDC();
                lx.SetTextSize( 0.05 );
                lx.DrawLatex( 0.20, 0.88, "#it{#bf{sPHENIX}} Internal" );
                lx.SetTextSize( 0.042 );
                lx.DrawLatex( 0.20, 0.83, Form( "Au+Au %s, %.0f #leq p_{T,1} < %.0f GeV", k_cent[ c ], ptb[ i ], ptb[ i + 1 ] ) );
                lx.DrawLatex( 0.20, 0.78, Form( "%.1f #leq p_{T,2} < %.1f GeV", ptb[ j ], ptb[ j + 1 ] ) );
                if ( j == 1 )
                {
                    auto * lg = new TLegend( 0.20, 0.58, 0.80, 0.76 );
                    lg -> SetBorderSize( 0 );
                    lg -> SetFillStyle( 0 );
                    lg -> SetTextSize( 0.04 );
                    lg -> AddEntry( hn, "Data, exclusive pairs", "PE" );
                    lg -> AddEntry( san, "Simulation, exclusive pairs", "L" );
                    lg -> AddEntry( smn, "Simulation, both jets truth matched", "F" );
                    lg -> Draw();
                }
                // figure 2: template fit on the data
                c2 -> cd( j );
                gPad -> SetRightMargin( 0.03 );
                auto * fr2 = gPad -> DrawFrame( 0, 0, k_pi, 1.9 * h -> GetMaximum(), ";#Delta#phi [rad];Pairs / (#pi/32)" );
                fr2 -> GetYaxis() -> SetTitleOffset( 1.5 );
                auto * hb = static_cast< TH1D * >( h -> Clone( Form( "hb_%d_%d_%d", c, i, j ) ) ), * ht = static_cast< TH1D * >( h -> Clone( Form( "ht_%d_%d_%d", c, i, j ) ) );
                auto * hsb = static_cast< TH1D * >( h -> Clone( Form( "hsb_%d_%d_%d", c, i, j ) ) ), * hsg = static_cast< TH1D * >( h -> Clone( Form( "hsg_%d_%d_%d", c, i, j ) ) );
                for ( int k = 1; k <= nb; ++k )
                {
                    hb -> SetBinContent( k, pb * F[ k ] );
                    ht -> SetBinContent( k, pa * T[ k ] + pb * F[ k ] );
                    hsb -> SetBinContent( k, level * F[ k ] );
                    hsg -> SetBinContent( k, pa * T[ k ] );
                }
                hsg -> SetFillColorAlpha( kViolet - 1, 0.35 );
                hsg -> SetLineColor( kViolet - 1 );
                hsg -> Draw( "HIST SAME" );
                hsb -> SetLineColor( kRed + 1 );
                hsb -> SetLineWidth( 2 );
                hsb -> Draw( "HIST C SAME" );
                hb -> SetLineColor( kGreen + 3 );
                hb -> SetLineStyle( 2 );
                hb -> SetLineWidth( 2 );
                hb -> Draw( "HIST C SAME" );
                ht -> SetLineColor( kAzure + 2 );
                ht -> SetLineWidth( 2 );
                ht -> Draw( "HIST SAME" );
                h -> SetMarkerStyle( 20 );
                h -> SetMarkerSize( 0.8 );
                h -> Draw( "PE SAME" );
                lx.SetTextSize( 0.05 );
                lx.DrawLatex( 0.20, 0.88, "#it{#bf{sPHENIX}} Internal" );
                lx.SetTextSize( 0.042 );
                lx.DrawLatex( 0.20, 0.83, Form( "Au+Au %s, %.0f #leq p_{T,1} < %.0f GeV", k_cent[ c ], ptb[ i ], ptb[ i + 1 ] ) );
                lx.DrawLatex( 0.20, 0.78, Form( "%.1f #leq p_{T,2} < %.1f GeV", ptb[ j ], ptb[ j + 1 ] ) );
                lx.DrawLatex( 0.20, 0.73, Form( "S: sideband %.0f, template %.0f", s_sb, s_t ) );
                if ( j == 1 )
                {
                    auto * lg = new TLegend( 0.20, 0.50, 0.85, 0.71 );
                    lg -> SetBorderSize( 0 );
                    lg -> SetFillStyle( 0 );
                    lg -> SetTextSize( 0.037 );
                    lg -> AddEntry( h, "Data, exclusive pairs", "PE" );
                    lg -> AddEntry( hsb, "Background, level from the sideband", "L" );
                    lg -> AddEntry( ht, "Template fit: total", "L" );
                    lg -> AddEntry( hb, "Template fit: background", "L" );
                    lg -> AddEntry( hsg, "Template fit: signal (simulation shape)", "F" );
                    lg -> Draw();
                }
            }
            c1 -> SaveAs( ( outdir + Form( "/dphi_data_vs_sim_lead%.0f-%.0f_cent%d.pdf", ptb[ i ], ptb[ i + 1 ], c ) ).c_str() );
            c2 -> SaveAs( ( outdir + Form( "/dphi_template_lead%.0f-%.0f_cent%d.pdf", ptb[ i ], ptb[ i + 1 ], c ) ).c_str() );
        }
    }
    txt.close();
    std::cout << "Wrote " << outdir << "/row25_template.txt and figures" << std::endl;
    return 0;
}

#endif
