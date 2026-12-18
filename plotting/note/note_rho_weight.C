// note_rho_weight.C
// Note figure fig:rho_weight (Sec. "Rho-based underlying-event subtraction"): the coefficients of the UE calibration of the rho
// payload, UE per tower = alpha * rho * cosh(eta) + beta, and the multiplicative w, against tower eta in four slices of the
// normalized MBD charge Q' = Q / Q_knee, averaged over the vertex bins with |z| < zmax (weights: event-weighted bin content of
// zvtx_bins). One canvas per layer and coefficient. Cells with |value| > 10 are not drawn: the payload README states that w is not
// usable at low Q' (|w| > 10 in many cells); such slices show up as gaps, not as zeros.
// Input : one v4 rho payload (calo004 only): TH3F <coef>_<CEMC|HCALIN|HCALOUT> (x = eta strip, y = z_vtx, z = Q'), TH1D zvtx_bins.
//         Data: jstgtf03 calibrations/rho_ue_cdb_v4/JET_RHO_UE_CALIB/jet_rho_ue_calib_run2auau_v4_<first>_<last>.root (one per run
//         period; the maps differ between periods). Simulation: output/calibrations/sim/rho_v4_emb_scaled_20261211/rho_ue_payload_emb_scaled_v4.root
// Outputs: <outdir>/rho_<coef>_vs_eta_<layer><suffix>.pdf for coef in w, alpha, beta and layer in cemc, ihcal, ohcal
//   root -l -b -q 'note_rho_weight.C+("payload.root","out","",5,"Internal")'
#ifndef _NOTE_RHO_WEIGHT_C_
#define _NOTE_RHO_WEIGHT_C_

#include <sPhenixStyle.C>

#include <TCanvas.h>
#include <TFile.h>
#include <TGraph.h>
#include <TH1D.h>
#include <TH3F.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TSystem.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>
#include <vector>

int note_rho_weight( const std::string & infile = "rho_ue_payload.root",
                     const std::string & outdir = "plots/rho_subtraction",
                     const std::string & suffix = "",
                     const double zmax = 5.0,
                     const std::string & status = "Internal",
                     const std::string & sample = "Au+Au #sqrt{s_{NN}} = 200 GeV" )
{
    SetsPhenixStyle();
    auto * f = TFile::Open( infile.c_str() );
    if ( !f || f -> IsZombie() )
    {
        std::cout << "note_rho_weight - cannot open " << infile << std::endl;
        return 1;
    }
    auto * h_z = dynamic_cast< TH1D * >( f -> Get( "zvtx_bins" ) );
    gSystem -> Exec( Form( "mkdir -p %s", outdir.c_str() ) );

    const int k_nlayer = 3;
    const char * k_layer[k_nlayer] = { "CEMC", "HCALIN", "HCALOUT" };
    const char * k_key[k_nlayer] = { "cemc", "ihcal", "ohcal" };
    const char * k_name[k_nlayer] = { "EMCal", "IHCal", "OHCal" };
    const int k_ncoef = 3;
    const char * k_coef[k_ncoef] = { "w", "alpha", "beta" };
    const char * k_ytitle[k_ncoef] = { "#it{w}", "#alpha", "#beta [GeV]" };
    const std::vector< double > k_qslice = { 0.15, 0.45, 0.75, 1.00 };  // Q' centres of the drawn slices, peripheral to central
    const int k_color[4] = { kBlack, kAzure + 2, kRed + 1, kGreen + 3 };
    const int k_marker[4] = { 20, 21, 33, 34 };
    const double k_eta_max = 1.1;
    const double k_bad = 10.0;

    auto draw_labels = [&]( double x, double y, const char * layer )
    {
        TLatex l;
        l.SetNDC();
        l.SetTextFont( 42 );
        l.SetTextSize( 0.05 );
        l.DrawLatex( x, y, Form( "#it{#bf{sPHENIX}} %s", status.c_str() ) );
        l.SetTextSize( 0.04 );
        l.DrawLatex( x, y - 0.05, sample.c_str() );
        l.DrawLatex( x, y - 0.10, Form( "%s, |#it{z}_{vtx}| < %.0f cm", layer, zmax ) );
    };

    for ( int c = 0; c < k_ncoef; ++c )
    {
        for ( int k = 0; k < k_nlayer; ++k )
        {
            auto * h = dynamic_cast< TH3F * >( f -> Get( Form( "%s_%s", k_coef[c], k_layer[k] ) ) );
            if ( !h )
            {
                std::cout << "note_rho_weight - no " << k_coef[c] << "_" << k_layer[k] << " in " << infile << std::endl;
                return 1;
            }
            const int neta = h -> GetNbinsX();
            std::vector< TGraph * > g;
            double ylo = 1e9;
            double yhi = -1e9;
            for ( const double q : k_qslice )
            {
                const int iq = h -> GetZaxis() -> FindFixBin( q );
                auto * gr = new TGraph();
                for ( int ie = 1; ie <= neta; ++ie )
                {
                    double sw = 0;
                    double swv = 0;
                    for ( int iz = 1; iz <= h -> GetNbinsY(); ++iz )
                    {
                        if ( std::fabs( h -> GetYaxis() -> GetBinCenter( iz ) ) > zmax )
                        {
                            continue;
                        }
                        const double v = h -> GetBinContent( ie, iz, iq );
                        if ( v == 0 || std::fabs( v ) > k_bad )
                        {
                            continue;
                        }
                        const double wz = ( h_z && h_z -> GetBinContent( iz ) > 0 ) ? h_z -> GetBinContent( iz ) : 1.0;
                        sw += wz;
                        swv += wz * v;
                    }
                    if ( sw <= 0 )
                    {
                        continue;
                    }
                    const double eta = -k_eta_max + 2 * k_eta_max * ( ie - 0.5 ) / neta;
                    const double v = swv / sw;
                    gr -> SetPoint( gr -> GetN(), eta, v );
                    ylo = std::min( ylo, v );
                    yhi = std::max( yhi, v );
                }
                g.push_back( gr );
            }
            if ( ylo > yhi )
            {
                std::cout << "note_rho_weight - " << k_coef[c] << "_" << k_layer[k] << ": no usable cells" << std::endl;
                continue;
            }
            const double span = std::max( yhi - ylo, 1e-3 );
            auto * cv = new TCanvas( Form( "c_rho_%s_%s", k_coef[c], k_key[k] ), "", 500, 500 );
            auto * frame = cv -> DrawFrame( -k_eta_max, ylo - 0.1 * span, k_eta_max, yhi + 1.1 * span );
            frame -> GetXaxis() -> SetTitle( "Tower #eta" );
            frame -> GetYaxis() -> SetTitle( k_ytitle[c] );
            frame -> GetXaxis() -> SetNdivisions( 505 );
            if ( c == 0 && ylo < 1 && yhi > 1 )
            {
                TLine line;
                line.SetLineStyle( 2 );
                line.SetLineColor( kGray + 2 );
                line.DrawLine( -k_eta_max, 1, k_eta_max, 1 );
            }
            auto * leg = new TLegend( 0.62, 0.62, 0.93, 0.83 );
            leg -> SetBorderSize( 0 );
            leg -> SetFillStyle( 0 );
            leg -> SetTextSize( 0.035 );
            for ( size_t i = 0; i < g.size(); ++i )
            {
                g[i] -> SetMarkerStyle( k_marker[i] );
                g[i] -> SetMarkerColor( k_color[i] );
                g[i] -> SetLineColor( k_color[i] );
                if ( g[i] -> GetN() > 0 )
                {
                    g[i] -> Draw( "PL same" );
                    const auto * ax = h -> GetZaxis();
                    const int iq = ax -> FindFixBin( k_qslice[i] );
                    leg -> AddEntry( g[i], Form( "#it{Q}' = %.2f#minus%.2f", ax -> GetBinLowEdge( iq ), ax -> GetBinUpEdge( iq ) ), "pl" );
                }
            }
            leg -> Draw();
            draw_labels( 0.20, 0.88, k_name[k] );
            cv -> RedrawAxis();
            const std::string out = outdir + "/rho_" + k_coef[c] + "_vs_eta_" + k_key[k] + suffix + ".pdf";
            cv -> SaveAs( out.c_str() );
            std::cout << "Wrote " << out << std::endl;
        }
    }
    return 0;
}

#endif
