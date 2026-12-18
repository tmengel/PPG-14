// note_hijing_scale.C
// Note figure replacing fig:sumeT_upscaled_sim and fig:hijing_only_scale_result (Sec. "HIJING underlying-event scaling"): the
// calorimeter sum ET of minimum-bias data against HIJING before and after the flat per-layer scale of the HIJING towers
// (EMCal, IHCal, OHCal), 0-90 %, normalized to unit area, with the simulation / data ratio. One canvas per layer and one for the sum.
// Also writes the per-layer scale table (applied factor, mean sum ET of data, simulation / data before and after) as LaTeX.
// Inputs : three outputs of macros/calibrations/hijing_scale/sumet_fill.C (TH2D h_<layer>_livecorr_<set>, centrality vs sum ET,
//          dead towers corrected ring by ring): data (set "notube"), HIJING with the scale applied, HIJING-only before the scale
//          (set "all"). Stored: output/hijing_scale/oct_scaled/{sumet_data.root, sumet_UNSCALED.root}, output/hijing_scale/oct/sumet_UNSCALED.root
//          (embedding chain, scale 1.00 / 1.24 / 1.30).
//          scaledfile = "" (or "stretch"): no scaled-HIJING file; the scaled curve of each layer is the unscaled one stretched,
//          sum ET -> s * sum ET (exact for one layer, since the scale is flat per tower). The sum of the layers cannot be built
//          that way: in this mode the total panel shows data and unscaled HIJING only. Used for the v4 / calo004 scales, for which
//          only unscaled HIJING sum-ET files exist (jstgtf03 campaign_v4set/scales/fit/data/{all,hijing_emb,hijing_mb}.root).
// Outputs: <outdir>/sumet_hijing_scale_{total,cemc,ihcal,ohcal}<suffix>.pdf, <outdir>/hijing_scale_table<suffix>.tex
//   root -l -b -q 'note_hijing_scale.C+("sumet_data.root","sumet_scaled.root","sumet_unscaled.root","out")'
#ifndef _NOTE_HIJING_SCALE_C_
#define _NOTE_HIJING_SCALE_C_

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
#include <fstream>
#include <iostream>
#include <string>

int note_hijing_scale( const std::string & datafile = "sumet_data.root",
                       const std::string & scaledfile = "sumet_scaled.root",
                       const std::string & unscaledfile = "sumet_unscaled.root",
                       const std::string & outdir = "plots/hijing_scale",
                       const std::string & suffix = "",
                       const float s_cemc = 1.00,
                       const float s_ihcal = 1.24,
                       const float s_ohcal = 1.30,
                       const std::string & data_set = "notube",
                       const std::string & status = "Internal" )
{
    SetsPhenixStyle();
    auto * fd = TFile::Open( datafile.c_str() );
    const bool stretch = scaledfile.empty() || scaledfile == "stretch";
    auto * fs = stretch ? fd : TFile::Open( scaledfile.c_str() );
    auto * fu = TFile::Open( unscaledfile.c_str() );
    for ( auto * f : { fd, fs, fu } )
    {
        if ( !f || f -> IsZombie() )
        {
            std::cout << "note_hijing_scale - cannot open " << datafile << " / " << scaledfile << " / " << unscaledfile << std::endl;
            return 1;
        }
    }
    gSystem -> Exec( Form( "mkdir -p %s", outdir.c_str() ) );

    const int k_nlayer = 4;
    const char * k_key[k_nlayer] = { "total", "cemc", "ihcal", "ohcal" };
    const char * k_name[k_nlayer] = { "EMCal + IHCal + OHCal", "EMCal", "IHCal", "OHCal" };
    const double k_xmax[k_nlayer] = { 2000, 1500, 125, 370 };
    const float k_scale[k_nlayer] = { -1, s_cemc, s_ihcal, s_ohcal };
    const int k_rebin = 10;

    auto proj = [&]( TFile * f, int k, const std::string & set, const char * tag ) -> TH1D *
    {
        auto * h2 = dynamic_cast< TH2D * >( f -> Get( Form( "h_%s_livecorr_%s", k_key[k], set.c_str() ) ) );
        if ( !h2 )
        {
            return nullptr;
        }
        auto * h = h2 -> ProjectionY( Form( "p_%s_%s", tag, k_key[k] ), 1, 90 );  // centrality bins of 1 %: 0-90 %
        h -> SetDirectory( nullptr );
        return h;
    };
    auto norm = [&]( TH1D * h )
    {
        h -> Rebin( k_rebin );
        const double s = h -> Integral( 0, h -> GetNbinsX() + 1 );
        if ( s > 0 )
        {
            h -> Scale( 1.0 / s, "width" );
        }
    };
    // stretch: bin [lo, hi) of the unscaled histogram goes to [s lo, s hi), shared among the target bins by overlap
    auto stretch_hist = [&]( TH1D * u, float s, const char * name ) -> TH1D *
    {
        auto * h = (TH1D *) u -> Clone( name );
        h -> Reset();
        const auto * ax = h -> GetXaxis();
        for ( int b = 1; b <= u -> GetNbinsX(); ++b )
        {
            const double c = u -> GetBinContent( b );
            if ( c == 0 )
            {
                continue;
            }
            const double lo = s * u -> GetBinLowEdge( b );
            const double hi = s * u -> GetBinLowEdge( b + 1 );
            const int t0 = ax -> FindFixBin( lo );
            const int t1 = ax -> FindFixBin( hi );
            for ( int t = t0; t <= t1 && t <= h -> GetNbinsX() + 1; ++t )
            {
                const double a = std::max( lo, ax -> GetBinLowEdge( t ) );
                const double z = std::min( hi, ax -> GetBinUpEdge( t ) );
                if ( z > a )
                {
                    h -> AddBinContent( t, c * ( z - a ) / ( hi - lo ) );
                }
            }
        }
        h -> ResetStats();
        return h;
    };
    auto draw_labels = [&]( double x, double y, const char * layer )
    {
        TLatex l;
        l.SetNDC();
        l.SetTextFont( 42 );
        l.SetTextSize( 0.055 );
        l.DrawLatex( x, y, Form( "#it{#bf{sPHENIX}} %s", status.c_str() ) );
        l.SetTextSize( 0.045 );
        l.DrawLatex( x, y - 0.065, "Au+Au #sqrt{s_{NN}} = 200 GeV, 0#minus90%" );
        l.DrawLatex( x, y - 0.13, layer );
    };

    std::ofstream tex( outdir + "/hijing_scale_table" + suffix + ".tex" );
    tex << "% written by note_hijing_scale.C from " << datafile << ", " << scaledfile << ", " << unscaledfile << "\n";
    tex << "\\begin{tabular}{lcccc}\n\\hline\n";
    tex << "Layer & Scale & $\\langle\\Sigma E_{T}\\rangle_{\\rm data}$ [GeV] & HIJING / data, unscaled & HIJING / data, scaled \\\\\n\\hline\n";

    for ( int k = 0; k < k_nlayer; ++k )
    {
        auto * d = proj( fd, k, data_set, "d" );
        auto * u = proj( fu, k, "all", "u" );
        TH1D * s = nullptr;
        if ( !stretch )
        {
            s = proj( fs, k, "all", "s" );
        }
        else if ( u && k > 0 )
        {
            s = stretch_hist( u, k_scale[k], Form( "p_s_%s", k_key[k] ) );
        }
        const bool has_s = ( s != nullptr );
        if ( !d || !u || ( !has_s && !( stretch && k == 0 ) ) )
        {
            std::cout << "note_hijing_scale - missing h_" << k_key[k] << "_livecorr_* in the inputs" << std::endl;
            return 1;
        }
        const double m_d = d -> GetMean();
        double m_s = has_s ? s -> GetMean() : -1;
        if ( stretch && k == 0 )
        {
            // the mean is additive and the stretch scales a layer mean by s: the total mean after the scale is exact
            m_s = 0;
            for ( int j = 1; j < k_nlayer; ++j )
            {
                auto * uj = proj( fu, j, "all", "m" );
                m_s += k_scale[j] * uj -> GetMean();
                delete uj;
            }
        }
        const double m_u = u -> GetMean();
        tex << k_name[k] << " & " << ( k_scale[k] > 0 ? Form( "%.2f", k_scale[k] ) : "--" ) << " & " << Form( "%.1f", m_d ) << " & "
            << Form( "%.3f", m_u / m_d ) << " & " << ( m_s > 0 ? Form( "%.3f", m_s / m_d ) : "--" ) << " \\\\\n";
        norm( d );
        norm( u );
        if ( has_s )
        {
            norm( s );
            s -> SetLineColor( kRed + 1 );
        }
        d -> SetMarkerStyle( 20 );
        d -> SetMarkerColor( kBlack );
        d -> SetLineColor( kBlack );
        u -> SetLineColor( kAzure + 2 );
        u -> SetLineStyle( 2 );

        auto * c = new TCanvas( Form( "c_sumet_%s", k_key[k] ), "", 500, 700 );
        auto * p_top = new TPad( Form( "p_top_%d", k ), "", 0, 0.30, 1, 1 );
        auto * p_bot = new TPad( Form( "p_bot_%d", k ), "", 0, 0, 1, 0.30 );
        p_top -> SetLeftMargin( 0.19 );
        p_bot -> SetLeftMargin( 0.19 );
        p_top -> SetBottomMargin( 0.02 );
        p_bot -> SetTopMargin( 0.02 );
        p_bot -> SetBottomMargin( 0.35 );
        p_top -> SetLogy();
        p_top -> Draw();
        p_bot -> Draw();

        p_top -> cd();
        const double ymax = d -> GetMaximum();
        auto * frame = p_top -> DrawFrame( 0, ymax * 2e-5, k_xmax[k], ymax * 300 );
        frame -> GetXaxis() -> SetLabelSize( 0 );
        frame -> GetYaxis() -> SetTitle( "1/#it{N}_{evt} d#it{N}/d#SigmaE_{T} [GeV^{-1}]" );
        frame -> GetYaxis() -> SetTitleOffset( 1.6 );
        frame -> GetYaxis() -> SetTitleSize( 0.045 );
        u -> Draw( "hist same" );
        if ( has_s )
        {
            s -> Draw( "hist same" );
        }
        d -> Draw( "PE same" );
        auto * leg = new TLegend( 0.50, 0.50, 0.93, 0.68 );
        leg -> SetBorderSize( 0 );
        leg -> SetFillStyle( 0 );
        leg -> SetTextSize( 0.040 );
        leg -> AddEntry( d, "data, minimum bias", "p" );
        leg -> AddEntry( u, "HIJING, unscaled", "l" );
        if ( has_s )
        {
            leg -> AddEntry( s, k == 0 ? "HIJING, per-layer scale" : Form( "HIJING #times %.2f", k_scale[k] ), "l" );
        }
        leg -> Draw();
        draw_labels( 0.23, 0.88, k_name[k] );
        p_top -> RedrawAxis();

        p_bot -> cd();
        auto * frame_r = p_bot -> DrawFrame( 0, 0, k_xmax[k], 2 );
        frame_r -> GetXaxis() -> SetTitle( "#SigmaE_{T} [GeV]" );
        frame_r -> GetYaxis() -> SetTitle( "HIJING / data" );
        frame_r -> GetXaxis() -> SetLabelSize( 0.09 );
        frame_r -> GetXaxis() -> SetTitleSize( 0.11 );
        frame_r -> GetYaxis() -> SetLabelSize( 0.09 );
        frame_r -> GetYaxis() -> SetTitleSize( 0.11 );
        frame_r -> GetYaxis() -> SetTitleOffset( 0.6 );
        frame_r -> GetYaxis() -> SetNdivisions( 505 );
        frame_r -> GetXaxis() -> SetNdivisions( 505 );
        TLine line;
        line.SetLineStyle( 2 );
        line.SetLineColor( kGray + 2 );
        line.DrawLine( 0, 1, k_xmax[k], 1 );
        auto * r_s = has_s ? (TH1D *) s -> Clone( Form( "r_s_%d", k ) ) : nullptr;
        auto * r_u = (TH1D *) u -> Clone( Form( "r_u_%d", k ) );
        if ( r_s )
        {
            r_s -> Divide( d );
        }
        r_u -> Divide( d );
        // blank the bins where data has fewer than 1e-4 of the events: the ratio there is noise
        for ( int b = 1; b <= r_u -> GetNbinsX(); ++b )
        {
            if ( d -> GetBinContent( b ) * d -> GetBinWidth( b ) < 1e-4 )
            {
                if ( r_s )
                {
                    r_s -> SetBinContent( b, -9 );
                }
                r_u -> SetBinContent( b, -9 );
            }
        }
        r_u -> Draw( "hist same" );
        if ( r_s )
        {
            r_s -> Draw( "hist same" );
        }
        p_bot -> RedrawAxis();

        const std::string out = outdir + "/sumet_hijing_scale_" + k_key[k] + suffix + ".pdf";
        c -> SaveAs( out.c_str() );
        std::cout << "Wrote " << out << std::endl;
    }
    tex << "\\hline\n\\end{tabular}\n";
    tex.close();
    std::cout << "Wrote " << outdir << "/hijing_scale_table" << suffix << ".tex" << std::endl;
    return 0;
}

#endif
