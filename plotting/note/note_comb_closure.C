// note_comb_closure.C
// Note figures fig:cent_0-10_pt1_25-30_closure, fig:cent_10-30_pt1_25-30_closure and fig:pt1_25-30_closure_ratio
// (Sec. "Closure of the combinatoric subtraction in simulation"): reco-level closure of the subtraction in the stitched
// PYTHIA 8 + HIJING simulation.
// Input : comb_closure.root of macros/analysis/combinatoric/comb_closure_ana2.C (version 2: signal = both jets matched to
//         the two highest-pT truth jets). Per class c, reco leading bin i, sub-leading bin j:
//         s_ex_<c>_<i>_<j> (N, all leading / sub-leading pairs), s_exMM_<c>_<i>_<j> (M, true dijet), hU_<c>_<i>_<j> (U = N - M),
//         s_gap_<c>_<i>_<j> (|delta eta| > 0.8 pairs) and f_<c>_<i>_<j> (the shape fitted to s_gap over 0-2.5).
// Outputs: <outdir>/fakes/fit_result_cent_<lo>-<hi>_pt1_<..>_pt2_<..>.pdf  per sub-leading bin of leading bin <lead_bin>, classes 0, 1
//          <outdir>/ratio/ratio_cent<c>_pt1_<..>.pdf  (N - B_est) / M against pT,2 with a constant fit, classes 0..2
// B_est is the data method exactly as in comb_closure_ana2.C: the fitted shape scaled to ALL pairs of the sideband 0.8-2.5 and
// integrated over the window dphi >= 7pi/8; bins with fewer than 30 effective gap entries are skipped, as there.
// Note: the closure fits v22, v33 freely per bin; the data nominal fixes them to the pT,2 trends (note_flow_trend.C).
//   root -l -b -q 'note_comb_closure.C+("comb_closure.root","out")'
#ifndef _NOTE_COMB_CLOSURE_C_
#define _NOTE_COMB_CLOSURE_C_

#include <sPhenixStyle.C>

#include <TBox.h>
#include <TCanvas.h>
#include <TF1.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TMath.h>
#include <TSystem.h>

#include <cmath>
#include <iostream>
#include <string>

int note_comb_closure( const std::string & infile = "comb_closure.root",
                       const std::string & outdir = "plots/sim_closure",
                       const int lead_bin = 7,
                       const std::string & status = "Simulation" )
{
    SetsPhenixStyle();
    auto * f = TFile::Open( infile.c_str() );
    if ( !f || f -> IsZombie() )
    {
        std::cout << "note_comb_closure - cannot open " << infile << std::endl;
        return 1;
    }
    gSystem -> Exec( Form( "mkdir -p %s/fakes %s/ratio", outdir.c_str(), outdir.c_str() ) );

    const int k_nb = 15;
    double ptb[k_nb + 1];
    for ( int i = 0; i <= k_nb; ++i ) ptb[i] = 7.0 * std::pow( 1.19951, i );
    const double k_pi = TMath::Pi();
    const double dcut = 7 * k_pi / 8;
    const int k_cent_edge[5] = { 0, 10, 30, 50, 90 };
    const char * k_cent_label[4] = { "0#minus10%", "10#minus30%", "30#minus50%", "50#minus90%" };
    auto lab = []( double x ) { return static_cast< int >( std::floor( x + 0.01 ) ); };

    auto draw_labels = [&]( double x, double y, const std::string & line3, const std::string & line4 )
    {
        TLatex l;
        l.SetNDC();
        l.SetTextFont( 42 );
        l.SetTextSize( 0.045 );
        l.DrawLatex( x, y, Form( "#it{#bf{sPHENIX}} %s", status.c_str() ) );
        l.SetTextSize( 0.036 );
        l.DrawLatex( x, y - 0.05, "PYTHIA8 in HIJING Au+Au, #sqrt{s_{NN}} = 200 GeV" );
        l.DrawLatex( x, y - 0.095, "anti-#it{k}_{t} #it{R} = 0.3, |#eta^{jet}| < 0.7" );
        l.DrawLatex( x, y - 0.14, line3.c_str() );
        if ( !line4.empty() ) l.DrawLatex( x, y - 0.185, line4.c_str() );
    };

    // closure quantities of one bin, as comb_closure_ana2.C
    struct Clo
    {
        double N, eN, M, eM, B, eB, r, er, v2, v3;
    };
    auto closure = [&]( TH1D * h, TH1D * hM, TH1D * g, TF1 * ff, Clo & o )
    {
        const int b0 = h -> FindBin( 0.8 + 1e-4 ), b1 = h -> FindBin( 2.5 - 1e-4 ), s0 = h -> FindBin( dcut + 1e-4 ), s1 = h -> GetNbinsX();
        double eS = 0;
        o.N = h -> IntegralAndError( s0, s1, o.eN );
        o.M = hM -> IntegralAndError( s0, s1, o.eM );
        const double S = h -> IntegralAndError( b0, b1, eS );
        if ( !( o.N > 0 ) || g -> GetEffectiveEntries() < 30 ) return false;
        const double fside = ff -> Integral( 0.8, 2.5 ) / 1.7, fwin = ff -> Integral( dcut, k_pi ) / ( k_pi - dcut );
        if ( !( fside > 0 ) ) return false;
        const double nsb = b1 - b0 + 1, nwb = s1 - s0 + 1;
        o.B = S / nsb * fwin / fside * nwb;
        o.eB = S > 0 ? o.B * eS / S : 0;
        const double num = o.N - o.B, enum_ = std::sqrt( o.eN * o.eN + o.eB * o.eB );
        o.r = ( num > 0 && o.M > 0 ) ? num / o.M : 0;
        o.er = ( num > 0 && o.M > 0 ) ? o.r * std::sqrt( enum_ * enum_ / ( num * num ) + o.eM * o.eM / ( o.M * o.M ) ) : 0;
        o.v2 = ff -> GetParameter( 1 );
        o.v3 = ff -> GetParameter( 2 );
        return true;
    };

    int n_written = 0;
    // per-bin delta-phi panels
    for ( int c = 0; c < 2; ++c )
    {
        const int i = lead_bin;
        for ( int j = 1; j <= i; ++j )
        {
            auto * h = dynamic_cast< TH1D * >( f -> Get( Form( "s_ex_%d_%d_%d", c, i, j ) ) );
            auto * hM = dynamic_cast< TH1D * >( f -> Get( Form( "s_exMM_%d_%d_%d", c, i, j ) ) );
            auto * hU = dynamic_cast< TH1D * >( f -> Get( Form( "hU_%d_%d_%d", c, i, j ) ) );
            auto * g = dynamic_cast< TH1D * >( f -> Get( Form( "s_gap_%d_%d_%d", c, i, j ) ) );
            auto * ff = dynamic_cast< TF1 * >( f -> Get( Form( "f_%d_%d_%d", c, i, j ) ) );
            if ( !h || !hM || !hU || !g || !ff ) continue;
            Clo o;
            if ( !closure( h, hM, g, ff, o ) ) continue;
            const int b0 = h -> FindBin( 0.8 + 1e-4 ), b1 = h -> FindBin( 2.5 - 1e-4 );
            const double S = h -> Integral( b0, b1 );
            const double fside = ff -> Integral( 0.8, 2.5 ) / 1.7;
            // background per bin: the shape scaled to the exclusive sideband
            auto * hb = static_cast< TH1D * >( h -> Clone( Form( "hb_%d_%d_%d", c, i, j ) ) );
            hb -> Reset();
            for ( int b = 1; b <= hb -> GetNbinsX(); ++b )
            {
                const double lo = hb -> GetBinLowEdge( b ), hi = lo + hb -> GetBinWidth( b );
                hb -> SetBinContent( b, S / ( b1 - b0 + 1 ) * ( ff -> Integral( lo, hi ) / ( hi - lo ) ) / fside );
                hb -> SetBinError( b, 0 );
            }
            auto * gs = static_cast< TH1D * >( g -> Clone( Form( "gs_%d_%d_%d", c, i, j ) ) );
            const double Sg = g -> Integral( b0, b1 );
            if ( Sg > 0 ) gs -> Scale( S / Sg );
            auto * hs = static_cast< TH1D * >( h -> Clone( Form( "hs_%d_%d_%d", c, i, j ) ) );
            hs -> Add( hb, -1 );

            auto * cv = new TCanvas( Form( "c_clo_%d_%d_%d", c, i, j ), "", 500, 500 );
            cv -> SetLeftMargin( 0.18 );
            double hmax = 0, hmin = 0;
            for ( auto * x : { h, hs, hM, hU } )
            {
                for ( int b = 1; b <= x -> GetNbinsX(); ++b )
                {
                    hmax = std::max( hmax, x -> GetBinContent( b ) + x -> GetBinError( b ) );
                    hmin = std::min( hmin, x -> GetBinContent( b ) - x -> GetBinError( b ) );
                }
            }
            const double ymax = 3.3 * hmax;
            const double ymin = 1.2 * hmin;
            auto * fr = cv -> DrawFrame( 0, ymin, k_pi, ymax );
            fr -> GetXaxis() -> SetTitle( "#Delta#phi [rad]" );
            fr -> GetYaxis() -> SetTitle( Form( "Weighted pairs / (#pi/%d)", h -> GetNbinsX() ) );
            fr -> GetYaxis() -> SetTitleOffset( 1.7 );
            fr -> GetYaxis() -> SetMaxDigits( 3 );
            fr -> GetXaxis() -> SetNdivisions( 505 );
            auto * bw = new TBox( dcut, ymin, k_pi, 0.32 * ymax );
            bw -> SetFillColorAlpha( kGreen - 9, 0.35 );
            bw -> SetLineWidth( 0 );
            bw -> Draw();
            auto * l0 = new TLine( 0, 0, k_pi, 0 );
            l0 -> SetLineStyle( 2 );
            l0 -> SetLineColor( kGray + 2 );
            l0 -> Draw();
            gs -> SetLineColor( kRed + 1 );
            gs -> SetLineStyle( 2 );
            gs -> SetLineWidth( 2 );
            gs -> Draw( "hist same ][" );
            hb -> SetLineColor( kOrange + 7 );
            hb -> SetLineWidth( 3 );
            hb -> Draw( "hist same ][" );
            const int col[3] = { kViolet - 1, kGreen + 3, kAzure + 2 };
            const int mk[3] = { 25, 27, 21 };
            int k = 0;
            for ( auto * x : { hM, hU, hs } )
            {
                x -> SetMarkerStyle( mk[k] );
                x -> SetMarkerColor( col[k] );
                x -> SetLineColor( col[k] );
                x -> Draw( "PE same" );
                ++k;
            }
            h -> SetMarkerStyle( 20 );
            h -> SetMarkerColor( kBlack );
            h -> SetLineColor( kBlack );
            h -> Draw( "PE same" );
            draw_labels( 0.22, 0.88, Form( "%s, %.0f < #it{p}_{T,1} < %.0f GeV", k_cent_label[c], ptb[i], ptb[i + 1] ),
                         Form( "%.1f < #it{p}_{T,2} < %.1f GeV", ptb[j], ptb[j + 1] ) );
            TLatex t;
            t.SetNDC();
            t.SetTextFont( 42 );
            t.SetTextSize( 0.032 );
            t.DrawLatex( 0.22, 0.645, Form( "#it{v}_{2,2} = %.3f, #it{v}_{3,3} = %.3f, #chi^{2}/ndf = %.1f/%d", o.v2, o.v3, ff -> GetChisquare(), ff -> GetNDF() ) );
            t.DrawLatex( 0.22, 0.60, Form( "(#it{N} #minus #it{B}_{est}) / #it{M} = %.2f #pm %.2f", o.r, o.er ) );
            auto * leg = new TLegend( 0.20, 0.44, 0.93, 0.58 );
            leg -> SetNColumns( 2 );
            leg -> SetBorderSize( 0 );
            leg -> SetFillStyle( 0 );
            leg -> SetTextSize( 0.030 );
            leg -> AddEntry( h, "All pairs #it{N}", "PE" );
            leg -> AddEntry( gs, "|#Delta#eta| > 0.8 (scaled)", "L" );
            leg -> AddEntry( hb, "Background #it{B}_{est}", "L" );
            leg -> AddEntry( hs, "#it{N} #minus #it{B}_{est}", "PE" );
            leg -> AddEntry( hM, "Truth dijet #it{M}", "PE" );
            leg -> AddEntry( hU, "Other pairs #it{U}", "PE" );
            leg -> Draw();
            cv -> RedrawAxis();
            const std::string out = outdir + Form( "/fakes/fit_result_cent_%d-%d_pt1_%d-%d_pt2_%d-%d.pdf", k_cent_edge[c], k_cent_edge[c + 1], lab( ptb[i] ), lab( ptb[i + 1] ), lab( ptb[j] ), lab( ptb[j + 1] ) );
            cv -> SaveAs( out.c_str() );
            std::cout << "Wrote " << out << "  ((N-B)/M = " << o.r << " +- " << o.er << ", n_eff gap " << g -> GetEffectiveEntries() << ")" << std::endl;
            ++n_written;
        }
    }

    // ratio (N - B_est) / M against pT,2
    for ( int c = 0; c < 3; ++c )
    {
        const int i = lead_bin;
        auto * gr = new TGraphErrors();
        for ( int j = 1; j <= i; ++j )
        {
            auto * h = dynamic_cast< TH1D * >( f -> Get( Form( "s_ex_%d_%d_%d", c, i, j ) ) );
            auto * hM = dynamic_cast< TH1D * >( f -> Get( Form( "s_exMM_%d_%d_%d", c, i, j ) ) );
            auto * g = dynamic_cast< TH1D * >( f -> Get( Form( "s_gap_%d_%d_%d", c, i, j ) ) );
            auto * ff = dynamic_cast< TF1 * >( f -> Get( Form( "f_%d_%d_%d", c, i, j ) ) );
            if ( !h || !hM || !g || !ff ) continue;
            Clo o;
            if ( !closure( h, hM, g, ff, o ) || !( o.r > 0 ) ) continue;
            const int n = gr -> GetN();
            gr -> SetPoint( n, 0.5 * ( ptb[j] + ptb[j + 1] ), o.r );
            gr -> SetPointError( n, 0.5 * ( ptb[j + 1] - ptb[j] ), o.er );
        }
        if ( gr -> GetN() == 0 )
        {
            std::cout << "note_comb_closure - no closure point for class " << c << std::endl;
            continue;
        }
        auto * cv = new TCanvas( Form( "c_ratio_%d", c ), "", 500, 500 );
        auto * fr = cv -> DrawFrame( ptb[1], 0, ptb[i + 1], 3.0 );
        fr -> GetXaxis() -> SetTitle( "#it{p}_{T,2} [GeV]" );
        fr -> GetYaxis() -> SetTitle( "(#it{N} #minus #it{B}_{est}) / #it{M}" );
        fr -> GetXaxis() -> SetNdivisions( 505 );
        fr -> GetYaxis() -> SetNdivisions( 505 );
        auto * l1 = new TLine( ptb[1], 1, ptb[i + 1], 1 );
        l1 -> SetLineStyle( 2 );
        l1 -> SetLineColor( kGray + 2 );
        l1 -> Draw();
        auto * fc = new TF1( Form( "fc_%d", c ), "pol0", ptb[1], ptb[i + 1] );
        fc -> SetLineColor( kRed + 1 );
        fc -> SetLineStyle( 2 );
        fc -> SetLineWidth( 2 );
        const bool fitted = gr -> GetN() > 1 && gr -> Fit( fc, "Q0R" ) == 0;
        if ( fitted ) fc -> Draw( "same" );
        gr -> SetMarkerStyle( 20 );
        gr -> SetMarkerColor( kBlack );
        gr -> SetLineColor( kBlack );
        gr -> Draw( "PE same" );
        draw_labels( 0.20, 0.88, Form( "%s, %.0f < #it{p}_{T,1} < %.0f GeV", k_cent_label[c], ptb[i], ptb[i + 1] ), "7#pi/8 #leq #Delta#phi < #pi" );
        if ( fitted )
        {
            TLatex t;
            t.SetNDC();
            t.SetTextFont( 42 );
            t.SetTextSize( 0.036 );
            t.SetTextColor( kRed + 1 );
            t.DrawLatex( 0.20, 0.645, Form( "constant: %.2f #pm %.2f, #chi^{2}/ndf = %.1f/%d", fc -> GetParameter( 0 ), fc -> GetParError( 0 ), fc -> GetChisquare(), fc -> GetNDF() ) );
        }
        cv -> RedrawAxis();
        const std::string out = outdir + Form( "/ratio/ratio_cent%d_pt1_%d-%d.pdf", c, lab( ptb[i] ), lab( ptb[i + 1] ) );
        cv -> SaveAs( out.c_str() );
        std::cout << "Wrote " << out << "  (" << gr -> GetN() << " points" << ( fitted ? Form( ", constant %.3f +- %.3f", fc -> GetParameter( 0 ), fc -> GetParError( 0 ) ) : "" ) << ")" << std::endl;
        ++n_written;
    }
    return n_written > 0 ? 0 : 1;
}

#endif
