#ifndef _FORWARD_FOLD_MODELS_V1_C_
#define _FORWARD_FOLD_MODELS_V1_C_
// forward_fold_models_v1.C (2026-12-22): model comparison at the reconstructed level, from the stored outputs of forward_fold_v1.C
// (truth-level hypotheses folded with the response of the result). No unfolding enters, so the comparison does not depend on
// the regularization of the 0-30 % result.
//   Figure 1, per class: reconstructed x_J of the data after the combinatoric subtraction (points, statistical errors) and the
//             folded p+p shape, Hybrid (envelope of the four medium variants), X-SCAPE with a medium, JEWEL (envelope of the
//             two recoil options); lower panel folded / data. Unit area over 0.28 < x_J < 1 for every curve.
//   Figure 2: reco-level shift of <x_J> against centrality: data = <x_J>(data) - <x_J>(folded p+p shape); model = <x_J>(folded
//             medium) - <x_J>(folded vacuum of the same model). Data errors statistical only (data bins as uncorrelated); the
//             energy scale and resolution uncertainties of the response are NOT propagated to the folded curves.
// Input : <indir>/c<class>.root with h_rxj_data, h_rxj_pp, h_rxj_{hybrid_vacuum,hybrid_tc145_nowake,hybrid_tc145_wake,
//         hybrid_tc170_nowake,hybrid_tc170_wake,xscape_vacuum,xscape_medium,jewel_vacuum,jewel_norecoil,jewel_recoil_4momsub}.
// Output: <outdir>/forward_fold_models_cent<class>.pdf, forward_fold_models_delta.pdf, forward_fold_models.txt
//   root -l -b -q 'forward_fold_models_v1.C("<indir>","<outdir>")'
#include <sPhenixStyle.C>

#include <TCanvas.h>
#include <TFile.h>
#include <TGraph.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TStyle.h>
#include <TSystem.h>

#include <cmath>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

int forward_fold_models_v1( const std::string & indir = ".", const std::string & outdir = "plots/forward_fold_models_v1" )
{
    SetsPhenixStyle();
    gStyle -> SetErrorX( 0.5 );
    gSystem -> Exec( ( "mkdir -p " + outdir ).c_str() );
    const char * cname[4] = { "0-10 %", "10-30 %", "30-50 %", "50-90 %" };
    const double k_lo = 0.28, k_hi = 1.0;
    std::ofstream txt( outdir + "/forward_fold_models.txt" );
    txt << "# forward_fold_models_v1: reco-level <x_J> (unit area over 0.28-1) and shifts; data errors statistical only\n";
    struct Band { double lo, hi; };
    double d_data[4], e_data[4]; Band d_hyb[4], d_jew[4]; double d_xsc[4];

    for ( int c = 0; c < 4; ++c )
    {
        auto * f = TFile::Open( Form( "%s/c%d.root", indir.c_str(), c ) );
        if ( !f || f -> IsZombie() ) { std::cout << "forward_fold_models - cannot open class " << c << std::endl; return 1; }
        // histogram restricted to 0.28-1 and normalized to unit area there
        auto get = [&]( const std::string & n ) -> TH1D *
        {
            auto * h0 = (TH1D *) f -> Get( ( "h_rxj_" + n ).c_str() );
            if ( !h0 ) { std::cout << "forward_fold_models - no h_rxj_" << n << " in class " << c << std::endl; return nullptr; }
            auto * h = (TH1D *) h0 -> Clone( Form( "h_%s_c%d", n.c_str(), c ) ); h -> SetDirectory( nullptr );
            double s = 0;
            for ( int b = 1; b <= h -> GetNbinsX(); ++b ) { const double x = h -> GetBinCenter( b ); if ( x < k_lo || x > k_hi ) { h -> SetBinContent( b, 0 ); h -> SetBinError( b, 0 ); } else s += h -> GetBinContent( b ) * h -> GetBinWidth( b ); }
            if ( s > 0 ) h -> Scale( 1. / s );
            return h;
        };
        auto mean = []( const TH1D * h, double * err = nullptr )
        {
            double s = 0, sx = 0; for ( int b = 1; b <= h -> GetNbinsX(); ++b ) { const double w = h -> GetBinContent( b ) * h -> GetBinWidth( b ); s += w; sx += w * h -> GetBinCenter( b ); }
            const double m = s > 0 ? sx / s : 0;
            if ( err ) { double q = 0; for ( int b = 1; b <= h -> GetNbinsX(); ++b ) q += std::pow( h -> GetBinWidth( b ) * ( h -> GetBinCenter( b ) - m ) / s * h -> GetBinError( b ), 2 ); *err = std::sqrt( q ); }
            return m;
        };
        auto * hd = get( "data" ), * hp = get( "pp" );
        const std::vector<std::string> nh = { "hybrid_tc145_nowake", "hybrid_tc145_wake", "hybrid_tc170_nowake", "hybrid_tc170_wake" }, nj = { "jewel_norecoil", "jewel_recoil_4momsub" };
        std::vector<TH1D *> hh, hj;
        for ( const auto & n : nh ) hh.push_back( get( n ) );
        for ( const auto & n : nj ) hj.push_back( get( n ) );
        auto * hx = get( "xscape_medium" ), * hxv = get( "xscape_vacuum" ), * hhv = get( "hybrid_vacuum" ), * hjv = get( "jewel_vacuum" );
        if ( !hd || !hp || !hx || !hxv || !hhv || !hjv ) return 1;
        for ( auto * h : hh ) if ( !h ) return 1;
        for ( auto * h : hj ) if ( !h ) return 1;

        double ed = 0; const double md = mean( hd, &ed ), mp = mean( hp );
        d_data[c] = md - mp; e_data[c] = ed;
        d_hyb[c] = { 1e9, -1e9 }; d_jew[c] = { 1e9, -1e9 };
        txt << "\nclass " << cname[c] << Form( ": data %.4f +- %.4f, folded p+p shape %.4f, shift %+.4f\n", md, ed, mp, d_data[c] );
        for ( size_t i = 0; i < hh.size(); ++i ) { const double d = mean( hh[i] ) - mean( hhv ); d_hyb[c].lo = std::min( d_hyb[c].lo, d ); d_hyb[c].hi = std::max( d_hyb[c].hi, d ); txt << Form( "  %-22s %.4f  vacuum %.4f  shift %+.4f\n", nh[i].c_str(), mean( hh[i] ), mean( hhv ), d ); }
        d_xsc[c] = mean( hx ) - mean( hxv ); txt << Form( "  %-22s %.4f  vacuum %.4f  shift %+.4f\n", "xscape_medium", mean( hx ), mean( hxv ), d_xsc[c] );
        for ( size_t i = 0; i < hj.size(); ++i ) { const double d = mean( hj[i] ) - mean( hjv ); d_jew[c].lo = std::min( d_jew[c].lo, d ); d_jew[c].hi = std::max( d_jew[c].hi, d ); txt << Form( "  %-22s %.4f  vacuum %.4f  shift %+.4f\n", nj[i].c_str(), mean( hj[i] ), mean( hjv ), d ); }

        // envelope of a set as two histograms (lower, upper)
        auto env = [&]( const std::vector<TH1D *> & v, const char * tag, int col ) -> TGraph *
        {
            auto * g = new TGraph(); int n = 0;
            std::vector<double> xl, yl, yh;
            for ( int b = 1; b <= v[0] -> GetNbinsX(); ++b )
            {
                const double x = v[0] -> GetBinCenter( b ); if ( x < k_lo || x > k_hi ) continue;
                double lo = 1e9, hi = -1e9; for ( auto * h : v ) { lo = std::min( lo, h -> GetBinContent( b ) ); hi = std::max( hi, h -> GetBinContent( b ) ); }
                xl.push_back( v[0] -> GetBinLowEdge( b ) ); xl.push_back( v[0] -> GetBinLowEdge( b + 1 ) ); yl.push_back( lo ); yl.push_back( lo ); yh.push_back( hi ); yh.push_back( hi );
            }
            for ( size_t i = 0; i < xl.size(); ++i ) g -> SetPoint( n++, xl[i], yl[i] );
            for ( size_t i = xl.size(); i-- > 0; ) g -> SetPoint( n++, xl[i], yh[i] );
            g -> SetFillColorAlpha( col, 0.40 ); g -> SetLineColor( col ); g -> SetLineWidth( 1 ); g -> SetName( Form( "g_%s_c%d", tag, c ) );
            return g;
        };
        auto ratio = [&]( const std::vector<TH1D *> & v ) { std::vector<TH1D *> r; for ( auto * h : v ) { auto * q = (TH1D *) h -> Clone( Form( "%s_r", h -> GetName() ) ); q -> SetDirectory( nullptr ); for ( int b = 1; b <= q -> GetNbinsX(); ++b ) { const double dd = hd -> GetBinContent( b ); q -> SetBinContent( b, dd > 0 ? h -> GetBinContent( b ) / dd : 0 ); q -> SetBinError( b, 0 ); } r.push_back( q ); } return r; };

        auto * cv = new TCanvas( Form( "c_forward_fold_models_cent%d", c ), "", 500, 700 );
        auto * p1 = new TPad( "p1", "", 0, 0.30, 1, 1 ); auto * p2 = new TPad( "p2", "", 0, 0, 1, 0.30 );
        p1 -> SetBottomMargin( 0.02 ); p1 -> SetLeftMargin( 0.18 ); p2 -> SetTopMargin( 0.03 ); p2 -> SetBottomMargin( 0.35 ); p2 -> SetLeftMargin( 0.18 );
        p1 -> Draw(); p2 -> Draw();
        p1 -> cd();
        double ymax = 0; for ( int b = 1; b <= hd -> GetNbinsX(); ++b ) ymax = std::max( { ymax, hd -> GetBinContent( b ), hp -> GetBinContent( b ) } );
        auto * fr = p1 -> DrawFrame( k_lo, 0., k_hi, 1.9 * ymax, ";;1/N_{pair} dN_{pair}/dx_{J}^{reco}" );
        fr -> GetXaxis() -> SetLabelSize( 0 ); fr -> GetYaxis() -> SetTitleOffset( 1.3 );
        auto * gh = env( hh, "hyb", kAzure + 2 ), * gj = env( hj, "jew", kRed + 1 );
        gh -> Draw( "F SAME" ); gj -> Draw( "F SAME" );
        hx -> SetLineColor( kGreen + 3 ); hx -> SetLineWidth( 2 ); hx -> GetXaxis() -> SetRangeUser( k_lo, k_hi ); hx -> Draw( "HIST SAME" );
        hp -> SetLineColor( kGray + 2 ); hp -> SetLineStyle( 2 ); hp -> SetLineWidth( 2 ); hp -> GetXaxis() -> SetRangeUser( k_lo, k_hi ); hp -> Draw( "HIST SAME" );
        hd -> SetMarkerStyle( 20 ); hd -> SetMarkerColor( kBlack ); hd -> SetLineColor( kBlack ); hd -> GetXaxis() -> SetRangeUser( k_lo, k_hi ); hd -> Draw( "PE SAME" );
        TLatex t; t.SetNDC(); t.SetTextFont( 42 ); t.SetTextSize( 0.050 );
        t.DrawLatex( 0.22, 0.87, "#it{#bf{sPHENIX}} Internal" );
        t.SetTextSize( 0.038 );
        t.DrawLatex( 0.22, 0.82, Form( "Au+Au #sqrt{s_{NN}} = 200 GeV, %s", cname[c] ) );
        t.DrawLatex( 0.22, 0.775, "anti-k_{t} R = 0.3, reconstructed level" );
        t.DrawLatex( 0.22, 0.73, "30 < p_{T,1}^{reco} < 43.2 GeV, p_{T,2}^{reco} > 10.1 GeV" );
        auto * lg = new TLegend( 0.56, 0.44, 0.93, 0.68 ); lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextSize( 0.035 );
        lg -> AddEntry( hd, "Data (stat.)", "PE" ); lg -> AddEntry( hp, "p+p shape, folded", "L" );
        lg -> AddEntry( gh, "Hybrid, folded", "F" ); lg -> AddEntry( hx, "X-SCAPE, folded", "L" ); lg -> AddEntry( gj, "JEWEL, folded", "F" );
        lg -> Draw();
        p1 -> RedrawAxis();
        p2 -> cd();
        auto * f2 = p2 -> DrawFrame( k_lo, 0., k_hi, 2.5, ";x_{J}^{reco};Folded / data" );
        f2 -> GetXaxis() -> SetLabelSize( 0.10 ); f2 -> GetXaxis() -> SetTitleSize( 0.12 ); f2 -> GetXaxis() -> SetTitleOffset( 1.1 );
        f2 -> GetYaxis() -> SetLabelSize( 0.10 ); f2 -> GetYaxis() -> SetTitleSize( 0.10 ); f2 -> GetYaxis() -> SetTitleOffset( 0.75 ); f2 -> GetYaxis() -> SetNdivisions( 505 );
        const auto rh = ratio( hh ), rj = ratio( hj ), rx = ratio( { hx } ), rp = ratio( { hp } );
        env( rh, "hybr", kAzure + 2 ) -> Draw( "F SAME" ); env( rj, "jewr", kRed + 1 ) -> Draw( "F SAME" );
        rx[0] -> SetLineColor( kGreen + 3 ); rx[0] -> SetLineWidth( 2 ); rx[0] -> GetXaxis() -> SetRangeUser( k_lo, k_hi ); rx[0] -> Draw( "HIST SAME" );
        rp[0] -> SetLineColor( kGray + 2 ); rp[0] -> SetLineStyle( 2 ); rp[0] -> SetLineWidth( 2 ); rp[0] -> GetXaxis() -> SetRangeUser( k_lo, k_hi ); rp[0] -> Draw( "HIST SAME" );
        auto * hr = (TH1D *) hd -> Clone( Form( "hr_c%d", c ) ); hr -> SetDirectory( nullptr );
        for ( int b = 1; b <= hr -> GetNbinsX(); ++b ) { const double v = hd -> GetBinContent( b ); hr -> SetBinContent( b, v > 0 ? 1 : 0 ); hr -> SetBinError( b, v > 0 ? hd -> GetBinError( b ) / v : 0 ); }
        hr -> GetXaxis() -> SetRangeUser( k_lo, k_hi ); hr -> Draw( "PE SAME" );
        TLine one; one.SetLineStyle( 2 ); one.SetLineColor( kGray + 2 ); one.DrawLine( k_lo, 1, k_hi, 1 );
        p2 -> RedrawAxis();
        cv -> SaveAs( Form( "%s/forward_fold_models_cent%d.pdf", outdir.c_str(), c ) );
        std::cout << "Wrote " << outdir << "/forward_fold_models_cent" << c << ".pdf" << std::endl;
        f -> Close();
    }

    // reco-level shift of <x_J> against centrality, central to peripheral
    auto * cv = new TCanvas( "c_forward_fold_models_delta", "", 600, 500 );
    cv -> SetLeftMargin( 0.18 );
    auto * fr = new TH1D( "h_frame_ffdelta", ";centrality class;#LTx_{J}^{reco}#GT #minus #LTx_{J}^{reco}#GT_{no medium}", 4, 0, 4 ); fr -> SetDirectory( nullptr );
    for ( int i = 0; i < 4; ++i ) fr -> GetXaxis() -> SetBinLabel( i + 1, cname[3 - i] );
    fr -> GetXaxis() -> SetLabelSize( 0.055 ); fr -> GetXaxis() -> SetTitleOffset( 1.25 );
    fr -> SetMinimum( -0.16 ); fr -> SetMaximum( 0.06 ); fr -> GetYaxis() -> SetNdivisions( 505 ); fr -> GetYaxis() -> SetTitleOffset( 1.6 ); fr -> Draw( "AXIS" );
    TLine zero; zero.SetLineStyle( 2 ); zero.SetLineColor( kGray + 2 ); zero.DrawLine( 0, 0, 4, 0 );
    auto band = [&]( const Band * B, int col ) { auto * g = new TGraph(); for ( int i = 0; i < 4; ++i ) g -> SetPoint( i, i + 0.5, B[3 - i].lo ); for ( int i = 0; i < 4; ++i ) g -> SetPoint( 4 + i, 3.5 - i, B[i].hi ); g -> SetFillColorAlpha( col, 0.40 ); g -> SetLineColor( col ); g -> Draw( "F SAME" ); return g; };
    auto * gh = band( d_hyb, kAzure + 2 ), * gj = band( d_jew, kRed + 1 );
    auto * gx = new TGraph(); for ( int i = 0; i < 4; ++i ) gx -> SetPoint( i, i + 0.5, d_xsc[3 - i] );
    gx -> SetLineColor( kGreen + 3 ); gx -> SetLineWidth( 3 ); gx -> Draw( "L SAME" );
    auto * gd = new TGraphErrors(); for ( int i = 0; i < 4; ++i ) { gd -> SetPoint( i, i + 0.5, d_data[3 - i] ); gd -> SetPointError( i, 0, e_data[3 - i] ); }
    gd -> SetMarkerStyle( 20 ); gd -> SetMarkerColor( kBlack ); gd -> SetLineColor( kBlack ); gd -> Draw( "P SAME" );
    TLatex l; l.SetNDC(); l.SetTextFont( 42 ); l.SetTextSize( 0.045 ); l.DrawLatex( 0.22, 0.88, "#it{#bf{sPHENIX}} Internal" );
    l.SetTextSize( 0.033 ); l.DrawLatex( 0.22, 0.83, "Au+Au #sqrt{s_{NN}} = 200 GeV, reconstructed level" );
    l.DrawLatex( 0.22, 0.79, "anti-k_{t} R = 0.3, 30 < p_{T,1}^{reco} < 43.2 GeV" );
    auto * lg = new TLegend( 0.22, 0.17, 0.60, 0.44 ); lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextSize( 0.030 );
    lg -> SetHeader( "Models: medium #minus vacuum, folded" );
    lg -> AddEntry( gd, "Data #minus folded p+p (stat.)", "PE" );
    lg -> AddEntry( gh, "Hybrid", "F" );
    lg -> AddEntry( gx, "X-SCAPE", "L" );
    lg -> AddEntry( gj, "JEWEL", "F" );
    lg -> Draw();
    cv -> RedrawAxis();
    cv -> SaveAs( ( outdir + "/forward_fold_models_delta.pdf" ).c_str() );
    txt << "\n# reco-level shift of <x_J>: data - folded p+p | Hybrid band | X-SCAPE | JEWEL band\n";
    for ( int c = 0; c < 4; ++c ) txt << Form( "%-8s %+.4f +- %.4f | %+.4f to %+.4f | %+.4f | %+.4f to %+.4f\n", cname[c], d_data[c], e_data[c], d_hyb[c].lo, d_hyb[c].hi, d_xsc[c], d_jew[c].lo, d_jew[c].hi );
    txt.close();
    std::cout << "Wrote " << outdir << "/forward_fold_models_delta.pdf, forward_fold_models.txt" << std::endl;
    return 0;
}
#endif
