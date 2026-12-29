// paper_dxj_vs_raa_v6.C (2026-12-29, T. Mengel): v5 with the data label "sPHENIX #Delta<x_J>, PHENIX #pi^{0} R_{AA}" and the X-SCAPE entry
//   without "(MATTER+LBT)" (that goes into the caption), so the model legend is narrower and sits further right. Otherwise as v5. Header of v5:
// paper_dxj_vs_raa_v6.C (2026-12-29, T. Mengel's fourth round: consistent style, models from a ROOT file with switches)
// Paper Fig. 5: Delta<x_J> (Au+Au 0-10 % minus p+p) against the hadron R_AA (7 < pT^h < 14 GeV).
// Changes against v4:
//   - the models and the PHENIX pi0 R_AA are read from the curve file of make_paper_model_curves_v1.C (keys_raa, g_raa_<k>,
//     label_<k>, color_<k>, draw_<k>, lstyle_<k>, g_raa_phenix); nothing is typed in here. The argument "models" is a
//     comma-separated list of keys to draw, in legend order (default = all five of keys_raa);
//   - draw_<k> = 1: line (color, line style); draw_<k> = 2: filled box over the point's errors, alpha 0.40, no outline;
//   - a label "Group: entry" gets a header row "Group:" (as Figs. 3 and 4);
//   - layout of Fig. 4 (meant for 0.5 \linewidth): 750 x 625 canvas, 28-px text, marker 1.3, stat bar width 6, dashed zero line
//     width 4, frame line width 2, data box alpha 0.45; selection text right-aligned in its own lines (no long line);
//     y range -0.30 to 0.18 so the data legend row sits above the zero line;
//   - legend handles without outlines (the data entry is a fill-only box with the marker and stat bar drawn on top).
// Data point as v4: <x_J> 0-10 % and stat from sys/unfold_sys_v3_projcorr.root, p+p from pp/pp_final_hists_aajes_projcorr.root,
// sys = h_dmean_sys_corr bin 1 of sys/sys_corr_update_v1.root (JES / JER correlated, recipe v13).
// The model points and the PHENIX pi0 R_AA in the curve file are DIGITIZED from J. Nagle's image (see source_<k> there).
// Output: <outdir>/dxj_vs_raa_v5.pdf
//   root -l -b -q 'paper_dxj_vs_raa_v6.C+("<results/final>","<curve file>","<outdir>","raa_hybrid_scan,raa_xscape")'

#ifndef _PAPER_DXJ_VS_RAA_V6_C_
#define _PAPER_DXJ_VS_RAA_V6_C_

#include <sPhenixStyle.C>

#include <TBox.h>
#include <TCanvas.h>
#include <TFile.h>
#include <TGraph.h>
#include <TGraphAsymmErrors.h>
#include <TH1D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLegendEntry.h>
#include <TLine.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TSystem.h>

#include <cmath>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

int paper_dxj_vs_raa_v6( const std::string & resdir = "/sphenix/user/tmengel/ppg14/results/final",
                         const std::string & curvefile = "/sphenix/user/tmengel/ppg14/output/paper_build/figs_remake_20261229/paper_model_curves_v1.root",
                         const std::string & outdir = "plots/paper",
                         const std::string & models = "raa_hybrid_scan,raa_hybrid_k404,raa_hybrid_k600,raa_xscape,raa_jewel" )
{
    SetsPhenixStyle();
    // ---- data point from the published result
    auto * fa = TFile::Open( ( resdir + "/sys/unfold_sys_v3_projcorr.root" ).c_str() );
    auto * fp = TFile::Open( ( resdir + "/pp/pp_final_hists_aajes_projcorr.root" ).c_str() );
    auto * fc = TFile::Open( ( resdir + "/sys/sys_corr_update_v1.root" ).c_str() );
    auto * fm = TFile::Open( curvefile.c_str() );
    if ( !fa || fa -> IsZombie() || !fp || fp -> IsZombie() || !fc || fc -> IsZombie() || !fm || fm -> IsZombie() )
    {
        std::cout << "paper_dxj_vs_raa_v6 - cannot open the result files in " << resdir << " or " << curvefile << std::endl;
        return 1;
    }
    auto par = [ ]( TFile * f, const char * n ) -> double
    {
        auto * q = dynamic_cast< TParameter< double > * >( f -> Get( n ) );
        if ( !q ) { std::cout << "paper_dxj_vs_raa_v6 - missing " << n << std::endl; return -999; }
        return q -> GetVal();
    };
    auto * h_sys = dynamic_cast< TH1 * >( fc -> Get( "h_dmean_sys_corr" ) );
    const double mu_aa = par( fa, "mean_cent0" ), st_aa = par( fa, "mean_stat_cent0" );
    const double mu_pp = par( fp, "mean_pp" ), st_pp = par( fp, "mean_stat_pp" );
    if ( !h_sys || mu_aa < -900 || st_aa < -900 || mu_pp < -900 || st_pp < -900 ) return 1;
    const double dxj = mu_aa - mu_pp, dxj_stat = std::hypot( st_aa, st_pp ), dxj_sys = h_sys -> GetBinContent( 1 );
    std::cout << "Delta<x_J> 0-10 % = " << mu_aa << " - " << mu_pp << " = " << dxj << " +- " << dxj_stat << " (stat) +- " << dxj_sys << " (sys)" << std::endl;

    // ---- models and the PHENIX R_AA from the curve file
    auto * g_phx = dynamic_cast< TGraphAsymmErrors * >( fm -> Get( "g_raa_phenix" ) );
    if ( !g_phx ) { std::cout << "paper_dxj_vs_raa_v6 - missing g_raa_phenix" << std::endl; return 1; }
    const double raa = g_phx -> GetX()[ 0 ], raa_lo = raa - g_phx -> GetErrorXlow( 0 ), raa_hi = raa + g_phx -> GetErrorXhigh( 0 );
    struct Model { std::string key, label; int col, draw, lsty; TGraph * g; };
    std::vector< Model > M;
    {
        std::stringstream ss( models ); std::string k;
        while ( std::getline( ss, k, ',' ) )
        {
            if ( k.empty() ) continue;
            auto * g = dynamic_cast< TGraph * >( fm -> Get( ( "g_raa_" + k ).c_str() ) );
            auto * lab = dynamic_cast< TNamed * >( fm -> Get( ( "label_" + k ).c_str() ) );
            auto * col = dynamic_cast< TParameter< int > * >( fm -> Get( ( "color_" + k ).c_str() ) );
            auto * drw = dynamic_cast< TParameter< int > * >( fm -> Get( ( "draw_" + k ).c_str() ) );
            auto * lst = dynamic_cast< TParameter< int > * >( fm -> Get( ( "lstyle_" + k ).c_str() ) );
            if ( !g || !lab || !col || !drw || !lst ) { std::cout << "paper_dxj_vs_raa_v6 - model key " << k << " incomplete in " << curvefile << std::endl; return 1; }
            M.push_back( { k, lab -> GetTitle(), col -> GetVal(), drw -> GetVal(), lst -> GetVal(), g } );
        }
    }
    gSystem -> Exec( Form( "mkdir -p %s", outdir.c_str() ) );

    const int k_font = 43, k_sz = 28; const double k_dy = 0.056, k_alpha = 0.45, k_malpha = 0.40;
    auto text = [ & ]( double x, double y, const char * s, int align = 13 )
    {
        TLatex l; l.SetNDC(); l.SetTextFont( k_font ); l.SetTextSize( k_sz ); l.SetTextAlign( align ); l.DrawLatex( x, y, s );
    };
    auto legend = [ & ]( double x1, double y1, double x2, double y2 ) -> TLegend *
    {
        auto * lg = new TLegend( x1, y1, x2, y2 ); lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextFont( k_font ); lg -> SetTextSize( k_sz );
        return lg;
    };

    auto * cv = new TCanvas( "c_dxj_vs_raa", "", 750, 625 );
    cv -> SetLeftMargin( 0.17 ); cv -> SetRightMargin( 0.03 ); cv -> SetTopMargin( 0.03 ); cv -> SetBottomMargin( 0.15 );
    cv -> SetFrameLineWidth( 2 );
    auto * fr = new TH1D( "h_frame_raa", ";R_{AA}^{h} (7 < p_{T}^{h} < 14 GeV);#Delta#LTx_{J}#GT", 10, 0.0, 1.0 );
    fr -> SetDirectory( nullptr );
    for ( auto * a : { fr -> GetXaxis(), fr -> GetYaxis() } )
    {
        a -> SetLabelFont( k_font ); a -> SetLabelSize( k_sz ); a -> SetTitleFont( k_font ); a -> SetTitleSize( k_sz );
        a -> SetNdivisions( 505 );
    }
    fr -> GetXaxis() -> SetTitleOffset( 1.3 ); fr -> GetYaxis() -> SetTitleOffset( 1.55 );
    fr -> SetMinimum( -0.30 ); fr -> SetMaximum( 0.18 ); fr -> Draw( "AXIS" );
    TLine zero; zero.SetLineStyle( 2 ); zero.SetLineColor( kGray + 2 ); zero.SetLineWidth( 4 ); zero.DrawLine( 0, 0, 1, 0 );

    // models: boxes first, lines on top
    std::vector< TObject * > handle( M.size(), nullptr );
    for ( int pass = 0; pass < 2; ++pass )
        for ( size_t k = 0; k < M.size(); ++k )
        {
            const auto & d = M[ k ];
            if ( ( d.draw == 1 ) != ( pass == 1 ) ) continue;
            if ( d.draw == 1 )
            {
                auto * g = static_cast< TGraph * >( d.g -> Clone() );
                g -> SetLineColor( d.col ); g -> SetLineStyle( d.lsty ); g -> SetLineWidth( 6 ); g -> Draw( "L SAME" );
                handle[ k ] = g;
            }
            else
            {
                auto * ga = dynamic_cast< TGraphAsymmErrors * >( d.g );
                if ( !ga ) { std::cout << "paper_dxj_vs_raa_v6 - " << d.key << " has draw 2 but is no TGraphAsymmErrors" << std::endl; return 1; }
                for ( int i = 0; i < ga -> GetN(); ++i )
                {
                    auto * b = new TBox( ga -> GetX()[ i ] - ga -> GetErrorXlow( i ), ga -> GetY()[ i ] - ga -> GetErrorYlow( i ),
                                         ga -> GetX()[ i ] + ga -> GetErrorXhigh( i ), ga -> GetY()[ i ] + ga -> GetErrorYhigh( i ) );
                    b -> SetFillColorAlpha( d.col, k_malpha ); b -> SetFillStyle( 1001 ); b -> SetLineWidth( 0 ); b -> Draw();
                }
                auto * h = new TGraph(); h -> SetFillColorAlpha( d.col, k_malpha ); h -> SetFillStyle( 1001 ); h -> SetLineWidth( 0 );
                handle[ k ] = h;
            }
        }

    // data: grey box = sys on Delta<x_J> x R_AA uncertainty; bar = stat
    auto * b_dat = new TBox( raa_lo, dxj - dxj_sys, raa_hi, dxj + dxj_sys );
    b_dat -> SetFillColorAlpha( kGray + 1, k_alpha ); b_dat -> SetLineWidth( 0 ); b_dat -> Draw();
    auto * g_dat = new TGraphAsymmErrors( 1 );
    g_dat -> SetPoint( 0, raa, dxj ); g_dat -> SetPointError( 0, 0.0, 0.0, dxj_stat, dxj_stat );
    g_dat -> SetMarkerStyle( 20 ); g_dat -> SetMarkerSize( 1.3 ); g_dat -> SetMarkerColor( kBlack ); g_dat -> SetLineColor( kBlack );
    g_dat -> SetLineWidth( 6 ); g_dat -> Draw( "PZ SAME" );

    const double y0 = 0.94;
    text( 0.20, y0, "#it{#bf{sPHENIX}} Internal" );
    text( 0.20, y0 - 1 * k_dy, "Au+Au #sqrt{s_{NN}} = 200 GeV" );
    text( 0.20, y0 - 2 * k_dy, "p+p #sqrt{s} = 200 GeV" );
    text( 0.955, y0, "anti-k_{t} R = 0.3", 33 );
    text( 0.955, y0 - 1 * k_dy, "30 < p_{T,1} < 43.2 GeV", 33 );
    text( 0.955, y0 - 2 * k_dy, "p_{T,2} > 10.1 GeV", 33 );

    // data entry on one line, above the zero line: fill-only box, then the marker and stat bar from a label-less overlay
    {
        const double x1 = 0.19, x2 = 0.95, y1 = 0.675, y2 = 0.675 + k_dy;
        auto * f = new TGraph(); f -> SetFillColorAlpha( kGray + 1, k_alpha ); f -> SetFillStyle( 1001 ); f -> SetLineWidth( 0 );
        auto * lg = legend( x1, y1, x2, y2 ); lg -> SetMargin( 0.10 );
        lg -> AddEntry( f, "sPHENIX #Delta#LTx_{J}#GT, PHENIX #pi^{0} R_{AA}", "F" );
        auto * ov = legend( x1, y1, x2, y2 ); ov -> SetMargin( 0.10 );
        ov -> AddEntry( g_dat, " ", "PE" );
        lg -> Draw(); ov -> Draw();
    }
    // models, lower right; "Group: entry" labels get a header row
    {
        std::vector< std::pair< TObject *, std::pair< std::string, std::string > > > rows;
        std::string grp;
        for ( size_t k = 0; k < M.size(); ++k )
        {
            std::string lab = M[ k ].label;
            { const size_t pm = lab.find( " (MATTER+LBT)" ); if ( pm != std::string::npos ) lab.erase( pm, 13 ); }   // module names go into the caption
            const size_t cg = lab.find( ": " );
            if ( cg != std::string::npos )
            {
                const std::string g = lab.substr( 0, cg + 1 );
                if ( g != grp ) rows.push_back( { nullptr, { g, "" } } );
                grp = g; lab = lab.substr( cg + 2 );
            }
            else grp.clear();
            rows.push_back( { handle[ k ], { lab, M[ k ].draw == 1 ? "L" : "F" } } );
        }
        if ( !rows.empty() )
        {
            const double x1 = 0.58, y1 = 0.18;
            auto * lg = legend( x1, y1, 0.925, y1 + rows.size() * k_dy ); lg -> SetMargin( 0.13 );
            for ( const auto & r : rows ) lg -> AddEntry( r.first, r.second.first.c_str(), r.second.second.c_str() );
            lg -> Draw();
        }
    }

    cv -> RedrawAxis();
    const std::string out = outdir + "/dxj_vs_raa_v5.pdf";
    cv -> SaveAs( out.c_str() );
    std::cout << "Wrote " << out << std::endl;
    return 0;
}

#endif
