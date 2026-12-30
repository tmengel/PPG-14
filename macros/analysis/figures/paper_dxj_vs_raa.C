// paper_dxj_vs_raa.C: paper Fig. 5, Delta<x_J> (Au+Au 0-10 % minus p+p) against the hadron R_AA (7 < pT^h < 14 GeV).
// Data point: <x_J> 0-10 % and stat from sys/unfold_sys_v3_projcorr.root, p+p from pp/pp_final_hists_aajes_projcorr.root,
// sys = h_dmean_sys_corr bin 1 of sys/sys_corr_update_v1.root (JES / JER correlated between the systems).
// Models and the PHENIX pi0 R_AA from the curve file of make_paper_model_curves.C (keys_raa, g_raa_<k>, label_<k>, color_<k>, draw_<k>,
// lstyle_<k>, g_raa_phenix); <models> = comma-separated keys in legend order. draw_<k> = 1: line; 2: filled box over the point's errors.
// Layout for 0.5 \linewidth: 750 x 625 canvas, 28-px text, y range -0.30 to 0.18.
// Output: <outdir>/dxj_vs_raa.pdf
//   root -l -b -q 'paper_dxj_vs_raa.C+("<result directory with sys/ and pp/>","<curve file>","<outdir>")'

#ifndef _PAPER_DXJ_VS_RAA_C_
#define _PAPER_DXJ_VS_RAA_C_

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

int paper_dxj_vs_raa( const std::string & resdir = "plots/final_results",
                      const std::string & curvefile = "plots/final_results/paper/paper_model_curves.root",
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
        std::cout << "paper_dxj_vs_raa - cannot open the result files in " << resdir << " or " << curvefile << std::endl;
        return 1;
    }
    auto par = [ ]( TFile * f, const char * n ) -> double
    {
        auto * q = dynamic_cast< TParameter< double > * >( f -> Get( n ) );
        if ( !q ) { std::cout << "paper_dxj_vs_raa - missing " << n << std::endl; return -999; }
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
    if ( !g_phx ) { std::cout << "paper_dxj_vs_raa - missing g_raa_phenix" << std::endl; return 1; }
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
            if ( !g || !lab || !col || !drw || !lst ) { std::cout << "paper_dxj_vs_raa - model key " << k << " incomplete in " << curvefile << std::endl; return 1; }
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
    auto * fr = new TH1D( "h_frame_raa", ";R_{AA}^{#pi^{0}} (7 < p_{T}^{#pi^{0}} < 14 GeV);#Delta#LTx_{J}#GT", 10, 0.0, 1.0 );
    fr -> SetDirectory( nullptr );
    for ( auto * a : { fr -> GetXaxis(), fr -> GetYaxis() } )
    {
        a -> SetLabelFont( k_font ); a -> SetLabelSize( k_sz ); a -> SetTitleFont( k_font ); a -> SetTitleSize( k_sz );
        a -> SetNdivisions( 505 );
    }
    fr -> GetXaxis() -> SetTitleOffset( 1.3 ); fr -> GetYaxis() -> SetTitleOffset( 1.55 );
    fr -> SetMinimum( -0.30 ); fr -> SetMaximum( 0.30 ); fr -> Draw( "AXIS" );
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
                if ( !ga ) { std::cout << "paper_dxj_vs_raa - " << d.key << " has draw 2 but is no TGraphAsymmErrors" << std::endl; return 1; }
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

    // tag and system at the top left, above the legend; the jet selection as a left-aligned block in the lower right
    text( 0.205, 0.94, "#it{#bf{sPHENIX}} Internal" );
    {
        auto small = [ & ]( double x, double y, const char * t, int align, int size = 25 )
        {
            TLatex l; l.SetNDC(); l.SetTextFont( k_font ); l.SetTextSize( size ); l.SetTextAlign( align ); l.DrawLatex( x, y, t );
        };
        small( 0.205, 0.878, "Au+Au #sqrt{s_{NN}} = 200 GeV, 0-10%", 13 );
        const double xl = 0.475, yt = 0.33, dt = 0.066;
        small( xl, yt, "R = 0.3 anti-k_{t}", 13 );
        small( xl, yt - 1 * dt, "30 < p_{T,1} < 43.2, p_{T,2} > 10.1 GeV", 13 );
    }

    // one legend above the zero line: the data entry first (fill-only box, with the marker and stat bar from a label-less overlay), then
    // every model entry with its full name ("Group: entry" labels are written as "Group, entry")
    {
        std::vector< std::pair< TObject *, std::pair< std::string, std::string > > > rows;
        for ( size_t k = 0; k < M.size(); ++k )
        {
            std::string lab = M[ k ].label;
            { const size_t pm = lab.find( " (MATTER+LBT)" ); if ( pm != std::string::npos ) lab.erase( pm, 13 ); }   // module names go into the caption
            const size_t cg = lab.find( ": " );
            if ( cg != std::string::npos ) lab.replace( cg, 2, ", " );
            rows.push_back( { handle[ k ], { lab, M[ k ].draw == 1 ? "L" : "F" } } );
        }
        // two columns: left column = data and the calculations with one entry,
        // right column = the calculation with several entries ("Group, entry" labels)
        std::vector< size_t > single, multi;
        for ( size_t k = 0; k < rows.size(); ++k ) ( M[ k ].label.find( ": " ) == std::string::npos ? single : multi ).push_back( k );
        const size_t nrow = std::max( single.size(), multi.size() );
        const double x1 = 0.19, x2 = 0.955, dy = 0.052, y2 = 0.815 - dy, y1 = y2 - nrow * dy;
        auto * f = new TGraph(); f -> SetFillColorAlpha( kGray + 1, k_alpha ); f -> SetFillStyle( 1001 ); f -> SetLineWidth( 0 );
        // the data entry on its own row across the frame, above the two columns
        auto * ld = legend( x1, y2, x2, y2 + dy ); ld -> SetMargin( 0.065 ); ld -> SetTextSize( 22 );
        ld -> AddEntry( f, "sPHENIX #Delta#LTx_{J}#GT, PHENIX #pi^{0} R_{AA}", "F" );
        auto * ov = legend( x1, y2, x2, y2 + dy ); ov -> SetMargin( 0.065 ); ov -> SetTextSize( 22 );
        ov -> AddEntry( g_dat, " ", "PE" );
        auto * lg = legend( x1, y1, x2, y2 ); lg -> SetMargin( 0.13 ); lg -> SetTextSize( 22 ); lg -> SetNColumns( 2 ); lg -> SetColumnSeparation( 0.0 );
        auto blank = [ & ]( TLegend * l ) { l -> AddEntry( static_cast< TObject * >( nullptr ), " ", "" ); };
        for ( size_t r = 0; r < nrow; ++r )
        {
            if ( r < single.size() ) { const auto & e = rows[ single[ r ] ]; lg -> AddEntry( e.first, e.second.first.c_str(), e.second.second.c_str() ); }
            else blank( lg );
            if ( r < multi.size() ) { const auto & e = rows[ multi[ r ] ]; lg -> AddEntry( e.first, e.second.first.c_str(), e.second.second.c_str() ); }
            else blank( lg );
        }
        ld -> Draw(); ov -> Draw(); lg -> Draw();
    }

    cv -> RedrawAxis();
    const std::string out = outdir + "/dxj_vs_raa.pdf";
    cv -> SaveAs( out.c_str() );
    std::cout << "Wrote " << out << std::endl;
    return 0;
}

#endif
