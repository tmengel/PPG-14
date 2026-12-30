// paper_dxj_vs_raa.C: paper Fig. 4, Delta<x_J> (Au+Au 0-10 % minus p+p) against the hadron R_AA (7 < pT^h < 14 GeV).
// Data point: <x_J> 0-10 % and stat from sys/unfold_sys_v3_projcorr.root, p+p from pp/pp_final_hists_aajes_projcorr.root,
// sys = h_dmean_sys_corr bin 1 of sys/sys_corr_update_v1.root (JES / JER correlated between the systems).
// Models and the PHENIX pi0 R_AA from the curve file of make_paper_model_curves.C (keys_raa, g_raa_<k>, label_<k>, color_<k>, draw_<k>,
// lstyle_<k>, g_raa_phenix); <models> = comma-separated keys in legend order. draw_<k> = 1: line; 2: filled box over the point's errors.
// Layout (2026-12-29, round Q second pass): all text 28 px. <legpos> = "inside" (default): legend in one column inside the frame at the
// lower right (right of the Hybrid-C 0.404 box, below the Hybrid-C line), tags in two columns above the zero line (left: tag, system,
// centrality and jet definition; right, right-aligned: pT,1, pT,2, Delta phi); y from -0.32 to +0.125 so that the three tag rows end above
// the zero line and the seven legend rows (36 px) fit below the line. "right" / "top": the earlier legends outside the frame (records).
// Output: <outdir>/dxj_vs_raa.pdf
//   root -l -b -q 'paper_dxj_vs_raa.C+("<result directory with sys/ and pp/>","<curve file>","<outdir>"[,"<models>","<legpos>"])'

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
                      const std::string & models = "raa_hybrid_scan,raa_hybrid_k404,raa_hybrid_k600,raa_xscape,raa_jewel",
                      const std::string & legpos = "inside" )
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

    // frame of 600 x 506 px in both variants (the frame of the 750 x 625 layout of round P); the legend gets the extra width or height
    const bool inside = legpos == "inside", right = legpos == "right";
    const double fl = 127.5, fb = 94, fw = 600, fh = 506;   // frame left, bottom, width, height in px
    const double cw = right ? fl + fw + 330 : fl + fw + 22, ch = legpos == "top" ? fb + fh + 150 : fb + fh + 19;
    const double k_ylo = inside ? -0.32 : -0.30, k_yhi = inside ? 0.125 : 0.25;
    auto * cv = new TCanvas( "c_dxj_vs_raa", "", int( cw ), int( ch ) );
    cv -> SetLeftMargin( fl / cw ); cv -> SetRightMargin( 1 - ( fl + fw ) / cw ); cv -> SetBottomMargin( fb / ch ); cv -> SetTopMargin( 1 - ( fb + fh ) / ch );
    cv -> SetFrameLineWidth( 2 );
    auto * fr = new TH1D( "h_frame_raa", ";R_{AA}^{#pi^{0}} (7 < p_{T}^{#pi^{0}} < 14 GeV);#Delta#LTx_{J}#GT", 10, 0.0, 1.0 );
    fr -> SetDirectory( nullptr );
    for ( auto * a : { fr -> GetXaxis(), fr -> GetYaxis() } )
    {
        a -> SetLabelFont( k_font ); a -> SetLabelSize( k_sz ); a -> SetTitleFont( k_font ); a -> SetTitleSize( k_sz );
        a -> SetNdivisions( 505 );
    }
    fr -> GetXaxis() -> SetTitleOffset( 1.3 ); fr -> GetYaxis() -> SetTitleOffset( 1.55 );
    fr -> SetMinimum( k_ylo ); fr -> SetMaximum( k_yhi ); fr -> Draw( "AXIS" );
    TLine zero; zero.SetLineStyle( 2 ); zero.SetLineColor( kGray + 2 ); zero.SetLineWidth( 4 ); zero.DrawLine( 0, 0, 1, 0 );
    auto px = [ & ]( double x ) { return x / cw; };   // canvas px -> NDC
    auto py = [ & ]( double y ) { return y / ch; };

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

    // tag, system and jet selection at the top left inside the frame (wording and order of Figs. 2-4)
    {
        auto small = [ & ]( double y, const char * t )
        {
            TLatex l; l.SetNDC(); l.SetTextFont( k_font ); l.SetTextSize( 25 ); l.SetTextAlign( 13 ); l.DrawLatex( px( fl + 22 ), y, t );
        };
        const double yt = py( fb + fh - 18 ), dt = py( 34 );
        if ( inside )
        {
            const double d38 = py( 38 ), xr = px( fl + fw - 18 ), xl = px( fl + 18 );
            const char * k_dphi = "#scale[1.15]{#Delta#phi}#kern[0.5]{#scale[1.1]{#geq}} 7#scale[1.15]{#pi}/8";
            text( xl, yt, "#it{#bf{sPHENIX}} Internal" );
            text( xl, yt - d38, "Au+Au#kern[0.25]{#sqrt{s_{NN}}} = 200 GeV" );
            text( xl, yt - 2 * d38, "0-10%, anti-k_{t} R = 0.3" );
            text( xr, yt, "30 < p_{T,1} < 43.2 GeV", 33 );
            text( xr, yt - d38, "p_{T,2} > 10.1 GeV", 33 );
            text( xr, yt - 2 * d38, k_dphi, 33 );
        }
        else
        {
        text( px( fl + 22 ), yt, "#it{#bf{sPHENIX}} Internal" );
        small( yt - py( 38 ), "Au+Au#kern[0.25]{#sqrt{s_{NN}}} = 200 GeV, 0-10%" );
        small( yt - py( 38 ) - 1 * dt, "anti-k_{t} R = 0.3" );
        small( yt - py( 38 ) - 2 * dt, "30 < p_{T,1} < 43.2, p_{T,2} > 10.1 GeV" );
        small( yt - py( 38 ) - 3 * dt, "#Delta#phi#kern[0.35]{#geq} 7#pi/8" );
        }
    }

    // legend outside the frame: data entry (fill-only box, marker and stat bar from a label-less overlay), then the calculations with one
    // entry, then the Hybrid-C entries ("Group: entry" written "Group, entry" with the gap before kappa narrowed)
    {
        std::vector< std::pair< TObject *, std::pair< std::string, std::string > > > rows;
        auto * f = new TGraph(); f -> SetFillColorAlpha( kGray + 1, k_alpha ); f -> SetFillStyle( 1001 ); f -> SetLineWidth( 0 );
        std::vector< size_t > single, multi;
        for ( size_t k = 0; k < M.size(); ++k ) ( M[ k ].label.find( ": " ) == std::string::npos ? single : multi ).push_back( k );
        auto label = [ & ]( size_t k )
        {
            std::string lab = M[ k ].label;
            { const size_t pm = lab.find( " (MATTER+LBT)" ); if ( pm != std::string::npos ) lab.erase( pm, 13 ); }   // module names go into the caption
            { const size_t pp0 = lab.find( " (" ); if ( pp0 != std::string::npos ) lab.erase( pp0 ); }
            const size_t cg = lab.find( ": " ); if ( cg != std::string::npos ) lab.replace( cg, 2, ",#kern[-0.5]{ }" );
            return lab;
        };
        const int k_lsz = 22; const double ldy = 34;
        const char * k_dl1 = "sPHENIX#kern[-0.5]{ }#Delta#LTx_{J}#GT,";   // data entry on two rows
        const char * k_dl2 = "PHENIX#kern[-0.5]{ }#pi^{0}#kern[-0.5]{ }R_{AA}";   // legend text and row height in px
        auto blank = [ & ]( TLegend * l ) { l -> AddEntry( static_cast< TObject * >( nullptr ), " ", "" ); };
        if ( inside )
        {
            // one column inside the frame at the lower right, 28 px text, 36 px rows; the data entry on two rows
            std::vector< size_t > order = single; order.insert( order.end(), multi.begin(), multi.end() );
            const int n = 2 + int( order.size() ); const double r36 = 36;
            const double x1 = px( fl + 0.43 * fw ), x2 = px( fl + fw - 6 ), y1 = py( fb + 6 ), y2 = py( fb + 6 + n * r36 );
            auto * lg = legend( x1, y1, x2, y2 ); lg -> SetMargin( 0.17 );
            auto * ov = legend( x1, y1, x2, y2 ); ov -> SetMargin( 0.17 );
            lg -> AddEntry( f, k_dl1, "F" ); ov -> AddEntry( g_dat, " ", "PE" );
            lg -> AddEntry( static_cast< TObject * >( nullptr ), k_dl2, "" ); blank( ov );
            for ( size_t k : order )
            {
                std::string lab = label( k ); const size_t pd = lab.find( "0 - 0.60" ); if ( pd != std::string::npos ) lab.replace( pd, 8, "0-0.60" );
                lg -> AddEntry( handle[ k ], lab.c_str(), M[ k ].draw == 1 ? "L" : "F" ); blank( ov );
            }
            lg -> Draw(); ov -> Draw();
            std::cout << "legend top at Delta<x_J> = " << k_ylo + ( 6 + n * r36 ) / fh * ( k_yhi - k_ylo ) << ", left edge at R_AA = 0.43" << std::endl;
        }
        else if ( right )
        {
            // one column right of the frame, top aligned with it; the data entry on two rows
            std::vector< size_t > order = single; order.insert( order.end(), multi.begin(), multi.end() );
            const int n = 2 + int( order.size() );
            const double x1 = px( fl + fw + 12 ), x2 = px( cw - 4 ), y2 = py( fb + fh ), y1 = py( fb + fh - n * ldy );
            auto * lg = legend( x1, y1, x2, y2 ); lg -> SetTextSize( k_lsz ); lg -> SetMargin( 0.22 );
            auto * ov = legend( x1, y1, x2, y2 ); ov -> SetTextSize( k_lsz ); ov -> SetMargin( 0.22 );
            lg -> AddEntry( f, k_dl1, "F" ); ov -> AddEntry( g_dat, " ", "PE" );
            lg -> AddEntry( static_cast< TObject * >( nullptr ), k_dl2, "" ); blank( ov );
            for ( size_t k : order ) { lg -> AddEntry( handle[ k ], label( k ).c_str(), M[ k ].draw == 1 ? "L" : "F" ); blank( ov ); }
            lg -> Draw(); ov -> Draw();
        }
        else
        {
            // two columns above the frame: data (two rows) and the single-entry calculations left, the Hybrid-C entries right
            std::vector< std::pair< int, std::string > > c1 { { -1, k_dl1 }, { -2, k_dl2 } };   // -1 data, -2 text only, else model index
            for ( size_t k : single ) c1.push_back( { int( k ), label( k ) } );
            const size_t nrow = std::max( c1.size(), multi.size() );
            const double x1 = px( fl - 8 ), x2 = px( fl + fw ), y1 = py( fb + fh + 8 ), y2 = py( fb + fh + 8 + nrow * ldy );
            auto * lg = legend( x1, y1, x2, y2 ); lg -> SetTextSize( k_lsz ); lg -> SetMargin( 0.14 ); lg -> SetNColumns( 2 ); lg -> SetColumnSeparation( 0.0 );
            auto * ov = legend( x1, y1, x2, y2 ); ov -> SetTextSize( k_lsz ); ov -> SetMargin( 0.14 ); ov -> SetNColumns( 2 ); ov -> SetColumnSeparation( 0.0 );
            for ( size_t r = 0; r < nrow; ++r )
            {
                if ( r < c1.size() )
                {
                    const int k = c1[ r ].first;
                    if ( k == -1 ) { lg -> AddEntry( f, c1[ r ].second.c_str(), "F" ); ov -> AddEntry( g_dat, " ", "PE" ); }
                    else if ( k == -2 ) { lg -> AddEntry( static_cast< TObject * >( nullptr ), c1[ r ].second.c_str(), "" ); blank( ov ); }
                    else { lg -> AddEntry( handle[ k ], c1[ r ].second.c_str(), M[ k ].draw == 1 ? "L" : "F" ); blank( ov ); }
                }
                else { blank( lg ); blank( ov ); }
                if ( r < multi.size() ) { const size_t k = multi[ r ]; lg -> AddEntry( handle[ k ], label( k ).c_str(), M[ k ].draw == 1 ? "L" : "F" ); }
                else blank( lg );
                blank( ov );
            }
            lg -> Draw(); ov -> Draw();
        }
    }

    cv -> RedrawAxis();
    const std::string out = outdir + "/dxj_vs_raa.pdf";
    cv -> SaveAs( out.c_str() );
    std::cout << "Wrote " << out << std::endl;
    return 0;
}

#endif
