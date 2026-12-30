// paper_endmatter_pp_showers.C
// Purpose: public supplementary figure: the unfolded p+p x_J of this Letter against X-SCAPE with four shower settings and PYTHIA 8
//   (Monash) alone. Redraws J. Nagle's figure of 2026-12-23 with the final p+p result in place of the stale one of his figure.
// Inputs: <resdir> = published result directory (results/final): pp/pp_final_hists_aajes_projcorr.root with
//   h_final_xj_pp_unfold_range_1_iter_1 (central, stat) and g_final_xj_pp_systematics_range_1_iter_1 (sys);
//   <points> = paper_endmatter_points/pp_xscape_showers.txt (model densities per x_J bin read out of his vector PDF by
//   paper_endmatter_points/extract_endmatter_points.py; the header has source, method, precision).
// Output: <outdir>/endmatter_pp_showers.pdf
// Choices: the p+p result is normalized to unit area over x_J 0.28-1 (the analysis bins), the same as the paper figures; the models
//   are drawn as he normalized them. Model means in the legend are his (from his histograms); the means from the bin centers of the
//   coarse bins are printed for comparison only.
//   Style (2026-12-29, Tanner: "use his color and plotting choices identically in figure 7 and figure 10"): J. Nagle's colors and
//   line styles for every curve (default orange solid, starting scale halved dark red solid, PYTHIA shower purple dashed, no
//   final-state shower gray dotted, PYTHIA alone blue long-dashed), his data marker (open black square) and gray box, legend entry
//   of the data as gray box with black outline, his legend order and wording, label on one line, his y range 0-5.2 and layout.
//   Ours: the data values and the p+p <x_J> of the legend (this Letter's result), the sPHENIX label font; the legend text is sized
//   so that it ends left of the top x_J bin.
//   root -l -b -q 'paper_endmatter_pp_showers.C+("results/final","paper_endmatter_points/pp_xscape_showers.txt","plots/paper")'

#ifndef _PAPER_ENDMATTER_PP_SHOWERS_C_
#define _PAPER_ENDMATTER_PP_SHOWERS_C_

#include <sPhenixStyle.C>

#include <TBox.h>
#include <TCanvas.h>
#include <TColor.h>
#include <TFile.h>
#include <TGraph.h>
#include <TGraphAsymmErrors.h>
#include <TH1D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TSystem.h>

#include <cmath>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

int paper_endmatter_pp_showers( const std::string & resdir,
                                const std::string & points,
                                const std::string & outdir )
{
    SetsPhenixStyle();

    const std::vector< double > k_xe = { 0.28, 0.336, 0.403, 0.483, 0.579, 0.695, 0.834, 1.0 };
    const int k_nb = static_cast< int >( k_xe.size() ) - 1;

    // ---- p+p result
    const std::string fname = resdir + "/pp/pp_final_hists_aajes_projcorr.root";
    auto * f = TFile::Open( fname.c_str(), "READ" );
    if ( !f || f -> IsZombie() )
    {
        std::cout << "paper_endmatter_pp_showers - cannot open " << fname << std::endl;
        return 1;
    }
    auto * h = dynamic_cast< TH1 * >( f -> Get( "h_final_xj_pp_unfold_range_1_iter_1" ) );
    auto * gs = dynamic_cast< TGraphAsymmErrors * >( f -> Get( "g_final_xj_pp_systematics_range_1_iter_1" ) );
    if ( !h || !gs )
    {
        std::cout << "paper_endmatter_pp_showers - p+p objects missing in " << fname << std::endl;
        return 1;
    }
    std::vector< double > y( k_nb ), es( k_nb ), lo( k_nb ), hi( k_nb );
    double area = 0, mean = 0;
    for ( int i = 0; i < k_nb; ++i )
    {
        const double xc = 0.5 * ( k_xe[ i ] + k_xe[ i + 1 ] );
        const int b = h -> FindBin( xc );
        y[ i ] = h -> GetBinContent( b ); es[ i ] = h -> GetBinError( b );
        int j = -1;
        for ( int k = 0; k < gs -> GetN(); ++k ) if ( std::fabs( gs -> GetX()[ k ] - h -> GetBinCenter( b ) ) < 1e-4 ) j = k;
        if ( j < 0 )
        {
            std::cout << "paper_endmatter_pp_showers - no systematic point at x_J = " << h -> GetBinCenter( b ) << std::endl;
            return 1;
        }
        lo[ i ] = gs -> GetErrorYlow( j ); hi[ i ] = gs -> GetErrorYhigh( j );
        area += y[ i ] * ( k_xe[ i + 1 ] - k_xe[ i ] );
    }
    for ( int i = 0; i < k_nb; ++i )
    {
        y[ i ] /= area; es[ i ] /= area; lo[ i ] /= area; hi[ i ] /= area;
        mean += y[ i ] * ( k_xe[ i + 1 ] - k_xe[ i ] ) * 0.5 * ( k_xe[ i ] + k_xe[ i + 1 ] );
    }
    std::cout << "p+p mean x_J (bin centers, unit area over 0.28-1) = " << mean << std::endl;

    // ---- model densities
    std::vector< std::vector< double > > md( 5, std::vector< double >( k_nb, 0.0 ) );
    {
        std::ifstream in( points );
        if ( !in )
        {
            std::cout << "paper_endmatter_pp_showers - cannot open " << points << std::endl;
            return 1;
        }
        std::string line;
        int i = 0;
        while ( std::getline( in, line ) )
        {
            if ( line.empty() || line[ 0 ] == '#' || line[ 0 ] == '@' ) continue;
            std::stringstream ss( line );
            double a, b;
            ss >> a >> b;
            if ( i >= k_nb ) { std::cout << "paper_endmatter_pp_showers - too many rows in " << points << std::endl; return 1; }
            for ( int m = 0; m < 5; ++m ) ss >> md[ m ][ i ];
            ++i;
        }
        if ( i != k_nb ) { std::cout << "paper_endmatter_pp_showers - expected " << k_nb << " rows in " << points << std::endl; return 1; }
    }
    struct Model { const char * label; double his_mean; int col; int sty; };
    const Model k_m[ 5 ] = {
        { "X-SCAPE, default shower", 0.723, TColor::GetColor( 230, 110, 30 ), 1 },
        { "X-SCAPE, starting scale halved", 0.777, TColor::GetColor( 170, 30, 30 ), 1 },
        { "X-SCAPE, PYTHIA shower", 0.737, TColor::GetColor( 120, 60, 170 ), 2 },
        { "X-SCAPE, no final-state shower", 0.798, TColor::GetColor( 120, 120, 120 ), 3 },
        { "PYTHIA alone (Monash)", 0.753, TColor::GetColor( 30, 110, 200 ), 9 } };

    gSystem -> Exec( Form( "mkdir -p %s", outdir.c_str() ) );
    const int k_font = 43, k_sz = 25, k_leg = 21;
    const double k_dy = 0.049;
    const int k_box = TColor::GetColor( 190, 190, 190 );   // his gray boxes (opaque)

    auto * cv = new TCanvas( "c_pp_showers", "", 700, 640 );
    cv -> SetLeftMargin( 0.15 ); cv -> SetRightMargin( 0.012 ); cv -> SetTopMargin( 0.012 ); cv -> SetBottomMargin( 0.115 );
    auto * fr = new TH1D( "h_frame_pp_showers", ";x_{J};(1/N_{pair}) dN_{pair}/dx_{J}", 10, 0.28, 1.0 );
    fr -> SetDirectory( nullptr );
    for ( auto * a : { fr -> GetXaxis(), fr -> GetYaxis() } )
    {
        a -> SetLabelFont( k_font ); a -> SetLabelSize( k_sz ); a -> SetTitleFont( k_font ); a -> SetTitleSize( 30 );
        a -> SetNdivisions( 505 );
    }
    fr -> GetYaxis() -> SetNdivisions( 403 );   // labels 0, 2, 4 with minor ticks every 0.5 as in his figure
    fr -> GetXaxis() -> SetTitleOffset( 1.2 ); fr -> GetYaxis() -> SetTitleOffset( 1.45 );
    fr -> SetMinimum( 0.0 ); fr -> SetMaximum( 5.2 ); fr -> Draw( "AXIS" );

    for ( int i = 0; i < k_nb; ++i )
    {
        auto * b = new TBox( k_xe[ i ], y[ i ] - lo[ i ], k_xe[ i + 1 ], y[ i ] + hi[ i ] );
        b -> SetFillColor( k_box ); b -> SetFillStyle( 1001 ); b -> SetLineWidth( 0 );
        b -> Draw();
    }
    std::vector< TH1D * > hm;
    for ( int m = 0; m < 5; ++m )
    {
        auto * hh = new TH1D( Form( "h_model_%d", m ), "", k_nb, k_xe.data() );
        hh -> SetDirectory( nullptr );
        double mm = 0, aa = 0;
        for ( int i = 0; i < k_nb; ++i )
        {
            hh -> SetBinContent( i + 1, md[ m ][ i ] );
            aa += md[ m ][ i ] * ( k_xe[ i + 1 ] - k_xe[ i ] );
            mm += md[ m ][ i ] * ( k_xe[ i + 1 ] - k_xe[ i ] ) * 0.5 * ( k_xe[ i ] + k_xe[ i + 1 ] );
        }
        std::cout << k_m[ m ].label << ": area " << aa << ", mean from bin centers " << mm / aa << ", his legend " << k_m[ m ].his_mean << std::endl;
        hh -> SetLineColor( k_m[ m ].col ); hh -> SetLineStyle( k_m[ m ].sty ); hh -> SetLineWidth( 4 );
        hh -> Draw( "HIST SAME" );
        hm.push_back( hh );
    }
    auto * gd = new TGraphAsymmErrors();
    for ( int i = 0; i < k_nb; ++i )
    {
        gd -> SetPoint( i, 0.5 * ( k_xe[ i ] + k_xe[ i + 1 ] ), y[ i ] );
        gd -> SetPointError( i, 0, 0, es[ i ], es[ i ] );
    }
    gd -> SetMarkerStyle( 25 ); gd -> SetMarkerSize( 1.4 ); gd -> SetMarkerColor( kBlack ); gd -> SetLineColor( kBlack ); gd -> SetLineWidth( 2 );
    gd -> Draw( "PZ SAME" );
    // stat bars shorter than the marker would show inside the open square: cover them with a box-colored filled square (his look)
    auto * gw = new TGraph( gd -> GetN(), gd -> GetX(), gd -> GetY() );
    gw -> SetMarkerStyle( 21 ); gw -> SetMarkerSize( 1.4 ); gw -> SetMarkerColor( k_box );
    gw -> Draw( "P SAME" );
    auto * gm = new TGraph( gd -> GetN(), gd -> GetX(), gd -> GetY() );
    gm -> SetMarkerStyle( 25 ); gm -> SetMarkerSize( 1.4 ); gm -> SetMarkerColor( kBlack );
    gm -> Draw( "P SAME" );
    cv -> RedrawAxis();

    TLatex l;
    l.SetNDC(); l.SetTextFont( k_font ); l.SetTextSize( 27 ); l.SetTextAlign( 13 );
    l.DrawLatex( 0.175, 0.965, "#it{#bf{sPHENIX}} Internal   p+p #sqrt{s} = 200 GeV" );
    const double yt = 0.895;
    auto mklg = [ & ]( double y2, int n ) -> TLegend *
    {
        auto * lg = new TLegend( 0.16, y2 - n * k_dy, 0.79, y2 );
        lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextFont( k_font ); lg -> SetTextSize( k_leg ); lg -> SetMargin( 0.13 );
        return lg;
    };
    auto * hb = new TGraph();
    hb -> SetFillColor( k_box ); hb -> SetFillStyle( 1001 ); hb -> SetLineColor( kBlack ); hb -> SetLineWidth( 2 );
    auto * lg = mklg( yt, 6 );
    lg -> AddEntry( hb, Form( "p+p data: #LTx_{J}#GT = %.3f", mean ), "F" );
    for ( int m = 0; m < 5; ++m ) lg -> AddEntry( hm[ m ], Form( "%s: %.3f", k_m[ m ].label, k_m[ m ].his_mean ), "L" );
    lg -> Draw();
    auto * ov = mklg( yt, 1 );
    ov -> AddEntry( gd, " ", "P" );
    ov -> Draw();

    const std::string out = outdir + "/endmatter_pp_showers.pdf";
    cv -> SaveAs( out.c_str() );
    std::cout << "Wrote " << out << std::endl;
    f -> Close();
    return 0;
}

#endif // _PAPER_ENDMATTER_PP_SHOWERS_C_
