// paper_endmatter_lhc.C
// Purpose: End Matter figure "comparison to the LHC": Delta<x_J> (Pb+Pb - p+p) against the charged-hadron R_AA
//   in 0-10 % Pb+Pb at 5.02 TeV, ATLAS dijets and CMS hadrons with Hybrid-C and JEWEL. Redraws J. Nagle's figure of
//   2026-12-23 (panel b) in the style of the Letter figures. No sPHENIX number enters this figure.
// Inputs: <points> = paper_endmatter_points/lhc_dxj_raa_hepdata.txt: model curves read out of his vector PDF
//   (paper_endmatter_points/extract_endmatter_points.py); ATLAS and CMS point and box from HEPData ins2075431 / ins1496050
//   (make_hepdata_points.py, hepdata/README.md). The read-off file lhc_dxj_raa.txt is kept as a record.
// Output: <outdir>/endmatter_lhc_dxj_raa.pdf
// Choices: his legend had an X-SCAPE entry with nothing drawn for it; it is left out. Style (2026-12-29): his outlined boxes and
//   light scan band; Hybrid-C shades and JEWEL red of the body figure (Fig. 5); details at "style" below. Layout (2026-12-29, round P,
//   shown beside Fig. 5 as panel (b)): y range, label stack, legend position, order and wording and the selection block as in Fig. 5.
//   The data box: x = CMS R_AA (p+p-yield-weighted over 14.4-28.8 GeV)
//   with all its uncertainties; y = ATLAS Delta<x_J> with stat (+) the tilt of each system's x_J systematic (header of the points file).
//   root -l -b -q 'paper_endmatter_lhc.C+("paper_endmatter_points/lhc_dxj_raa_hepdata.txt","plots/paper")'

#ifndef _PAPER_ENDMATTER_LHC_C_
#define _PAPER_ENDMATTER_LHC_C_

#include <sPhenixStyle.C>

#include <TBox.h>
#include <TCanvas.h>
#include <TColor.h>
#include <TGraph.h>
#include <TGraphAsymmErrors.h>
#include <TH1D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TSystem.h>

#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

int paper_endmatter_lhc( const std::string & points,
                         const std::string & outdir )
{
    SetsPhenixStyle();
    // ---- points file: "@ section" lines, "#" comments, rows of whitespace-separated fields
    std::map< std::string, std::vector< std::vector< std::string > > > sec;
    {
        std::ifstream in( points );
        if ( !in ) { std::cout << "paper_endmatter_lhc - cannot open " << points << std::endl; return 1; }
        std::string line, cur;
        while ( std::getline( in, line ) )
        {
            if ( line.empty() || line[ 0 ] == '#' ) continue;
            if ( line[ 0 ] == '@' ) { cur = line.substr( 2 ); continue; }
            std::stringstream ss( line ); std::vector< std::string > row; std::string f;
            while ( ss >> f ) row.push_back( f );
            sec[ cur ].push_back( row );
        }
    }
    for ( const auto * s : { "hybridc_band_kappa0_to_0p60", "boxes", "data_point" } )
        if ( sec[ s ].empty() ) { std::cout << "paper_endmatter_lhc - section " << s << " missing in " << points << std::endl; return 1; }
    std::map< std::string, std::vector< double > > box;
    for ( const auto & r : sec[ "boxes" ] ) box[ r[ 0 ] ] = { std::stod( r[ 1 ] ), std::stod( r[ 2 ] ), std::stod( r[ 3 ] ), std::stod( r[ 4 ] ) };
    for ( const auto * k : { "data_atlas_cms", "hybridc_kappa0p404", "hybridc_kappa0p60", "jewel" } )
        if ( box[ k ].size() != 4 ) { std::cout << "paper_endmatter_lhc - box " << k << " missing" << std::endl; return 1; }
    gSystem -> Exec( Form( "mkdir -p %s", outdir.c_str() ) );

    // ---- style (2026-12-29, Tanner: J. Nagle's colors and style choices where they agree with the body figures)
    //   his: boxes filled and outlined in the same color, Hybrid-C coupling scan as a light filled band with edge lines,
    //        legend order Data / 0.404 / 0.60 / 0 to 0.60 / JEWEL and its wording, y range, data source line.
    //   body (Fig. 5 of the Letter): Hybrid-C 0.404 and 0.60 in the body shades (0.60 the lighter one), JEWEL red,
    //        data box gray without outline with a black marker, dashed gray zero line, sPHENIX label stack, axis titles.
    const int k_font = 43, k_sz = 28; const double k_alpha = 0.45, k_malpha = 0.55;
    const int k_c404 = TColor::GetColor( 0, 102, 204 ), k_c60 = TColor::GetColor( 102, 153, 255 );   // body Hybrid-C shades
    const int k_cband = TColor::GetColor( 140, 185, 225 );                                             // his light band
    const int k_cjew = kRed + 1;                                                                        // body JEWEL
    auto text = [ & ]( double x, double y, const char * s, int align = 13 )
    {
        TLatex l; l.SetNDC(); l.SetTextFont( k_font ); l.SetTextSize( k_sz ); l.SetTextAlign( align ); l.DrawLatex( x, y, s );
    };
    auto legend = [ & ]( double x1, double y1, double x2, double y2 ) -> TLegend *
    {
        auto * lg = new TLegend( x1, y1, x2, y2 ); lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextFont( k_font ); lg -> SetTextSize( k_sz );
        return lg;
    };
    // filled box; outlined in the same color when outline is set (his model boxes), plain for the data (body)
    auto fbox = [ & ]( const std::vector< double > & b, int col, double alpha, bool outline ) -> TBox *
    {
        auto * x = new TBox( b[ 0 ], b[ 2 ], b[ 1 ], b[ 3 ] ); x -> SetFillColorAlpha( col, alpha ); x -> SetFillStyle( 1001 ); x -> SetLineWidth( 0 ); x -> Draw();
        if ( outline )
        {
            auto * o = new TBox( b[ 0 ], b[ 2 ], b[ 1 ], b[ 3 ] ); o -> SetFillStyle( 0 ); o -> SetLineColor( col ); o -> SetLineWidth( 3 ); o -> Draw( "L" );
        }
        return x;
    };
    auto handle = [ & ]( int col, double alpha, bool outline ) -> TGraph *
    {
        auto * g = new TGraph(); g -> SetFillColorAlpha( col, alpha ); g -> SetFillStyle( 1001 );
        g -> SetLineColor( col ); g -> SetLineWidth( outline ? 3 : 0 );
        return g;
    };

    auto * cv = new TCanvas( "c_lhc_dxj_raa", "", 750, 625 );
    cv -> SetLeftMargin( 0.17 ); cv -> SetRightMargin( 0.03 ); cv -> SetTopMargin( 0.03 ); cv -> SetBottomMargin( 0.15 );
    cv -> SetFrameLineWidth( 2 );
    auto * fr = new TH1D( "h_frame_lhc", ";R_{AA}^{h} (14 < p_{T}^{h} < 29 GeV);#Delta#LTx_{J}#GT", 10, 0.0, 1.0 );
    fr -> SetDirectory( nullptr );
    for ( auto * a : { fr -> GetXaxis(), fr -> GetYaxis() } )
    {
        a -> SetLabelFont( k_font ); a -> SetLabelSize( k_sz ); a -> SetTitleFont( k_font ); a -> SetTitleSize( k_sz );
        a -> SetNdivisions( 505 );
    }
    fr -> GetXaxis() -> SetTitleOffset( 1.3 ); fr -> GetYaxis() -> SetTitleOffset( 1.55 );
    fr -> SetMinimum( -0.30 ); fr -> SetMaximum( 0.30 ); fr -> Draw( "AXIS" );
    TLine zero; zero.SetLineStyle( 2 ); zero.SetLineColor( kGray + 2 ); zero.SetLineWidth( 4 ); zero.DrawLine( 0, 0, 1, 0 );

    // Hybrid-C band over kappa_sc 0 to 0.60: upper edge, then the lower edge backwards; edge lines on top (his style)
    auto * band = new TGraph();
    auto * e_hi = new TGraph();
    auto * e_lo = new TGraph();
    {
        const auto & b = sec[ "hybridc_band_kappa0_to_0p60" ];
        for ( const auto & r : b )
        {
            band -> SetPoint( band -> GetN(), std::stod( r[ 0 ] ), std::stod( r[ 2 ] ) );
            e_hi -> SetPoint( e_hi -> GetN(), std::stod( r[ 0 ] ), std::stod( r[ 2 ] ) );
            e_lo -> SetPoint( e_lo -> GetN(), std::stod( r[ 0 ] ), std::stod( r[ 1 ] ) );
        }
        for ( auto it = b.rbegin(); it != b.rend(); ++it ) band -> SetPoint( band -> GetN(), std::stod( ( *it )[ 0 ] ), std::stod( ( *it )[ 1 ] ) );
    }
    band -> SetFillColorAlpha( k_cband, 0.80 ); band -> SetLineWidth( 0 ); band -> Draw( "F SAME" );
    for ( auto * e : { e_hi, e_lo } ) { e -> SetLineColor( k_cband ); e -> SetLineWidth( 2 ); e -> Draw( "L SAME" ); }
    fbox( box[ "hybridc_kappa0p404" ], k_c404, k_malpha, true );
    fbox( box[ "hybridc_kappa0p60" ], k_c60, k_malpha, true );
    fbox( box[ "jewel" ], k_cjew, k_alpha, true );
    fbox( box[ "data_atlas_cms" ], kGray + 1, k_alpha, false );
    auto * g_dat = new TGraphAsymmErrors( 1 );
    g_dat -> SetPoint( 0, std::stod( sec[ "data_point" ][ 0 ][ 0 ] ), std::stod( sec[ "data_point" ][ 0 ][ 1 ] ) );
    g_dat -> SetMarkerStyle( 20 ); g_dat -> SetMarkerSize( 1.3 ); g_dat -> SetMarkerColor( kBlack ); g_dat -> Draw( "P SAME" );
    gPad -> RedrawAxis();

    // layout of the body figure (Fig. 5, paper_dxj_vs_raa.C): tag and system at the top left, the selection as a left-aligned block in
    // the lower right, one legend above the zero line with the data entry on its own row and two columns below it
    // (left: calculations with one entry, right: the Hybrid-C entries, in the order and wording of Fig. 5)
    text( 0.205, 0.94, "#it{#bf{sPHENIX}} Internal" );
    {
        auto small = [ & ]( double x, double y, const char * t, int align, int size = 25 )
        {
            TLatex l; l.SetNDC(); l.SetTextFont( k_font ); l.SetTextSize( size ); l.SetTextAlign( align ); l.DrawLatex( x, y, t );
        };
        small( 0.205, 0.878, "Pb+Pb #sqrt{s_{NN}} = 5.02 TeV, 0-10%", 13 );
        const double xl = 0.475, yt = 0.33, dt = 0.066;
        small( xl, yt, "R = 0.4 anti-k_{t}", 13 );
        small( xl, yt - 1 * dt, "158 < p_{T,1} < 178 GeV", 13 );
    }
    {
        const double x1 = 0.19, x2 = 0.955, dy = 0.052, y2 = 0.815 - dy, y1 = y2 - 3 * dy;
        auto * f = handle( kGray + 1, k_alpha, false );
        auto * band_h = handle( k_cband, 0.80, true ); band_h -> SetLineWidth( 2 );
        auto * ld = legend( x1, y2, x2, y2 + dy ); ld -> SetMargin( 0.065 ); ld -> SetTextSize( 22 );
        ld -> AddEntry( f, "ATLAS #Delta#LTx_{J}#GT, CMS h^{#pm} R_{AA}", "F" );
        auto * ov = legend( x1, y2, x2, y2 + dy ); ov -> SetMargin( 0.065 ); ov -> SetTextSize( 22 );
        ov -> AddEntry( g_dat, " ", "P" );
        auto * lg = legend( x1, y1, x2, y2 ); lg -> SetMargin( 0.13 ); lg -> SetTextSize( 22 ); lg -> SetNColumns( 2 ); lg -> SetColumnSeparation( 0.0 );
        auto blank = [ & ]( TLegend * l ) { l -> AddEntry( static_cast< TObject * >( nullptr ), " ", "" ); };
        lg -> AddEntry( handle( k_cjew, k_alpha, true ), "JEWEL", "F" );
        lg -> AddEntry( band_h, "Hybrid-C, #kappa_{sc} = 0 - 0.60", "F" );
        blank( lg );
        lg -> AddEntry( handle( k_c404, k_malpha, true ), "Hybrid-C, #kappa_{sc} = 0.404", "F" );
        blank( lg );
        lg -> AddEntry( handle( k_c60, k_malpha, true ), "Hybrid-C, #kappa_{sc} = 0.60", "F" );
        ld -> Draw(); ov -> Draw(); lg -> Draw();
    }
    const std::string out = outdir + "/endmatter_lhc_dxj_raa.pdf";
    cv -> SaveAs( out.c_str() );
    std::cout << "Wrote " << out << std::endl;
    return 0;
}

#endif // _PAPER_ENDMATTER_LHC_C_
