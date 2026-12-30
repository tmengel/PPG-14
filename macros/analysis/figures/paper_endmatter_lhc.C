// paper_endmatter_lhc.C
// Purpose: End Matter figure "comparison to the LHC": Delta<x_J> (Pb+Pb - p+p) against the charged-hadron R_AA
//   in 0-10 % Pb+Pb at 5.02 TeV, ATLAS dijets and CMS hadrons with Hybrid-C and JEWEL. Redraws J. Nagle's figure of
//   2026-12-23 (panel b) in the style of the Letter figures. No sPHENIX number enters this figure.
// Inputs: <points> = paper_endmatter_points/lhc_dxj_raa_hepdata.txt: model curves read out of his vector PDF
//   (paper_endmatter_points/extract_endmatter_points.py); ATLAS and CMS point and box from HEPData ins2075431 / ins1496050
//   (make_hepdata_points.py, hepdata/README.md). The read-off file lhc_dxj_raa.txt is kept as a record.
// Output: <outdir>/endmatter_lhc_dxj_raa.pdf
// Choices: his legend had an X-SCAPE entry with nothing drawn for it; it is left out. Style (2026-12-29): his outlined boxes and
//   light scan band; Hybrid-C shades and JEWEL red of the body figure (Fig. 4); details at "style" below. Layout (2026-12-29, round P,
//   shown beside Fig. 4 as panel (b) of Fig. 6); round Q: canvas, frame, label stack with the jet selection inside the frame and the
//   two-column legend above the frame ("anti-k_t R = 0.4"). Round Q second pass (Fig. 6 b, matched to Fig. 4 = paper_dxj_vs_raa.C
//   "inside"): all text 28 px, y -0.32 to +0.125, tags in two columns above the zero line, legend in one column inside the frame at
//   the lower right with the data entry on two rows.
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
    //   body (Fig. 4 of the Letter): Hybrid-C 0.404 and 0.60 in the body shades (0.60 the lighter one), JEWEL red,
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

    // canvas and frame of Fig. 4 (paper_dxj_vs_raa.C, legend "inside"): 600 x 506 px frame, legend inside it
    const double fl = 127.5, fb = 94, fw = 600, fh = 506, cw = fl + fw + 22, ch = fb + fh + 19;
    const double k_ylo = -0.32, k_yhi = 0.125;
    auto * cv = new TCanvas( "c_lhc_dxj_raa", "", int( cw ), int( ch ) );
    cv -> SetLeftMargin( fl / cw ); cv -> SetRightMargin( 1 - ( fl + fw ) / cw ); cv -> SetBottomMargin( fb / ch ); cv -> SetTopMargin( 1 - ( fb + fh ) / ch );
    auto px = [ & ]( double x ) { return x / cw; };   // canvas px -> NDC
    auto py = [ & ]( double y ) { return y / ch; };
    cv -> SetFrameLineWidth( 2 );
    auto * fr = new TH1D( "h_frame_lhc", ";R_{AA}^{h} (14 < p_{T}^{h} < 29 GeV);#Delta#LTx_{J}#GT", 10, 0.0, 1.0 );
    fr -> SetDirectory( nullptr );
    for ( auto * a : { fr -> GetXaxis(), fr -> GetYaxis() } )
    {
        a -> SetLabelFont( k_font ); a -> SetLabelSize( k_sz ); a -> SetTitleFont( k_font ); a -> SetTitleSize( k_sz );
        a -> SetNdivisions( 505 );
    }
    fr -> GetXaxis() -> SetTitleOffset( 1.3 ); fr -> GetYaxis() -> SetTitleOffset( 1.55 );
    fr -> SetMinimum( k_ylo ); fr -> SetMaximum( k_yhi ); fr -> Draw( "AXIS" );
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

    // layout of Fig. 4 (paper_dxj_vs_raa.C "inside"): tags in two columns at the top of the frame, all 28 px, 38 px rows
    {
        const double yt = py( fb + fh - 18 ), d38 = py( 38 ), xl = px( fl + 18 ), xr = px( fl + fw - 18 );
        text( xl, yt, "#it{#bf{sPHENIX}} Internal" );
        text( xl, yt - d38, "Pb+Pb#kern[0.25]{#sqrt{s_{NN}}} = 5.02 TeV" );
        text( xl, yt - 2 * d38, "0-10%, anti-k_{t} R = 0.4" );
        text( xr, yt, "158 < p_{T,1} < 178 GeV", 33 );
    }
    // legend: one column inside the frame at the lower right, 28 px text, 36 px rows; data entry on two rows (fill box plus a
    // label-less marker overlay), then JEWEL, then the Hybrid-C entries
    {
        const int n = 6; const double r36 = 36;
        const double x1 = px( fl + 0.43 * fw ), x2 = px( fl + fw - 6 ), y1 = py( fb + 6 ), y2 = py( fb + 6 + n * r36 );
        auto * f = handle( kGray + 1, k_alpha, false );
        auto * band_h = handle( k_cband, 0.80, true ); band_h -> SetLineWidth( 2 );
        auto * lg = legend( x1, y1, x2, y2 ); lg -> SetMargin( 0.17 );
        auto * ov = legend( x1, y1, x2, y2 ); ov -> SetMargin( 0.17 );
        auto blank = [ & ]( TLegend * l ) { l -> AddEntry( static_cast< TObject * >( nullptr ), " ", "" ); };
        lg -> AddEntry( f, "ATLAS#kern[-0.5]{ }#Delta#LTx_{J}#GT,", "F" ); ov -> AddEntry( g_dat, " ", "P" );
        lg -> AddEntry( static_cast< TObject * >( nullptr ), "CMS h^{#pm}#kern[-0.5]{ }R_{AA}", "" ); blank( ov );
        lg -> AddEntry( handle( k_cjew, k_alpha, true ), "JEWEL", "F" ); blank( ov );
        lg -> AddEntry( handle( k_c404, k_malpha, true ), "Hybrid-C,#kern[-0.5]{ }#kappa_{sc} = 0.404", "F" ); blank( ov );
        lg -> AddEntry( handle( k_c60, k_malpha, true ), "Hybrid-C,#kern[-0.5]{ }#kappa_{sc} = 0.60", "F" ); blank( ov );
        lg -> AddEntry( band_h, "Hybrid-C,#kern[-0.5]{ }#kappa_{sc} = 0-0.60", "F" ); blank( ov );
        lg -> Draw(); ov -> Draw();
        std::cout << "legend top at Delta<x_J> = " << k_ylo + ( 6 + n * r36 ) / fh * ( k_yhi - k_ylo ) << ", left edge at R_AA = 0.43" << std::endl;
    }
    const std::string out = outdir + "/endmatter_lhc_dxj_raa.pdf";
    cv -> SaveAs( out.c_str() );
    std::cout << "Wrote " << out << std::endl;
    return 0;
}

#endif // _PAPER_ENDMATTER_LHC_C_
