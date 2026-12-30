// paper_endmatter_hybrid_raa.C
// Purpose: public supplementary figure: R_AA of charged hadrons from Hybrid-C (kappa_sc = 0.404, the LHC fit, and 0.60) against
//   the PHENIX pi0 R_AA in 0-10 % and 10-30 % Au+Au at 200 GeV. Redraws J. Nagle's figure of 2026-12-23 in the style of the
//   Letter figures. No sPHENIX number enters this figure.
// Inputs: <points> = paper_endmatter_points/hybrid_raa_hepdata.txt: Hybrid-C boxes per pT bin read out of his vector PDF
//   (paper_endmatter_points/extract_endmatter_points.py), PHENIX points from HEPData ins1127262 (make_hepdata_points.py,
//   hepdata/README.md; 10-30 % = Ncoll-weighted 10-20 % and 20-30 %). The read-off file hybrid_raa.txt is kept as a record.
// Output: <outdir>/endmatter_hybrid_raa.pdf
// Choices (style of 2026-12-29, Tanner: J. Nagle's colors and style choices where they agree with the body figures): Hybrid-C
//   0.404 and 0.60 in the body shades (as in Fig. 5 and the LHC End Matter figure: 0.60 the lighter one; his 0.60 is darker), bands
//   without outline (his), his legend wording and the line "Bands cover T_c of 145 to 170 MeV and stat. errors" on the figure, his
//   y range 0-1.05 with ticks every 0.2; sPHENIX label in the left panel only (body multi-panel figures). PHENIX: bar =
//   "pT Uncorr", box = "pT Corr" of HEPData; the 12 % global uncertainty is not shown (as in his figure).
//   root -l -b -q 'paper_endmatter_hybrid_raa.C+("paper_endmatter_points/hybrid_raa_hepdata.txt","plots/paper")'

#ifndef _PAPER_ENDMATTER_HYBRID_RAA_C_
#define _PAPER_ENDMATTER_HYBRID_RAA_C_

#include <sPhenixStyle.C>

#include <TBox.h>
#include <TCanvas.h>
#include <TColor.h>
#include <TGraph.h>
#include <TGraphAsymmErrors.h>
#include <TH1D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TPad.h>
#include <TSystem.h>

#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

int paper_endmatter_hybrid_raa( const std::string & points,
                                const std::string & outdir )
{
    SetsPhenixStyle();

    // ---- points file: "@ section" lines, "#" comments, rows of whitespace-separated fields
    std::map< std::string, std::vector< std::vector< std::string > > > sec;
    {
        std::ifstream in( points );
        if ( !in )
        {
            std::cout << "paper_endmatter_hybrid_raa - cannot open " << points << std::endl;
            return 1;
        }
        std::string line, cur;
        while ( std::getline( in, line ) )
        {
            if ( line.empty() || line[ 0 ] == '#' ) continue;
            if ( line[ 0 ] == '@' ) { cur = line.substr( 2 ); continue; }
            std::stringstream ss( line );
            std::vector< std::string > row;
            std::string f;
            while ( ss >> f ) row.push_back( f );
            sec[ cur ].push_back( row );
        }
    }
    const char * k_cl[ 2 ] = { "0-10", "10-30" };
    for ( const auto * c : k_cl )
    {
        for ( const auto * s : { "hybridc_kappa0p404_", "hybridc_kappa0p60_", "phenix_pi0_" } )
        {
            if ( sec[ std::string( s ) + c ].empty() )
            {
                std::cout << "paper_endmatter_hybrid_raa - section " << s << c << " missing in " << points << std::endl;
                return 1;
            }
        }
    }
    gSystem -> Exec( Form( "mkdir -p %s", outdir.c_str() ) );

    const int k_font = 43, k_sz = 28;
    const double k_dy = 0.056, k_alpha = 0.45;
    auto text = [ & ]( double x, double y, const char * s, int align = 13 )
    {
        TLatex l;
        l.SetNDC(); l.SetTextFont( k_font ); l.SetTextSize( k_sz ); l.SetTextAlign( align );
        l.DrawLatex( x, y, s );
    };
    auto legend = [ & ]( double x1, double y1, double x2, double y2 ) -> TLegend *
    {
        auto * lg = new TLegend( x1, y1, x2, y2 );
        lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextFont( k_font ); lg -> SetTextSize( k_sz );
        return lg;
    };
    auto fbox = [ & ]( double x1, double y1, double x2, double y2, int col, double alpha )
    {
        auto * b = new TBox( x1, y1, x2, y2 );
        b -> SetFillColorAlpha( col, alpha ); b -> SetFillStyle( 1001 ); b -> SetLineWidth( 0 );
        b -> Draw();
    };
    auto handle = [ & ]( int col, double alpha ) -> TGraph *
    {
        auto * g = new TGraph();
        g -> SetFillColorAlpha( col, alpha ); g -> SetFillStyle( 1001 ); g -> SetLineWidth( 0 );
        return g;
    };
    const int k_c404 = TColor::GetColor( 0, 102, 204 ), k_c60 = TColor::GetColor( 102, 153, 255 );   // body Hybrid-C shades
    const double k_a404 = 0.45, k_a60 = 0.60;                                                           // his alphas

    auto * cv = new TCanvas( "c_hybrid_raa", "", 1500, 625 );
    for ( int p = 0; p < 2; ++p )
    {
        cv -> cd();
        auto * pad = new TPad( Form( "p_%d", p ), "", 0.5 * p, 0.0, 0.5 * ( p + 1 ), 1.0 );
        pad -> SetLeftMargin( 0.17 ); pad -> SetRightMargin( 0.03 ); pad -> SetTopMargin( 0.03 ); pad -> SetBottomMargin( 0.15 );
        pad -> SetFrameLineWidth( 2 ); pad -> SetFillStyle( 0 );
        pad -> Draw(); pad -> cd();
        auto * fr = new TH1D( Form( "h_frame_hybrid_%d", p ), ";p_{T} [GeV];R_{AA}", 10, 4.5, 20.5 );
        fr -> SetDirectory( nullptr );
        for ( auto * a : { fr -> GetXaxis(), fr -> GetYaxis() } )
        {
            a -> SetLabelFont( k_font ); a -> SetLabelSize( k_sz ); a -> SetTitleFont( k_font ); a -> SetTitleSize( k_sz );
            a -> SetNdivisions( 505 );
        }
        fr -> GetXaxis() -> SetTitleOffset( 1.3 ); fr -> GetYaxis() -> SetTitleOffset( 1.55 );
        fr -> GetYaxis() -> SetNdivisions( 506 );
        fr -> SetMinimum( 0.0 ); fr -> SetMaximum( 1.05 ); fr -> Draw( "AXIS" );

        const std::string c = k_cl[ p ];
        for ( const auto & r : sec[ "hybridc_kappa0p404_" + c ] )
            fbox( std::stod( r[ 0 ] ), std::stod( r[ 2 ] ), std::stod( r[ 1 ] ), std::stod( r[ 3 ] ), k_c404, k_a404 );
        for ( const auto & r : sec[ "hybridc_kappa0p60_" + c ] )
            fbox( std::stod( r[ 0 ] ), std::stod( r[ 2 ] ), std::stod( r[ 1 ] ), std::stod( r[ 3 ] ), k_c60, k_a60 );
        auto * gp = new TGraphAsymmErrors();
        for ( const auto & r : sec[ "phenix_pi0_" + c ] )
        {
            const double pt = std::stod( r[ 0 ] ), y = std::stod( r[ 1 ] );
            fbox( pt - 0.18, y - std::stod( r[ 4 ] ), pt + 0.18, y + std::stod( r[ 5 ] ), kGray + 1, 0.6 );
            const int i = gp -> GetN();
            gp -> SetPoint( i, pt, y ); gp -> SetPointError( i, 0, 0, std::stod( r[ 2 ] ), std::stod( r[ 3 ] ) );
        }
        gp -> SetMarkerStyle( 20 ); gp -> SetMarkerSize( 1.1 ); gp -> SetMarkerColor( kBlack ); gp -> SetLineColor( kBlack ); gp -> SetLineWidth( 3 );
        gp -> Draw( "PZ SAME" );
        pad -> RedrawAxis();

        const double y0 = 0.935;
        // label stack in the left panel only; legend at the top of each panel, then the class and his band note
        double yt = y0;
        if ( p == 0 )
        {
            text( 0.21, y0, "#it{#bf{sPHENIX}} Internal" );
            yt = y0 - 1.2 * k_dy;
        }
        auto * lg = legend( 0.20, yt - 3 * k_dy, 0.95, yt );
        lg -> SetMargin( 0.12 );
        lg -> AddEntry( handle( kGray + 1, 0.6 ), "PHENIX#kern[0.3]{#pi^{0}} (box correlated syst)", "F" );
        lg -> AddEntry( handle( k_c404, k_a404 ), "Hybrid-C h^{#pm}, #kappa_{sc} = 0.404 (LHC fit)", "F" );
        lg -> AddEntry( handle( k_c60, k_a60 ), "Hybrid-C h^{#pm}, #kappa_{sc} = 0.60", "F" );
        lg -> Draw();
        text( 0.21, yt - 3.4 * k_dy, Form( "Au+Au #sqrt{s_{NN}} = 200 GeV, %s%%", c.c_str() ) );
        text( 0.21, yt - 4.4 * k_dy, "Bands: T_{c} = 145-170 MeV and stat. errors" );
        auto * ov = legend( 0.20, yt - k_dy, 0.95, yt );
        ov -> SetMargin( 0.12 );
        ov -> AddEntry( gp, " ", "PE" );
        ov -> Draw();
    }

    const std::string out = outdir + "/endmatter_hybrid_raa.pdf";
    cv -> SaveAs( out.c_str() );
    std::cout << "Wrote " << out << std::endl;
    return 0;
}

#endif // _PAPER_ENDMATTER_HYBRID_RAA_C_
