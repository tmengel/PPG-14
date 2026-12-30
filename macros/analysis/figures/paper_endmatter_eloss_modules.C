// paper_endmatter_eloss_modules.C
// Purpose: End Matter figure "energy-loss modules": (left) Delta<x_J> (Au+Au - p+p) per centrality class from X-SCAPE with
//   four energy-loss modules against the final sPHENIX result; (right) R_AA of charged hadrons in 0-10 % Au+Au from three of the
//   same calculations against the PHENIX pi0 R_AA. Redraws J. Nagle's figure of 2026-12-23 with the final sPHENIX points (his
//   left panel carried an older sPHENIX result).
// Inputs: <resdir> = published result directory (results/final): sys/unfold_sys_v3_projcorr.root (mean_cent<c>, mean_stat_cent<c>),
//   pp/pp_final_hists_aajes_projcorr.root (mean_pp, mean_stat_pp), sys/sys_corr_update_v1.root (h_dmean_sys_corr: systematic of
//   Delta<x_J> with JES and JER correlated between Au+Au and p+p, bin c+1 for class c);
//   <points> = paper_endmatter_points/xscape_eloss_modules_hepdata.txt: model bands read out of his vector PDF
//   (paper_endmatter_points/extract_endmatter_points.py), PHENIX points from HEPData ins1127262 (make_hepdata_points.py,
//   hepdata/README.md). The read-off file xscape_eloss_modules.txt is kept as a record.
// Output: <outdir>/endmatter_eloss_modules.pdf
// Choices (2026-12-29, Tanner: "use his color and plotting choices identically in figure 7 and figure 10"): J. Nagle's colors,
//   fills, hatch, edge lines, legend order and wording, axis titles and ranges, label text and panel layout. MATTER+LBT orange,
//   LBT without the Q^2 dependence brown and hatched, MATTER+MARTINI pink, MATTER+AdS/CFT purple (fill = edge color at alpha);
//   left legend: fill with a line through the middle, sPHENIX as gray box with black outline; right legend: outlined fills, PHENIX
//   marker only. Ours: the data values (final sPHENIX points, Delta<x_J> systematic with JES / JER correlated; PHENIX from HEPData)
//   and the sPHENIX label font. sPHENIX: marker with stat bar, gray box = systematic. Class index c: 0 = 0-10, 1 = 10-30,
//   2 = 30-50, 3 = 50-90 %, drawn peripheral to central. MATTER+MARTINI has no R_AA in his figure and is not in the right panel.
//   PHENIX: bar = "pT Uncorr", box = "pT Corr" of HEPData; the 12 % global uncertainty is not shown (as in his figure).
//   root -l -b -q 'paper_endmatter_eloss_modules.C+("<resdir>","paper_endmatter_points/xscape_eloss_modules_hepdata.txt","plots/paper")'

#ifndef _PAPER_ENDMATTER_ELOSS_MODULES_C_
#define _PAPER_ENDMATTER_ELOSS_MODULES_C_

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
#include <TLine.h>
#include <TPad.h>
#include <TParameter.h>
#include <TStyle.h>
#include <TSystem.h>

#include <cmath>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

int paper_endmatter_eloss_modules( const std::string & resdir,
                                   const std::string & points,
                                   const std::string & outdir )
{
    SetsPhenixStyle();
    gStyle -> SetHatchesLineWidth( 2 );
    gStyle -> SetHatchesSpacing( 2.0 );

    // ---- points file: "@ section" lines, "#" comments, rows of whitespace-separated fields
    std::map< std::string, std::vector< std::vector< std::string > > > sec;
    {
        std::ifstream in( points );
        if ( !in )
        {
            std::cout << "paper_endmatter_eloss_modules - cannot open " << points << std::endl;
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
    const std::vector< std::string > k_mdl = { "matter_lbt", "lbt_qhat_noQ2", "matter_martini", "matter_adscft" };
    for ( const auto & m : k_mdl )
    {
        if ( sec[ "dxj_" + m ].size() != 4 )
        {
            std::cout << "paper_endmatter_eloss_modules - section dxj_" << m << " missing or incomplete in " << points << std::endl;
            return 1;
        }
    }
    for ( const auto * s : { "raa_matter_lbt", "raa_lbt_qhat_noQ2", "raa_matter_adscft", "phenix_pi0_0-10" } )
    {
        if ( sec[ s ].empty() )
        {
            std::cout << "paper_endmatter_eloss_modules - section " << s << " missing in " << points << std::endl;
            return 1;
        }
    }

    // ---- sPHENIX Delta<x_J>
    auto * fa = TFile::Open( ( resdir + "/sys/unfold_sys_v3_projcorr.root" ).c_str() );
    auto * fp = TFile::Open( ( resdir + "/pp/pp_final_hists_aajes_projcorr.root" ).c_str() );
    auto * fc = TFile::Open( ( resdir + "/sys/sys_corr_update_v1.root" ).c_str() );
    if ( !fa || fa -> IsZombie() || !fp || fp -> IsZombie() || !fc || fc -> IsZombie() )
    {
        std::cout << "paper_endmatter_eloss_modules - cannot open an input in " << resdir << std::endl;
        return 1;
    }
    bool missing = false;
    auto par = [ & ]( TFile * f, const std::string & n ) -> double
    {
        auto * p = dynamic_cast< TParameter< double > * >( f -> Get( n.c_str() ) );
        if ( !p ) { std::cout << "paper_endmatter_eloss_modules - missing " << n << std::endl; missing = true; return 0; }
        return p -> GetVal();
    };
    auto * h_sys = dynamic_cast< TH1 * >( fc -> Get( "h_dmean_sys_corr" ) );
    if ( !h_sys )
    {
        std::cout << "paper_endmatter_eloss_modules - missing h_dmean_sys_corr" << std::endl;
        return 1;
    }
    const double mean_pp = par( fp, "mean_pp" ), stat_pp = par( fp, "mean_stat_pp" );
    double dd[ 4 ], dst[ 4 ], dsy[ 4 ];
    for ( int c = 0; c < 4; ++c )
    {
        dd[ c ] = par( fa, Form( "mean_cent%d", c ) ) - mean_pp;
        dst[ c ] = std::hypot( par( fa, Form( "mean_stat_cent%d", c ) ), stat_pp );
        dsy[ c ] = h_sys -> GetBinContent( c + 1 );
    }
    if ( missing ) return 1;
    const char * k_cl[ 4 ] = { "0-10", "10-30", "30-50", "50-90" };
    const int k_order[ 4 ] = { 3, 2, 1, 0 };   // drawn peripheral to central
    std::cout << "p+p <x_J> " << mean_pp << std::endl;
    for ( int c = 0; c < 4; ++c )
        std::cout << "class " << k_cl[ c ] << " %: Delta<x_J> " << dd[ c ] << " +- " << dst[ c ] << " (stat) +- " << dsy[ c ] << " (sys)" << std::endl;
    gSystem -> Exec( Form( "mkdir -p %s", outdir.c_str() ) );

    // ---- drawing helpers (sizes in pixels, font 43; layout of his 2026-12-23 figure)
    const int k_font = 43, k_lab = 27, k_tit = 38, k_leg = 25;
    const double k_alpha = 0.45;
    const int k_box = TColor::GetColor( 190, 190, 190 );   // his gray boxes (opaque)
    auto text = [ & ]( double x, double y, const char * s, int sz, int align = 13 )
    {
        TLatex l;
        l.SetNDC(); l.SetTextFont( k_font ); l.SetTextSize( sz ); l.SetTextAlign( align );
        l.DrawLatex( x, y, s );
    };
    auto legend = [ & ]( double x1, double y1, double x2, double y2 ) -> TLegend *
    {
        auto * lg = new TLegend( x1, y1, x2, y2 );
        lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextFont( k_font ); lg -> SetTextSize( k_leg );
        return lg;
    };
    auto fbox = [ & ]( double x1, double y1, double x2, double y2 )
    {
        auto * b = new TBox( x1, y1, x2, y2 );
        b -> SetFillColor( k_box ); b -> SetFillStyle( 1001 ); b -> SetLineWidth( 0 );
        b -> Draw();
    };
    auto frame = [ & ]( TH1D * fr, double xoff, double yoff )
    {
        fr -> SetDirectory( nullptr );
        for ( auto * a : { fr -> GetXaxis(), fr -> GetYaxis() } )
        {
            a -> SetLabelFont( k_font ); a -> SetLabelSize( k_lab ); a -> SetTitleFont( k_font ); a -> SetTitleSize( k_tit );
            a -> SetNdivisions( 505 );
        }
        fr -> GetXaxis() -> SetTitleOffset( xoff ); fr -> GetYaxis() -> SetTitleOffset( yoff );
    };
    // his colors: edge line in the full color, fill = the same color at alpha 0.45 (0.35 for AdS/CFT), LBT without Q^2 hatched
    struct Sty { int col; int fill; double alpha; std::string label; std::string label_raa; };
    const std::map< std::string, Sty > k_sty = {
        { "matter_lbt",     { TColor::GetColor( 230, 110, 30 ), 1001, 0.45, "X-SCAPE MATTER+LBT", "X-SCAPE h^{#pm} MATTER+LBT" } },
        { "lbt_qhat_noQ2",  { TColor::GetColor( 160, 60, 0 ), 3354, 1.00, "X-SCAPE LBT, #kern[-0.5]{#hat{q}} no Q^{2} dep.",
                              "X-SCAPE h^{#pm} LBT, #kern[-0.5]{#hat{q}} without Q^{2} dep." } },
        { "matter_martini", { TColor::GetColor( 215, 70, 150 ), 1001, 0.45, "X-SCAPE MATTER+MARTINI", "" } },
        { "matter_adscft",  { TColor::GetColor( 120, 60, 170 ), 1001, 0.35, "X-SCAPE MATTER+AdS/CFT", "X-SCAPE h^{#pm} MATTER+AdS/CFT" } } };
    auto set_fill = [ & ]( TAttFill * g, const Sty & s )
    {
        g -> SetFillStyle( s.fill );
        if ( s.fill == 1001 ) g -> SetFillColorAlpha( s.col, s.alpha );
        else g -> SetFillColor( s.col );
    };
    // band through ( x, low, high ) rows; upper and lower edge lines in the same color (his style)
    auto band = [ & ]( const std::vector< double > & x, const std::vector< double > & lo, const std::vector< double > & hi, const Sty & s )
    {
        const int n = x.size();
        auto * g = new TGraph();
        auto * gh = new TGraph();
        auto * gl = new TGraph();
        for ( int i = 0; i < n; ++i ) { g -> SetPoint( g -> GetN(), x[ i ], hi[ i ] ); gh -> SetPoint( i, x[ i ], hi[ i ] ); gl -> SetPoint( i, x[ i ], lo[ i ] ); }
        for ( int i = n - 1; i >= 0; --i ) g -> SetPoint( g -> GetN(), x[ i ], lo[ i ] );
        set_fill( g, s );
        g -> SetLineWidth( 0 );
        g -> Draw( "F SAME" );
        for ( auto * e : { gh, gl } ) { e -> SetLineColor( s.col ); e -> SetLineWidth( 2 ); e -> Draw( "L SAME" ); }
    };
    // legend handles: left panel = fill with a line through the middle (no outline), right panel = fill with outline
    auto h_fill = [ & ]( const Sty & s ) -> TGraph * { auto * g = new TGraph(); set_fill( g, s ); g -> SetLineWidth( 0 ); return g; };
    auto h_line = [ & ]( const Sty & s ) -> TGraph * { auto * g = new TGraph(); g -> SetLineColor( s.col ); g -> SetLineWidth( 3 ); return g; };
    auto h_outl = [ & ]( const Sty & s ) -> TGraph * { auto * g = new TGraph(); set_fill( g, s ); g -> SetLineColor( s.col ); g -> SetLineWidth( 2 ); return g; };

    // his layout: narrow left panel, wide gap, right panel
    auto * cv = new TCanvas( "c_eloss_modules", "", 1700, 690 );
    auto * pl = new TPad( "p_left", "", 0.0, 0.0, 0.43, 1.0 );
    auto * pr = new TPad( "p_right", "", 0.57, 0.0, 1.0, 1.0 );
    for ( auto * p : { pl, pr } )
    {
        p -> SetLeftMargin( 0.17 ); p -> SetRightMargin( 0.015 ); p -> SetTopMargin( 0.012 ); p -> SetBottomMargin( 0.15 );
        p -> SetFillStyle( 0 );
        cv -> cd(); p -> Draw();
    }

    // ===== left: Delta<x_J> per class
    pl -> cd();
    auto * fl = new TH1D( "h_frame_modules", ";Centrality;#Delta#LTx_{J}#GT", 4, 0, 4 );
    frame( fl, 1.25, 1.45 );
    for ( int i = 0; i < 4; ++i ) fl -> GetXaxis() -> SetBinLabel( i + 1, Form( "%s%%", k_cl[ k_order[ i ] ] ) );
    fl -> GetXaxis() -> SetLabelOffset( 0.012 );
    fl -> GetXaxis() -> CenterTitle();
    fl -> SetMinimum( -0.29 ); fl -> SetMaximum( 0.075 ); fl -> Draw( "AXIS" );
    TLine zero;
    zero.SetLineStyle( 2 ); zero.SetLineColor( kBlack ); zero.SetLineWidth( 1 );
    zero.DrawLine( 0, 0, 4, 0 );
    for ( const auto & m : k_mdl )
    {
        std::map< std::string, std::vector< double > > row;
        for ( const auto & r : sec[ "dxj_" + m ] ) row[ r[ 0 ] ] = { std::stod( r[ 1 ] ), std::stod( r[ 2 ] ) };
        std::vector< double > x, lo, hi;
        for ( int i = 0; i < 4; ++i )
        {
            const auto & v = row[ k_cl[ k_order[ i ] ] ];
            if ( v.size() != 2 ) { std::cout << "paper_endmatter_eloss_modules - class " << k_cl[ k_order[ i ] ] << " missing for " << m << std::endl; return 1; }
            x.push_back( i + 0.5 ); lo.push_back( v[ 0 ] ); hi.push_back( v[ 1 ] );
        }
        band( x, lo, hi, k_sty.at( m ) );
    }
    for ( int i = 0; i < 4; ++i )
    {
        const int c = k_order[ i ];
        fbox( i + 0.5 - 0.09, dd[ c ] - dsy[ c ], i + 0.5 + 0.09, dd[ c ] + dsy[ c ] );
    }
    auto * gd = new TGraphAsymmErrors();
    for ( int i = 0; i < 4; ++i )
    {
        const int c = k_order[ i ];
        gd -> SetPoint( i, i + 0.5, dd[ c ] ); gd -> SetPointError( i, 0, 0, dst[ c ], dst[ c ] );
    }
    gd -> SetMarkerStyle( 20 ); gd -> SetMarkerSize( 1.5 ); gd -> SetMarkerColor( kBlack ); gd -> SetLineColor( kBlack ); gd -> SetLineWidth( 3 );
    gd -> Draw( "PZ SAME" );
    pl -> RedrawAxis();
    text( 0.21, 0.95, "#it{#bf{sPHENIX}} Internal", 34 );
    text( 0.21, 0.885, "#sqrt{s_{NN}} = 200 GeV, dijets, R = 0.3", k_lab );
    {
        // sPHENIX: gray box with black outline and the marker; models: fill with a line through the middle
        auto * fd = new TGraph();
        fd -> SetFillColor( k_box ); fd -> SetFillStyle( 1001 ); fd -> SetLineColor( kBlack ); fd -> SetLineWidth( 3 );
        const double x1 = 0.20, x2 = 0.98, y1 = 0.205, y2 = 0.205 + 5 * 0.0655;
        auto * lg = legend( x1, y1, x2, y2 );
        lg -> SetMargin( 0.15 );
        lg -> AddEntry( fd, "sPHENIX", "F" );
        for ( const auto & m : k_mdl ) lg -> AddEntry( h_fill( k_sty.at( m ) ), k_sty.at( m ).label.c_str(), "F" );
        lg -> Draw();
        auto * ov = legend( x1, y1, x2, y2 );
        ov -> SetMargin( 0.15 );
        ov -> AddEntry( gd, " ", "P" );
        for ( const auto & m : k_mdl ) ov -> AddEntry( h_line( k_sty.at( m ) ), " ", "L" );
        ov -> Draw();
    }

    // ===== right: charged-hadron R_AA in 0-10 %
    pr -> cd();
    auto * fr = new TH1D( "h_frame_raa", ";p_{T} (GeV);R_{AA}", 10, 4.55, 20.5 );
    frame( fr, 1.25, 1.45 );
    fr -> GetXaxis() -> SetNdivisions( 508 );
    fr -> GetYaxis() -> SetNdivisions( 506 );   // ticks every 0.2 as in his figure
    fr -> SetMinimum( 0.0 ); fr -> SetMaximum( 1.05 ); fr -> Draw( "AXIS" );
    for ( const auto & m : { "matter_lbt", "lbt_qhat_noQ2", "matter_adscft" } )
    {
        std::vector< double > x, lo, hi;
        for ( const auto & r : sec[ std::string( "raa_" ) + m ] ) { x.push_back( std::stod( r[ 0 ] ) ); lo.push_back( std::stod( r[ 1 ] ) ); hi.push_back( std::stod( r[ 2 ] ) ); }
        band( x, lo, hi, k_sty.at( m ) );
    }
    auto * gp = new TGraphAsymmErrors();
    for ( const auto & r : sec[ "phenix_pi0_0-10" ] )
    {
        const double pt = std::stod( r[ 0 ] ), y = std::stod( r[ 1 ] );
        fbox( pt - 0.18, y - std::stod( r[ 4 ] ), pt + 0.18, y + std::stod( r[ 5 ] ) );
        const int i = gp -> GetN();
        gp -> SetPoint( i, pt, y ); gp -> SetPointError( i, 0, 0, std::stod( r[ 2 ] ), std::stod( r[ 3 ] ) );
    }
    gp -> SetMarkerStyle( 20 ); gp -> SetMarkerSize( 1.1 ); gp -> SetMarkerColor( kBlack ); gp -> SetLineColor( kBlack ); gp -> SetLineWidth( 2 );
    gp -> Draw( "PZ SAME" );
    pr -> RedrawAxis();
    {
        // PHENIX: marker only; models: fill with outline (his right-panel legend)
        auto * lg = legend( 0.21, 0.74, 0.98, 0.96 );
        lg -> SetMargin( 0.24 );
        lg -> AddEntry( gp, "PHENIX#kern[0.3]{#pi^{0}} (box correlated syst)", "PE" );
        for ( const auto & m : { "matter_lbt", "lbt_qhat_noQ2", "matter_adscft" } )
            lg -> AddEntry( h_outl( k_sty.at( m ) ), k_sty.at( m ).label_raa.c_str(), "F" );
        lg -> Draw();
        text( 0.205, 0.725, "Au+Au 200 GeV, 0-10%", k_lab );
    }

    const std::string out = outdir + "/endmatter_eloss_modules.pdf";
    cv -> SaveAs( out.c_str() );
    std::cout << "Wrote " << out << std::endl;
    return 0;
}

#endif // _PAPER_ENDMATTER_ELOSS_MODULES_C_
