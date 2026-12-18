#ifndef _NOTE_VAR_XJ_V2_C_
#define _NOTE_VAR_XJ_V2_C_
// note_var_xj_v2.C (note worker, 2026-12-15; Tanner via the CEO: "make any remaining needed plots that involve no condor jobs").
// v2 (12-15, CEO): legend moved below the label stack in two columns, y maximum raised from the largest drawn curve.
// Per-variation unfolded x_J against the nominal for one systematic source, one PDF per centrality class, for the analysis note.
// The projection is the one of macros/analysis/crosschecks/window_sys_v2.C (same reader, same window, same normalisation), so the
// curves are the inputs of the systematic table of the 2/2/2/2 result.
// Inputs : rundir   run directory with unfolding_hists/unfolding_hists_AA_cent_<c>_r03_<variation>.root (h_flat_unfold_pt1pt2_<it>);
//                   the nominal result uses .../comb_trend2_cnn_it2222_20261215/A1_scaled/perbin/sys2222_links
//          config   binning config of that run
//          source   JES | JER | PRIOR | COMB | COMBNC   (variation lists below)
//          window   leading-bin indices "lo,hi" (8,10 = 30-43.2 GeV)
//          iter     index of h_flat_unfold_pt1pt2_<iter> (1 = two iterations in this run)
// Outputs: <outdir>/xjvar_<source>_it2222_cent<c>.pdf: top pad (1/N) dN/dx_J nominal (markers, stat. not drawn) and variations (lines),
//          bottom pad variation / nominal.
//   root -l -b -q 'note_var_xj_v2.C+("<rundir>","<config>","JES","8,10",1,"plots")'
#include <sPhenixStyle.C>

#include "read_binning.h"
#include "histo_opps.h"

#include <TCanvas.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TSystem.h>

#include <cmath>
#include <cstdio>
#include <iostream>
#include <string>
#include <vector>

int note_var_xj_v2( const std::string & rundir = "",
                    const std::string & config = "",
                    const std::string & source = "JES",
                    const std::string & window = "8,10",
                    const int iter = 1,
                    const std::string & outdir = "plots" )
{
    SetsPhenixStyle();
    gStyle -> SetErrorX( 0 );
    gSystem -> Exec( Form( "mkdir -p %s", outdir.c_str() ) );

    read_binning rb( config.c_str() );
    const int nbins = rb.get_nbins();
    float fpt[64], fxj[64]; rb.get_pt_bins( fpt ); rb.get_xj_bins( fxj );
    std::vector<double> ptb( nbins + 1 ), xjb( nbins + 1 );
    for ( int i = 0; i <= nbins; ++i ) { ptb[i] = fpt[i]; xjb[i] = fxj[i]; }
    const int sub_bin = rb.get_measure_subleading_bin();
    int wlo = 0, whi = 0; if ( sscanf( window.c_str(), "%d,%d", &wlo, &whi ) != 2 ) { std::cout << "note_var_xj_v2 - bad window " << window << std::endl; return 1; }

    std::vector<std::string> var, lab;
    if ( source == "JES" )        { var = { "posJES", "negJES" }; lab = { "JES up", "JES down" }; }
    else if ( source == "JER" )   { var = { "posJER", "negJER" }; lab = { "JER up", "JER down" }; }
    else if ( source == "PRIOR" ) { var = { "PRIOR" }; lab = { "prior variation" }; }
    else if ( source == "COMB" )  { var = { "COMBNSB", "COMBNR20", "COMBNR04", "COMBLVLUp", "COMBLVLDown", "COMBFIT2Up", "COMBFIT2Dn", "COMBFIT3Up", "COMBFIT3Dn" };
                                    lab = { "shape fitted in sideband", "level range 0-2.0", "level range 0.4-2.5", "level up", "level down", "v_{22} up", "v_{22} down", "v_{33} up", "v_{33} down" }; }
    else if ( source == "COMBNC" ) { var = { "COMBPT2Up", "COMBPT2Dn" }; lab = { "non-closure up", "non-closure down" }; }
    else { std::cout << "note_var_xj_v2 - unknown source " << source << std::endl; return 1; }

    auto get_xj = [&]( const std::string & v, int c ) -> TH1D *
    {
        const std::string fn = Form( "%s/unfolding_hists/unfolding_hists_AA_cent_%d_r03_%s.root", rundir.c_str(), c, v.c_str() );
        TFile * f = TFile::Open( fn.c_str() ); if ( !f || f -> IsZombie() ) { std::cout << "note_var_xj_v2 - cannot open " << fn << std::endl; return nullptr; }
        auto * hf = (TH1 *) f -> Get( Form( "h_flat_unfold_pt1pt2_%d", iter ) ); if ( !hf ) { f -> Close(); return nullptr; }
        TH2D h2( Form( "h2_%s_%d", v.c_str(), c ), "", nbins, ptb.data(), nbins, ptb.data() ); h2.SetDirectory( 0 );
        for ( int ib = 0; ib < nbins * nbins; ++ib ) h2.SetBinContent( h2.GetBin( ib / nbins + 1, ib % nbins + 1 ), hf -> GetBinContent( ib + 1 ) );
        f -> Close();
        TH1D * hx = new TH1D( Form( "hx_%s_%d", v.c_str(), c ), "", nbins, xjb.data() ); hx -> SetDirectory( 0 );
        histo_opps::project_xj( &h2, hx, nbins, wlo, whi, sub_bin, nbins - 2 );
        double s = 0; for ( int b = 1; b <= nbins; ++b ) s += hx -> GetBinContent( b );
        if ( s > 0 ) for ( int b = 1; b <= nbins; ++b ) { hx -> SetBinContent( b, hx -> GetBinContent( b ) / ( s * hx -> GetBinWidth( b ) ) ); hx -> SetBinError( b, 0 ); }
        return hx;
    };

    const int k_col[9] = { kAzure + 2, kRed + 1, kGreen + 3, kViolet - 1, kOrange + 7, kAzure - 4, kPink + 6, kSpring - 6, kGray + 2 };
    const int k_sty[9] = { 1, 2, 1, 2, 1, 2, 1, 2, 1 };
    const char * k_cl[4] = { "0-10%", "10-30%", "30-50%", "50-90%" };
    const double k_xmin = 0.28;
    for ( int c = 0; c < 4; ++c )
    {
        TH1D * hn = get_xj( "nominal", c ); if ( !hn ) return 1;
        std::vector<TH1D *> hv, hr;
        for ( size_t k = 0; k < var.size(); ++k )
        {
            TH1D * h = get_xj( var[k], c ); if ( !h ) return 1;
            TH1D * r = (TH1D *) h -> Clone( Form( "r_%s_%d", var[k].c_str(), c ) ); r -> SetDirectory( 0 ); r -> Divide( hn );
            h -> SetLineColor( k_col[k] ); h -> SetLineStyle( k_sty[k] ); h -> SetLineWidth( 2 );
            r -> SetLineColor( k_col[k] ); r -> SetLineStyle( k_sty[k] ); r -> SetLineWidth( 2 );
            hv.push_back( h ); hr.push_back( r );
        }
        // empty bins below k_xmin are not drawn
        for ( auto * h : hv ) for ( int b = 1; b <= nbins; ++b ) if ( h -> GetBinCenter( b ) < k_xmin ) h -> SetBinContent( b, -1 );
        for ( auto * h : hr ) for ( int b = 1; b <= nbins; ++b ) if ( h -> GetBinCenter( b ) < k_xmin || hn -> GetBinContent( b ) <= 0 ) h -> SetBinContent( b, -1 );
        int bfirst = 1; while ( bfirst < nbins && hn -> GetBinCenter( bfirst ) < k_xmin ) ++bfirst;
        for ( auto * h : hv ) h -> GetXaxis() -> SetRange( bfirst, nbins );
        for ( auto * h : hr ) h -> GetXaxis() -> SetRange( bfirst, nbins );
        double rmin = 1, rmax = 1;
        for ( auto * h : hr ) for ( int b = 1; b <= nbins; ++b ) { if ( h -> GetBinCenter( b ) < k_xmin || h -> GetBinContent( b ) < 0 ) continue; rmin = std::min( rmin, h -> GetBinContent( b ) ); rmax = std::max( rmax, h -> GetBinContent( b ) ); }
        const double dr = std::max( 0.05, 1.3 * std::max( 1 - rmin, rmax - 1 ) );

        auto * cv = new TCanvas( Form( "c_var_%s_%d", source.c_str(), c ), "", 500, 700 );
        auto * p1 = new TPad( "p1", "", 0, 0.30, 1, 1 ); p1 -> SetBottomMargin( 0.02 ); p1 -> Draw();
        auto * p2 = new TPad( "p2", "", 0, 0, 1, 0.30 ); p2 -> SetTopMargin( 0.02 ); p2 -> SetBottomMargin( 0.35 ); p2 -> Draw();
        p1 -> cd();
        double hmax = hn -> GetMaximum(); for ( auto * h : hv ) hmax = std::max( hmax, h -> GetMaximum() );
        auto * fr = p1 -> DrawFrame( 0.25, 0, 1.0, ( var.size() > 4 ? 2.7 : 2.0 ) * hmax );
        fr -> SetYTitle( "(1/#it{N}_{pair}) d#it{N}_{pair}/d#it{x}_{J}" ); fr -> GetXaxis() -> SetLabelSize( 0 ); fr -> GetXaxis() -> SetNdivisions( 505 );
        for ( auto * h : hv ) h -> Draw( "HIST SAME" );
        for ( int b = 1; b <= nbins; ++b ) if ( hn -> GetBinCenter( b ) < k_xmin ) hn -> SetBinContent( b, -1 );
        hn -> SetMarkerStyle( 20 ); hn -> SetMarkerColor( kBlack ); hn -> SetLineColor( kBlack ); hn -> Draw( "P SAME" );
        TLatex tl; tl.SetNDC(); tl.SetTextSize( 0.045 );
        tl.DrawLatex( 0.19, 0.88, "#it{#bf{sPHENIX}} Internal" );
        tl.SetTextSize( 0.036 );
        tl.DrawLatex( 0.19, 0.83, "Au+Au #sqrt{s_{NN}} = 200 GeV" );
        tl.DrawLatex( 0.19, 0.78, Form( "anti-k_{t} R = 0.3, %s", k_cl[c] ) );
        tl.DrawLatex( 0.19, 0.73, Form( "%.0f < p_{T,1} < %.1f GeV, unfolded", ptb[wlo], ptb[whi] ) );
        auto * lg = new TLegend( 0.19, var.size() > 4 ? 0.44 : 0.60, 0.93, 0.70 ); lg -> SetNColumns( 2 ); lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextSize( 0.033 );
        lg -> AddEntry( hn, "nominal", "p" ); for ( size_t k = 0; k < hv.size(); ++k ) lg -> AddEntry( hv[k], lab[k].c_str(), "l" ); lg -> Draw();
        p1 -> RedrawAxis();
        p2 -> cd();
        auto * fr2 = p2 -> DrawFrame( 0.25, 1 - dr, 1.0, 1 + dr );
        fr2 -> SetXTitle( "x_{J}" ); fr2 -> SetYTitle( "var. / nom." );
        fr2 -> GetXaxis() -> SetLabelSize( 0.11 ); fr2 -> GetXaxis() -> SetTitleSize( 0.13 ); fr2 -> GetXaxis() -> SetTitleOffset( 1.1 );
        fr2 -> GetYaxis() -> SetLabelSize( 0.10 ); fr2 -> GetYaxis() -> SetTitleSize( 0.11 ); fr2 -> GetYaxis() -> SetTitleOffset( 0.65 );
        fr2 -> GetXaxis() -> SetNdivisions( 505 ); fr2 -> GetYaxis() -> SetNdivisions( 505 );
        TLine ln; ln.SetLineStyle( 2 ); ln.SetLineColor( kGray + 2 ); ln.DrawLine( 0.25, 1, 1.0, 1 );
        for ( auto * h : hr ) h -> Draw( "HIST SAME" );
        p2 -> RedrawAxis();
        const std::string fn = Form( "%s/xjvar_%s_it2222_cent%d.pdf", outdir.c_str(), source.c_str(), c );
        cv -> SaveAs( fn.c_str() ); std::cout << "Wrote " << fn << std::endl;
    }
    return 0;
}

#endif
