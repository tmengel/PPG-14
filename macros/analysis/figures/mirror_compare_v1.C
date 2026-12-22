#ifndef _MIRROR_COMPARE_V1_C_
#define _MIRROR_COMPARE_V1_C_
// mirror_compare_v1.C (2026-12-21): cross check "Mirrored response" of the note. Unfolded x_J with the mirrored (all-jet) response
// (mirror_final_chain_v1.sh) against the nominal unfolding of the same data stage (final_v2_chain_v1.sh, view "nominal"), one PDF per
// centrality class, and a table of mirrored / nominal per x_J bin and <x_J> of both.
// Inputs : nomdir  view (or run directory) with unfolding_hists/unfolding_hists_AA_cent_<c>_r03_nominal.root of the nominal
//                  (final_v2: .../final_v2_20261221/views/nominal)
//          mirdir  the same for the mirrored run (.../final_v2_20261221/mirror_v1/views/MIRROR)
//          config  binning config of both runs (configs/unfolding_final_v2/binning_AA.config)
//          band    file with g_stat_cent<c> and g_sys_cent<c> (unit-area x_J, as unfold_sys_v3); their relative sizes are drawn as the band of
//                  the nominal around 1 in the ratio pad. "" = no band. The published file is of the projection-corrected result: its relative
//                  sizes are an approximation for the uncorrected projection used here.
//          iter    index of h_flat_unfold_pt1pt2_<iter> (1 = the 2 iterations of the 2 / 2 / 2 / 2 nominal)
// Projection: histo_opps::project_xj over truth pT1 30-43.2 GeV (edges looked up in the config), unit area over x_J 0.28-1, density per
// bin width; the same reader for both runs (the binning correction of the projection is not applied to either: like with like).
// Outputs: <outdir>/mirror_vs_nominal_cent<c>.pdf (top: (1/N) dN/dx_J, nominal markers, mirrored open markers; bottom: mirrored / nominal
//          with the nominal's stat (+) sys band), <outdir>/mirror_vs_nominal.txt.
//   root -l -b -q 'mirror_compare_v1.C+("<nomdir>","<mirdir>","<config>","<band file>",1,"plots/mirror")'
#include <sPhenixStyle.C>

#include <dijetana/histo_opps.h>
#include <dijetana/read_binning.h>

#include <TCanvas.h>
#include <TFile.h>
#include <TGraphAsymmErrors.h>
#include <TGraphErrors.h>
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

int mirror_compare_v1( const std::string & nomdir = "",
                       const std::string & mirdir = "",
                       const std::string & config = "",
                       const std::string & band   = "",
                       const int iter             = 1,
                       const std::string & outdir = "plots/mirror" )
{
    SetsPhenixStyle();
    gStyle -> SetErrorX( 0 );
    gSystem -> Exec( Form( "mkdir -p %s", outdir.c_str() ) );

    read_binning rb( config.c_str() );
    const int nbins = rb.get_nbins();
    float fpt[ 64 ], fxj[ 64 ]; rb.get_pt_bins( fpt ); rb.get_xj_bins( fxj );
    std::vector< double > ptb( nbins + 1 ), xjb( nbins + 1 );
    for( int i = 0; i <= nbins; ++i ) { ptb[ i ] = fpt[ i ]; xjb[ i ] = fxj[ i ]; }
    const int sub_bin = rb.get_measure_subleading_bin();
    auto edge = [ & ]( double v ) { int k = 0; for( int i = 0; i <= nbins; ++i ) if( std::fabs( ptb[ i ] - v ) < std::fabs( ptb[ k ] - v ) ) k = i; return k; };
    const int wlo = edge( 30.0 ), whi = edge( 43.16 );
    if( std::fabs( ptb[ wlo ] - 30.0 ) > 0.1 || std::fabs( ptb[ whi ] - 43.16 ) > 0.1 )
    {
        std::cout << "mirror_compare_v1 - no pT edges 30 / 43.2 GeV in " << config << std::endl;
        return 1;
    }
    const double k_xmin = 0.28;

    auto get_xj = [ & ]( const std::string & dir, int c, const char * nm ) -> TH1D *
    {
        const std::string fn = Form( "%s/unfolding_hists/unfolding_hists_AA_cent_%d_r03_nominal.root", dir.c_str(), c );
        TFile * f = TFile::Open( fn.c_str() );
        if( !f || f -> IsZombie() ) { std::cout << "mirror_compare_v1 - cannot open " << fn << std::endl; return nullptr; }
        auto * hf = ( TH1 * ) f -> Get( Form( "h_flat_unfold_pt1pt2_%d", iter ) );
        if( !hf ) { std::cout << "mirror_compare_v1 - no h_flat_unfold_pt1pt2_" << iter << " in " << fn << std::endl; f -> Close(); return nullptr; }
        TH2D h2( Form( "h2_%s_%d", nm, c ), "", nbins, ptb.data(), nbins, ptb.data() ); h2.SetDirectory( 0 );
        for( int ib = 0; ib < nbins * nbins; ++ib )
        {
            h2.SetBinContent( h2.GetBin( ib / nbins + 1, ib % nbins + 1 ), hf -> GetBinContent( ib + 1 ) );
            h2.SetBinError( h2.GetBin( ib / nbins + 1, ib % nbins + 1 ), hf -> GetBinError( ib + 1 ) );
        }
        f -> Close();
        auto * hx = new TH1D( Form( "hx_%s_%d", nm, c ), ";x_{J};(1/#it{N}_{pair}) d#it{N}_{pair}/d#it{x}_{J}", nbins, xjb.data() ); hx -> SetDirectory( 0 );
        histo_opps::project_xj( &h2, hx, nbins, wlo, whi, sub_bin, nbins - 2 );
        double s = 0;
        for( int b = 1; b <= nbins; ++b ) if( hx -> GetBinCenter( b ) > k_xmin ) s += hx -> GetBinContent( b );
        for( int b = 1; b <= nbins; ++b )
        {
            const bool in = hx -> GetBinCenter( b ) > k_xmin && s > 0;
            hx -> SetBinContent( b, in ? hx -> GetBinContent( b ) / ( s * hx -> GetBinWidth( b ) ) : 0 );
            hx -> SetBinError( b, in ? hx -> GetBinError( b ) / ( s * hx -> GetBinWidth( b ) ) : 0 );
        }
        return hx;
    };
    auto mean_xj = [ & ]( TH1D * h ) { double sw = 0, sx = 0; for( int b = 1; b <= nbins; ++b ) { if( h -> GetBinCenter( b ) < k_xmin ) continue; const double w = h -> GetBinContent( b ) * h -> GetBinWidth( b ); sw += w; sx += w * h -> GetBinCenter( b ); } return sw > 0 ? sx / sw : 0.0; };

    TFile * fb = nullptr;
    if( !band.empty() )
    {
        fb = TFile::Open( band.c_str() );
        if( !fb || fb -> IsZombie() ) { std::cout << "mirror_compare_v1 - cannot open " << band << std::endl; return 1; }
    }
    // relative stat (+) sys of the band file at the bin centre (nearest point inside the bin)
    auto rel_band = [ & ]( int c, double lo, double hi ) -> double
    {
        if( !fb ) return 0;
        auto * gs = dynamic_cast< TGraph * >( fb -> Get( Form( "g_stat_cent%d", c ) ) );
        auto * gy = dynamic_cast< TGraph * >( fb -> Get( Form( "g_sys_cent%d", c ) ) );
        double r2 = 0;
        for( auto * g : { gs, gy } )
        {
            if( !g ) continue;
            for( int i = 0; i < g -> GetN(); ++i )
            {
                const double x = g -> GetPointX( i ), y = g -> GetPointY( i );
                if( x <= lo || x >= hi || !( y > 0 ) ) continue;
                const double e = 0.5 * ( g -> GetErrorYlow( i ) + g -> GetErrorYhigh( i ) );
                r2 += ( e / y ) * ( e / y ); break;
            }
        }
        return std::sqrt( r2 );
    };

    const char * k_cl[ 4 ] = { "0-10%", "10-30%", "30-50%", "50-90%" };
    const std::string ftxt = outdir + "/mirror_vs_nominal.txt";
    FILE * ft = fopen( ftxt.c_str(), "w" );
    if( !ft ) { std::cout << "mirror_compare_v1 - cannot write " << ftxt << std::endl; return 1; }
    fprintf( ft, "# mirror_compare_v1: mirrored / nominal of the unit-area x_J (truth pT1 %.1f-%.1f GeV, x_J > %.2f), iteration index %d\n", ptb[ wlo ], ptb[ whi ], k_xmin, iter );
    fprintf( ft, "# nominal %s\n# mirrored %s\n# band %s\n", nomdir.c_str(), mirdir.c_str(), band.empty() ? "none" : band.c_str() );
    fprintf( ft, "# class x_lo x_hi nominal mirrored ratio ratio_stat(mirrored) band_rel\n" );
    for( int c = 0; c < 4; ++c )
    {
        TH1D * hn = get_xj( nomdir, c, "nom" );
        TH1D * hm = get_xj( mirdir, c, "mir" );
        if( !hn || !hm ) { fclose( ft ); return 1; }
        auto * hr = ( TH1D * ) hm -> Clone( Form( "hr_%d", c ) ); hr -> SetDirectory( 0 );
        auto * gband = new TGraphErrors();
        for( int b = 1; b <= nbins; ++b )
        {
            const double n = hn -> GetBinContent( b ), m = hm -> GetBinContent( b );
            const bool in = hn -> GetBinCenter( b ) > k_xmin && n > 0;
            hr -> SetBinContent( b, in ? m / n : -1 ); hr -> SetBinError( b, in ? hm -> GetBinError( b ) / n : 0 );
            if( !in ) continue;
            const double rb_ = rel_band( c, xjb[ b - 1 ], xjb[ b ] );
            const int k = gband -> GetN(); gband -> SetPoint( k, hn -> GetBinCenter( b ), 1 ); gband -> SetPointError( k, 0.5 * hn -> GetBinWidth( b ), rb_ );
            fprintf( ft, "%d %.3f %.3f %.5f %.5f %.4f %.4f %.4f\n", c, xjb[ b - 1 ], xjb[ b ], n, m, m / n, hm -> GetBinError( b ) / n, rb_ );
        }
        fprintf( ft, "# class %d <x_J> nominal %.4f mirrored %.4f\n", c, mean_xj( hn ), mean_xj( hm ) );
        double rmin = 1, rmax = 1;
        for( int b = 1; b <= nbins; ++b ) if( hr -> GetBinContent( b ) > 0 ) { rmin = std::min( rmin, hr -> GetBinContent( b ) - hr -> GetBinError( b ) ); rmax = std::max( rmax, hr -> GetBinContent( b ) + hr -> GetBinError( b ) ); }
        const double dr = std::min( 1.0, std::max( 0.1, 1.2 * std::max( 1 - rmin, rmax - 1 ) ) );

        auto * cv = new TCanvas( Form( "c_mirror_%d", c ), "", 500, 700 );
        auto * p1 = new TPad( "p1", "", 0, 0.30, 1, 1 ); p1 -> SetBottomMargin( 0.02 ); p1 -> Draw();
        auto * p2 = new TPad( "p2", "", 0, 0, 1, 0.30 ); p2 -> SetTopMargin( 0.02 ); p2 -> SetBottomMargin( 0.35 ); p2 -> Draw();
        p1 -> cd();
        const double hmax = std::max( hn -> GetMaximum(), hm -> GetMaximum() );
        auto * fr = p1 -> DrawFrame( 0.25, 0, 1.0, 1.9 * hmax );
        fr -> SetYTitle( "(1/#it{N}_{pair}) d#it{N}_{pair}/d#it{x}_{J}" ); fr -> GetXaxis() -> SetLabelSize( 0 ); fr -> GetXaxis() -> SetNdivisions( 505 );
        for( int b = 1; b <= nbins; ++b ) if( hn -> GetBinCenter( b ) < k_xmin ) { hn -> SetBinContent( b, -1 ); hm -> SetBinContent( b, -1 ); }
        hm -> SetMarkerStyle( 24 ); hm -> SetMarkerColor( kAzure + 2 ); hm -> SetLineColor( kAzure + 2 ); hm -> Draw( "PE SAME" );
        hn -> SetMarkerStyle( 20 ); hn -> SetMarkerColor( kBlack ); hn -> SetLineColor( kBlack ); hn -> Draw( "PE SAME" );
        TLatex tl; tl.SetNDC(); tl.SetTextSize( 0.045 );
        tl.DrawLatex( 0.19, 0.88, "#it{#bf{sPHENIX}} Internal" );
        tl.SetTextSize( 0.036 );
        tl.DrawLatex( 0.19, 0.83, "Au+Au #sqrt{s_{NN}} = 200 GeV" );
        tl.DrawLatex( 0.19, 0.78, Form( "anti-k_{t} R = 0.3, %s", k_cl[ c ] ) );
        tl.DrawLatex( 0.19, 0.73, Form( "%.0f < p_{T,1} < %.1f GeV, unfolded", ptb[ wlo ], ptb[ whi ] ) );
        auto * lg = new TLegend( 0.19, 0.56, 0.70, 0.69 ); lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextSize( 0.034 );
        lg -> AddEntry( hn, "nominal response", "pe" ); lg -> AddEntry( hm, "mirrored response", "pe" ); lg -> Draw();
        p1 -> RedrawAxis();
        p2 -> cd();
        auto * fr2 = p2 -> DrawFrame( 0.25, 1 - dr, 1.0, 1 + dr );
        fr2 -> SetXTitle( "x_{J}" ); fr2 -> SetYTitle( "mirr. / nom." );
        fr2 -> GetXaxis() -> SetLabelSize( 0.11 ); fr2 -> GetXaxis() -> SetTitleSize( 0.13 ); fr2 -> GetXaxis() -> SetTitleOffset( 1.1 );
        fr2 -> GetYaxis() -> SetLabelSize( 0.10 ); fr2 -> GetYaxis() -> SetTitleSize( 0.11 ); fr2 -> GetYaxis() -> SetTitleOffset( 0.65 );
        fr2 -> GetXaxis() -> SetNdivisions( 505 ); fr2 -> GetYaxis() -> SetNdivisions( 505 );
        if( fb ) { gband -> SetFillColorAlpha( kGray + 1, 0.35 ); gband -> SetLineWidth( 0 ); gband -> Draw( "2 SAME" ); }
        TLine ln; ln.SetLineStyle( 2 ); ln.SetLineColor( kGray + 2 ); ln.DrawLine( 0.25, 1, 1.0, 1 );
        hr -> SetMarkerStyle( 24 ); hr -> SetMarkerColor( kAzure + 2 ); hr -> SetLineColor( kAzure + 2 ); hr -> Draw( "PE SAME" );
        if( fb ) { TLatex tb; tb.SetNDC(); tb.SetTextSize( 0.08 ); tb.DrawLatex( 0.19, 0.85, "band: nominal stat. #oplus sys." ); }
        p2 -> RedrawAxis();
        const std::string fn = Form( "%s/mirror_vs_nominal_cent%d.pdf", outdir.c_str(), c );
        cv -> SaveAs( fn.c_str() );
        std::cout << "Wrote " << fn << std::endl;
    }
    fclose( ft );
    std::cout << "Wrote " << ftxt << std::endl;
    if( fb ) fb -> Close();
    return 0;
}

#endif
