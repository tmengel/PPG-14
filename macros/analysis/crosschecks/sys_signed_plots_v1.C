#ifndef _SYS_SIGNED_PLOTS_V1_C_
#define _SYS_SIGNED_PLOTS_V1_C_
// sys_signed_plots_v1.C (2026-12-23): figures of sys_signed_cov_v1.root: the signed shifts of the main sources per x_J bin and the
// statistical correlation matrix of the toys, per system (cent0-3, pp).
// Output: <outdir>/signed_<system>.pdf, corr_<system>.pdf
#include <sPhenixStyle.C>

#include <TCanvas.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TStyle.h>
#include <TSystem.h>

#include <string>
#include <vector>

int sys_signed_plots_v1( const std::string & infile, const std::string & outdir )
{
    SetsPhenixStyle();
    gSystem -> Exec( ( "mkdir -p " + outdir ).c_str() );
    auto * f = TFile::Open( infile.c_str() );
    if ( !f || f -> IsZombie() ) return 1;
    const char * tg[ 5 ] = { "cent0", "cent1", "cent2", "cent3", "pp" };
    const char * lab[ 5 ] = { "Au+Au #sqrt{s_{NN}} = 200 GeV, 0-10%", "Au+Au #sqrt{s_{NN}} = 200 GeV, 10-30%", "Au+Au #sqrt{s_{NN}} = 200 GeV, 30-50%", "Au+Au #sqrt{s_{NN}} = 200 GeV, 50-90%", "p+p #sqrt{s} = 200 GeV" };
    const std::vector< std::pair< std::string, std::string > > aa = { { "posJES", "JES up" }, { "negJES", "JES down" }, { "posJER", "JER up" }, { "negJER", "JER down" },
        { "COMBLVLUp", "Comb. level up" }, { "PRIMER2_nominal", "No prior update" }, { "closure", "Closure" }, { "iter_1_1", "1 iteration" }, { "iter_3_3", "3 iterations" } };
    const std::vector< std::pair< std::string, std::string > > pp = { { "jesup", "JES up" }, { "jesdown", "JES down" }, { "jerup", "JER up" }, { "jerdown", "JER down" }, { "iter_1_1", "1 iteration" }, { "iter_3_3", "3 iterations" } };
    const int col[ 9 ] = { kRed + 1, kRed + 1, kAzure + 2, kAzure + 2, kGreen + 3, kViolet - 1, kOrange + 7, kBlack, kBlack };
    const int sty[ 9 ] = { 1, 2, 1, 2, 1, 1, 1, 1, 2 };
    for ( int s = 0; s < 5; ++s )
    {
        const auto & src = s == 4 ? pp : aa;
        double mx = 5;
        for ( const auto & e : src )
        {
            auto * h = static_cast< TH1 * >( f -> Get( Form( "h_signed_%s_%s", e.first.c_str(), tg[ s ] ) ) );
            if ( h ) mx = std::max( { mx, std::fabs( h -> GetMaximum() ), std::fabs( h -> GetMinimum() ) } );
        }
        auto * cv = new TCanvas( Form( "c_signed_%d", s ), "", 600, 600 );
        auto * fr = cv -> DrawFrame( 0.28, -1.3 * mx, 1.0, 2.6 * mx, ";x_{J};Signed shift [%]" );
        fr -> GetYaxis() -> SetTitleOffset( 1.4 );
        auto * lg = new TLegend( 0.20, 0.62, 0.92, 0.80 );
        lg -> SetNColumns( 3 );
        lg -> SetBorderSize( 0 );
        lg -> SetFillStyle( 0 );
        lg -> SetTextSize( 0.032 );
        int k = 0;
        for ( const auto & e : src )
        {
            auto * h = static_cast< TH1 * >( f -> Get( Form( "h_signed_%s_%s", e.first.c_str(), tg[ s ] ) ) );
            const int kk = s == 4 && k >= 4 ? k + 3 : k;
            ++k;
            if ( !h ) continue;
            h -> SetLineColor( col[ kk ] );
            h -> SetLineStyle( sty[ kk ] );
            h -> SetLineWidth( 2 );
            h -> Draw( "HIST SAME" );
            lg -> AddEntry( h, e.second.c_str(), "L" );
        }
        lg -> Draw();
        TLine ln;
        ln.SetLineStyle( 2 );
        ln.SetLineColor( kGray + 2 );
        ln.DrawLine( 0.28, 0, 1.0, 0 );
        TLatex lx;
        lx.SetNDC();
        lx.SetTextSize( 0.05 );
        lx.DrawLatex( 0.20, 0.88, "#it{#bf{sPHENIX}} Internal" );
        lx.SetTextSize( 0.04 );
        lx.DrawLatex( 0.20, 0.83, lab[ s ] );
        cv -> SaveAs( ( outdir + "/signed_" + tg[ s ] + ".pdf" ).c_str() );

        auto * hc = static_cast< TH2 * >( f -> Get( Form( "h_corrmat_%s", tg[ s ] ) ) );
        if ( !hc ) continue;
        auto * c2 = new TCanvas( Form( "c_corr_%d", s ), "", 600, 600 );
        c2 -> SetRightMargin( 0.17 );
        c2 -> SetTopMargin( 0.12 );
        gStyle -> SetPaintTextFormat( ".2f" );
        hc -> SetTitle( ";x_{J} bin;x_{J} bin;Statistical correlation" );
        hc -> GetZaxis() -> SetRangeUser( -1, 1 );
        hc -> GetZaxis() -> SetTitleOffset( 1.3 );
        hc -> SetMarkerSize( 1.3 );
        hc -> Draw( "COLZ TEXT" );
        lx.SetTextSize( 0.045 );
        lx.DrawLatex( 0.16, 0.94, "#it{#bf{sPHENIX}} Internal" );
        lx.SetTextSize( 0.035 );
        lx.DrawLatex( 0.16, 0.895, lab[ s ] );
        c2 -> SaveAs( ( outdir + "/corr_" + tg[ s ] + ".pdf" ).c_str() );
    }
    return 0;
}

#endif
