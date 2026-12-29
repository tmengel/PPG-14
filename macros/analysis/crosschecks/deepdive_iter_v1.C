#ifndef _DEEPDIVE_ITER_V1_C_
#define _DEEPDIVE_ITER_V1_C_
// deepdive_iter_v1.C (2026-12-28): <x_J> of the truth window (leading 30-43.2 GeV, before the binning correction) against the
// number of iterations of the final pass (prior pass 2), for the nominal chain and the diagnostic variants of the 12-28 study.
// Inputs : base   store of the chain final_v2 (.../final_v2_20261221); reads the iteration-scan tables
//                 <base>/<variant dir>/np2/perbin/c<cent>.txt (row "2" of the first <x_J> block, written by prior_scheme_scan_v6.C)
// Output : <outdir>/deepdive_iter_cent<range>.pdf for 0-10 % (four variants) and 10-30 % (nominal, no 25-30 GeV row)
//   root -l -b -q 'deepdive_iter_v1.C("/sphenix/tg/tg01/jets/tmengel/ppg14/final_v2_20261221","plots/deepdive_v1")'
#include <sPhenixStyle.C>

#include <TCanvas.h>
#include <TGraph.h>
#include <TH1.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TSystem.h>

#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

int deepdive_iter_v1( const std::string & base   = "/sphenix/tg/tg01/jets/tmengel/ppg14/final_v2_20261221"
                    , const std::string & outdir = "plots/deepdive_v1" )
{
    SetsPhenixStyle();
    gSystem -> Exec( Form( "mkdir -p %s", outdir.c_str() ) );
    // first line of the table that starts with "2" after the "<x_J>" header: <x_J> for N_p = 2, N_f = 1..10
    auto read_row = [ & ]( const std::string & dir, const int cent )
    {
        std::vector< double > v;
        std::ifstream in( Form( "%s/%s/np2/perbin/c%d.txt", base.c_str(), dir.c_str(), cent ) );
        std::string line;
        bool in_block = false;
        while ( std::getline( in, line ) )
        {
            if ( line.rfind( "<x_J>", 0 ) == 0 ) { in_block = true; continue; }
            if ( !in_block ) { continue; }
            std::istringstream ss( line );
            std::string first;
            ss >> first;
            if ( first != "2" ) { continue; }
            double x = 0;
            while ( ss >> x ) { v.push_back( x ); }
            break;
        }
        return v;
    };
    struct Var { std::string dir; std::string title; int color; int marker; };
    const std::vector< Var > vars = { { "iterscan_npnf", "nominal", kBlack, 20 }
                                    , { "recocut_v1/NOUF/iterscan", "no 25-30 GeV reco row", kAzure + 2, 21 }
                                    , { "ncorr_v1/MASKK/iterscan", "masking factor of sim. removed", kRed + 1, 33 }
                                    , { "ncorr_v1/MASKK_NOUF/iterscan", "both", kGreen + 3, 34 } };
    const char * cname[ 2 ] = { "0-10", "10-30" };
    for ( int cent = 0; cent < 2; ++cent )
    {
        auto * c = new TCanvas( Form( "c_iter_%d", cent ), "", 500, 500 );
        auto * fr = c -> DrawFrame( 0.5, 0.50, 10.5, 0.95 );
        fr -> SetTitle( ";iterations of the final pass;#LTx_{J}#GT (before binning correction)" );
        auto * leg = new TLegend( 0.19, 0.56, 0.62, 0.74 );
        leg -> SetBorderSize( 0 ); leg -> SetFillStyle( 0 ); leg -> SetTextSize( 0.033 );
        int nd = 0;
        for ( const auto & var : vars )
        {
            const auto v = read_row( var.dir, cent );
            if ( v.empty() ) { std::cout << "no table for " << var.dir << " class " << cent << std::endl; continue; }
            auto * g = new TGraph();
            for ( size_t i = 0; i < v.size(); ++i ) { g -> SetPoint( i, i + 1, v[ i ] ); }
            g -> SetMarkerStyle( var.marker ); g -> SetMarkerColor( var.color ); g -> SetLineColor( var.color );
            g -> Draw( "PL SAME" );
            leg -> AddEntry( g, var.title.c_str(), "pl" );
            ++nd;
        }
        if ( nd == 0 ) { return 1; }
        auto * l = new TLine( 2, 0.50, 2, 0.70 );
        l -> SetLineStyle( 2 ); l -> SetLineColor( kGray + 2 ); l -> Draw();
        leg -> Draw();
        TLatex t; t.SetNDC(); t.SetTextSize( 0.05 );
        t.DrawLatex( 0.19, 0.88, "#it{#bf{sPHENIX}} Internal" );
        t.SetTextSize( 0.036 );
        t.DrawLatex( 0.19, 0.83, Form( "Au+Au #sqrt{s_{NN}} = 200 GeV, %s %%", cname[ cent ] ) );
        t.DrawLatex( 0.19, 0.78, "anti-k_{t} R = 0.3, 30 < p_{T,1}^{truth} < 43.2 GeV" );
        c -> RedrawAxis();
        const std::string out = Form( "%s/deepdive_iter_cent%s.pdf", outdir.c_str(), cname[ cent ] );
        c -> SaveAs( out.c_str() );
        std::cout << "Wrote " << out << std::endl;
    }
    return 0;
}
#endif
