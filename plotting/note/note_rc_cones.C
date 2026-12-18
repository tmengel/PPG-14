// note_rc_cones.C
// Note figure (new; Sec. "Jet energy resolution"): random-cone delta pT of R = 0.3 cones after the UE subtraction, data against the
// simulation chains, one pad per centrality class, unit area. The width difference sim / data is the input of the UE term of the
// resolution smearing (output/ue_smearing/<version>/ueterm_*.txt). Copy of macros/preprocessing/ue_smearing/rc_ue_fig_v3.C in the
// note-figure conventions, with the cone collection and the inputs as arguments; the widths printed are the histogram RMS (the
// summary file of the cone job quotes the core width as well).
// Inputs : cones_<data|emb|mdc2>.root of rc_cones.C, TH1D h_rc_<collection>_c<0-3>. mdc2file = "" draws data and
//          embedding only. Stored (calo002 trees with the calo003 friend centrality): output/ue_smearing/remake_v3_20261210/.
// Outputs: <outdir>/rc_cones_<collection>_data_vs_sim<suffix>.pdf
//   root -l -b -q 'note_rc_cones.C+("cones_data.root","cones_emb.root","cones_mdc2.root","out")'
#ifndef _NOTE_RC_CONES_C_
#define _NOTE_RC_CONES_C_

#include <sPhenixStyle.C>

#include <TCanvas.h>
#include <TFile.h>
#include <TH1D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TPad.h>
#include <TSystem.h>

#include <iostream>
#include <string>
#include <vector>

int note_rc_cones( const std::string & datafile = "cones_data.root",
                   const std::string & embfile = "cones_emb.root",
                   const std::string & mdc2file = "cones_mdc2.root",
                   const std::string & outdir = "plots/jer",
                   const std::string & suffix = "",
                   const std::string & collection = "rhonf",
                   const std::string & status = "Internal" )
{
    SetsPhenixStyle();
    std::vector< std::string > files = { datafile, embfile };
    std::vector< std::string > names = { "Data", "Embedding" };
    if ( !mdc2file.empty() )
    {
        files.push_back( mdc2file );
        names.push_back( "MDC2" );
    }
    std::vector< TFile * > f;
    for ( const auto & fn : files )
    {
        auto * tf = TFile::Open( fn.c_str() );
        if ( !tf || tf -> IsZombie() )
        {
            std::cout << "note_rc_cones - cannot open " << fn << std::endl;
            return 1;
        }
        f.push_back( tf );
    }
    gSystem -> Exec( Form( "mkdir -p %s", outdir.c_str() ) );

    const char * k_cent_label[4] = { "0#minus10%", "10#minus30%", "30#minus50%", "50#minus90%" };
    const double k_xmax[4] = { 25, 20, 15, 10 };
    const int k_color[3] = { kBlack, kAzure + 2, kRed + 1 };
    const int k_rebin = 4;

    auto * c = new TCanvas( "c_rc_cones", "", 1000, 1000 );
    for ( int k = 0; k < 4; ++k )
    {
        c -> cd();
        const double x0 = ( k % 2 ) * 0.5;
        const double y0 = ( k < 2 ) ? 0.5 : 0.0;
        auto * p = new TPad( Form( "p_%d", k ), "", x0, y0, x0 + 0.5, y0 + 0.5 );
        p -> SetLogy();
        p -> Draw();
        p -> cd();
        auto * frame = p -> DrawFrame( -k_xmax[k], 2e-5, 2 * k_xmax[k], 300 );
        frame -> GetXaxis() -> SetTitle( "#deltap_{T}^{cone} [GeV]" );
        frame -> GetYaxis() -> SetTitle( "Probability density [GeV^{-1}]" );
        frame -> GetXaxis() -> SetNdivisions( 505 );
        auto * leg = new TLegend( 0.44, 0.58, 0.90, 0.58 + 0.055 * f.size() );
        leg -> SetBorderSize( 0 );
        leg -> SetFillStyle( 0 );
        leg -> SetTextSize( 0.033 );
        for ( size_t i = 0; i < f.size(); ++i )
        {
            auto * h0 = dynamic_cast< TH1D * >( f[i] -> Get( Form( "h_rc_%s_c%d", collection.c_str(), k ) ) );
            if ( !h0 )
            {
                std::cout << "note_rc_cones - no h_rc_" << collection << "_c" << k << " in " << files[i] << std::endl;
                return 1;
            }
            auto * h = (TH1D *) h0 -> Clone( Form( "h_rc_%zu_%d", i, k ) );
            h -> SetDirectory( nullptr );
            h -> Rebin( k_rebin );
            h -> Scale( 1.0 / h -> Integral(), "width" );
            h -> SetLineColor( k_color[i] );
            h -> SetMarkerColor( k_color[i] );
            if ( i == 0 )
            {
                h -> SetMarkerStyle( 20 );
                h -> SetMarkerSize( 0.6 );
                h -> Draw( "PE same" );
            }
            else
            {
                h -> SetLineStyle( i == 2 ? 2 : 1 );
                h -> Draw( "hist same" );
            }
            leg -> AddEntry( h, Form( "%s, RMS %.2f GeV", names[i].c_str(), h -> GetRMS() ), i == 0 ? "p" : "l" );
            std::cout << "note_rc_cones - " << k_cent_label[k] << " " << names[i] << ": mean " << h -> GetMean() << " RMS " << h -> GetRMS() << std::endl;
        }
        leg -> Draw();
        TLatex l;
        l.SetNDC();
        l.SetTextFont( 42 );
        l.SetTextSize( 0.05 );
        l.DrawLatex( 0.20, 0.88, Form( "#it{#bf{sPHENIX}} %s", status.c_str() ) );
        l.SetTextSize( 0.04 );
        l.DrawLatex( 0.20, 0.83, "Au+Au #sqrt{s_{NN}} = 200 GeV" );
        l.DrawLatex( 0.20, 0.78, Form( "random cones #it{R} = 0.3, %s", k_cent_label[k] ) );
        p -> RedrawAxis();
    }
    const std::string out = outdir + "/rc_cones_" + collection + "_data_vs_sim" + suffix + ".pdf";
    c -> SaveAs( out.c_str() );
    std::cout << "Wrote " << out << std::endl;
    return 0;
}

#endif
