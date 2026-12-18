// matching_efficiency_v1.C (PPG-14, 2026-12-18): truth-to-reconstructed jet matching efficiency of the present chain, for the note
// figure that until now showed the September simulation.
// Input: the matched tree of one sample, written by condor/sim/match.sh with MATCH_KEEP_ALL=1
// (<RESPONSE_STORE>/response_sets/nom_emf_rhonf/matched/<name>.root, tree T of sim_match_calib.C).
// Efficiency = truth jets with truth_jet_reco_match_idx >= 0 / all truth jets, against the truth pT, per centrality class
// (cent >= lo && cent < hi, as the analysis), minimum-bias events. Drawn for the truth jets inside the vertex-dependent
// acceptance of the analysis (truth_jet_accept_eta == 1, closed markers) and, for 0-10 %, for all truth jets (open markers).
// Output: <outdir>/matching_efficiency_<tag>.pdf and .txt (efficiency and Clopper-Pearson interval per bin).
//   root -l -b -q 'matching_efficiency_v1.C("matched.root","plots/matching","jet30e")'
#ifndef _MATCHING_EFFICIENCY_V1_C_
#define _MATCHING_EFFICIENCY_V1_C_

#include <sPhenixStyle.C>

#include <TCanvas.h>
#include <TEfficiency.h>
#include <TFile.h>
#include <TGraphAsymmErrors.h>
#include <TH1D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TSystem.h>
#include <TTree.h>

#include <fstream>
#include <iostream>
#include <string>
#include <vector>

int matching_efficiency_v1( const std::string & infile = "", const std::string & outdir = "plots/matching", const std::string & tag = "jet30e" )
{
    SetsPhenixStyle();
    auto * f = TFile::Open( infile.c_str() );
    if ( !f || f -> IsZombie() ) { std::cerr << "cannot open " << infile << std::endl; return 1; }
    auto * t = (TTree *) f -> Get( "T" );
    if ( !t ) { std::cerr << "no tree T" << std::endl; return 1; }

    const int k_ncl = 4;
    const int k_cent_edge[k_ncl + 1] = { 0, 10, 30, 50, 90 };
    const char * k_cl[k_ncl] = { "0-10 %", "10-30 %", "30-50 %", "50-90 %" };
    const int k_nb = 12;
    const double k_pt[k_nb + 1] = { 7, 8.4, 10.1, 12.1, 14.5, 17.4, 20.9, 25, 30, 36, 43.2, 52, 62 };

    int cent = 0, is_minbias = 0;
    std::vector< float > * tpt = nullptr;
    std::vector< int > * tacc = nullptr, * tmatch = nullptr;
    t -> SetBranchStatus( "*", 0 );
    for ( const char * b : { "cent", "is_minbias", "truth_jet_pT", "truth_jet_accept_eta", "truth_jet_reco_match_idx" } ) t -> SetBranchStatus( b, 1 );
    t -> SetBranchAddress( "cent", &cent ); t -> SetBranchAddress( "is_minbias", &is_minbias );
    t -> SetBranchAddress( "truth_jet_pT", &tpt ); t -> SetBranchAddress( "truth_jet_accept_eta", &tacc );
    t -> SetBranchAddress( "truth_jet_reco_match_idx", &tmatch );

    TH1D * h_all[k_ncl][2], * h_pass[k_ncl][2];   // [class][0 = in acceptance, 1 = all truth jets]
    for ( int c = 0; c < k_ncl; ++c ) for ( int a = 0; a < 2; ++a )
    {
        h_all[c][a] = new TH1D( Form( "h_all_%d_%d", c, a ), ";p_{T}^{truth} [GeV];Truth jets", k_nb, k_pt );
        h_pass[c][a] = new TH1D( Form( "h_pass_%d_%d", c, a ), ";p_{T}^{truth} [GeV];Matched truth jets", k_nb, k_pt );
    }
    const Long64_t n = t -> GetEntries();
    Long64_t n_used = 0;
    for ( Long64_t i = 0; i < n; ++i )
    {
        t -> GetEntry( i );
        if ( !is_minbias ) continue;
        int c = -1;
        for ( int k = 0; k < k_ncl; ++k ) if ( cent >= k_cent_edge[k] && cent < k_cent_edge[k + 1] ) c = k;
        if ( c < 0 ) continue;
        ++n_used;
        for ( size_t j = 0; j < tpt -> size(); ++j )
        {
            const bool matched = tmatch -> at( j ) >= 0;
            h_all[c][1] -> Fill( tpt -> at( j ) ); if ( matched ) h_pass[c][1] -> Fill( tpt -> at( j ) );
            if ( tacc -> at( j ) != 1 ) continue;
            h_all[c][0] -> Fill( tpt -> at( j ) ); if ( matched ) h_pass[c][0] -> Fill( tpt -> at( j ) );
        }
    }

    gSystem -> Exec( Form( "mkdir -p %s", outdir.c_str() ) );
    std::ofstream txt( outdir + "/matching_efficiency_" + tag + ".txt" );
    txt << "# matching_efficiency_v1.C " << infile << ", " << n_used << " minimum-bias events in 0-90 %\n";
    txt << "# class selection pT_lo pT_hi truth_jets matched efficiency err_low err_up\n";

    const int k_col[k_ncl] = { kBlack, kAzure + 2, kRed + 1, kGreen + 3 };
    const int k_mk[k_ncl] = { 20, 21, 33, 34 };
    auto * c_eff = new TCanvas( "c_eff", "", 500, 500 );
    auto * fr = c_eff -> DrawFrame( 7, 0.40, 62, 1.22 );
    fr -> SetTitle( ";p_{T}^{truth} [GeV];Matching efficiency" );
    auto * lu = new TLine( 7, 1, 62, 1 ); lu -> SetLineStyle( 2 ); lu -> SetLineColor( kGray + 2 ); lu -> Draw();
    auto * leg = new TLegend( 0.47, 0.20, 0.92, 0.45 );
    leg -> SetBorderSize( 0 ); leg -> SetFillStyle( 0 ); leg -> SetTextSize( 0.032 );
    for ( int a = 1; a >= 0; --a ) for ( int c = 0; c < k_ncl; ++c )
    {
        auto * g = new TGraphAsymmErrors();
        g -> Divide( h_pass[c][a], h_all[c][a], "cp" );
        for ( int b = 0; b < g -> GetN(); ++b )
        {
            const int ib = h_all[c][a] -> FindBin( g -> GetPointX( b ) );
            txt << k_cl[c] << " " << ( a == 0 ? "acceptance" : "all" ) << " " << k_pt[ib - 1] << " " << k_pt[ib] << " " << h_all[c][a] -> GetBinContent( ib ) << " "
                << h_pass[c][a] -> GetBinContent( ib ) << " " << g -> GetPointY( b ) << " " << g -> GetErrorYlow( b ) << " " << g -> GetErrorYhigh( b ) << "\n";
        }
        if ( a == 1 && c != 0 ) continue;   // all truth jets: drawn for 0-10 % only
        g -> SetMarkerColor( k_col[c] ); g -> SetLineColor( k_col[c] ); g -> SetMarkerStyle( a == 0 ? k_mk[c] : 24 ); g -> SetMarkerSize( 1.0 );
        g -> Draw( "P SAME" );
        if ( a == 0 ) leg -> AddEntry( g, Form( "%s, in acceptance", k_cl[c] ), "P" ); else leg -> AddEntry( g, "0-10 %, all truth jets", "P" );
    }
    leg -> Draw();
    TLatex lab; lab.SetNDC(); lab.SetTextFont( 42 );
    lab.SetTextSize( 0.045 ); lab.DrawLatex( 0.20, 0.88, "#it{#bf{sPHENIX}} Simulation" );
    lab.SetTextSize( 0.036 ); lab.DrawLatex( 0.20, 0.83, "PYTHIA 8 jets in HIJING Au+Au #sqrt{s_{NN}} = 200 GeV" );
    lab.DrawLatex( 0.20, 0.785, "anti-k_{t} R = 0.3, matched within #DeltaR < 0.225" );
    gPad -> RedrawAxis();
    const std::string out = outdir + "/matching_efficiency_" + tag + ".pdf";
    c_eff -> SaveAs( out.c_str() );
    std::cout << "Wrote " << out << std::endl;
    return 0;
}

#endif
