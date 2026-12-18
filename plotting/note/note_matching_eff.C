// note_matching_eff.C
// Note figure fig:matchingeff (Sec. "Truth matching"): truth-to-reco jet matching efficiency vs truth pT, i.e. the fraction
// of truth jets with a reco partner (truth_jet_reco_match_idx >= 0; one-to-one, truth jets in pT order, dR < 0.225).
//   left  : all truth jets vs truth jets in the acceptance (truth_jet_accept_eta), 0-90 %
//   centre: truth jets in the acceptance by pT rank in the event (leading, sub-leading, rank >= 3), 0-90 %
//   right : leading and sub-leading truth jets in the acceptance, per centrality class and 0-90 %
// Inputs : matched trees "T" of sim_match_calib.C (condor/sim/match.sh), <response_set>/matched/<sample>_scaled.root; infile
//          may be one file or a wildcard (TChain::Add). Events: is_minbias, |z_vtx| < 60 cm, centrality < 90 %.
//          Simulation has no in-situ JES factor, so the emf and leg sets have the same matching up to the 5 GeV reco cut.
// Outputs: <outdir>/matching_eff_{acceptance,rank,cent}_r03<suffix>.pdf
// Unweighted: the samples are not cross-section stitched. The efficiency is a ratio in narrow truth-pT bins, so the
// stitching changes it only through the pT shape inside a bin.
//   root -l -b -q 'note_matching_eff.C+("matched/*_scaled.root","out")'
#ifndef _NOTE_MATCHING_EFF_C_
#define _NOTE_MATCHING_EFF_C_

#include <sPhenixStyle.C>

#include <TCanvas.h>
#include <TChain.h>
#include <TGraphAsymmErrors.h>
#include <TH1D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TSystem.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>

int note_matching_eff( const std::string & infile = "matched/*_scaled.root",
                       const std::string & outdir = "plots/matching",
                       const std::string & suffix = "",
                       const long max_events = -1,
                       const std::string & status = "Simulation" )
{
    SetsPhenixStyle();
    auto * t = new TChain( "T" );
    const int n_files = t -> Add( infile.c_str() );
    if ( n_files < 1 || t -> GetEntries() < 1 )
    {
        std::cout << "note_matching_eff - cannot open " << infile << std::endl;
        return 1;
    }
    gSystem -> Exec( Form( "mkdir -p %s", outdir.c_str() ) );

    const int k_ncent = 5;  // 0 = 0-90 %
    const int k_cent_lo[k_ncent] = { 0, 0, 10, 30, 50 };
    const int k_cent_hi[k_ncent] = { 90, 10, 30, 50, 90 };
    const char * k_cent_label[k_ncent] = { "0#minus90%", "0#minus10%", "10#minus30%", "30#minus50%", "50#minus90%" };
    const int k_color[6] = { kBlack, kAzure + 2, kRed + 1, kGreen + 3, kViolet - 1, kOrange + 7 };
    const int k_marker[6] = { 20, 21, 33, 34, 22, 24 };
    const std::vector< double > k_pt_edges = { 5, 7, 9, 11, 13, 15, 17.5, 20, 22.5, 25, 30, 35, 40, 50, 60 };
    const double k_pt_lo = k_pt_edges.front();
    const double k_pt_hi = k_pt_edges.back();

    t -> SetBranchStatus( "*", 0 );
    int cent = -1;
    int is_minbias = 0;
    float zvrtx = 0;
    std::vector< float > * tpt = nullptr;
    std::vector< int > * tacc = nullptr;
    std::vector< int > * tmatch = nullptr;
    for ( const auto & n : { "cent", "is_minbias", "zvrtx", "truth_jet_pT", "truth_jet_accept_eta", "truth_jet_reco_match_idx" } )
    {
        t -> SetBranchStatus( n, 1 );
    }
    t -> SetBranchAddress( "cent", &cent );
    t -> SetBranchAddress( "is_minbias", &is_minbias );
    t -> SetBranchAddress( "zvrtx", &zvrtx );
    t -> SetBranchAddress( "truth_jet_pT", &tpt );
    t -> SetBranchAddress( "truth_jet_accept_eta", &tacc );
    t -> SetBranchAddress( "truth_jet_reco_match_idx", &tmatch );

    // numerator / denominator pairs; index: [0] all, [1] accepted, [2..4] rank 1, 2, >=3, [5..9] lead+sublead per cent class
    const int k_nset = 10;
    std::vector< TH1D * > h_den( k_nset ), h_num( k_nset );
    for ( int i = 0; i < k_nset; ++i )
    {
        h_den[i] = new TH1D( Form( "h_den_%d", i ), "", k_pt_edges.size() - 1, k_pt_edges.data() );
        h_num[i] = new TH1D( Form( "h_num_%d", i ), "", k_pt_edges.size() - 1, k_pt_edges.data() );
    }
    auto fill = [&]( int i, double pt, bool matched )
    {
        h_den[i] -> Fill( pt );
        if ( matched )
        {
            h_num[i] -> Fill( pt );
        }
    };

    const long n_entries = ( max_events > 0 ) ? std::min( max_events, (long) t -> GetEntries() ) : (long) t -> GetEntries();
    long n_used = 0;
    for ( long ie = 0; ie < n_entries; ++ie )
    {
        t -> GetEntry( ie );
        if ( !is_minbias || std::fabs( zvrtx ) >= 60.0 || cent < 0 || cent >= 90 )
        {
            continue;
        }
        ++n_used;
        std::vector< size_t > order( tpt -> size() );
        std::iota( order.begin(), order.end(), 0 );
        std::sort( order.begin(), order.end(), [&]( size_t a, size_t b ) { return tpt -> at( a ) > tpt -> at( b ); } );
        for ( size_t r = 0; r < order.size(); ++r )
        {
            const size_t j = order[r];
            const double pt = tpt -> at( j );
            const bool matched = tmatch -> at( j ) >= 0;
            const bool acc = tacc -> at( j ) != 0;
            fill( 0, pt, matched );
            if ( !acc )
            {
                continue;
            }
            fill( 1, pt, matched );
            fill( 2 + std::min( r, (size_t) 2 ), pt, matched );
            if ( r < 2 )
            {
                for ( int c = 0; c < k_ncent; ++c )
                {
                    if ( cent >= k_cent_lo[c] && cent < k_cent_hi[c] )
                    {
                        fill( 5 + c, pt, matched );
                    }
                }
            }
        }
    }
    std::cout << "note_matching_eff - " << n_files << " files, " << n_used << " of " << n_entries << " events used" << std::endl;

    auto make_eff = [&]( int i, int style )
    {
        auto * g = new TGraphAsymmErrors();
        g -> Divide( h_num[i], h_den[i], "cl=0.683 b(1,1) mode" );
        g -> SetMarkerStyle( k_marker[style] );
        g -> SetMarkerColor( k_color[style] );
        g -> SetLineColor( k_color[style] );
        return g;
    };
    auto draw_labels = [&]( double x, double y )
    {
        TLatex l;
        l.SetNDC();
        l.SetTextFont( 42 );
        l.SetTextSize( 0.045 );
        l.DrawLatex( x, y, Form( "#it{#bf{sPHENIX}} %s", status.c_str() ) );
        l.SetTextSize( 0.038 );
        l.DrawLatex( x, y - 0.05, "PYTHIA 8 + HIJING Au+Au #sqrt{s_{NN}} = 200 GeV" );
        l.DrawLatex( x, y - 0.10, "anti-#it{k}_{t} #it{R} = 0.3, #DeltaR < 0.225" );
    };
    auto draw_panel = [&]( const std::string & name, const std::vector< std::pair< int, std::string > > & sets, const std::string & extra )
    {
        auto * c = new TCanvas( Form( "c_%s", name.c_str() ), "", 500, 500 );
        auto * frame = c -> DrawFrame( k_pt_lo, 0.4, k_pt_hi, 1.25 );
        frame -> GetXaxis() -> SetTitle( "#it{p}_{T}^{truth} [GeV]" );
        frame -> GetYaxis() -> SetTitle( "Matching efficiency" );
        TLine line;
        line.SetLineStyle( 2 );
        line.SetLineColor( kGray + 2 );
        line.DrawLine( k_pt_lo, 1, k_pt_hi, 1 );
        auto * leg = new TLegend( 0.50, 0.20, 0.93, 0.22 + 0.05 * sets.size() );
        leg -> SetBorderSize( 0 );
        leg -> SetFillStyle( 0 );
        leg -> SetTextSize( 0.038 );
        int style = 0;
        for ( const auto & s : sets )
        {
            auto * g = make_eff( s.first, style++ );
            g -> Draw( "PE same" );
            leg -> AddEntry( g, s.second.c_str(), "p" );
        }
        leg -> Draw();
        draw_labels( 0.20, 0.88 );
        TLatex l;
        l.SetNDC();
        l.SetTextFont( 42 );
        l.SetTextSize( 0.038 );
        l.DrawLatex( 0.20, 0.73, extra.c_str() );
        c -> RedrawAxis();
        const std::string out = outdir + "/matching_eff_" + name + "_r03" + suffix + ".pdf";
        c -> SaveAs( out.c_str() );
        std::cout << "Wrote " << out << std::endl;
    };

    draw_panel( "acceptance", { { 0, "all truth jets" }, { 1, "|#eta^{truth}| in acceptance" } }, "0#minus90%" );
    draw_panel( "rank", { { 2, "leading" }, { 3, "sub-leading" }, { 4, "rank #geq3" } }, "0#minus90%, truth jets in acceptance" );
    std::vector< std::pair< int, std::string > > cent_sets;
    for ( int c = 1; c < k_ncent; ++c )
    {
        cent_sets.push_back( { 5 + c, k_cent_label[c] } );
    }
    cent_sets.push_back( { 5, k_cent_label[0] } );
    draw_panel( "cent", cent_sets, "leading and sub-leading, in acceptance" );

    // summary for the note text
    for ( int i : { 1, 6, 5 } )
    {
        const int b7 = h_den[i] -> FindBin( 7.5 );
        const int b20 = h_den[i] -> FindBin( 21 );
        auto eff = [&]( int b ) { return h_den[i] -> GetBinContent( b ) > 0 ? h_num[i] -> GetBinContent( b ) / h_den[i] -> GetBinContent( b ) : -1.0; };
        std::cout << "note_matching_eff - set " << i << ": eff(7-9 GeV) = " << eff( b7 ) << ", eff(20-22.5 GeV) = " << eff( b20 ) << std::endl;
    }
    return 0;
}

#endif
