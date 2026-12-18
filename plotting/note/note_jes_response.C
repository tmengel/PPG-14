// note_jes_response.C
// Note figures fig:rho_centrality_check and fig:jes_single_jet_flavor: single-jet energy scale (JES = mean of pT,reco / pT,truth)
// and resolution (JER = standard deviation / mean of the same ratio) of matched R = 0.3 jets against truth pT, for the
// rho-subtracted, EM-fraction calibrated reco jets of the embedding.
//   jes_vs_pt_cent_r03 / jer_vs_pt_cent_r03 : the four centrality classes (does the rho subtraction leave a centrality dependence?)
//   jes_vs_pt_flavor_r03 / jer_vs_pt_flavor_r03 : quark- (|PDG| 1-6) against gluon-initiated (21) truth jets, 0-10 % and 50-90 %
// Inputs : matched trees "T" of sim_match_calib.C (condor/sim/match.sh), <response_set>/matched/<sample>_scaled.root, one file or a
//          wildcard. Events: is_minbias, |z_vtx| < 60 cm, centrality < 90 %. Truth jets in the acceptance (truth_jet_accept_eta)
//          with a reco partner (truth_jet_reco_match_idx >= 0). reco_branch: jet_calib_pT (calibrated, not smeared; default) or
//          jet_pT (with the extra JER smearing of the response set). Samples without a flavor tag (truth_jet_flavor = -1) enter the
//          centrality plots only. Simulation has no in-situ factor (no 1/0.935): JES here is the simulation closure.
// Mean and standard deviation of the ratio in 0 < r < 3, not Gaussian fits; unweighted (no cross-section stitching), which
// changes the result only through the truth-pT shape inside a bin.
// Outputs: <outdir>/{jes,jer}_vs_pt_{cent,flavor}_r03<suffix>.pdf
//   root -l -b -q 'note_jes_response.C+("matched/*_scaled.root","out")'
#ifndef _NOTE_JES_RESPONSE_C_
#define _NOTE_JES_RESPONSE_C_

#include <sPhenixStyle.C>

#include <TCanvas.h>
#include <TChain.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TSystem.h>

#include <cmath>
#include <iostream>
#include <string>
#include <vector>

int note_jes_response( const std::string & infile = "matched/*_scaled.root",
                       const std::string & outdir = "plots/jes",
                       const std::string & suffix = "",
                       const long max_events = -1,
                       const std::string & reco_branch = "jet_calib_pT",
                       const std::string & status = "Simulation" )
{
    SetsPhenixStyle();
    auto * t = new TChain( "T" );
    const int n_files = t -> Add( infile.c_str() );
    if ( n_files < 1 || t -> GetEntries() < 1 )
    {
        std::cout << "note_jes_response - cannot open " << infile << std::endl;
        return 1;
    }
    gSystem -> Exec( Form( "mkdir -p %s", outdir.c_str() ) );

    const int k_ncent = 4;
    const int k_cent_lo[k_ncent] = { 0, 10, 30, 50 };
    const int k_cent_hi[k_ncent] = { 10, 30, 50, 90 };
    const char * k_cent_label[k_ncent] = { "0#minus10%", "10#minus30%", "30#minus50%", "50#minus90%" };
    const int k_color[4] = { kBlack, kAzure + 2, kRed + 1, kGreen + 3 };
    const int k_marker[4] = { 20, 21, 33, 34 };
    const std::vector< double > k_pt_edges = { 10, 12, 15, 17.5, 20, 22.5, 25, 30, 35, 40, 50, 60 };
    const int k_npt = k_pt_edges.size() - 1;

    // [centrality][flavor]: flavor 0 = all, 1 = quark, 2 = gluon
    TH2D * h_r[k_ncent][3];
    for ( int c = 0; c < k_ncent; ++c )
    {
        for ( int q = 0; q < 3; ++q )
        {
            h_r[c][q] = new TH2D( Form( "h_r_%d_%d", c, q ), ";p_{T}^{truth} [GeV];p_{T}^{reco}/p_{T}^{truth}", k_npt, k_pt_edges.data(), 300, 0, 3 );
        }
    }

    int cent = -1;
    int is_minbias = 0;
    float zvrtx = 0;
    std::vector< float > * truth_pt = nullptr;
    std::vector< int > * truth_acc = nullptr;
    std::vector< int > * truth_match = nullptr;
    std::vector< int > * truth_flavor = nullptr;
    std::vector< float > * reco_pt = nullptr;
    t -> SetBranchStatus( "*", 0 );
    for ( const char * b : { "cent", "is_minbias", "zvrtx", "truth_jet_pT", "truth_jet_accept_eta", "truth_jet_reco_match_idx", "truth_jet_flavor" } )
    {
        t -> SetBranchStatus( b, 1 );
    }
    t -> SetBranchStatus( reco_branch.c_str(), 1 );
    t -> SetBranchAddress( "cent", &cent );
    t -> SetBranchAddress( "is_minbias", &is_minbias );
    t -> SetBranchAddress( "zvrtx", &zvrtx );
    t -> SetBranchAddress( "truth_jet_pT", &truth_pt );
    t -> SetBranchAddress( "truth_jet_accept_eta", &truth_acc );
    t -> SetBranchAddress( "truth_jet_reco_match_idx", &truth_match );
    t -> SetBranchAddress( "truth_jet_flavor", &truth_flavor );
    t -> SetBranchAddress( reco_branch.c_str(), &reco_pt );

    const long n_entries = ( max_events > 0 && max_events < t -> GetEntries() ) ? max_events : t -> GetEntries();
    long n_used = 0;
    for ( long i = 0; i < n_entries; ++i )
    {
        t -> GetEntry( i );
        if ( !is_minbias || std::fabs( zvrtx ) > 60 || cent < 0 || cent >= 90 )
        {
            continue;
        }
        int c = -1;
        for ( int k = 0; k < k_ncent; ++k )
        {
            if ( cent >= k_cent_lo[k] && cent < k_cent_hi[k] )
            {
                c = k;
            }
        }
        ++n_used;
        for ( size_t j = 0; j < truth_pt -> size(); ++j )
        {
            const int m = truth_match -> at( j );
            if ( !truth_acc -> at( j ) || m < 0 || m >= (int) reco_pt -> size() )
            {
                continue;
            }
            const float pt = truth_pt -> at( j );
            const float r = reco_pt -> at( m ) / pt;
            h_r[c][0] -> Fill( pt, r );
            const int fl = std::abs( truth_flavor -> at( j ) );
            if ( fl >= 1 && fl <= 6 )
            {
                h_r[c][1] -> Fill( pt, r );
            }
            else if ( fl == 21 )
            {
                h_r[c][2] -> Fill( pt, r );
            }
        }
    }
    std::cout << "note_jes_response - " << n_used << " events used of " << n_entries << " read" << std::endl;

    // mode 0: JES (mean), 1: JER (sigma / mean)
    auto make_graph = [&]( TH2D * h, int mode ) -> TGraphErrors *
    {
        auto * g = new TGraphErrors();
        for ( int b = 1; b <= h -> GetNbinsX(); ++b )
        {
            auto * p = h -> ProjectionY( Form( "%s_py%d", h -> GetName(), b ), b, b );
            if ( p -> GetEntries() < 20 )
            {
                delete p;
                continue;
            }
            const double m = p -> GetMean();
            const double s = p -> GetStdDev();
            const int n = g -> GetN();
            if ( mode == 0 )
            {
                g -> SetPoint( n, h -> GetXaxis() -> GetBinCenter( b ), m );
                g -> SetPointError( n, 0, p -> GetMeanError() );
            }
            else
            {
                g -> SetPoint( n, h -> GetXaxis() -> GetBinCenter( b ), s / m );
                g -> SetPointError( n, 0, p -> GetStdDevError() / m );
            }
            delete p;
        }
        return g;
    };
    auto draw_labels = [&]( double x, double y, const char * extra )
    {
        TLatex l;
        l.SetNDC();
        l.SetTextFont( 42 );
        l.SetTextSize( 0.05 );
        l.DrawLatex( x, y, Form( "#it{#bf{sPHENIX}} %s", status.c_str() ) );
        l.SetTextSize( 0.04 );
        l.DrawLatex( x, y - 0.05, "PYTHIA 8 + HIJING Au+Au #sqrt{s_{NN}} = 200 GeV" );
        l.DrawLatex( x, y - 0.10, "anti-#it{k}_{t} #it{R} = 0.3, |#eta^{jet}| < 0.7, #rho subtraction" );
        if ( extra )
        {
            l.DrawLatex( x, y - 0.15, extra );
        }
    };
    auto draw_one = [&]( const std::vector< TGraphErrors * > & g, const std::vector< std::string > & lab, const std::vector< int > & col,
                         const std::vector< int > & mrk, int mode, const std::string & name, const char * extra )
    {
        auto * cv = new TCanvas( Form( "c_%s", name.c_str() ), "", 500, 500 );
        auto * frame = mode == 0 ? cv -> DrawFrame( 10, 0.7, 60, 1.45 ) : cv -> DrawFrame( 10, 0, 60, 0.8 );
        frame -> GetXaxis() -> SetTitle( "p_{T}^{truth} [GeV]" );
        frame -> GetYaxis() -> SetTitle( mode == 0 ? "#LTp_{T}^{reco}/p_{T}^{truth}#GT" : "#sigma/#mu of p_{T}^{reco}/p_{T}^{truth}" );
        frame -> GetXaxis() -> SetNdivisions( 505 );
        if ( mode == 0 )
        {
            TLine line;
            line.SetLineStyle( 2 );
            line.SetLineColor( kGray + 2 );
            line.DrawLine( 10, 1, 60, 1 );
        }
        auto * leg = new TLegend( 0.55, 0.52, 0.93, 0.52 + 0.05 * g.size() );
        leg -> SetBorderSize( 0 );
        leg -> SetFillStyle( 0 );
        leg -> SetTextSize( 0.035 );
        for ( size_t i = 0; i < g.size(); ++i )
        {
            g[i] -> SetMarkerStyle( mrk[i] );
            g[i] -> SetMarkerColor( col[i] );
            g[i] -> SetLineColor( col[i] );
            if ( g[i] -> GetN() > 0 )
            {
                g[i] -> Draw( "P same" );
                leg -> AddEntry( g[i], lab[i].c_str(), "p" );
            }
        }
        leg -> Draw();
        draw_labels( 0.20, 0.88, extra );
        cv -> RedrawAxis();
        const std::string out = outdir + "/" + name + suffix + ".pdf";
        cv -> SaveAs( out.c_str() );
        std::cout << "Wrote " << out << std::endl;
    };

    for ( int mode = 0; mode < 2; ++mode )
    {
        const std::string what = mode == 0 ? "jes" : "jer";
        std::vector< TGraphErrors * > g;
        std::vector< std::string > lab;
        for ( int c = 0; c < k_ncent; ++c )
        {
            g.push_back( make_graph( h_r[c][0], mode ) );
            lab.push_back( k_cent_label[c] );
        }
        draw_one( g, lab, { k_color[0], k_color[1], k_color[2], k_color[3] }, { k_marker[0], k_marker[1], k_marker[2], k_marker[3] }, mode,
                  what + "_vs_pt_cent_r03", nullptr );

        std::vector< TGraphErrors * > gf;
        std::vector< std::string > labf;
        for ( const int c : { 0, 3 } )
        {
            gf.push_back( make_graph( h_r[c][1], mode ) );
            labf.push_back( std::string( "quark, " ) + k_cent_label[c] );
            gf.push_back( make_graph( h_r[c][2], mode ) );
            labf.push_back( std::string( "gluon, " ) + k_cent_label[c] );
        }
        draw_one( gf, labf, { kAzure + 2, kRed + 1, kAzure + 2, kRed + 1 }, { 20, 21, 24, 25 }, mode, what + "_vs_pt_flavor_r03",
                  "truth-jet flavor from PYTHIA" );
    }
    return 0;
}

#endif
