#ifndef _CONSTITUENT_CUT_ANA_V1_C_
#define _CONSTITUENT_CUT_ANA_V1_C_
// constituent_cut_ana_v1.C (2026-12-29): analysis of the constituent-cut feasibility look (slides/.../final_v2/constituent_cut_v1).
// Question: does a jet-level requirement separate real jets from underlying-event (UE) fluctuation jets at reco pT 8.4-25 GeV well enough
// to be worth a full pass? Only jet-level variables exist in the stored trees (no tower arrays): f_EM, f_IH, f_OH, max layer fraction, m / pT.
// Inputs (sums made with hadd)
//   simfile   constituent_cut_sim_v1.C fills of the 13 embedded samples (sample weights inside)
//   datafile  constituent_cut_tree_v1.C on data (every 30th anatree_v5 file)
//   mbfile    constituent_cut_tree_v1.C on the minimum-bias HIJING trees (unscaled towers, no smearing)
// Definitions
//   real      reco jet whose truth partner has pT >= 7 GeV; UE-like = no truth partner or partner pT < 7 GeV
//   cut       one-sided on one variable, keep var >= x (dir +) or var <= x (dir -); jet working point = the tightest bin edge with
//             real-jet efficiency >= 95 / 90 / 80 % in that class and reco bin; rejection = fraction of UE-like jets removed
//   pair WP   tightest grid threshold (0.05 steps; m / pT 0.075) with the response Fill yield kept >= 95 / 90 / 80 %, cut on jets below
//             the leading cut (mode 0) or on all jets (mode 1); fake share = (Fake + FakeMiss) / (Fill + Fake + FakeMiss)
//   n_eff     (sum w)^2 / sum w^2 of the simulated jets entering a number
// Outputs (outdir): constituent_cut_ana_v1.txt (tables), PDFs.
//   root -l -b -q 'constituent_cut_ana_v1.C+("sim.root","data.root","mb.root","binning_AA.config","outdir")'

#include <sPhenixStyle.C>
#include <read_binning.h>

#include <TCanvas.h>
#include <TFile.h>
#include <TGraph.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TH3D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TSystem.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

int constituent_cut_ana_v1( const std::string & simfile  = "sim.root",
                            const std::string & datafile = "data.root",
                            const std::string & mbfile   = "mb.root",
                            const std::string & config   = "binning_AA.config",
                            const std::string & outdir   = "constituent_cut_v1" )
{
    SetsPhenixStyle();
    gStyle -> SetOptStat( 0 );
    read_binning rb( config.c_str() );
    float ipt[ 64 ]; rb.get_pt_bins( ipt );
    auto * fs = TFile::Open( simfile.c_str() ), * fd = TFile::Open( datafile.c_str() ), * fm = TFile::Open( mbfile.c_str() );
    if ( !fs || fs -> IsZombie() || !fd || fd -> IsZombie() || !fm || fm -> IsZombie() ) { std::cout << "ERROR: cannot open the inputs" << std::endl; return 1; }
    gSystem -> Exec( Form( "mkdir -p %s", outdir.c_str() ) );
    std::ofstream tab( outdir + "/constituent_cut_ana_v1.txt" );

    const int ncls = 4, nvar = 5, nthr = 21, ncfg = nvar * 2 * nthr + 1, nocut = ncfg - 1;
    const char * cname[ ncls ] = { "0-10%", "10-30%", "30-50%", "50-90%" };
    const char * vname[ nvar ] = { "f_EM", "f_IH", "f_OH", "maxfrac", "m/pT" };
    const char * vtit[ nvar ] = { "f_{EM}", "f_{IH}", "f_{OH}", "max layer fraction", "m / p_{T}" };
    const char * vfile[ nvar ] = { "fem", "fih", "foh", "maxfrac", "mass" };
    auto thr = [&]( int v, int k ) { return v < 4 ? 0.05 * k : -0.5 + 0.075 * k; };
    const std::vector< int > jbins = { 1, 2, 3, 4, 5, 6 };   // reco bins 8.4-10.1 ... 20.9-25 GeV
    const std::vector< int > pbins = { 1, 3, 5 };            // bins shown in the figures
    const double targ[ 3 ] = { 0.95, 0.90, 0.80 };
    auto binlab = [&]( int ib ) { return std::string( Form( "%.1f-%.1f GeV", ipt[ ib ], ipt[ ib + 1 ] ) ); };

    // ---------------- jet level (embedded simulation) ----------------
    auto proj = [&]( TH3D * h, int ib, int tlo, int thi, const char * nm )
    {
        auto * p = h -> ProjectionX( nm, tlo, thi, ib + 1, ib + 1, "e" ); p -> SetDirectory( nullptr ); return p;
    };
    auto neff = []( TH1D * h ) { double s = 0, s2 = 0; for ( int i = 0; i <= h -> GetNbinsX() + 1; ++i ) { s += h -> GetBinContent( i ); s2 += std::pow( h -> GetBinError( i ), 2 ); } return s2 > 0 ? s * s / s2 : 0.; };
    struct WP { int dir = 0; double x = 0, eff = 0, rej = 0; };
    // scan the bin edges of real / ue for the tightest cut with eff >= t; dir 0 keep >= x, 1 keep <= x
    auto find_wp = []( TH1D * r, TH1D * u, double t, int dir )
    {
        WP w; w.dir = dir; const int n = r -> GetNbinsX();
        const double rt = r -> Integral( 0, n + 1 ), ut = u -> Integral( 0, n + 1 );
        if ( rt <= 0 || ut <= 0 ) return w;
        w.eff = 1; w.rej = 0; w.x = dir == 0 ? r -> GetXaxis() -> GetXmin() : r -> GetXaxis() -> GetXmax();
        for ( int i = 1; i <= n; ++i )
        {
            const int j = dir == 0 ? i : n + 1 - i;   // cut edge
            const double er = dir == 0 ? r -> Integral( j, n + 1 ) / rt : r -> Integral( 0, j ) / rt;
            const double eu = dir == 0 ? u -> Integral( j, n + 1 ) / ut : u -> Integral( 0, j ) / ut;
            if ( er < t ) break;
            w.eff = er; w.rej = 1 - eu; w.x = dir == 0 ? r -> GetXaxis() -> GetBinLowEdge( j ) : r -> GetXaxis() -> GetBinUpEdge( j );
        }
        return w;
    };
    auto roc = []( TH1D * r, TH1D * u, int dir )
    {
        auto * g = new TGraph(); const int n = r -> GetNbinsX();
        const double rt = r -> Integral( 0, n + 1 ), ut = u -> Integral( 0, n + 1 );
        for ( int i = 1; i <= n; ++i )
        {
            const int j = dir == 0 ? i : n + 1 - i;
            const double er = dir == 0 ? r -> Integral( j, n + 1 ) / rt : r -> Integral( 0, j ) / rt;
            const double eu = dir == 0 ? u -> Integral( j, n + 1 ) / ut : u -> Integral( 0, j ) / ut;
            g -> SetPoint( g -> GetN(), er, 1 - eu );
        }
        g -> SetPoint( g -> GetN(), 0, 1 );
        return g;
    };
    // best direction at 90 % per (class, bin, variable); table of all working points
    std::array< std::array< std::array< WP, 3 >, nvar >, 64 > wpcb[ ncls ];
    tab << "# Jet level, embedded simulation. real = truth partner >= 7 GeV, UE-like = unmatched or partner < 7 GeV.\n"
        << "# per class, reco bin, variable: n_eff (real / UE-like), UE-like share of the jets, and for eff >= 95 / 90 / 80 %: cut (dir x) and UE-like rejection\n";
    for ( int c = 0; c < ncls; ++c )
    {
        for ( const auto & ib : jbins )
        {
            for ( int v = 0; v < nvar; ++v )
            {
                auto * h = (TH3D *) fs -> Get( Form( "h_jet_c%d_v%d", c, v ) );
                if ( !h ) { std::cout << "ERROR: no h_jet_c" << c << "_v" << v << std::endl; return 1; }
                auto * r = proj( h, ib, 10, 51, "r_tmp" ), * u = proj( h, ib, 1, 9, "u_tmp" );
                const double nr = neff( r ), nu = neff( u ), sh = u -> Integral( 0, -1 ) / ( u -> Integral( 0, -1 ) + r -> Integral( 0, -1 ) );
                std::ostringstream line;
                line << Form( "%-7s %-14s %-8s neff %8.0f / %8.0f  UE share %.3f |", cname[ c ], binlab( ib ).c_str(), vname[ v ], nr, nu, sh );
                const WP a90 = find_wp( r, u, 0.90, 0 ), b90 = find_wp( r, u, 0.90, 1 );
                const int dir = a90.rej >= b90.rej ? 0 : 1;
                for ( int t = 0; t < 3; ++t )
                {
                    wpcb[ c ][ ib ][ v ][ t ] = find_wp( r, u, targ[ t ], dir );
                    const auto & w = wpcb[ c ][ ib ][ v ][ t ];
                    line << Form( " %s%6.3f eff %.3f rej %.3f |", dir == 0 ? ">=" : "<=", w.x, w.eff, w.rej );
                }
                tab << line.str() << "\n";
                delete r; delete u;
            }
        }
    }
    tab << "\n";

    // ---------------- figure helpers ----------------
    const int col[ 6 ] = { kBlack, kAzure + 2, kRed + 1, kGreen + 3, kViolet - 1, kOrange + 7 };
    auto grid = [&]( const char * nm, int nx, int ny, int w, int hgt )
    {
        auto * cv = new TCanvas( nm, nm, w, hgt );
        cv -> Divide( nx, ny, 0.001, 0.001 );
        for ( int i = 1; i <= nx * ny; ++i )
        {
            auto * p = cv -> cd( i );
            p -> SetLeftMargin( 0.15 ); p -> SetRightMargin( 0.03 ); p -> SetTopMargin( 0.05 ); p -> SetBottomMargin( 0.15 );
        }
        return cv;
    };
    TLatex lt; lt.SetNDC(); lt.SetTextFont( 42 );
    auto label = [&]( const char * status, double x, double y, double s, const std::string & extra )
    {
        lt.SetTextSize( s ); lt.DrawLatex( x, y, Form( "#it{#bf{sPHENIX}} %s", status ) );
        lt.SetTextSize( 0.8 * s ); lt.DrawLatex( x, y - 1.15 * s, "Au+Au #sqrt{s_{NN}} = 200 GeV, anti-k_{t} R = 0.3" );
        if ( !extra.empty() ) lt.DrawLatex( x, y - 2.3 * s, extra.c_str() );
    };
    auto save = [&]( TCanvas * cv, const std::string & nm ) { const std::string p = outdir + "/" + nm + ".pdf"; cv -> SaveAs( p.c_str() ); std::cout << "Wrote " << p << std::endl; delete cv; };
    auto norm = []( TH1D * h ) { const double s = h -> Integral(); if ( s > 0 ) h -> Scale( 1.0 / s ); return h; };
    auto frame = [&]( TH1D * h, double ymax, const char * xt, const char * yt )
    {
        h -> SetMaximum( ymax ); h -> SetMinimum( 0 );
        h -> GetXaxis() -> SetTitle( xt ); h -> GetYaxis() -> SetTitle( yt );
        h -> GetXaxis() -> SetTitleSize( 0.065 ); h -> GetYaxis() -> SetTitleSize( 0.065 ); h -> GetXaxis() -> SetLabelSize( 0.055 ); h -> GetYaxis() -> SetLabelSize( 0.055 );
        h -> GetXaxis() -> SetTitleOffset( 1.0 ); h -> GetYaxis() -> SetTitleOffset( 1.15 ); h -> GetXaxis() -> SetNdivisions( 505 ); h -> GetYaxis() -> SetNdivisions( 505 );
    };
    const double xr[ nvar ][ 2 ] = { { -0.1, 1.1 }, { -0.1, 1.1 }, { -0.3, 1.1 }, { 0.2, 1.1 }, { -0.25, 0.45 } };

    // ---------------- (1) + (2a): distributions, real vs UE-like, MB HIJING, MB data ----------------
    for ( int v = 0; v < nvar; ++v )
    {
        auto * cv = grid( Form( "c_dist_%s", vfile[ v ] ), 3, 4, 1200, 1500 );
        for ( int c = 0; c < ncls; ++c )
        {
            auto * h = (TH3D *) fs -> Get( Form( "h_jet_c%d_v%d", c, v ) );
            auto * hm = (TH2D *) fm -> Get( Form( "h_mb_c%d_v%d", c, v ) ), * hd = (TH2D *) fd -> Get( Form( "h_mb_c%d_v%d", c, v ) );
            for ( size_t j = 0; j < pbins.size(); ++j )
            {
                const int ib = pbins[ j ];
                cv -> cd( c * 3 + j + 1 );
                const int rb2 = v < 4 ? 2 : 1;
                auto * r = proj( h, ib, 10, 51, Form( "dr_%d_%d_%d", v, c, ib ) ); r -> Rebin( rb2 ); norm( r );
                auto * u = proj( h, ib, 1, 9, Form( "du_%d_%d_%d", v, c, ib ) ); u -> Rebin( rb2 ); norm( u );
                auto * m = hm -> ProjectionX( Form( "dm_%d_%d_%d", v, c, ib ), ib + 1, ib + 1, "e" ); m -> Rebin( rb2 ); norm( m );
                auto * d = hd -> ProjectionX( Form( "dd_%d_%d_%d", v, c, ib ), ib + 1, ib + 1, "e" ); d -> Rebin( rb2 ); norm( d );
                const double ymax = ( c == 0 ? 2.1 : 1.45 ) * std::max( { r -> GetMaximum(), u -> GetMaximum(), m -> GetMaximum(), d -> GetMaximum() } );
                r -> GetXaxis() -> SetRangeUser( xr[ v ][ 0 ], xr[ v ][ 1 ] );
                frame( r, ymax, vtit[ v ], "Probability" );
                r -> SetLineColor( kAzure + 2 ); r -> SetLineWidth( 2 ); r -> SetMarkerSize( 0 );
                u -> SetLineColor( kRed + 1 ); u -> SetFillColorAlpha( kRed + 1, 0.25 ); u -> SetLineWidth( 2 ); u -> SetMarkerSize( 0 );
                m -> SetLineColor( kGreen + 3 ); m -> SetLineStyle( 2 ); m -> SetLineWidth( 2 ); m -> SetMarkerSize( 0 );
                d -> SetMarkerStyle( 20 ); d -> SetMarkerSize( 0.7 ); d -> SetMarkerColor( kBlack ); d -> SetLineColor( kBlack );
                r -> Draw( "hist" ); u -> Draw( "hist same" ); m -> Draw( "hist same" ); d -> Draw( "pe same" ); r -> Draw( "hist same" );
                lt.SetTextSize( 0.06 ); lt.DrawLatex( 0.19, 0.87, Form( "%s, %s", cname[ c ], binlab( ib ).c_str() ) );
                if ( c == 0 && j == 0 )
                {
                    lt.SetTextSize( 0.06 ); lt.DrawLatex( 0.19, 0.80, "#it{#bf{sPHENIX}} Internal" );
                    lt.SetTextSize( 0.05 ); lt.DrawLatex( 0.19, 0.74, "Au+Au 200 GeV, R = 0.3" );
                }
                if ( c == 0 && j == 1 )
                {
                    auto * lg = new TLegend( 0.17, 0.56, 0.62, 0.84 ); lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextSize( 0.048 );
                    lg -> AddEntry( r, "emb. sim: real (truth #geq 7 GeV)", "l" ); lg -> AddEntry( u, "emb. sim: UE-like", "f" );
                    lg -> AddEntry( m, "MB HIJING, all jets", "l" ); lg -> AddEntry( d, "data MB, all jets", "pe" ); lg -> Draw();
                }
            }
        }
        save( cv, Form( "dist_%s", vfile[ v ] ) );
    }

    // ---------------- (1) ROC curves ----------------
    {
        auto * cv = grid( "c_roc", 3, 4, 1200, 1500 );
        for ( int c = 0; c < ncls; ++c )
        {
            for ( size_t j = 0; j < pbins.size(); ++j )
            {
                const int ib = pbins[ j ];
                cv -> cd( c * 3 + j + 1 );
                auto * fr = new TH1D( Form( "fr_roc_%d_%d", c, ib ), "", 10, 0.5, 1.0 );
                frame( fr, 1.7, "real-jet efficiency", "UE-like rejection" ); fr -> Draw( "axis" );
                auto * lg = ( c == 0 && j == 0 ) ? new TLegend( 0.18, 0.63, 0.95, 0.84 ) : nullptr;
                if ( lg ) lg -> SetNColumns( 2 );
                TLine l1; l1.SetLineStyle( 3 ); l1.SetLineColor( kGray + 1 ); l1.DrawLine( 0.5, 1.0, 1.0, 1.0 );
                for ( int v = 0; v < nvar; ++v )
                {
                    auto * h = (TH3D *) fs -> Get( Form( "h_jet_c%d_v%d", c, v ) );
                    auto * r = proj( h, ib, 10, 51, "rr" ), * u = proj( h, ib, 1, 9, "ru" );
                    auto * g = roc( r, u, wpcb[ c ][ ib ][ v ][ 1 ].dir );
                    g -> SetLineColor( col[ v ] ); g -> SetLineWidth( 2 ); g -> Draw( "l same" );
                    if ( lg ) lg -> AddEntry( g, Form( "%s %s", vtit[ v ], wpcb[ c ][ ib ][ v ][ 1 ].dir == 0 ? "#geq x" : "#leq x" ), "l" );
                    delete r; delete u;
                }
                TLine ln; ln.SetLineStyle( 2 ); ln.SetLineColor( kGray + 2 ); ln.DrawLine( 0.5, 0.5, 1.0, 0.0 );
                lt.SetTextSize( 0.06 ); lt.DrawLatex( 0.19, 0.87, Form( "%s, %s", cname[ c ], binlab( ib ).c_str() ) );
                if ( lg ) { lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextSize( 0.045 ); lg -> Draw(); }
                if ( c == 0 && j == 1 ) { lt.SetTextSize( 0.06 ); lt.DrawLatex( 0.19, 0.79, "#it{#bf{sPHENIX}} Simulation" ); lt.SetTextSize( 0.05 ); lt.DrawLatex( 0.19, 0.72, "PYTHIA 8 #oplus HIJING, R = 0.3" ); }
            }
        }
        save( cv, "roc" );
    }

    // ---------------- (1) passing fraction of the 90 % working point vs truth partner pT, at fixed reco pT ----------------
    {
        auto * cv = grid( "c_vs_truth", 2, 2, 1000, 1000 );
        tab << "# Fraction passing the 90 % working point of the best variable vs truth partner pT (unmatched at -1.5)\n";
        for ( int c = 0; c < ncls; ++c )
        {
            cv -> cd( c + 1 );
            auto * fr = new TH1D( Form( "fr_vt_%d", c ), "", 10, -2, 30 );
            frame( fr, 1.6, "truth partner p_{T} [GeV]", "fraction passing the cut" ); fr -> Draw( "axis" );
            fr -> GetXaxis() -> SetTitleSize( 0.055 ); fr -> GetYaxis() -> SetTitleSize( 0.055 );
            auto * lg = new TLegend( 0.42, 0.17, 0.97, 0.38 ); lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextSize( 0.038 );
            const char * vshort[ 5 ] = { "f_{EM}", "f_{IH}", "f_{OH}", "f_{max}", "m/p_{T}" };
            for ( size_t j = 0; j < pbins.size(); ++j )
            {
                const int ib = pbins[ j ];
                int vb = 0; for ( int v = 1; v < nvar; ++v ) if ( wpcb[ c ][ ib ][ v ][ 1 ].rej > wpcb[ c ][ ib ][ vb ][ 1 ].rej ) vb = v;
                const auto & w = wpcb[ c ][ ib ][ vb ][ 1 ];
                auto * h = (TH3D *) fs -> Get( Form( "h_jet_c%d_v%d", c, vb ) );
                auto * g = new TGraphErrors();
                tab << Form( "%-7s %-14s %s %s %.3f:", cname[ c ], binlab( ib ).c_str(), vname[ vb ], w.dir == 0 ? ">=" : "<=", w.x );
                for ( int tb = 1; tb <= 31; tb += 2 )   // tb 1: unmatched; then 2 GeV bins from 0 GeV
                {
                    const int t2 = tb == 1 ? 1 : tb + 1;
                    auto * p = h -> ProjectionX( "pv", tb, t2, ib + 1, ib + 1, "e" );
                    const int xb = p -> GetXaxis() -> FindBin( w.x + 1e-6 );
                    double ea = 0, eb = 0;
                    const double tot = p -> IntegralAndError( 0, p -> GetNbinsX() + 1, eb );
                    const double pass = w.dir == 0 ? p -> IntegralAndError( xb, p -> GetNbinsX() + 1, ea ) : p -> IntegralAndError( 0, xb - 1, ea );
                    const double ne = neff( p );
                    if ( tot > 0 && ne > 5 )
                    {
                        const double fpass = pass / tot, x = tb == 1 ? -1.5 : h -> GetYaxis() -> GetBinLowEdge( tb ) + 1.0;
                        g -> SetPoint( g -> GetN(), x, fpass ); g -> SetPointError( g -> GetN() - 1, 0, std::sqrt( std::max( 0., fpass * ( 1 - fpass ) / ne ) ) );
                        tab << Form( " [%.0f] %.2f", x, fpass );
                    }
                    delete p;
                }
                tab << "\n";
                g -> SetMarkerStyle( 20 + j ); g -> SetMarkerColor( col[ j ] ); g -> SetLineColor( col[ j ] ); g -> SetMarkerSize( 0.9 ); g -> Draw( "pe same" );
                lg -> AddEntry( g, Form( "%s: %s %s %.2f", binlab( ib ).c_str(), vshort[ vb ], w.dir == 0 ? "#geq" : "#leq", w.x ), "pe" );
                fr -> SetMaximum( 1.6 );
            }
            TLine ln; ln.SetLineStyle( 2 ); ln.SetLineColor( kGray + 2 ); ln.DrawLine( 7, 0, 7, 1.1 );
            TLine l1; l1.SetLineStyle( 3 ); l1.SetLineColor( kGray + 1 ); l1.DrawLine( -2, 1.0, 30, 1.0 );
            lg -> Draw();
            lt.SetTextSize( 0.05 ); lt.DrawLatex( 0.19, 0.88, cname[ c ] );
            lt.SetTextSize( 0.04 ); lt.DrawLatex( 0.19, 0.76, "90% eff. cut; unmatched at -1.5" );
            if ( c == 0 ) { lt.SetTextSize( 0.05 ); lt.DrawLatex( 0.45, 0.88, "#it{#bf{sPHENIX}} Simulation" ); lt.SetTextSize( 0.04 ); lt.DrawLatex( 0.45, 0.83, "PYTHIA 8 #oplus HIJING, R = 0.3" ); }
        }
        save( cv, "pass_vs_truth" );
        tab << "\n";
    }

    // ---------------- (2b): sub-leading jets of the analysis pairs, data vs simulation ----------------
    for ( int v = 0; v < nvar; ++v )
    {
        auto * cv = grid( Form( "c_sub_%s", vfile[ v ] ), 2, 4, 1000, 1500 );
        for ( int c = 0; c < ncls; ++c )
        {
            auto * hs = (TH3D *) fs -> Get( Form( "h_sub_c%d_v%d", c, v ) ), * hd = (TH3D *) fd -> Get( Form( "h_sub_c%d_v%d", c, v ) );
            for ( int reg = 0; reg < 2; ++reg )
            {
                cv -> cd( c * 2 + reg + 1 );
                auto * sr = hs -> ProjectionX( Form( "sr_%d_%d_%d", v, c, reg ), 2, 7, 2 * reg + 1, 2 * reg + 1, "e" );   // l2 8.4-25 GeV, truth >= 7
                auto * su = hs -> ProjectionX( Form( "su_%d_%d_%d", v, c, reg ), 2, 7, 2 * reg + 2, 2 * reg + 2, "e" );
                auto * dd = hd -> ProjectionX( Form( "sd_%d_%d_%d", v, c, reg ), 2, 7, reg + 1, reg + 1, "e" );
                if ( v < 4 ) { sr -> Rebin( 2 ); su -> Rebin( 2 ); dd -> Rebin( 2 ); }
                auto * st = (TH1D *) sr -> Clone( Form( "st_%d_%d_%d", v, c, reg ) ); st -> Add( su );
                const double sn = st -> Integral(); const double nd = dd -> Integral();
                if ( sn > 0 ) { st -> Scale( 1 / sn ); su -> Scale( 1 / sn ); }
                if ( nd > 0 ) dd -> Scale( 1 / nd );
                double dmax = 0;
                for ( int b = 1; b <= dd -> GetNbinsX(); ++b ) dmax = std::max( dmax, dd -> GetBinContent( b ) + ( dd -> GetBinContent( b ) > 0 ? dd -> GetBinError( b ) : 0 ) );
                const double ymax = ( c == 0 ? 2.0 : 1.6 ) * std::max( st -> GetMaximum(), dmax );
                st -> GetXaxis() -> SetRangeUser( xr[ v ][ 0 ], xr[ v ][ 1 ] );
                frame( st, ymax, vtit[ v ], "Probability" );
                st -> SetLineColor( kAzure + 2 ); st -> SetLineWidth( 2 ); st -> SetMarkerSize( 0 );
                su -> SetLineColor( kRed + 1 ); su -> SetFillColorAlpha( kRed + 1, 0.25 ); su -> SetMarkerSize( 0 );
                dd -> SetMarkerStyle( 20 ); dd -> SetMarkerSize( 0.7 ); dd -> SetMarkerColor( kBlack ); dd -> SetLineColor( kBlack );
                st -> Draw( "hist" ); su -> Draw( "hist same" ); dd -> Draw( "pe same" );
                lt.SetTextSize( 0.055 );
                lt.DrawLatex( 0.19, 0.87, Form( "%s, %s, p_{T,2} 8.4-25 GeV", cname[ c ], reg == 0 ? "|#Delta#phi| #geq 7#pi/8" : "0.8 #leq |#Delta#phi| #leq 2.5" ) );
                lt.SetTextSize( 0.045 ); lt.DrawLatex( 0.19, 0.81, Form( "data pairs %.0f", nd ) );
                if ( c == 0 && reg == 0 ) { lt.SetTextSize( 0.055 ); lt.DrawLatex( 0.19, 0.74, "#it{#bf{sPHENIX}} Internal" ); }
                if ( c == 0 && reg == 1 )
                {
                    auto * lg = new TLegend( 0.18, 0.56, 0.70, 0.79 ); lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextSize( 0.045 );
                    lg -> AddEntry( dd, "data, sub-leading jet", "pe" ); lg -> AddEntry( st, "emb. sim, all", "l" ); lg -> AddEntry( su, "emb. sim, UE-like part", "f" ); lg -> Draw();
                }
            }
        }
        save( cv, Form( "sub_%s", vfile[ v ] ) );
    }

    // ---------------- (3): pair yields under the cuts; MB jet rates ----------------
    tab << "# Pair level. q = grid cut; Fill kept = response Fill yield with cut / without; fake share (Fake + FakeMiss) / all response pairs;\n"
        << "# sim W / SB kept = data-like window / sideband pair yield kept (simulation); data W / SB kept = the same in data;\n"
        << "# UE-like share of the sim data-like window pairs (category 5); MB jet rate kept above 8.4 / 14.5 GeV (data, MB HIJING).\n";
    auto cell = []( TH3D * h, int q, int mode, int cat ) { return h -> GetBinContent( q + 1, mode + 1, cat + 1 ); };
    struct PairRow { double fill, fake, ws, sbs, wd, sbd, uesh, rd8, rm8, rd14, rm14; };
    auto pairrow = [&]( int c, int q, int mode )
    {
        auto * hp = (TH3D *) fs -> Get( Form( "h_pair_c%d", c ) ), * hdp = (TH3D *) fd -> Get( Form( "h_pair_c%d", c ) );
        auto * hrd = (TH2D *) fd -> Get( Form( "h_rate_c%d", c ) ), * hrm = (TH2D *) fm -> Get( Form( "h_rate_c%d", c ) );
        const int m0 = q == nocut ? 0 : mode;
        PairRow p;
        const double f0 = cell( hp, nocut, 0, 0 ), f = cell( hp, q, m0, 0 ), fk = cell( hp, q, m0, 1 ) + cell( hp, q, m0, 2 );
        p.fill = f0 > 0 ? f / f0 : 0; p.fake = ( f + fk ) > 0 ? fk / ( f + fk ) : 0;
        const double w0 = cell( hp, nocut, 0, 3 ) + cell( hp, nocut, 0, 4 ) + cell( hp, nocut, 0, 5 ), w = cell( hp, q, m0, 3 ) + cell( hp, q, m0, 4 ) + cell( hp, q, m0, 5 );
        p.ws = w0 > 0 ? w / w0 : 0; p.uesh = w > 0 ? cell( hp, q, m0, 5 ) / w : 0;
        p.sbs = cell( hp, nocut, 0, 6 ) > 0 ? cell( hp, q, m0, 6 ) / cell( hp, nocut, 0, 6 ) : 0;
        p.wd = cell( hdp, nocut, 0, 0 ) > 0 ? cell( hdp, q, m0, 0 ) / cell( hdp, nocut, 0, 0 ) : 0;
        p.sbd = cell( hdp, nocut, 0, 1 ) > 0 ? cell( hdp, q, m0, 1 ) / cell( hdp, nocut, 0, 1 ) : 0;
        auto rk = [&]( TH2D * h, int r ) { const double b = h -> GetBinContent( nocut + 1, r + 1 ); return b > 0 ? h -> GetBinContent( q + 1, r + 1 ) / b : 0; };
        p.rd8 = rk( hrd, 0 ); p.rm8 = rk( hrm, 0 ); p.rd14 = rk( hrd, 3 ); p.rm14 = rk( hrm, 3 );
        return p;
    };
    auto prow = [&]( const PairRow & p ) { return std::string( Form( "Fill kept %.3f fake %.3f | sim W %.3f SB %.3f | data W %.3f SB %.3f | UE-like %.3f | MB rate >8.4 data %.3f sim %.3f, >14.5 data %.3f sim %.3f",
                                                              p.fill, p.fake, p.ws, p.sbs, p.wd, p.sbd, p.uesh, p.rd8, p.rm8, p.rd14, p.rm14 ) ); };
    for ( int c = 0; c < ncls; ++c )
    {
        auto * hp = (TH3D *) fs -> Get( Form( "h_pair_c%d", c ) ), * hdp = (TH3D *) fd -> Get( Form( "h_pair_c%d", c ) );
        auto * hrd = (TH2D *) fd -> Get( Form( "h_rate_c%d", c ) );
        tab << Form( "%-7s no cut: response Fill %.4g Fake %.4g FakeMiss %.4g; data window %.0f sideband %.0f pairs; data MB jets > 8.4 GeV %.0f | %s\n", cname[ c ],
                     cell( hp, nocut, 0, 0 ), cell( hp, nocut, 0, 1 ), cell( hp, nocut, 0, 2 ), cell( hdp, nocut, 0, 0 ), cell( hdp, nocut, 0, 1 ),
                     hrd -> GetBinContent( nocut + 1, 1 ), prow( pairrow( c, nocut, 0 ) ).c_str() );
        for ( int mode = 0; mode < 2; ++mode )
        {
            for ( int v = 0; v < nvar; ++v )
            {
                for ( int d = 0; d < 2; ++d )
                {
                    for ( int t = 0; t < 3; ++t )
                    {
                        // tightest threshold keeping Fill >= target: dir + -> largest k, dir - -> smallest k
                        int best = -1;
                        for ( int kk = 0; kk < nthr; ++kk )
                        {
                            const int k = d == 0 ? kk : nthr - 1 - kk, q = v * 2 * nthr + d * nthr + k;
                            if ( pairrow( c, q, mode ).fill >= targ[ t ] ) best = q;
                        }
                        if ( best < 0 ) continue;
                        const int k = best % nthr;
                        tab << Form( "%-7s mode %d %-8s %s %6.3f (Fill >= %.2f): %s\n", cname[ c ], mode, vname[ v ], d == 0 ? ">=" : "<=", thr( v, k ), targ[ t ], prow( pairrow( c, best, mode ) ).c_str() );
                    }
                }
            }
        }
        tab << "\n";
    }

    // fake share vs Fill kept, per variable (both directions), 0-10 and 10-30 %, mode 0 and mode 1
    {
        auto * cv = grid( "c_fake", 2, 2, 1000, 1000 );
        for ( int c = 0; c < 2; ++c )
        {
            for ( int mode = 0; mode < 2; ++mode )
            {
                cv -> cd( c * 2 + mode + 1 );
                const PairRow p0 = pairrow( c, nocut, 0 );
                auto * fr = new TH1D( Form( "fr_fk_%d_%d", c, mode ), "", 10, 0.5, 1.02 );
                frame( fr, p0.fake + 0.16, "response Fill yield kept", "fake share of response pairs" ); fr -> SetMinimum( p0.fake - 0.12 ); fr -> Draw( "axis" );
                auto * lg = new TLegend( 0.18, 0.66, 0.93, 0.80 ); lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextSize( 0.038 ); lg -> SetNColumns( 3 );
                for ( int v = 0; v < nvar; ++v )
                {
                    for ( int d = 0; d < 2; ++d )
                    {
                        auto * g = new TGraph();
                        for ( int k = 0; k < nthr; ++k ) { const PairRow p = pairrow( c, v * 2 * nthr + d * nthr + k, mode ); if ( p.fill > 0.5 ) g -> SetPoint( g -> GetN(), p.fill, p.fake ); }
                        g -> Sort();
                        g -> SetLineColor( col[ v ] ); g -> SetLineStyle( d == 0 ? 1 : 2 ); g -> SetLineWidth( 2 ); g -> SetMarkerColor( col[ v ] ); g -> SetMarkerStyle( 20 ); g -> SetMarkerSize( 0.5 );
                        g -> Draw( "lp same" );
                        if ( d == 0 ) lg -> AddEntry( g, vtit[ v ], "l" );
                    }
                }
                TLine ln; ln.SetLineStyle( 3 ); ln.SetLineColor( kGray + 2 ); ln.DrawLine( 0.5, p0.fake, 1.02, p0.fake );
                lg -> Draw();
                lt.SetTextSize( 0.045 ); lt.DrawLatex( 0.19, 0.88, Form( "%s, cut on %s", cname[ c ], mode == 0 ? "jets below 25 GeV" : "all jets" ) );
                lt.SetTextSize( 0.035 ); lt.DrawLatex( 0.19, 0.83, "solid: keep #geq x, dashed: keep #leq x, dotted: no cut" );
                if ( c == 0 && mode == 1 ) { lt.SetTextSize( 0.045 ); lt.DrawLatex( 0.19, 0.25, "#it{#bf{sPHENIX}} Simulation" ); lt.SetTextSize( 0.035 ); lt.DrawLatex( 0.19, 0.20, "PYTHIA 8 #oplus HIJING" ); }
            }
        }
        save( cv, "fake_share_vs_fill" );
    }

    // data vs simulation: yields kept vs threshold (window, sideband pairs; MB jets above 8.4 GeV), each variable, 0-10 and 10-30 %
    for ( int c = 0; c < 2; ++c )
    {
        auto * cv = grid( Form( "c_keep_%d", c ), 6, 2, 2100, 750 );
        for ( int v = 0; v < nvar; ++v )
        {
            for ( int d = 0; d < 2; ++d )
            {
                cv -> cd( d * 6 + v + 1 );
                auto * fr = new TH1D( Form( "fr_kp_%d_%d_%d", c, v, d ), "", 10, thr( v, 0 ), thr( v, nthr - 1 ) );
                frame( fr, 1.8, Form( "x (%s %s x)", vtit[ v ], d == 0 ? "#geq" : "#leq" ), "fraction kept" ); fr -> Draw( "axis" );
                TGraph * g[ 6 ];
                for ( int s = 0; s < 6; ++s ) g[ s ] = new TGraph();
                for ( int k = 0; k < nthr; ++k )
                {
                    const PairRow p = pairrow( c, v * 2 * nthr + d * nthr + k, 0 );
                    const double x = thr( v, k );
                    g[ 0 ] -> SetPoint( k, x, p.ws ); g[ 1 ] -> SetPoint( k, x, p.wd ); g[ 2 ] -> SetPoint( k, x, p.sbs ); g[ 3 ] -> SetPoint( k, x, p.sbd );
                    g[ 4 ] -> SetPoint( k, x, p.rm8 ); g[ 5 ] -> SetPoint( k, x, p.rd8 );
                }
                const int gc[ 6 ] = { kAzure + 2, kAzure + 2, kRed + 1, kRed + 1, kGreen + 3, kGreen + 3 };
                for ( int s = 0; s < 6; ++s )
                {
                    g[ s ] -> SetLineColor( gc[ s ] ); g[ s ] -> SetMarkerColor( gc[ s ] ); g[ s ] -> SetLineWidth( 2 );
                    if ( s % 2 == 0 ) g[ s ] -> Draw( "l same" ); else { g[ s ] -> SetMarkerStyle( 20 ); g[ s ] -> SetMarkerSize( 0.6 ); g[ s ] -> Draw( "p same" ); }
                }
                TLine l1; l1.SetLineStyle( 3 ); l1.SetLineColor( kGray + 1 ); l1.DrawLine( thr( v, 0 ), 1.0, thr( v, nthr - 1 ), 1.0 );
                if ( v == 0 && d == 0 )
                {
                    cv -> cd( 6 );
                    auto * lg = new TLegend( 0.05, 0.30, 0.95, 0.75 ); lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextSize( 0.055 );
                    lg -> AddEntry( g[ 0 ], "window pairs, sim", "l" ); lg -> AddEntry( g[ 1 ], "window pairs, data", "p" );
                    lg -> AddEntry( g[ 2 ], "sideband pairs, sim", "l" ); lg -> AddEntry( g[ 3 ], "sideband pairs, data", "p" );
                    lg -> AddEntry( g[ 4 ], "MB jets > 8.4 GeV, MB HIJING", "l" ); lg -> AddEntry( g[ 5 ], "MB jets > 8.4 GeV, data", "p" ); lg -> Draw();
                    lt.SetTextSize( 0.065 ); lt.DrawLatex( 0.05, 0.88, "#it{#bf{sPHENIX}} Internal" );
                    lt.SetTextSize( 0.055 ); lt.DrawLatex( 0.05, 0.81, Form( "Au+Au, %s", cname[ c ] ) );
                    lt.DrawLatex( 0.05, 0.22, "cut on jets < 25 GeV" );
                    cv -> cd( d * 6 + v + 1 );
                }
                lt.SetTextSize( 0.05 ); lt.DrawLatex( 0.19, 0.88, cname[ c ] );
            }
        }
        save( cv, Form( "kept_data_vs_sim_c%d", c ) );
    }
    tab.close();
    std::cout << "Wrote " << outdir << "/constituent_cut_ana_v1.txt" << std::endl;
    return 0;
}
#endif
