#ifndef _XCHK_REDO_20261229_PLOTS_C_
#define _XCHK_REDO_20261229_PLOTS_C_
// xchk_redo_20261229_plots.C (2026-12-29): read-out and figures of the three cross checks redone on the final chain "final_v2"
// (condor/analysis/xchk_redo_20261229.{sh,job}): bunch split (main / satellite crossings), half closure, jet-v2 weight on the response.
// Projection as xchk_readout_corr_v1.C: h_flat_unfold_pt1pt2_1 (2 iterations) on the 15 x 15 pT grid, histo_opps::project_xj over the
// leading bins 30-43.2 GeV and sub-leading from 10.1 GeV, 7 x_J bins over 0.28-1, unit area. Data-like runs (nominal, bunch, jet v2) get the
// nominal binning correction of the class (h_corr_nominal_cent<c>); the half closure compares unfolded and truth in the same projection
// (like with like, no correction).
// Errors of the projection are those of histo_opps::project_xj (RooUnfold bin errors, off-diagonal cells shared by two x_J bins).
// Uncertainties:
//   nominal  : published toy statistics (h_xj_after_cent<c> errors and mean_stat_after of proj_correction_v14.root) and total.
//   bunch    : the subsamples are independent; their statistical uncertainty is the nominal toy one scaled by the ratio of the
//              RooUnfold-propagated uncertainty of the subsample to that of the nominal (same machinery, so the ratio carries the loss of
//              pairs and the change of the background); the main - satellite difference is divided by the two scaled ones in quadrature.
//   jet v2   : same data as the nominal; the shift is quoted in units of the nominal stat and total (not a significance).
//   closure  : per seed the RooUnfold uncertainty of the unfolded test half; over seeds the mean and the RMS of unfolded / truth.
// Inputs : store     the xchk store (bunch/{main,sat}/runs/nominal, jetv2/runs/JETV2, half_closure/seed<S>/cent<c>)
//          nominal   nominal run directory (runs/nominal of final_v2_20261221)
//          corrfile  proj_correction_v14.root (h_corr_nominal_cent<c>, h_xj_after_cent<c>, h_rel_tot_after_cent<c>, mean_*)
//          outdir    output directory: <outdir>/{bunch,half_closure,jetv2}/*.pdf and xchk_redo_20261229.txt
//          seeds     blank-separated seeds of the half closure
//   root -l -b -q 'xchk_redo_20261229_plots.C+("<store>","<nominal run>","<corrfile>","<outdir>","12345 23456")'
#include <TCanvas.h>
#include <TF1.h>
#include <TMath.h>
#include <TFile.h>
#include <TGraphAsymmErrors.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TSystem.h>
#include <TParameter.h>

#include <cmath>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

// after the ROOT headers: histo_opps.h does not include what it uses
#include "histo_opps.h"
#include <sPhenixStyle.C>

int xchk_redo_20261229_plots( const std::string & store, const std::string & nominal, const std::string & corrfile, const std::string & outdir,
                              const std::string & seeds = "12345 23456 34567 45678 56789 67890 78901 89012 90123 11111" )
{
    SetsPhenixStyle();
    const int k_nx = 7, k_first = 9, n = 15;
    const double xe[ k_nx + 1 ] = { 0.28, 0.336, 0.403, 0.483, 0.579, 0.695, 0.834, 1.0 };
    const char * cn[ 4 ] = { "0-10%", "10-30%", "30-50%", "50-90%" };
    const char * ctag[ 4 ] = { "cent0-10", "cent10-30", "cent30-50", "cent50-90" };
    const double alpha = std::pow( 30.0 / 7.0, 1.0 / 8 );
    auto * f_c = TFile::Open( corrfile.c_str() );
    if ( !f_c || f_c -> IsZombie() )
    {
        std::cout << "xchk_redo_20261229_plots - cannot open " << corrfile << std::endl;
        return 1;
    }
    for ( const char * d : { "bunch", "half_closure", "jetv2" } ) gSystem -> Exec( Form( "mkdir -p %s/%s", outdir.c_str(), d ) );

    using Vec = std::vector< double >;
    struct Dist
    {
        Vec v, e;           // unit-area values and RooUnfold-propagated errors per x_J bin
        double mean { 0 }, emean { 0 };
        bool ok { false };
    };
    auto finish = [ & ]( Dist & d )
    {
        double a = 0;
        for ( int b = 0; b < k_nx; ++b ) a += d.v[ b ] * ( xe[ b + 1 ] - xe[ b ] );
        if ( a <= 0 ) return;
        for ( int b = 0; b < k_nx; ++b )
        {
            d.v[ b ] /= a;
            d.e[ b ] /= a;
        }
        d.mean = 0;
        for ( int b = 0; b < k_nx; ++b ) d.mean += d.v[ b ] * ( xe[ b + 1 ] - xe[ b ] ) * 0.5 * ( xe[ b ] + xe[ b + 1 ] );
        double s2 = 0;
        for ( int b = 0; b < k_nx; ++b )
        {
            const double w = xe[ b + 1 ] - xe[ b ];
            const double der = w * ( 0.5 * ( xe[ b ] + xe[ b + 1 ] ) - d.mean );
            s2 += der * der * d.e[ b ] * d.e[ b ];
        }
        d.emean = std::sqrt( s2 );
        d.ok = true;
    };
    // project a flat 15 x 15 histogram; hc = correction per x_J bin (nullptr: none)
    auto project = [ & ]( TH1 * hf, TH1 * hc ) -> Dist
    {
        Dist d;
        if ( !hf ) return d;
        Vec pe( n + 1 ), xx( n + 1 );
        for ( int i = 0; i <= n; ++i )
        {
            pe[ i ] = 7.0 * std::pow( alpha, i );
            xx[ i ] = std::pow( alpha, i - n );
        }
        TH2D h2( "h2_tmp", "", n, pe.data(), n, pe.data() );
        TH1D hx( "hx_tmp", "", n, xx.data() );
        h2.SetDirectory( nullptr );
        hx.SetDirectory( nullptr );
        for ( int ib = 0; ib < n * n; ++ib )
        {
            h2.SetBinContent( ib / n + 1, ib % n + 1, hf -> GetBinContent( ib + 1 ) );
            h2.SetBinError( ib / n + 1, ib % n + 1, hf -> GetBinError( ib + 1 ) );
        }
        histo_opps::project_xj( &h2, &hx, n, 8, 10, 2, 13 );
        d.v.assign( k_nx, 0 );
        d.e.assign( k_nx, 0 );
        for ( int b = 0; b < k_nx; ++b )
        {
            const double cr = hc ? hc -> GetBinContent( b + 1 ) : 1.0;
            const double w = xe[ b + 1 ] - xe[ b ];
            d.v[ b ] = hx.GetBinContent( k_first + b ) / w * cr;
            d.e[ b ] = hx.GetBinError( k_first + b ) / w * cr;
        }
        finish( d );
        return d;
    };
    auto read = [ & ]( const std::string & file, const std::string & name, TH1 * hc ) -> Dist
    {
        Dist d;
        auto * f = TFile::Open( file.c_str() );
        if ( !f || f -> IsZombie() )
        {
            std::cout << "xchk_redo_20261229_plots - missing " << file << std::endl;
            return d;
        }
        d = project( static_cast< TH1 * >( f -> Get( name.c_str() ) ), hc );
        f -> Close();
        return d;
    };
    // integral of the data-level pair histogram (pT1, pT2 plane, after the data stage) for the sqrt(N) cross check of the stat scaling
    auto data_pairs = [ & ]( const std::string & file ) -> double
    {
        auto * f = TFile::Open( file.c_str() );
        if ( !f || f -> IsZombie() ) return 0;
        auto * h = static_cast< TH1 * >( f -> Get( "h_data_flat_pt1pt2" ) );
        const double v = h ? h -> Integral() : 0;
        f -> Close();
        return v;
    };
    auto to_hist = [ & ]( const std::string & name, const Vec & v, const Vec & e ) -> TH1D *
    {
        auto * h = new TH1D( name.c_str(), ";x_{J};1/N_{pair} dN_{pair}/dx_{J}", k_nx, xe );
        h -> SetDirectory( nullptr );
        for ( int b = 0; b < k_nx; ++b )
        {
            h -> SetBinContent( b + 1, v[ b ] );
            h -> SetBinError( b + 1, e.empty() ? 0 : e[ b ] );
        }
        return h;
    };
    auto labels = [ & ]( int c, const std::string & extra, double x = 0.19, double y = 0.86 )
    {
        TLatex l;
        l.SetNDC();
        l.SetTextSize( 0.05 );
        l.DrawLatex( x, y, "#it{#bf{sPHENIX}} Internal" );
        l.SetTextSize( 0.04 );
        l.DrawLatex( x, y - 0.06, Form( "Au+Au #sqrt{s_{NN}} = 200 GeV, %s", cn[ c ] ) );
        l.DrawLatex( x, y - 0.11, "anti-k_{t} R = 0.3" );
        l.DrawLatex( x, y - 0.16, "30 < p_{T,1} < 43.2 GeV, p_{T,2} > 10.1 GeV" );
        if ( !extra.empty() ) l.DrawLatex( x, y - 0.21, extra.c_str() );
    };
    // two-pad canvas; top: histograms, bottom: ratios to the first; bands: relative stat and total of the nominal around one
    struct Series
    {
        TH1D * h;
        std::string label;
        int color, marker;
        bool errors;
    };
    auto draw = [ & ]( const std::string & file, int c, const std::vector< Series > & s, const Vec & rel_stat, const Vec & rel_tot,
                       const std::string & extra, const std::string & rtitle, double rlo, double rhi, const std::string & note )
    {
        TCanvas cv( "c_xchk", "", 500, 700 );
        TPad p1( "p1", "", 0, 0.30, 1, 1 );
        TPad p2( "p2", "", 0, 0, 1, 0.30 );
        p1.SetBottomMargin( 0.02 );
        p2.SetTopMargin( 0.02 );
        p2.SetBottomMargin( 0.35 );
        p1.Draw();
        p2.Draw();
        p1.cd();
        double ymax = 0;
        for ( const auto & x : s )
        {
            for ( int b = 1; b <= x.h -> GetNbinsX(); ++b )
            {
                ymax = std::max( ymax, x.h -> GetBinContent( b ) + x.h -> GetBinError( b ) );
            }
        }
        auto * fr = p1.DrawFrame( 0.28, 0, 1.0, ymax * 2.5 );
        fr -> GetYaxis() -> SetTitle( "1/N_{pair} dN_{pair}/dx_{J}" );
        fr -> GetXaxis() -> SetLabelSize( 0 );
        fr -> GetXaxis() -> SetTitleSize( 0 );
        TLegend lg( 0.19, 0.60, 0.70, 0.60 - 0.05 * s.size() );
        lg.SetBorderSize( 0 );
        lg.SetFillStyle( 0 );
        lg.SetTextSize( 0.037 );
        for ( const auto & x : s )
        {
            x.h -> SetLineColor( x.color );
            x.h -> SetMarkerColor( x.color );
            x.h -> SetMarkerStyle( x.marker );
            x.h -> Draw( x.errors ? "PE SAME" : "P SAME" );
            lg.AddEntry( x.h, x.label.c_str(), x.errors ? "PE" : "P" );
        }
        lg.Draw();
        labels( c, extra );
        if ( !note.empty() )
        {
            TLatex l;
            l.SetNDC();
            l.SetTextSize( 0.035 );
            l.DrawLatex( 0.21, 0.57 - 0.05 * s.size(), note.c_str() );
        }
        p1.RedrawAxis();
        p2.cd();
        auto * fr2 = p2.DrawFrame( 0.28, rlo, 1.0, rhi );
        fr2 -> GetXaxis() -> SetTitle( "x_{J}" );
        fr2 -> GetYaxis() -> SetTitle( rtitle.c_str() );
        fr2 -> GetXaxis() -> SetLabelSize( 0.09 );
        fr2 -> GetYaxis() -> SetLabelSize( 0.09 );
        fr2 -> GetXaxis() -> SetTitleSize( 0.11 );
        fr2 -> GetYaxis() -> SetTitleSize( 0.10 );
        fr2 -> GetYaxis() -> SetTitleOffset( 0.65 );
        fr2 -> GetYaxis() -> SetNdivisions( 505 );
        TH1D * bt = nullptr, * bs = nullptr;
        if ( !rel_tot.empty() )
        {
            bt = to_hist( "h_band_tot", Vec( k_nx, 1.0 ), rel_tot );
            bt -> SetFillColorAlpha( kGray, 0.6 );
            bt -> SetLineWidth( 0 );
            bt -> SetMarkerSize( 0 );
            bt -> Draw( "E2 SAME" );
        }
        if ( !rel_stat.empty() )
        {
            bs = to_hist( "h_band_stat", Vec( k_nx, 1.0 ), rel_stat );
            bs -> SetFillColorAlpha( kAzure + 2, 0.35 );
            bs -> SetLineWidth( 0 );
            bs -> SetMarkerSize( 0 );
            bs -> Draw( "E2 SAME" );
        }
        TLine one( 0.28, 1, 1.0, 1 );
        one.SetLineStyle( 2 );
        one.SetLineColor( kGray + 2 );
        one.Draw();
        std::vector< TH1D * > keep;
        for ( size_t i = 1; i < s.size(); ++i )
        {
            auto * r = static_cast< TH1D * >( s[ i ].h -> Clone( Form( "h_ratio_%zu", i ) ) );
            r -> SetDirectory( nullptr );
            for ( int b = 1; b <= k_nx; ++b )
            {
                const double d = s[ 0 ].h -> GetBinContent( b );
                r -> SetBinContent( b, d > 0 ? s[ i ].h -> GetBinContent( b ) / d : 0 );
                r -> SetBinError( b, d > 0 ? s[ i ].h -> GetBinError( b ) / d : 0 );
            }
            r -> Draw( s[ i ].errors ? "PE SAME" : "P SAME" );
            keep.push_back( r );
        }
        if ( bs || bt )
        {
            TLegend lb( 0.19, 0.83, 0.90, 0.95 );
            lb.SetBorderSize( 0 );
            lb.SetFillStyle( 0 );
            lb.SetTextSize( 0.075 );
            lb.SetNColumns( 2 );
            if ( bs ) lb.AddEntry( bs, "nominal stat.", "F" );
            if ( bt ) lb.AddEntry( bt, "nominal total", "F" );
            lb.DrawClone();
        }
        p2.RedrawAxis();
        cv.SaveAs( file.c_str() );
        std::cout << "Wrote " << file << std::endl;
        for ( auto * r : keep ) delete r;
        delete bt;
        delete bs;
    };

    std::ostringstream o;
    o << "# xchk_redo_20261229_plots: <x_J> after the nominal binning correction (unit area over 0.28-1, 2 iterations)\n";
    o << "# store " << store << "\n# nominal " << nominal << "\n# correction " << corrfile << "\n";
    const std::string fn = nominal + "/unfolding_hists/unfolding_hists_AA_cent_%d_r03_nominal.root";
    const std::string fmain = store + "/bunch/main/runs/nominal/unfolding_hists/unfolding_hists_AA_cent_%d_r03_nominal.root";
    const std::string fsat = store + "/bunch/sat/runs/nominal/unfolding_hists/unfolding_hists_AA_cent_%d_r03_nominal.root";
    const std::string fv2 = store + "/jetv2/runs/JETV2/unfolding_hists/unfolding_hists_AA_cent_%d_r03_JETV2.root";
    std::vector< std::string > seed_list;
    {
        std::stringstream ss( seeds );
        std::string t;
        while ( ss >> t ) seed_list.push_back( t );
    }
    for ( int c = 0; c < 4; ++c )
    {
        auto * hc = static_cast< TH1 * >( f_c -> Get( Form( "h_corr_nominal_cent%d", c ) ) );
        auto * hpub = static_cast< TH1 * >( f_c -> Get( Form( "h_xj_after_cent%d", c ) ) );
        auto * hrt = static_cast< TH1 * >( f_c -> Get( Form( "h_rel_tot_after_cent%d", c ) ) );
        auto * vm = static_cast< TParameter< double > * >( f_c -> Get( Form( "mean_after_cent%d", c ) ) );
        auto * vs = static_cast< TParameter< double > * >( f_c -> Get( Form( "mean_stat_after_cent%d", c ) ) );
        auto * vl = static_cast< TParameter< double > * >( f_c -> Get( Form( "mean_sys_low_after_cent%d", c ) ) );
        auto * vh = static_cast< TParameter< double > * >( f_c -> Get( Form( "mean_sys_high_after_cent%d", c ) ) );
        if ( !hc || !hpub || !hrt || !vm || !vs || !vl || !vh )
        {
            std::cout << "xchk_redo_20261229_plots - correction file lacks class " << c << " objects" << std::endl;
            return 1;
        }
        const double m_pub = vm -> GetVal(), stat = vs -> GetVal(), sys = std::max( vl -> GetVal(), vh -> GetVal() );
        const double tot = std::sqrt( stat * stat + sys * sys );
        Vec rel_stat( k_nx ), rel_tot( k_nx ), v_pub( k_nx ), e_pub( k_nx );
        for ( int b = 0; b < k_nx; ++b )
        {
            v_pub[ b ] = hpub -> GetBinContent( b + 1 );
            e_pub[ b ] = hpub -> GetBinError( b + 1 );
            rel_stat[ b ] = e_pub[ b ] / v_pub[ b ];
            rel_tot[ b ] = hrt -> GetBinContent( b + 1 ) / 100.0;
        }
        Dist dn = read( Form( fn.c_str(), c ), "h_flat_unfold_pt1pt2_1", hc );
        if ( !dn.ok ) return 1;
        o << Form( "\n== Au+Au %s: nominal <x_J> %.4f (published %.4f), stat %.4f, sys %.4f, total %.4f; RooUnfold-propagated %.4f\n", cn[ c ], dn.mean,
                   m_pub, stat, sys, tot, dn.emean );
        auto * h_nom = to_hist( Form( "h_nom_%d", c ), v_pub, e_pub );
        h_nom -> SetLineColor( kBlack );

        // bunch split
        Dist dm = read( Form( fmain.c_str(), c ), "h_flat_unfold_pt1pt2_1", hc );
        Dist ds = read( Form( fsat.c_str(), c ), "h_flat_unfold_pt1pt2_1", hc );
        if ( dm.ok && ds.ok )
        {
            const double km = dm.emean / dn.emean, ks = ds.emean / dn.emean;
            const double sm = stat * km, s_s = stat * ks;
            const double diff = dm.mean - ds.mean, sd = std::sqrt( sm * sm + s_s * s_s );
            o << Form( "  bunch main : <x_J> %.4f  shift %+.4f  stat(scaled x%.2f) %.4f  shift/stat_nom %+.2f  shift/total %+.2f\n", dm.mean, dm.mean - dn.mean,
                       km, sm, ( dm.mean - dn.mean ) / stat, ( dm.mean - dn.mean ) / tot );
            o << Form( "  bunch sat  : <x_J> %.4f  shift %+.4f  stat(scaled x%.2f) %.4f  shift/stat_nom %+.2f  shift/total %+.2f\n", ds.mean, ds.mean - dn.mean,
                       ks, s_s, ( ds.mean - dn.mean ) / stat, ( ds.mean - dn.mean ) / tot );
            const double nn = data_pairs( Form( fn.c_str(), c ) ), nm = data_pairs( Form( fmain.c_str(), c ) ), ns = data_pairs( Form( fsat.c_str(), c ) );
            o << Form( "  data pairs (h_data_flat_pt1pt2): all %.4g, main %.4g (%.3f), sat %.4g (%.3f); sqrt(N_all/N) main %.2f, sat %.2f\n", nn, nm, nm / nn, ns,
                       ns / nn, std::sqrt( nn / nm ), std::sqrt( nn / ns ) );
            o << Form( "  main - sat : %+.4f +- %.4f  (%+.2f sigma, independent samples)\n", diff, sd, diff / sd );
            o << "  per bin main / sat - 1 [%] (sigma):";
            Vec em( k_nx ), es( k_nx );
            for ( int b = 0; b < k_nx; ++b )
            {
                em[ b ] = dm.v[ b ] * rel_stat[ b ] * ( dm.e[ b ] / dm.v[ b ] ) / ( dn.e[ b ] / dn.v[ b ] );
                es[ b ] = ds.v[ b ] * rel_stat[ b ] * ( ds.e[ b ] / ds.v[ b ] ) / ( dn.e[ b ] / dn.v[ b ] );
                const double sg = ( dm.v[ b ] - ds.v[ b ] ) / std::sqrt( em[ b ] * em[ b ] + es[ b ] * es[ b ] );
                o << Form( " %+.1f (%+.1f)", 100 * ( dm.v[ b ] / ds.v[ b ] - 1 ), sg );
            }
            o << "\n";
            auto * h_m = to_hist( Form( "h_main_%d", c ), dm.v, em );
            auto * h_s = to_hist( Form( "h_sat_%d", c ), ds.v, es );
            draw( Form( "%s/bunch/xchk_bunch_split_%s.pdf", outdir.c_str(), ctag[ c ] ), c,
                  { { h_nom, "Nominal (all crossings)", kBlack, 20, true }, { h_m, "Main crossings", kAzure + 2, 21, true },
                    { h_s, "Satellite crossings (#pm5 ns)", kRed + 1, 33, true } },
                  rel_stat, {}, "Bunch split, nominal binning correction", "Split / nominal", 0.4, 1.6,
                  Form( "main - sat: %+.3f #pm %.3f", diff, sd ) );
            delete h_m;
            delete h_s;
        }
        else
        {
            o << "  bunch: missing input\n";
        }

        // jet v2
        Dist dv = read( Form( fv2.c_str(), c ), "h_flat_unfold_pt1pt2_1", hc );
        if ( dv.ok )
        {
            const double sh = dv.mean - dn.mean;
            o << Form( "  jet v2     : <x_J> %.4f  shift %+.4f  shift/stat %+.2f  shift/total %+.2f\n", dv.mean, sh, sh / stat, sh / tot );
            o << "  per bin jet v2 / nominal - 1 [%]:";
            for ( int b = 0; b < k_nx; ++b ) o << Form( " %+.1f", 100 * ( dv.v[ b ] / dn.v[ b ] - 1 ) );
            o << "\n";
            // ratio relative to the nominal of the same projection (the published values carry the toy statistics)
            Vec vv( k_nx );
            for ( int b = 0; b < k_nx; ++b ) vv[ b ] = v_pub[ b ] * dv.v[ b ] / dn.v[ b ];
            auto * h_v = to_hist( Form( "h_v2_%d", c ), vv, {} );
            draw( Form( "%s/jetv2/xchk_jetv2_%s.pdf", outdir.c_str(), ctag[ c ] ), c,
                  { { h_nom, "Nominal", kBlack, 20, true }, { h_v, "Response with jet v_{2} = 0.03", kAzure + 2, 21, false } }, rel_stat, rel_tot,
                  "Jet-v_{2} weight on the response", "v_{2} / nominal", 0.6, 1.4, Form( "#Delta<x_{J}> = %+.4f", sh ) );
            delete h_v;
        }
        else
        {
            o << "  jet v2: missing input\n";
        }

        // half closure
        std::vector< Vec > ratios;
        Vec rel_roo( k_nx, 0 ), mu( k_nx, 0 ), mt( k_nx, 0 );
        std::vector< double > dmeans;
        int nseed = 0;
        for ( const auto & sd : seed_list )
        {
            const std::string f = store + "/half_closure/seed" + sd + Form( "/cent%d/response_matrices/response_matrix_AA_cent_%d_r03_HALF_nominal.root", c, c );
            Dist du = read( f, "h_flat_unfold_pt1pt2_1", nullptr );
            Dist dt = read( f, "h_truth_flat_pt1pt2", nullptr );
            if ( !du.ok || !dt.ok ) continue;
            Vec r( k_nx );
            for ( int b = 0; b < k_nx; ++b )
            {
                r[ b ] = du.v[ b ] / dt.v[ b ];
                rel_roo[ b ] += du.e[ b ] / du.v[ b ];
                mu[ b ] += du.v[ b ];
                mt[ b ] += dt.v[ b ];
            }
            ratios.push_back( r );
            dmeans.push_back( du.mean - dt.mean );
            ++nseed;
        }
        if ( nseed > 0 )
        {
            Vec rm( k_nx, 0 ), rs( k_nx, 0 );
            for ( int b = 0; b < k_nx; ++b )
            {
                for ( const auto & r : ratios ) rm[ b ] += r[ b ] / nseed;
                for ( const auto & r : ratios ) rs[ b ] += std::pow( r[ b ] - rm[ b ], 2 );
                rs[ b ] = nseed > 1 ? std::sqrt( rs[ b ] / ( nseed - 1 ) ) : 0;
                rel_roo[ b ] /= nseed;
                mu[ b ] /= nseed;
                mt[ b ] /= nseed;
            }
            double dmm = 0, dms = 0;
            for ( double x : dmeans ) dmm += x / nseed;
            for ( double x : dmeans ) dms += std::pow( x - dmm, 2 );
            dms = nseed > 1 ? std::sqrt( dms / ( nseed - 1 ) ) : 0;
            o << Form( "  half closure (%d seeds): unfolded / truth per bin, mean (RMS over seeds) [RooUnfold rel. error of one seed]\n   ", nseed );
            for ( int b = 0; b < k_nx; ++b ) o << Form( " %.3f(%.3f)[%.3f]", rm[ b ], rs[ b ], rel_roo[ b ] );
            o << Form( "\n    <x_J> unfolded - truth: %+.4f (RMS %.4f); in units of the nominal stat %+.2f\n", dmm, dms, dmm / stat );
            Vec eu( k_nx ), em( k_nx );
            for ( int b = 0; b < k_nx; ++b )
            {
                eu[ b ] = mu[ b ] * std::sqrt( rel_roo[ b ] * rel_roo[ b ] + std::pow( rs[ b ] / rm[ b ], 2 ) );
                em[ b ] = 0;
            }
            auto * h_t = to_hist( Form( "h_truth_%d", c ), mt, em );
            auto * h_u = to_hist( Form( "h_unf_%d", c ), mu, eu );
            // ratio panel: mean unfolded / truth with the RMS over seeds (+) RooUnfold error
            draw( Form( "%s/half_closure/xchk_half_closure_%s.pdf", outdir.c_str(), ctag[ c ] ), c,
                  { { h_t, "Truth (test half)", kBlack, 24, false }, { h_u, Form( "Unfolded test half, mean of %d splits", nseed ), kAzure + 2, 20, true } },
                  {}, {}, "PYTHIA 8 embedded in HIJING, half closure", "Unfolded / truth", 0.6, 1.4, Form( "#Delta<x_{J}> = %+.4f", dmm ) );
            delete h_t;
            delete h_u;
        }
        else
        {
            o << "  half closure: missing input\n";
        }
        delete h_nom;
    }
    std::cout << o.str();
    std::ofstream fo( outdir + "/xchk_redo_20261229.txt" );
    fo << o.str();
    std::cout << "Wrote " << outdir << "/xchk_redo_20261229.txt" << std::endl;
    return 0;
}

#endif
