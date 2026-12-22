#ifndef _SYS_WHATIF_INCL_FLAVOR_V1_C_
#define _SYS_WHATIF_INCL_FLAVOR_V1_C_
// sys_whatif_incl_flavor_v1.C (2026-12-22): what the boxes of the final result (recipe v9) become if the inclusive sub-leading
// selection and / or the parton-tag variation are added in quadrature. A comparison for a decision, not a recipe: nothing of the
// result is changed.
// Terms, per x_J bin of the unit-area distribution (0.28-1) and on <x_J>:
//   inclusive   |INCLUSIVE / nominal - 1|
//   qq share    |QQMIX38 / FLAVNOM - 1|                    (qq share lowered to 38 %, reference = the nine parton-tagged samples)
//   pure        0.5 |FLAVQQ - FLAVQGGG| / FLAVNOM          (half the difference of the qq-only and the (qg + gg)-only response)
// Options: v9; v9 (+) inclusive; v9 (+) qq share; v9 (+) inclusive (+) qq share; v9 (+) inclusive (+) pure.
// Every run is projected as the nominal (h_flat_unfold_pt1pt2_<it>, leading bins of the measurement region, histo_opps::project_xj)
// and multiplied by the nominal binning correction of its class (these runs have no finer unfoldings of their own), as in
// final_v2_xchk_run_v1.sh. The nominal projected here is checked against h_xj_after_cent<c> of the correction file.
// Inputs : <config> binning_AA.config of final_v2; <alldir> .../final_v2_20261221/views/all/unfolding_hists (links
//          unfolding_hists_AA_cent_<c>_r03_<variation>.root); <corrfile> proj_correction_v9.root (h_corr_nominal_cent<c>,
//          h_xj_after_cent<c>, h_rel_tot_after_cent<c> [%], mean_after_cent<c>, mean_sys_high_after_cent<c>, mean_stat_after_cent<c>).
// Outputs: <outdir>/sys_whatif_cent<c>.pdf (x_J with the boxes of three options; relative total per option), sys_whatif.txt
//   root -l -b -q 'sys_whatif_incl_flavor_v1.C("<config>","<alldir>","<corrfile>","<outdir>")'
#include <sPhenixStyle.C>
#include <dijetana/read_binning.h>
#include <dijetana/histo_opps.h>

#include <TBox.h>
#include <TCanvas.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TParameter.h>
#include <TStyle.h>
#include <TSystem.h>

#include <cmath>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

int sys_whatif_incl_flavor_v1( const std::string & config,
                               const std::string & alldir,
                               const std::string & corrfile,
                               const std::string & outdir = "plots/sys_whatif" )
{
    SetsPhenixStyle();
    gStyle -> SetErrorX( 0 );
    read_binning rb( config.c_str() );
    const int nbins = rb.get_nbins(), it = rb.get_bayes_iterations() - 1;
    float fpt[64], fxj[64];
    rb.get_pt_bins( fpt );
    rb.get_xj_bins( fxj );
    const int sub_bin = rb.get_measure_subleading_bin(), wlo = rb.get_measure_region( 1 ), whi = rb.get_measure_region( 2 );
    std::vector<double> ptb( nbins + 1 ), xjb( nbins + 1 );
    for ( int i = 0; i <= nbins; ++i ) { ptb[i] = fpt[i]; xjb[i] = fxj[i]; }
    std::cout << "leading range " << ptb[wlo] << " - " << ptb[whi] << " GeV, iteration index " << it << std::endl;

    auto * fc = TFile::Open( corrfile.c_str() );
    if ( !fc || fc -> IsZombie() ) { std::cout << "sys_whatif - cannot open " << corrfile << std::endl; return 1; }
    gSystem -> Exec( ( "mkdir -p " + outdir ).c_str() );
    std::ofstream txt( outdir + "/sys_whatif.txt" );
    txt << "# sys_whatif_incl_flavor_v1: boxes of recipe v9 with the inclusive and parton-tag terms added in quadrature (what-if)\n"
        << "# terms: inclusive = |INCLUSIVE / nominal - 1|; qqshare = |QQMIX38 / FLAVNOM - 1|; pure = 0.5 |FLAVQQ - FLAVQGGG| / FLAVNOM\n"
        << "# per-bin values in % of the unit-area x_J distribution; <x_J> values absolute\n";

    const char * cname[4] = { "0-10 %", "10-30 %", "30-50 %", "50-90 %" };
    const int k_first = 0;
    for ( int c = k_first; c < 4; ++c )
    {
        auto * hcorr = (TH1 *) fc -> Get( Form( "h_corr_nominal_cent%d", c ) );
        auto * hafter = (TH1 *) fc -> Get( Form( "h_xj_after_cent%d", c ) );
        auto * hreltot = (TH1 *) fc -> Get( Form( "h_rel_tot_after_cent%d", c ) );
        auto * pm = (TParameter<double> *) fc -> Get( Form( "mean_after_cent%d", c ) );
        auto * ps = (TParameter<double> *) fc -> Get( Form( "mean_sys_high_after_cent%d", c ) );
        auto * pst = (TParameter<double> *) fc -> Get( Form( "mean_stat_after_cent%d", c ) );
        if ( !hcorr || !hafter || !hreltot || !pm || !ps || !pst ) { std::cout << "sys_whatif - missing objects for class " << c << std::endl; return 1; }

        // corrected unit-area fractions per x_J bin of one run (empty vector: file missing)
        auto load = [&]( const std::string & var )
        {
            std::vector<double> y;
            const std::string path = Form( "%s/unfolding_hists_AA_cent_%d_r03_%s.root", alldir.c_str(), c, var.c_str() );
            if ( gSystem -> AccessPathName( path.c_str() ) ) return y;
            auto * f = TFile::Open( path.c_str() );
            if ( !f || f -> IsZombie() ) return y;
            auto * hf = (TH1 *) f -> Get( Form( "h_flat_unfold_pt1pt2_%d", it ) );
            if ( !hf ) { f -> Close(); return y; }
            TH2D h2( "h2_tmp", "", nbins, ptb.data(), nbins, ptb.data() );
            h2.SetDirectory( nullptr );
            for ( int ib = 0; ib < nbins * nbins; ++ib ) h2.SetBinContent( h2.GetBin( ib / nbins + 1, ib % nbins + 1 ), hf -> GetBinContent( ib + 1 ) );
            TH1D hx( "hx_tmp", "", nbins, xjb.data() );
            hx.SetDirectory( nullptr );
            histo_opps::project_xj( &h2, &hx, nbins, wlo, whi, sub_bin, nbins - 2 );
            f -> Close();
            y.assign( hcorr -> GetNbinsX(), 0. );
            double sum = 0;
            for ( int b = 1; b <= nbins; ++b )
            {
                const double x = hx.GetBinCenter( b );
                const int bc = hcorr -> FindBin( x );
                if ( x < 0.28 || x > 1.0 || bc < 1 || bc > hcorr -> GetNbinsX() ) continue;
                y[bc - 1] = hx.GetBinContent( b ) * hcorr -> GetBinContent( bc );
                sum += y[bc - 1];
            }
            if ( sum <= 0 ) { y.clear(); return y; }
            for ( auto & v : y ) v /= sum;
            return y;
        };
        const int nx = hcorr -> GetNbinsX();
        auto mean = [&]( const std::vector<double> & y ) { double m = 0; for ( int b = 0; b < nx; ++b ) m += y[b] * hcorr -> GetBinCenter( b + 1 ); return m; };

        const auto y_nom = load( "nominal" ), y_inc = load( "INCLUSIVE" ), y_fn = load( "FLAVNOM" ), y_mix = load( "QQMIX38" );
        const auto y_qq = load( "FLAVQQ" ), y_qg = load( "FLAVQGGG" );
        if ( y_nom.empty() || y_inc.empty() || y_fn.empty() || y_mix.empty() ) { std::cout << "sys_whatif - missing runs for class " << c << std::endl; return 1; }
        const bool have_pure = !y_qq.empty() && !y_qg.empty();
        if ( !have_pure ) std::cout << "sys_whatif - class " << c << ": no FLAVQQ / FLAVQGGG, the pure option is left out" << std::endl;

        // check of the nominal against the stored corrected result (densities, unit area)
        double dmax = 0;
        for ( int b = 0; b < nx; ++b ) dmax = std::max( dmax, std::fabs( y_nom[b] / hcorr -> GetBinWidth( b + 1 ) / hafter -> GetBinContent( b + 1 ) - 1 ) );
        std::cout << "class " << c << ": nominal projected here vs h_xj_after, largest relative difference " << dmax << "; <x_J> " << mean( y_nom ) << " vs " << pm -> GetVal() << std::endl;
        if ( dmax > 2e-3 ) { std::cout << "sys_whatif - nominal does not reproduce the stored result" << std::endl; return 1; }

        std::vector<double> t0( nx ), r_inc( nx ), r_mix( nx ), r_pure( nx, 0. );
        for ( int b = 0; b < nx; ++b )
        {
            t0[b] = hreltot -> GetBinContent( b + 1 );
            r_inc[b] = 100. * std::fabs( y_inc[b] / y_nom[b] - 1 );
            r_mix[b] = 100. * std::fabs( y_mix[b] / y_fn[b] - 1 );
            if ( have_pure ) r_pure[b] = 100. * 0.5 * std::fabs( y_qq[b] - y_qg[b] ) / y_fn[b];
        }
        const double m0 = ps -> GetVal(), m_inc = std::fabs( mean( y_inc ) - mean( y_nom ) ), m_mix = std::fabs( mean( y_mix ) - mean( y_fn ) );
        const double m_pure = have_pure ? 0.5 * std::fabs( mean( y_qq ) - mean( y_qg ) ) : 0.;
        auto q = []( double a, double b, double d = 0. ) { return std::sqrt( a * a + b * b + d * d ); };

        txt << "\nclass " << cname[c] << "   <x_J> " << Form( "%.4f +- %.4f (stat)", pm -> GetVal(), pst -> GetVal() ) << "\n";
        txt << Form( "  <x_J> runs: nominal %.4f  INCLUSIVE %.4f  FLAVNOM %.4f  QQMIX38 %.4f", mean( y_nom ), mean( y_inc ), mean( y_fn ), mean( y_mix ) );
        if ( have_pure ) txt << Form( "  FLAVQQ %.4f  FLAVQGGG %.4f", mean( y_qq ), mean( y_qg ) );
        txt << "\n";
        txt << Form( "  <x_J> terms: inclusive %.4f  qqshare %.4f  pure %.4f\n", m_inc, m_mix, m_pure );
        txt << Form( "  <x_J> sys: v9 %.4f | +inclusive %.4f | +qqshare %.4f | +inclusive+qqshare %.4f | +inclusive+pure %.4f\n",
                     m0, q( m0, m_inc ), q( m0, m_mix ), q( m0, m_inc, m_mix ), have_pure ? q( m0, m_inc, m_pure ) : 0. );
        txt << "  x_J bin        v9   incl  qqshare  pure | +incl  +qqshare  +incl+qqshare  +incl+pure\n";
        for ( int b = 0; b < nx; ++b )
            txt << Form( "  %.3f-%.3f  %5.1f  %5.1f  %5.1f  %5.1f | %5.1f  %5.1f  %5.1f  %5.1f\n", hcorr -> GetBinLowEdge( b + 1 ), hcorr -> GetBinLowEdge( b + 2 ),
                         t0[b], r_inc[b], r_mix[b], r_pure[b], q( t0[b], r_inc[b] ), q( t0[b], r_mix[b] ), q( t0[b], r_inc[b], r_mix[b] ), q( t0[b], r_inc[b], r_pure[b] ) );

        // figure
        auto * cv = new TCanvas( Form( "c_sys_whatif_cent%d", c ), "", 500, 700 );
        auto * p1 = new TPad( "p1", "", 0, 0.38, 1, 1 );
        auto * p2 = new TPad( "p2", "", 0, 0, 1, 0.38 );
        p1 -> SetBottomMargin( 0.02 ); p1 -> SetTopMargin( 0.06 ); p2 -> SetTopMargin( 0.03 ); p2 -> SetBottomMargin( 0.30 );
        p1 -> SetLeftMargin( 0.18 ); p2 -> SetLeftMargin( 0.18 );
        p1 -> Draw(); p2 -> Draw();
        p1 -> cd();
        double ymax = 0;
        for ( int b = 1; b <= nx; ++b ) ymax = std::max( ymax, hafter -> GetBinContent( b ) * ( 1 + 0.01 * q( t0[b - 1], r_inc[b - 1], std::max( r_mix[b - 1], r_pure[b - 1] ) ) ) );
        auto * fr = p1 -> DrawFrame( 0.28, 0., 1.0, 1.9 * ymax, ";x_{J};1/N_{pair} dN_{pair}/dx_{J}" );
        fr -> GetXaxis() -> SetLabelSize( 0 );
        fr -> GetYaxis() -> SetTitleOffset( 1.25 ); fr -> GetYaxis() -> SetTitleSize( 0.055 ); fr -> GetYaxis() -> SetLabelSize( 0.05 );
        std::vector<TBox *> keep;
        auto boxes = [&]( const std::vector<double> & rel, double half, int color, int lstyle, bool fill )
        {
            TBox * last = nullptr;
            for ( int b = 1; b <= nx; ++b )
            {
                const double x = hafter -> GetBinCenter( b ), y = hafter -> GetBinContent( b ), e = 0.01 * rel[b - 1] * y;
                auto * bx = new TBox( x - half, std::max( 0., y - e ), x + half, y + e );
                if ( fill ) { bx -> SetFillColorAlpha( color, 0.35 ); bx -> SetLineColor( color ); bx -> SetLineWidth( 0 ); bx -> Draw(); }
                else { bx -> SetFillStyle( 0 ); bx -> SetLineColor( color ); bx -> SetLineStyle( lstyle ); bx -> SetLineWidth( 2 ); bx -> Draw( "l" ); }
                last = bx;
            }
            keep.push_back( last );
        };
        std::vector<double> t_im( nx ), t_ip( nx ), t_i( nx ), t_m( nx );
        for ( int b = 0; b < nx; ++b ) { t_i[b] = q( t0[b], r_inc[b] ); t_m[b] = q( t0[b], r_mix[b] ); t_im[b] = q( t0[b], r_inc[b], r_mix[b] ); t_ip[b] = q( t0[b], r_inc[b], r_pure[b] ); }
        if ( have_pure ) boxes( t_ip, 0.020, kAzure + 2, 2, false );
        boxes( t_im, 0.016, kBlack, 1, false );
        boxes( t0, 0.012, kRed + 1, 1, true );
        auto * hp = (TH1 *) hafter -> Clone( Form( "hp_cent%d", c ) );
        hp -> SetMarkerStyle( 20 ); hp -> SetMarkerColor( kRed + 1 ); hp -> SetLineColor( kRed + 1 );
        hp -> Draw( "PE same" );
        TLatex t; t.SetNDC(); t.SetTextFont( 42 ); t.SetTextSize( 0.050 );
        t.DrawLatex( 0.22, 0.87, "#it{#bf{sPHENIX}} Internal" );
        t.SetTextSize( 0.038 );
        t.DrawLatex( 0.22, 0.815, "Au+Au #sqrt{s_{NN}} = 200 GeV" );
        t.DrawLatex( 0.22, 0.77, Form( "%s, anti-k_{t} R = 0.3", cname[c] ) );
        t.DrawLatex( 0.22, 0.725, Form( "%.1f < p_{T,1} < %.1f GeV", ptb[wlo], ptb[whi] ) );
        auto * lg = new TLegend( 0.56, 0.70, 0.94, 0.91 );
        lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextSize( 0.033 );
        lg -> AddEntry( hp, "Result, stat. bars", "pe" );
        lg -> AddEntry( keep.back(), "Boxes: recipe v9", "f" );
        lg -> AddEntry( keep[have_pure ? 1 : 0], "+ inclusive + qq share", "f" );
        if ( have_pure ) lg -> AddEntry( keep[0], "+ incl. + pure qq, qg+gg", "f" );
        lg -> Draw();
        p1 -> RedrawAxis();

        p2 -> cd();
        double rmax = 0;
        for ( int b = 0; b < nx; ++b ) rmax = std::max( rmax, std::max( t_im[b], t_ip[b] ) );
        auto * fr2 = p2 -> DrawFrame( 0.28, 0., 1.0, 1.75 * rmax, ";x_{J};Sys. uncertainty [%]" );
        fr2 -> GetXaxis() -> SetLabelSize( 0.08 ); fr2 -> GetXaxis() -> SetTitleSize( 0.09 ); fr2 -> GetXaxis() -> SetTitleOffset( 1.2 );
        fr2 -> GetYaxis() -> SetLabelSize( 0.08 ); fr2 -> GetYaxis() -> SetTitleSize( 0.07 ); fr2 -> GetYaxis() -> SetTitleOffset( 1.0 );
        fr2 -> GetYaxis() -> SetNdivisions( 505 );
        auto steps = [&]( const std::vector<double> & v, int color, int lstyle, int width )
        {
            auto * h = (TH1 *) hcorr -> Clone( Form( "hs_%d_%d_%d_%d", c, color, lstyle, width ) );
            h -> SetDirectory( nullptr );
            for ( int b = 1; b <= nx; ++b ) { h -> SetBinContent( b, v[b - 1] ); h -> SetBinError( b, 0 ); }
            h -> SetLineColor( color ); h -> SetLineStyle( lstyle ); h -> SetLineWidth( width ); h -> SetMarkerSize( 0 );
            h -> Draw( "hist same" );
            return h;
        };
        auto * h0 = steps( t0, kRed + 1, 1, 3 );
        auto * hi = steps( r_inc, kGreen + 3, 2, 2 );
        auto * hm = steps( r_mix, kViolet - 1, 2, 2 );
        TH1 * hpu = have_pure ? steps( r_pure, kAzure + 2, 2, 2 ) : nullptr;
        auto * him = steps( t_im, kBlack, 1, 2 );
        TH1 * hip = have_pure ? steps( t_ip, kAzure + 2, 1, 2 ) : nullptr;
        auto * lg2 = new TLegend( 0.21, 0.70, 0.94, 0.95 );
        lg2 -> SetNColumns( 2 ); lg2 -> SetBorderSize( 0 ); lg2 -> SetFillStyle( 0 ); lg2 -> SetTextSize( 0.052 );
        lg2 -> AddEntry( h0, "Total, recipe v9", "l" );
        lg2 -> AddEntry( hi, "Inclusive term", "l" );
        lg2 -> AddEntry( him, "Total + incl. + qq share", "l" );
        lg2 -> AddEntry( hm, "qq-share term", "l" );
        if ( have_pure ) { lg2 -> AddEntry( hip, "Total + incl. + pure", "l" ); lg2 -> AddEntry( hpu, "Pure qq / qg+gg term", "l" ); }
        lg2 -> Draw();
        p2 -> RedrawAxis();
        const std::string out = Form( "%s/sys_whatif_cent%d.pdf", outdir.c_str(), c );
        cv -> SaveAs( out.c_str() );
        std::cout << "Wrote " << out << std::endl;
    }
    txt.close();
    std::cout << "Wrote " << outdir << "/sys_whatif.txt" << std::endl;
    return 0;
}
#endif
