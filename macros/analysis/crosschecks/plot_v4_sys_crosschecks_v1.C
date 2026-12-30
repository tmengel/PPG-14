#ifndef _PLOT_V4_SYS_CROSSCHECKS_V1_C_
#define _PLOT_V4_SYS_CROSSCHECKS_V1_C_
// plot_v4_sys_crosschecks_v1.C (2026-12-17): figures of the A2W candidate for the systematics and cross checks of 12-17.
// Inputs (all in the candidate): sys tables of xjSystematics_v2.C (proj none / direct / x3, MAIN, SAT), the projection outputs
// (proj_direct/direct_cent<c>.root, proj_x3/finebin_cent<c>.root) and xj_means_v1.root (exclusive, inclusive, flavor).
// Outputs in outdir: result_cent<c> (x_J with stat bars and sys boxes, three projection treatments), sysbreak_cent<c> (relative
// uncertainties per source), proj_options (x_J of the three projection treatments, ratio to the nominal projection),
// xc_inclusive, xc_bunch, xc_flavor (overlays with a ratio panel), all four classes per canvas. The unfolded x_J histograms carry
// no usable bin errors: stat. bars come from the toys (h_rel_stat of the sys files) and are drawn on the reference only for
// variations on the same data (inclusive, flavor, projection); main and +-5 ns bunches are independent samples, each with its own.
//   root -l -b -q 'plot_v4_sys_crosschecks_v1.C("<candidate dir>","<outdir>")'
#include <sPhenixStyle.C>

#include <TCanvas.h>
#include <TFile.h>
#include <TGraphAsymmErrors.h>
#include <TH1D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TStyle.h>
#include <TSystem.h>

#include <cmath>
#include <iostream>
#include <string>
#include <vector>

int plot_v4_sys_crosschecks_v1( const std::string & cand = "",
                                const std::string & outdir = "plots/v4" )
{
    if ( cand.empty() ) { std::cerr << "plot_v4_sys_crosschecks_v1: give the candidate directory (record of an earlier chain)" << std::endl; return 1; }
    SetsPhenixStyle();
    gSystem -> Exec( Form( "mkdir -p %s", outdir.c_str() ) );
    const std::string sys = cand + "/production/unfolding/sys/", run = cand + "/output/unfolding/NEWTREND/A1_scaled/perbin/";
    const char * cls[4] = { "0-10%", "10-30%", "30-50%", "50-90%" };
    const int col[6] = { kBlack, kAzure + 2, kRed + 1, kGreen + 3, kViolet - 1, kOrange + 7 };
    const int mk[6] = { 20, 21, 33, 34, 22, 24 };

    auto get = [&]( const std::string & fn, const std::string & name ) -> TObject *
    {
        TFile * f = TFile::Open( fn.c_str() ); if ( !f || f -> IsZombie() ) { std::cerr << "missing " << fn << std::endl; return nullptr; }
        TObject * o = f -> Get( name.c_str() ); if ( !o ) { std::cerr << "no " << name << " in " << fn << std::endl; f -> Close(); return nullptr; }
        o = o -> Clone( Form( "%s_%zu", name.c_str(), fn.size() + name.size() ) ); if ( o -> InheritsFrom( "TH1" ) ) ( (TH1 *) o ) -> SetDirectory( nullptr );
        f -> Close(); return o;
    };
    auto labels = [&]( int c, double x, double y, double s )
    {
        TLatex l; l.SetNDC(); l.SetTextSize( s );
        l.DrawLatex( x, y, "#it{#bf{sPHENIX}} Internal" );
        l.SetTextSize( 0.8 * s );
        l.DrawLatex( x, y - 1.1 * s, Form( "Au+Au #sqrt{s_{NN}} = 200 GeV, %s", cls[c] ) );
        l.DrawLatex( x, y - 2.1 * s, "anti-k_{t} R = 0.3, 30 < p_{T,1} < 43.2 GeV" );
    };
    // unit area over x_J >= 0.28 as density, so that all inputs compare
    auto norm = [&]( TH1D * h ) -> TH1D *
    {
        if ( !h ) return nullptr; double s = 0;
        for ( int b = 1; b <= h -> GetNbinsX(); ++b ) if ( h -> GetBinCenter( b ) >= 0.28 ) s += h -> GetBinContent( b ) * h -> GetBinWidth( b );
        if ( s > 0 ) h -> Scale( 1. / s );
        for ( int b = 1; b <= h -> GetNbinsX(); ++b ) if ( h -> GetBinCenter( b ) < 0.28 ) { h -> SetBinContent( b, 0 ); h -> SetBinError( b, 0 ); }
        return h;
    };
    auto density = [&]( TH1D * h ) -> TH1D *   // unit-sum per bin -> per unit x_J
    {
        if ( !h ) return nullptr; for ( int b = 1; b <= h -> GetNbinsX(); ++b ) { h -> SetBinContent( b, h -> GetBinContent( b ) / h -> GetBinWidth( b ) ); h -> SetBinError( b, h -> GetBinError( b ) / h -> GetBinWidth( b ) ); }
        return norm( h );
    };
    // bin errors: the unfolded histograms carry no usable errors; set them from the toy-based relative stat. (h_rel_stat, %)
    // of a sys file, or to zero for variations that use the same data as the reference (fully correlated)
    auto setstat = [&]( TH1D * h, const std::string & sysfile, int c ) -> TH1D *
    {
        if ( !h ) return nullptr; TH1D * r = sysfile.empty() ? nullptr : (TH1D *) get( sysfile, Form( "h_rel_stat_cent%d", c ) );
        for ( int b = 1; b <= h -> GetNbinsX(); ++b )
        {
            double e = 0; if ( r ) { const int rb = r -> FindBin( h -> GetBinCenter( b ) ); e = h -> GetBinContent( b ) * r -> GetBinContent( rb ) / 100.; }
            h -> SetBinError( b, e );
        }
        return h;
    };
    // overlay of four classes with a ratio panel to the first entry; corr = variations share the data of the reference,
    // ratio drawn without errors
    auto overlay = [&]( const std::string & name, const std::vector<std::vector<TH1D *>> & hs, const std::vector<std::string> & leg,
                        const char * rtitle, double rlo, double rhi, bool corr )
    {
        gStyle -> SetErrorX( 0 );
        auto * cv = new TCanvas( Form( "c_%s", name.c_str() ), "", 2000, 700 );
        for ( int c = 0; c < 4; ++c )
        {
            cv -> cd();
            auto * p1 = new TPad( Form( "p1_%d", c ), "", c * 0.25, 0.30, ( c + 1 ) * 0.25, 1.0 ); p1 -> SetBottomMargin( 0.02 ); p1 -> Draw();
            auto * p2 = new TPad( Form( "p2_%d", c ), "", c * 0.25, 0.0, ( c + 1 ) * 0.25, 0.30 ); p2 -> SetBottomMargin( 0.35 ); p2 -> SetTopMargin( 0.02 ); p2 -> Draw();
            p1 -> cd();
            auto * fr = p1 -> DrawFrame( 0.28, 0., 1.0, 5.0 ); fr -> GetYaxis() -> SetTitle( "1/N dN/dx_{J}" ); fr -> GetXaxis() -> SetLabelSize( 0 );
            auto * lg = new TLegend( 0.45, 0.50, 0.93, 0.70 ); lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextSize( 0.045 );
            for ( size_t k = 0; k < hs[c].size(); ++k )
            {
                TH1D * h = hs[c][k]; if ( !h ) continue;
                h -> SetLineColor( col[k] ); h -> SetMarkerColor( col[k] ); h -> SetMarkerStyle( mk[k] ); h -> SetMarkerSize( 1.0 );
                h -> Draw( "PE same" ); lg -> AddEntry( h, leg[k].c_str(), "p" );
            }
            lg -> Draw(); labels( c, 0.20, 0.88, 0.055 ); p1 -> RedrawAxis();
            p2 -> cd();
            auto * fr2 = p2 -> DrawFrame( 0.28, rlo, 1.0, rhi ); fr2 -> GetXaxis() -> SetTitle( "x_{J}" ); fr2 -> GetYaxis() -> SetTitle( rtitle );
            fr2 -> GetXaxis() -> SetLabelSize( 0.09 ); fr2 -> GetXaxis() -> SetTitleSize( 0.11 ); fr2 -> GetYaxis() -> SetLabelSize( 0.09 ); fr2 -> GetYaxis() -> SetTitleSize( 0.10 );
            fr2 -> GetYaxis() -> SetTitleOffset( 0.7 ); fr2 -> GetYaxis() -> SetNdivisions( 505 );
            TLine ln( 0.28, 1, 1.0, 1 ); ln.SetLineStyle( 2 ); ln.SetLineColor( kGray + 2 ); ln.DrawClone();
            for ( size_t k = 1; k < hs[c].size(); ++k )
            {
                if ( !hs[c][k] || !hs[c][0] ) continue;
                auto * r = (TH1D *) hs[c][k] -> Clone( Form( "r_%s_%d_%zu", name.c_str(), c, k ) ); r -> Divide( hs[c][0] );
                if ( corr ) for ( int b = 1; b <= r -> GetNbinsX(); ++b ) r -> SetBinError( b, 0 );
                r -> Draw( corr ? "P same" : "PE same" );
            }
            p2 -> RedrawAxis();
        }
        cv -> SaveAs( ( outdir + "/" + name + ".pdf" ).c_str() ); std::cout << "Wrote " << outdir << "/" << name << ".pdf" << std::endl;
    };

    // ---- results with the three projection treatments, and the breakdown
    for ( int c = 0; c < 4; ++c )
    {
        auto * hn = (TH1D *) get( sys + "NEWTREND_v2_projnone_perbin_w30.root", Form( "h_xj_cent%d", c ) );
        auto * gst = (TGraphAsymmErrors *) get( sys + "NEWTREND_v2_projnone_perbin_w30.root", Form( "g_stat_cent%d", c ) );
        const char * pv[3] = { "none", "direct", "x3" };
        const char * pl[3] = { "sys. without projection", "sys. with direct projection", "sys. with fine-bin #times3" };
        auto * cv = new TCanvas( Form( "c_result_cent%d", c ), "", 500, 500 );
        auto * fr = cv -> DrawFrame( 0.28, 0., 1.0, 4.2 ); fr -> GetXaxis() -> SetTitle( "x_{J}" ); fr -> GetYaxis() -> SetTitle( "1/N dN/dx_{J}" );
        auto * lg = new TLegend( 0.45, 0.56, 0.93, 0.74 ); lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextSize( 0.035 );
        for ( int k = 2; k >= 0; --k )
        {
            auto * g = (TGraphAsymmErrors *) get( sys + Form( "NEWTREND_v2_proj%s_perbin_w30.root", pv[k] ), Form( "g_sys_cent%d", c ) ); if ( !g ) continue;
            const int gc = k == 0 ? kGray + 1 : k == 1 ? kAzure + 2 : kRed + 1;
            if ( k == 0 ) { g -> SetFillColorAlpha( gc, 0.5 ); g -> SetLineWidth( 0 ); g -> Draw( "2 same" ); }
            else { g -> SetFillStyle( 0 ); g -> SetLineColor( gc ); g -> SetLineWidth( 2 ); g -> Draw( "5 same" ); }
            lg -> AddEntry( g, pl[k], k == 0 ? "f" : "l" );
        }
        if ( gst ) { gst -> SetMarkerStyle( 20 ); gst -> SetMarkerColor( kBlack ); gst -> SetLineColor( kBlack ); gst -> Draw( "P same" ); lg -> AddEntry( gst, "data, stat.", "p" ); }
        ( void ) hn;
        lg -> Draw(); labels( c, 0.20, 0.88, 0.045 ); cv -> RedrawAxis();
        cv -> SaveAs( Form( "%s/result_cent%d.pdf", outdir.c_str(), c ) );

        // breakdown, relative uncertainties in percent
        auto * cb = new TCanvas( Form( "c_sysbreak_cent%d", c ), "", 500, 500 );
        auto * fb = cb -> DrawFrame( 0.28, 0., 1.0, c == 0 ? 100. : 50. ); fb -> GetXaxis() -> SetTitle( "x_{J}" ); fb -> GetYaxis() -> SetTitle( "relative uncertainty [%]" );
        auto * lb = new TLegend( 0.19, 0.52, 0.93, 0.74 ); lb -> SetNColumns( 2 ); lb -> SetBorderSize( 0 ); lb -> SetFillStyle( 0 ); lb -> SetTextSize( 0.028 );
        const std::string fn = sys + "NEWTREND_v2_projnone_perbin_w30.root";
        const char * src[7] = { "stat", "jes_up", "jer_up", "prior", "comb", "tot_up", "nc" };
        const char * sl[7] = { "stat.", "JES (in situ) +", "JER +", "prior", "comb. (level, v_{22}, v_{33})", "total + (no proj.)", "comb. non-closure (not in tot.)" };
        const int sc[7] = { kBlack, kAzure + 2, kRed + 1, kGreen + 3, kViolet - 1, kGray + 2, kOrange + 7 };
        for ( int k = 0; k < 7; ++k )
        {
            auto * h = (TH1D *) get( fn, Form( "h_rel_%s_cent%d", src[k], c ) ); if ( !h ) continue;
            h -> SetLineColor( sc[k] ); h -> SetLineWidth( 2 ); h -> SetLineStyle( k == 6 ? 2 : 1 ); h -> Draw( "hist same" ); lb -> AddEntry( h, sl[k], "l" );
        }
        // projection terms from the files
        for ( int k = 1; k <= 2; ++k )
        {
            const std::string pf = k == 1 ? run + Form( "proj_direct/direct_cent%d.root", c ) : run + Form( "proj_x3/finebin_cent%d.root", c );
            auto * ha = (TH1D *) get( pf, k == 1 ? "h_xj_direct" : "h_xj_fine" ); auto * h0 = (TH1D *) get( pf, "h_xj_nom" ); if ( !ha || !h0 ) continue;
            auto * hr = (TH1D *) ha -> Clone( Form( "hprj_%d_%d", c, k ) ); hr -> Reset();
            for ( int b = 1; b <= ha -> GetNbinsX(); ++b ) if ( h0 -> GetBinContent( b ) > 0 && ha -> GetBinCenter( b ) >= 0.28 ) hr -> SetBinContent( b, 100. * std::fabs( ha -> GetBinContent( b ) / h0 -> GetBinContent( b ) - 1. ) );
            hr -> SetLineColor( k == 1 ? kAzure + 2 : kRed + 1 ); hr -> SetLineStyle( 3 ); hr -> SetLineWidth( 3 ); hr -> Draw( "hist same" );
            lb -> AddEntry( hr, k == 1 ? "proj.: direct" : "proj.: fine-bin #times3", "l" );
        }
        lb -> Draw(); labels( c, 0.20, 0.88, 0.045 ); cb -> RedrawAxis();
        cb -> SaveAs( Form( "%s/sysbreak_cent%d.pdf", outdir.c_str(), c ) );
    }

    // ---- projection options: nominal projection, direct, fine-bin x3
    {
        std::vector<std::vector<TH1D *>> hs( 4 );
        for ( int c = 0; c < 4; ++c )
        {
            hs[c].push_back( setstat( density( (TH1D *) get( run + Form( "proj_direct/direct_cent%d.root", c ), "h_xj_nom" ) ), sys + "NEWTREND_v2_projnone_perbin_w30.root", c ) );
            hs[c].push_back( setstat( density( (TH1D *) get( run + Form( "proj_direct/direct_cent%d.root", c ), "h_xj_direct" ) ), "", c ) );
            hs[c].push_back( setstat( density( (TH1D *) get( run + Form( "proj_x3/finebin_cent%d.root", c ), "h_xj_fine" ) ), "", c ) );
        }
        overlay( "proj_options", hs, { "nominal (projected)", "direct (split cells)", "fine-bin #times3" }, "option / nominal", 0.5, 1.5, true );
    }
    // ---- cross checks
    const std::string xm = cand + "/production/unfolding/crosschecks/xj_means_v1.root";
    {
        std::vector<std::vector<TH1D *>> hs( 4 );
        for ( int c = 0; c < 4; ++c ) { hs[c].push_back( setstat( norm( (TH1D *) get( xm, Form( "h_xj_excl_c%d", c ) ) ), sys + "NEWTREND_v2_projnone_perbin_w30.root", c ) );
                                       hs[c].push_back( setstat( norm( (TH1D *) get( xm, Form( "h_xj_incl_c%d", c ) ) ), "", c ) ); }
        overlay( "xc_inclusive", hs, { "exclusive, stat.", "inclusive" }, "incl. / excl.", 0.5, 1.5, true );
    }
    {
        std::vector<std::vector<TH1D *>> hs( 4 );
        for ( int c = 0; c < 4; ++c )
        {
            hs[c].push_back( setstat( norm( (TH1D *) get( sys + "NEWTREND_MAIN_v2_perbin_w30.root", Form( "h_xj_cent%d", c ) ) ), sys + "NEWTREND_MAIN_v2_perbin_w30.root", c ) );
            hs[c].push_back( setstat( norm( (TH1D *) get( sys + "NEWTREND_SAT_v2_perbin_w30.root", Form( "h_xj_cent%d", c ) ) ), sys + "NEWTREND_SAT_v2_perbin_w30.root", c ) );
        }
        overlay( "xc_bunch", hs, { "main bunch", "#pm5 ns bunches" }, "sat. / main", 0.5, 1.5, false );
    }
    {
        std::vector<std::vector<TH1D *>> hs( 4 );
        const char * fl[4] = { "red", "qq", "qggg", "mix38" };
        for ( int c = 0; c < 4; ++c ) for ( int k = 0; k < 4; ++k ) hs[c].push_back( setstat( norm( (TH1D *) get( xm, Form( "h_xj_%s_c%d", fl[k], c ) ) ), "", c ) );
        overlay( "xc_flavor", hs, { "tagged samples, all", "qq response", "qg+gg response", "38 % qq mix" }, "var. / all", 0.5, 1.5, true );
    }
    return 0;
}

#endif
