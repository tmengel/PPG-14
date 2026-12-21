#ifndef _W2_XCHK_XJ_V3_C_
#define _W2_XCHK_XJ_V3_C_
// v3 (2026-12-18): binning correction of the projection (proj_correction_v3.C). An entry may end in "%<file>::<hist>": the
// correction of that result per x_J bin (7 bins over 0.28-1, h_corr_<result>_cent<c> of proj_correction_v3.root); the projected
// yields are multiplied by it and the entry is normalised to unit area over 0.28-1 (bins below are set to zero), as the corrected
// result. The statistical errors may be given as "@<file>.root::<hist>" (relative errors of that 7-bin histogram, e.g. h_xj_after
// of proj_correction_stat_v1.C) instead of an uncertainties directory. Else as v2.
// v2 (2026-12-17): legend clear of the points (two columns from five entries, frame maximum from the legend position); else as v1.
// w2_xchk_xj_v2.C (2026-12-17): one cross check of the A2W_AAJES_IS nominal for one centrality class: unfolded
// x_J of a reference and of variants, normalised to unit area, upper panel; variant / reference, lower panel; <x_J> over 0.28-1.0.
// Same projection as xjSystematics_v2.C / xj_means_v1.C: h_flat_unfold_pt1pt2_<BAYES_ITERATIONS-1>, leading bins wlo-whi
// (8-10 = 30-43.2 GeV), histo_opps::project_xj. An entry whose path ends in "::<hist>" is read as a ready x_J TH1 instead
// (projection outputs: direct_cent<c>.root::h_xj_direct).
// Statistical errors: relative errors of hp_xj_range_<range>_<it> of an uncertainties directory (response toys (+) data toys),
// given per entry after "@" ("label=path@uncdir"); without it the entry is drawn without errors. The nominal statistical error
// is also drawn as a grey band around 1 in the ratio panel. <x_J> errors use the bin errors as uncorrelated (approximation).
// entries: "label=path[@uncdir];label=path[@uncdir];..." , first entry = reference (black, closed), then kAzure+2, kRed+1, ...
// Output: <outdir>/<tag>_cent<c>.pdf and lines "XCHK <tag> <class> <label> <mean> <err>" on stdout.
//   root -l -b -q 'w2_xchk_xj_v3.C+("<config>","<entries>","<tag>","<outdir>",<class>,"<legend header>")'
#include <sPhenixStyle.C>
#include <dijetana/read_binning.h>
#include <dijetana/histo_opps.h>

#include <TCanvas.h>
#include <TFile.h>
#include <TGraphAsymmErrors.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TProfile.h>
#include <TStyle.h>
#include <TSystem.h>

#include <cmath>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

int w2_xchk_xj_v3( const std::string & config,
                   const std::string & entries,
                   const std::string & tag,
                   const std::string & outdir,
                   const int cls,
                   const std::string & header = "",
                   const int range = 1,
                   const double rlo = 0.5,
                   const double rhi = 1.5 )
{
    SetsPhenixStyle();
    gStyle -> SetErrorX( 0 );
    read_binning rb( config.c_str() );
    const int nbins = rb.get_nbins(), it = rb.get_bayes_iterations() - 1;
    float fpt[64], fxj[64];
    rb.get_pt_bins( fpt );
    rb.get_xj_bins( fxj );
    const int sub_bin = rb.get_measure_subleading_bin(), wlo = rb.get_measure_region( range ), whi = rb.get_measure_region( range + 1 );
    std::vector<double> ptb( nbins + 1 ), xjb( nbins + 1 );
    for ( int i = 0; i <= nbins; ++i ) { ptb[i] = fpt[i]; xjb[i] = fxj[i]; }
    const char * cent[4] = { "0-10%", "10-30%", "30-50%", "50-90%" };
    const int col[7] = { kBlack, kAzure + 2, kRed + 1, kGreen + 3, kViolet - 1, kOrange + 7, kGray + 2 };   // seventh entry added 2026-12-18 (w2_xchk_var_v4.sh)
    const int mk[7] = { 20, 25, 24, 27, 26, 32, 28 };
    const double dx[7] = { 0, -0.010, 0.010, -0.005, 0.005, 0.0, 0.0 };

    // x_J of one entry, normalised to unit area over all bins, with the relative errors of the uncertainties directory
    auto get_xj = [&]( const std::string & lab, const std::string & spec, const std::string & unc, const std::string & corr ) -> TH1D *
    {
        std::string path = spec, hname;
        const size_t cc = spec.find( "::" );
        if ( cc != std::string::npos ) { path = spec.substr( 0, cc ); hname = spec.substr( cc + 2 ); }
        TFile * f = TFile::Open( path.c_str() );
        if ( !f || f -> IsZombie() ) { std::cout << "XCHK " << tag << " " << lab << " missing " << path << std::endl; return nullptr; }
        auto * hx = new TH1D( Form( "hx_%s", lab.c_str() ), "", nbins, xjb.data() );
        hx -> SetDirectory( nullptr );
        if ( !hname.empty() )
        {
            auto * h = (TH1 *) f -> Get( hname.c_str() );
            if ( !h || h -> GetNbinsX() != nbins ) { std::cout << "XCHK " << tag << " " << lab << " no " << hname << std::endl; f -> Close(); return nullptr; }
            for ( int b = 1; b <= nbins; ++b ) hx -> SetBinContent( b, h -> GetBinContent( b ) * ( h -> GetBinWidth( b ) > 0 ? 1. : 0. ) );
            // ready histograms may be densities: convert back to yields per bin if the integral with widths is ~1
            double s1 = 0, s2 = 0;
            for ( int b = 1; b <= nbins; ++b ) { s1 += h -> GetBinContent( b ); s2 += h -> GetBinContent( b ) * h -> GetBinWidth( b ); }
            if ( std::fabs( s2 - 1 ) < 0.02 && std::fabs( s1 - 1 ) > 0.02 ) for ( int b = 1; b <= nbins; ++b ) hx -> SetBinContent( b, h -> GetBinContent( b ) * h -> GetBinWidth( b ) );
        }
        else
        {
            auto * hf = (TH1 *) f -> Get( Form( "h_flat_unfold_pt1pt2_%d", it ) );
            if ( !hf ) { std::cout << "XCHK " << tag << " " << lab << " no h_flat_unfold_pt1pt2_" << it << std::endl; f -> Close(); return nullptr; }
            TH2D h2( Form( "h2_%s", lab.c_str() ), "", nbins, ptb.data(), nbins, ptb.data() );
            h2.SetDirectory( nullptr );
            for ( int ib = 0; ib < nbins * nbins; ++ib ) h2.SetBinContent( h2.GetBin( ib / nbins + 1, ib % nbins + 1 ), hf -> GetBinContent( ib + 1 ) );
            histo_opps::project_xj( &h2, hx, nbins, wlo, whi, sub_bin, nbins - 2 );
        }
        f -> Close();
        // v3: binning correction of this result
        if ( !corr.empty() )
        {
            const size_t c2 = corr.find( "::" );
            TFile * fc = c2 == std::string::npos ? nullptr : TFile::Open( corr.substr( 0, c2 ).c_str() );
            auto * hc = fc && !fc -> IsZombie() ? (TH1 *) fc -> Get( corr.substr( c2 + 2 ).c_str() ) : nullptr;
            if ( !hc ) { std::cout << "XCHK " << tag << " " << lab << " no correction " << corr << std::endl; return nullptr; }
            for ( int b = 1; b <= nbins; ++b )
            {
                const double x = hx -> GetBinCenter( b );
                const int bc = hc -> FindBin( x );
                const bool in = x > 0.28 && x < 1.0 && bc >= 1 && bc <= hc -> GetNbinsX() && std::fabs( hc -> GetBinLowEdge( bc ) - hx -> GetBinLowEdge( b ) ) < 1e-3;
                hx -> SetBinContent( b, in ? hx -> GetBinContent( b ) * hc -> GetBinContent( bc ) : 0. );
            }
            fc -> Close();
        }
        double sa = 0;
        for ( int b = 1; b <= nbins; ++b ) sa += hx -> GetBinContent( b );
        if ( sa <= 0 ) return nullptr;
        std::vector<double> rel( nbins + 1, 0. );
        const size_t ur = unc.find( ".root::" );
        if ( ur != std::string::npos )
        {
            TFile * fu = TFile::Open( unc.substr( 0, ur + 5 ).c_str() );
            auto * he = fu && !fu -> IsZombie() ? (TH1 *) fu -> Get( unc.substr( ur + 7 ).c_str() ) : nullptr;
            if ( !he ) { std::cout << "XCHK " << tag << " " << lab << " no errors " << unc << std::endl; return nullptr; }
            for ( int b = 1; b <= nbins; ++b )
            {
                const int be = he -> FindBin( hx -> GetBinCenter( b ) );
                if ( be >= 1 && be <= he -> GetNbinsX() && he -> GetBinContent( be ) > 0 ) rel[b] = std::pow( he -> GetBinError( be ) / he -> GetBinContent( be ), 2 );
            }
            fu -> Close();
        }
        else if ( !unc.empty() )
        {
            for ( const char * fn : { "uncertainties", "datastat" } )
            {
                TFile * fu = TFile::Open( Form( "%s/%s_AA_cent_%d_r03_nominal.root", unc.c_str(), fn, cls ) );
                if ( !fu || fu -> IsZombie() ) continue;
                auto * p = (TProfile *) fu -> Get( Form( "hp_xj_range_%d_%d", range, it ) );
                if ( p ) for ( int b = 1; b <= nbins; ++b ) if ( p -> GetBinContent( b ) > 0 ) rel[b] += std::pow( p -> GetBinError( b ) / p -> GetBinContent( b ), 2 );
                fu -> Close();
            }
        }
        for ( int b = 1; b <= nbins; ++b )
        {
            const double v = hx -> GetBinContent( b ) / ( sa * hx -> GetBinWidth( b ) );
            hx -> SetBinContent( b, v );
            hx -> SetBinError( b, v * std::sqrt( rel[b] ) );
        }
        return hx;
    };
    auto mean_xj = [&]( TH1D * h, double & err ) -> double
    {
        double s = 0, sx = 0;
        for ( int b = 1; b <= nbins; ++b ) { const double x = h -> GetBinCenter( b ); if ( x < 0.28 || x > 1.0 ) continue; const double y = h -> GetBinContent( b ) * h -> GetBinWidth( b ); s += y; sx += y * x; }
        const double m = s > 0 ? sx / s : -1;
        double e2 = 0;
        for ( int b = 1; b <= nbins; ++b ) { const double x = h -> GetBinCenter( b ); if ( x < 0.28 || x > 1.0 ) continue; const double ey = h -> GetBinError( b ) * h -> GetBinWidth( b ); e2 += std::pow( ( x - m ) / s * ey, 2 ); }
        err = std::sqrt( e2 );
        return m;
    };

    std::vector<std::string> labs;
    std::vector<TH1D *> hs;
    std::stringstream ss( entries );
    std::string tok;
    while ( std::getline( ss, tok, ';' ) )
    {
        const size_t e = tok.find( '=' );
        if ( e == std::string::npos ) continue;
        std::string lab = tok.substr( 0, e ), rest = tok.substr( e + 1 ), unc, corr;
        const size_t pc = rest.find( '%' );
        if ( pc != std::string::npos ) { corr = rest.substr( pc + 1 ); rest = rest.substr( 0, pc ); }
        const size_t a = rest.find( '@' );
        if ( a != std::string::npos ) { unc = rest.substr( a + 1 ); rest = rest.substr( 0, a ); }
        TH1D * h = get_xj( Form( "%s_%zu", tag.c_str(), labs.size() ), rest, unc, corr );
        labs.push_back( lab );
        hs.push_back( h );
    }
    if ( hs.empty() || !hs[0] ) { std::cout << "XCHK " << tag << " reference missing" << std::endl; return 1; }

    gSystem -> Exec( Form( "mkdir -p %s", outdir.c_str() ) );
    auto * c = new TCanvas( Form( "c_%s_%d", tag.c_str(), cls ), "", 500, 700 );
    auto * pu = new TPad( "pu", "", 0, 0.30, 1, 1 );
    auto * pl = new TPad( "pl", "", 0, 0, 1, 0.30 );
    pu -> SetBottomMargin( 0.02 );
    pl -> SetTopMargin( 0.02 );
    pl -> SetBottomMargin( 0.35 );
    pu -> Draw();
    pl -> Draw();
    const double xlo = 0.25, xhi = 1.02;
    double ymax = 0;
    for ( auto * h : hs ) if ( h ) for ( int b = 1; b <= nbins; ++b ) if ( h -> GetBinCenter( b ) > 0.28 ) ymax = std::max( ymax, h -> GetBinContent( b ) + h -> GetBinError( b ) );
    // v2: legend in two columns from five entries on; the frame maximum keeps the highest point below the legend
    const int ncol = hs.size() >= 5 ? 2 : 1;
    const int nrow = ( (int) hs.size() + ncol - 1 ) / ncol + ( ( !header.empty() || ncol == 2 ) ? 1 : 0 );
    const double leg_lo = 0.625 - 0.052 * nrow;
    pu -> cd();
    TH1 * fu = pu -> DrawFrame( xlo, 0, xhi, 1.08 * ymax * 0.93 / ( leg_lo - 0.02 ) );
    fu -> GetXaxis() -> SetLabelSize( 0 );
    fu -> GetYaxis() -> SetTitle( "1/N_{pair} dN_{pair}/dx_{J}" );
    fu -> GetYaxis() -> SetNdivisions( 505 );
    pl -> cd();
    TH1 * fl = pl -> DrawFrame( xlo, rlo, xhi, rhi );
    fl -> GetXaxis() -> SetTitle( "x_{J}" );
    const std::string rshort = labs[0].substr( 0, labs[0].find( " (" ) );
    fl -> GetYaxis() -> SetTitle( rshort.size() <= 8 ? Form( "Ratio to %s", rshort.c_str() ) : "Ratio to first" );
    for ( TAxis * ax : { fl -> GetXaxis(), fl -> GetYaxis() } ) { ax -> SetLabelSize( 0.11 ); ax -> SetTitleSize( 0.12 ); }
    fl -> GetYaxis() -> SetTitleSize( 0.10 );
    fl -> GetYaxis() -> SetTitleOffset( 0.62 );
    fl -> GetXaxis() -> SetTitleOffset( 1.2 );
    fl -> GetYaxis() -> SetNdivisions( 505 );
    TLine one( xlo, 1, xhi, 1 );
    one.SetLineStyle( 2 );
    one.SetLineColor( kGray + 2 );
    one.Draw();
    auto * band = new TGraphAsymmErrors();
    for ( int b = 1; b <= nbins; ++b )
    {
        const double x = hs[0] -> GetBinCenter( b ), y = hs[0] -> GetBinContent( b );
        if ( x < 0.28 || !( y > 0 ) ) continue;
        const double e = hs[0] -> GetBinError( b ) / y;
        const int i = band -> GetN();
        band -> SetPoint( i, x, 1 );
        band -> SetPointError( i, 0.015, 0.015, e, e );
    }
    band -> SetFillColorAlpha( kGray + 1, 0.45 );
    band -> SetLineWidth( 0 );
    band -> Draw( "2 same" );

    auto * lg = new TLegend( 0.19, leg_lo, 0.93, 0.625 );
    lg -> SetNColumns( ncol );
    lg -> SetBorderSize( 0 );
    lg -> SetFillStyle( 0 );
    lg -> SetTextSize( ncol == 2 ? 0.034 : 0.038 );
    if ( ncol == 2 ) lg -> SetHeader( header.empty() ? "Variation, #LTx_{J}#GT" : Form( "%s, #LTx_{J}#GT", header.c_str() ) );
    else if ( !header.empty() ) lg -> SetHeader( header.c_str() );
    for ( size_t k = 0; k < hs.size(); ++k )
    {
        if ( !hs[k] ) continue;
        double err = 0;
        const double m = mean_xj( hs[k], err );
        std::cout << "XCHK " << tag << " " << cls << " " << labs[k] << " " << m << " " << err << std::endl;
        auto * g = new TGraphAsymmErrors();
        auto * r = new TGraphAsymmErrors();
        for ( int b = 1; b <= nbins; ++b )
        {
            const double x = hs[k] -> GetBinCenter( b ), y = hs[k] -> GetBinContent( b ), a = hs[0] -> GetBinContent( b );
            if ( x < 0.28 || !( y > 0 ) ) continue;
            const int i = g -> GetN();
            g -> SetPoint( i, x + dx[k % 7], y );
            g -> SetPointError( i, 0, 0, hs[k] -> GetBinError( b ), hs[k] -> GetBinError( b ) );
            if ( k > 0 && a > 0 )
            {
                const int j = r -> GetN();
                const double er = hs[k] -> GetBinError( b ) / a;
                r -> SetPoint( j, x + dx[k % 7], y / a );
                r -> SetPointError( j, 0, 0, er, er );
            }
        }
        for ( auto * q : { g, r } )
        {
            q -> SetMarkerStyle( mk[k % 7] );
            q -> SetMarkerColor( col[k % 7] );
            q -> SetLineColor( col[k % 7] );
            q -> SetMarkerSize( 1.2 );
            q -> SetLineWidth( 2 );
        }
        pu -> cd();
        g -> Draw( "PZ same" );
        if ( k > 0 ) { pl -> cd(); r -> Draw( "PZ same" ); }
        lg -> AddEntry( g, ncol == 2 ? Form( "%s, %.3f", labs[k].c_str(), m ) : Form( "%s, #LTx_{J}#GT = %.3f", labs[k].c_str(), m ), "p" );
    }
    pu -> cd();
    lg -> Draw();
    TLatex t;
    t.SetNDC();
    t.SetTextSize( 0.050 );
    t.DrawLatex( 0.19, 0.86, "#it{#bf{sPHENIX}} Internal" );
    t.SetTextSize( 0.040 );
    t.DrawLatex( 0.19, 0.80, "Au+Au #sqrt{s_{NN}} = 200 GeV" );
    t.DrawLatex( 0.19, 0.75, Form( "anti-k_{t} R = 0.3, %s", cent[cls] ) );
    t.DrawLatex( 0.19, 0.70, Form( "%.1f < p_{T,1} < %.1f GeV", ptb[wlo], ptb[whi] ) );
    t.DrawLatex( 0.19, 0.65, Form( "p_{T,2} > %.1f GeV, unfolded", ptb[sub_bin] ) );
    pu -> RedrawAxis();
    pl -> cd();
    pl -> RedrawAxis();
    const std::string out = Form( "%s/%s_cent%d.pdf", outdir.c_str(), tag.c_str(), cls );
    c -> SaveAs( out.c_str() );
    std::cout << "Wrote " << out << std::endl;
    return 0;
}

#endif
