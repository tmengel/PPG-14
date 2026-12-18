#ifndef _COMB_CLOSURE_ANA_C_
#define _COMB_CLOSURE_ANA_C_
// Reco-level closure of the combinatoric subtraction, analysis step (lead 23, 2026-12-12).
// Input: the per-sample outputs of comb_closure_fill.C (condor/analysis/comb_closure.job), summed with their response weights;
//   samples named in <exclude> (comma separated basenames, default jet5: the response drops jet5 to avoid its fake pairs) are skipped.
// Procedure = makeUnfoldingHists.C (data, nominal config), per class c and reco bin (i, j):
//   f(dphi) = p0 (1 + 2 v22 cos 2dphi + 2 v33 cos 3dphi); p0 scaled so that the mean of f over 0.8-2.5 equals the mean of the exclusive
//   sideband (FLOW_NORM_MODE 1); background = nbins_diff * mean of f over [7pi/8, pi]; signal = max(0, N_window - background).
//   Harmonics are set to 0 where the DATA eta-gap pair count over 0-2.5 is below the number of bins (the data rule; the data counts decide,
//   so the simulation follows the same per-bin choice as data).
//   Two harmonic choices: (dt) the data trend FLOW_A2/A3_TREND_C<c> of the config; (own) the simulation's own trend: v22, v33 fitted
//   free (0-0.5, chi2, Sumw2) to the simulated eta-gap pairs (|deta| > 0.8) summed over leading bins 7-12, per sub-leading bin, then a
//   straight line in pT2 (the data trend was made from the 25-30 GeV leading bin; summed here for statistics).
// Reference = truth-matched reco dijets (MM: both legs matched to a truth jet) in the same window. Chi2 of (S - MM): S - MM = (non-MM
//   pairs in the window) - background, which are disjoint regions, so sigma^2 = sum w^2 (non-MM in window) + R^2 sum w^2 (sideband),
//   R = background / sideband sum.
// Data subtracted fraction: the same function on the data per-bin histograms h_dphi_exclusive_i_j / h_dphi_eta_inclusive_i_j of
//   <datadir>/unfolding_hists_preload_AA_cent_<c>_r03_nominal.root, data trend.
// Output: <outdir>/comb_closure_{pt2,xj,fraction,vn}_cent<lo>-<hi>.pdf (one file per class), <outdir>/comb_closure_summary.txt.
//   root -l -b -q 'comb_closure_ana.C("<fill dir>","jet5","<datadir>","<config>","<outdir>")'

#include <dijetana/read_binning.h>
#include <sPhenixStyle.C>

#include <TCanvas.h>
#include <TEnv.h>
#include <TF1.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TMath.h>
#include <TPad.h>
#include <TString.h>
#include <TSystem.h>

#include <algorithm>

#include <cmath>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

int comb_closure_ana( const std::string & indir,
                         const std::string & exclude,
                         const std::string & datadir,
                         const std::string & config,
                         const std::string & outdir = "output/plots/comb_closure" )
{
    SetsPhenixStyle();
    gStyle -> SetOptStat( 0 );
    gSystem -> Exec( Form( "mkdir -p %s", outdir.c_str() ) );

    read_binning rb( config.c_str() );
    const int nb = 15;
    if( rb.get_nbins() != nb ) { std::cout << "expected " << nb << " bins, config has " << rb.get_nbins() << std::endl; return 1; }
    float fedges[ 64 ];
    rb.get_pt_bins( fedges );
    double edges[ nb + 1 ];
    for( int k = 0; k <= nb; k++ ) edges[ k ] = fedges[ k ];
    const float dphicut = rb.get_dphicut();
    const float zlo = rb.get_zyam_region_low(), zhi = rb.get_zyam_region_high();
    const float flo = rb.get_flow_fit_low(), fhi = rb.get_flow_fit_high();
    const float nbins_diff = ( TMath::Pi() - dphicut ) / ( TMath::Pi() / 32. );
    const int ilo = 7, ihi = 12, ncl = 4;
    const std::vector< std::string > cats = { "all", "MM", "MU", "UM", "UU", "M12" };
    const std::vector< std::string > clname = { "0-10 %", "10-30 %", "30-50 %", "50-90 %" };
    const std::vector< std::vector< int > > wins = { { 7 }, { 8, 9 }, { 10, 11 } };
    const double xj_ref = edges[ nb ];

    // ---- sum the samples
    std::vector< std::string > excl;
    { std::stringstream ss( exclude ); std::string t; while( std::getline( ss, t, ',' ) ) if( !t.empty() ) excl.push_back( t ); }
    std::map< std::string, TH1D * > hs;
    std::vector< std::string > used;
    void * dir = gSystem -> OpenDirectory( indir.c_str() );
    if( !dir ) { std::cout << "cannot open " << indir << std::endl; return 1; }
    std::vector< std::string > files;
    while( const char * e = gSystem -> GetDirEntry( dir ) ) { std::string s( e ); if( s.size() > 5 && s.substr( s.size() - 5 ) == ".root" ) files.push_back( s ); }
    gSystem -> FreeDirectory( dir );
    std::sort( files.begin(), files.end() );
    for( const auto & fn : files )
    {
        const std::string base = fn.substr( 0, fn.size() - 5 );
        if( std::find( excl.begin(), excl.end(), base ) != excl.end() ) { std::cout << "excluded " << base << std::endl; continue; }
        auto * f = TFile::Open( ( indir + "/" + fn ).c_str() );
        if( !f || f -> IsZombie() ) { std::cout << "bad file " << fn << std::endl; return 1; }
        used.push_back( base );
        for( int c = 0; c < ncl; c++ ) for( int i = ilo; i <= ihi; i++ ) for( int j = 0; j <= i; j++ )
        {
            std::vector< std::string > names;
            for( const auto & k : cats ) names.push_back( Form( "h_ex_%s_c%d_%d_%d", k.c_str(), c, i, j ) );
            names.push_back( Form( "h_etain_c%d_%d_%d", c, i, j ) );
            for( const auto & n : names )
            {
                auto * h = ( TH1D * ) f -> Get( n.c_str() );
                if( !h ) { std::cout << "missing " << n << " in " << fn << std::endl; return 1; }
                if( !hs.count( n ) ) { hs[ n ] = ( TH1D * ) h -> Clone(); hs[ n ] -> SetDirectory( nullptr ); }
                else hs[ n ] -> Add( h );
            }
        }
        f -> Close();
    }
    if( used.empty() ) { std::cout << "no input files" << std::endl; return 1; }
    auto H = [ & ]( const std::string & k, int c, int i, int j ) { return hs[ Form( "h_ex_%s_c%d_%d_%d", k.c_str(), c, i, j ) ]; };
    auto HE = [ & ]( int c, int i, int j ) { return hs[ Form( "h_etain_c%d_%d_%d", c, i, j ) ]; };

    // ---- the data procedure on one exclusive histogram; returns background, R = background / sideband sum, N_window
    struct Est { double bkg { 0 }, R { 0 }, win { 0 }, side_w2 { 0 }; };
    auto estimate = [ & ]( TH1D * hex, double a2, double a3 )
    {
        Est e;
        auto shape = [ & ]( double x ) { return 1 + 2 * a2 * std::cos( 2 * x ) + 2 * a3 * std::cos( 3 * x ); };
        auto integ = [ & ]( double a, double b ) { return ( b - a ) + a2 * ( std::sin( 2 * b ) - std::sin( 2 * a ) ) + 2. / 3. * a3 * ( std::sin( 3 * b ) - std::sin( 3 * a ) ); };
        ( void ) shape;
        const int b1 = hex -> FindBin( zlo ), b2 = hex -> FindBin( zhi );
        double w2 = 0;
        const double side = hex -> IntegralAndError( b1, b2, w2 );
        const double side_mean = side / ( b2 - b1 + 1 );
        const double fit_mean = integ( zlo, zhi ) / ( zhi - zlo );
        const double p0 = fit_mean > 0 ? side_mean / fit_mean : 0;
        e.bkg = nbins_diff * p0 * integ( dphicut, TMath::Pi() ) / ( TMath::Pi() - dphicut );
        e.R = side > 0 ? e.bkg / side : 0;
        e.side_w2 = w2 * w2;
        e.win = hex -> Integral( hex -> FindBin( dphicut ), -1 );
        return e;
    };
    auto clamp = []( double v ) { return std::min( 0.5, std::max( 0.0, v ) ); };
    auto ptc = [ & ]( int j ) { return 0.5 * ( edges[ j ] + edges[ j + 1 ] ); };

    TEnv env( config.c_str() );
    std::ofstream txt( outdir + "/comb_closure_summary.txt" );
    txt << "# comb closure v3, samples:";
    for( const auto & u : used ) txt << " " << u;
    txt << "\n# excluded: " << exclude << "; harmonics-zero rule from the data eta-gap counts\n";

    // canvases (one page per class)
    auto * c_pt2 = new TCanvas( "c_pt2", "", 1800, 800 );
    auto * c_xj = new TCanvas( "c_xj", "", 1800, 800 );
    auto * c_fr = new TCanvas( "c_fr", "", 1800, 650 );
    auto * c_vn = new TCanvas( "c_vn", "", 1000, 500 );
    const std::string p_pt2 = outdir + "/comb_closure_pt2", p_xj = outdir + "/comb_closure_xj";
    const std::string p_fr = outdir + "/comb_closure_fraction", p_vn = outdir + "/comb_closure_vn";
    const std::vector< std::string > cltag = { "cent0-10", "cent10-30", "cent30-50", "cent50-90" };
    auto page = [ & ]( const std::string & stem, int c ) { return stem + "_" + cltag[ c ] + ".pdf"; };   // one file per class (ROOT keeps one open PDF stream)
    std::vector< TObject * > keep;

    auto label = [ & ]( double x, double y, int c, const std::string & extra, double size )
    {
        TLatex l; l.SetNDC(); l.SetTextSize( size );
        l.DrawLatex( x, y, "#it{#bf{sPHENIX}} Internal" );
        l.SetTextSize( size * 0.85 );
        l.DrawLatex( x, y - 1.1 * size, "PYTHIA 8 + HIJING, reco level" );
        l.DrawLatex( x, y - 2.2 * size, Form( "anti-k_{t} R = 0.3, %s", clname[ c ].c_str() ) );
        if( !extra.empty() ) l.DrawLatex( x, y - 3.3 * size, extra.c_str() );
    };

    for( int c = 0; c < ncl; c++ )
    {
        // data trend
        double a2p0 = 0, a2p1 = 0, a3p0 = 0, a3p1 = 0;
        sscanf( env.GetValue( Form( "FLOW_A2_TREND_C%d", c ), "0:0" ), "%lf:%lf", &a2p0, &a2p1 );
        sscanf( env.GetValue( Form( "FLOW_A3_TREND_C%d", c ), "0:0" ), "%lf:%lf", &a3p0, &a3p1 );

        // own trend: v22, v33 free per sub-leading bin on eta-gap pairs summed over leading bins 7-12
        auto * g2 = new TGraphErrors(); auto * g3 = new TGraphErrors(); keep.push_back( g2 ); keep.push_back( g3 );
        TF1 fv( "fv", "[0]*(1+2*[1]*cos(2*x)+2*[2]*cos(3*x))", flo, fhi );
        for( int j = 1; j <= ihi; j++ )
        {
            TH1D * hsum = nullptr;
            for( int i = std::max( ilo, j ); i <= ihi; i++ )
            {
                if( !hsum ) { hsum = ( TH1D * ) HE( c, i, j ) -> Clone( Form( "hsum_%d_%d", c, j ) ); hsum -> SetDirectory( nullptr ); }
                else hsum -> Add( HE( c, i, j ) );
            }
            if( !hsum ) continue;
            const double neff = hsum -> GetEffectiveEntries();
            if( neff < 50 ) { delete hsum; continue; }
            const double m = hsum -> Integral( hsum -> FindBin( flo ), hsum -> FindBin( fhi ) ) / ( hsum -> FindBin( fhi ) - hsum -> FindBin( flo ) + 1 );
            fv.SetParameters( m, 0.01, 0.01 );
            fv.SetParLimits( 0, 0, 100 * m + 1 ); fv.SetParLimits( 1, 0, 0.5 ); fv.SetParLimits( 2, 0, 0.5 );
            hsum -> Fit( &fv, "0RQ" );
            const int n = g2 -> GetN();
            g2 -> SetPoint( n, ptc( j ), fv.GetParameter( 1 ) ); g2 -> SetPointError( n, 0, fv.GetParError( 1 ) );
            g3 -> SetPoint( n, ptc( j ), fv.GetParameter( 2 ) ); g3 -> SetPointError( n, 0, fv.GetParError( 2 ) );
            txt << Form( "own-fit c%d j%d pT2 %.1f neff %.0f v22 %.4f +- %.4f v33 %.4f +- %.4f\n", c, j, ptc( j ), neff,
                         fv.GetParameter( 1 ), fv.GetParError( 1 ), fv.GetParameter( 2 ), fv.GetParError( 2 ) );
            delete hsum;
        }
        double o2p0 = 0, o2p1 = 0, o3p0 = 0, o3p1 = 0;
        if( g2 -> GetN() >= 2 )
        {
            TF1 l2( "l2", "pol1", 0, 80 ), l3( "l3", "pol1", 0, 80 );
            g2 -> Fit( &l2, "0Q" ); g3 -> Fit( &l3, "0Q" );
            o2p0 = l2.GetParameter( 0 ); o2p1 = l2.GetParameter( 1 ); o3p0 = l3.GetParameter( 0 ); o3p1 = l3.GetParameter( 1 );
        }
        txt << Form( "class %d data trend v22 %.4f + %.5f pT2, v33 %.4f + %.5f pT2 | own trend v22 %.4f + %.5f pT2, v33 %.4f + %.5f pT2\n",
                     c, a2p0, a2p1, a3p0, a3p1, o2p0, o2p1, o3p0, o3p1 );

        // vn page
        c_vn -> cd(); c_vn -> Clear(); c_vn -> Divide( 2, 1 );
        for( int h = 0; h < 2; h++ )
        {
            c_vn -> cd( h + 1 );
            gPad -> SetLeftMargin( 0.18 ); gPad -> SetRightMargin( 0.04 ); gPad -> SetTopMargin( 0.05 );
            auto * fr = gPad -> DrawFrame( 5, -0.02, 60, h == 0 ? 0.45 : 0.25 );
            fr -> SetTitle( Form( ";p_{T,2} [GeV];%s", h == 0 ? "v_{22}" : "v_{33}" ) );
            auto * g = h == 0 ? g2 : g3;
            g -> SetMarkerStyle( 24 ); g -> SetMarkerColor( kAzure + 2 ); g -> SetLineColor( kAzure + 2 ); g -> Draw( "P" );
            auto * ld = new TF1( Form( "ld_%d_%d", c, h ), "[0]+[1]*x", 5, 60 ); keep.push_back( ld );
            ld -> SetParameters( h == 0 ? a2p0 : a3p0, h == 0 ? a2p1 : a3p1 ); ld -> SetLineColor( kBlack ); ld -> Draw( "same" );
            auto * lo = new TF1( Form( "lo_%d_%d", c, h ), "[0]+[1]*x", 5, 60 ); keep.push_back( lo );
            lo -> SetParameters( h == 0 ? o2p0 : o3p0, h == 0 ? o2p1 : o3p1 ); lo -> SetLineColor( kAzure + 2 ); lo -> SetLineStyle( 2 ); lo -> Draw( "same" );
            label( 0.22, 0.88, c, "", 0.045 );
            auto * lg = new TLegend( 0.22, 0.58, 0.70, 0.72 ); keep.push_back( lg );
            lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextSize( 0.035 );
            lg -> AddEntry( g, "sim. eta-gap pairs, free fit", "p" );
            lg -> AddEntry( lo, "sim. own trend (line)", "l" );
            lg -> AddEntry( ld, "data trend (config)", "l" );
            lg -> Draw();
        }
        c_vn -> SaveAs( page( p_vn, c ).c_str() );

        // data file for the harmonics rule and the data fraction
        auto * fd = TFile::Open( Form( "%s/unfolding_hists_preload_AA_cent_%d_r03_nominal.root", datadir.c_str(), c ) );
        const bool have_data = fd && !fd -> IsZombie();
        if( !have_data ) std::cout << "no data preload for class " << c << ": harmonics rule from the simulation effective entries" << std::endl;
        auto harm_on = [ & ]( int i, int j )
        {
            TH1 * he = have_data ? ( TH1 * ) fd -> Get( Form( "h_dphi_eta_inclusive_%d_%d", i, j ) ) : ( TH1 * ) HE( c, i, j );
            if( !he ) return false;
            const int nover = he -> FindBin( fhi ) - he -> FindBin( flo );
            const double cnt = have_data ? he -> Integral( he -> FindBin( flo ), he -> FindBin( fhi ) ) : he -> GetEffectiveEntries();
            return ( int ) cnt >= nover;
        };

        // per-bin results
        // index: [mode 0 = dt, 1 = own][i][j]
        double S[ 2 ][ nb ][ nb ] = {}, V[ 2 ][ nb ][ nb ] = {}, B[ 2 ][ nb ][ nb ] = {};
        double MM[ nb ][ nb ] = {}, MMe2[ nb ][ nb ] = {}, M12[ nb ][ nb ] = {}, WIN[ nb ][ nb ] = {}, FD[ nb ][ nb ] = {}, BD[ nb ][ nb ] = {};
        for( int i = ilo; i <= ihi; i++ ) for( int j = 1; j <= i; j++ )
        {
            const bool on = harm_on( i, j );
            const double v2d = on ? clamp( a2p0 + a2p1 * ptc( j ) ) : 0, v3d = on ? clamp( a3p0 + a3p1 * ptc( j ) ) : 0;
            const double v2o = on ? clamp( o2p0 + o2p1 * ptc( j ) ) : 0, v3o = on ? clamp( o3p0 + o3p1 * ptc( j ) ) : 0;
            auto * ha = H( "all", c, i, j ); auto * hm = H( "MM", c, i, j );
            const int wb = ha -> FindBin( dphicut );
            double e_mm = 0, e_all = 0;
            MM[ i ][ j ] = hm -> IntegralAndError( wb, -1, e_mm );
            WIN[ i ][ j ] = ha -> IntegralAndError( wb, -1, e_all );
            MMe2[ i ][ j ] = e_mm * e_mm;
            M12[ i ][ j ] = H( "M12", c, i, j ) -> Integral( wb, -1 );
            const double nonmm_w2 = std::max( 0.0, e_all * e_all - e_mm * e_mm );   // non-MM pairs are a disjoint subset of all
            for( int m = 0; m < 2; m++ )
            {
                const Est e = estimate( ha, m == 0 ? v2d : v2o, m == 0 ? v3d : v3o );
                B[ m ][ i ][ j ] = e.bkg;
                S[ m ][ i ][ j ] = std::max( 0.0, e.win - e.bkg );
                V[ m ][ i ][ j ] = nonmm_w2 + e.R * e.R * e.side_w2;
            }
            if( have_data )
            {
                auto * hd = ( TH1D * ) fd -> Get( Form( "h_dphi_exclusive_%d_%d", i, j ) );
                if( hd )
                {
                    const Est e = estimate( hd, v2d, v3d );
                    FD[ i ][ j ] = e.win; BD[ i ][ j ] = e.bkg;
                }
            }
        }

        // ---- pages: pT2 and x_J closure, fraction
        for( int obs = 0; obs < 2; obs++ )
        {
            auto * cv = obs == 0 ? c_pt2 : c_xj;
            cv -> cd(); cv -> Clear();
            for( int w = 0; w < 3; w++ )
            {
                const auto & wi = wins[ w ];
                // histograms over j (pT2) or k = i - j (x_J)
                TH1D * hS[ 2 ], * hM, * hR[ 2 ];
                double xjed[ nb + 1 ];
                for( int k = 0; k <= nb; k++ ) xjed[ k ] = edges[ k ] / xj_ref;
                for( int m = 0; m < 2; m++ )
                {
                    hS[ m ] = obs == 0 ? new TH1D( Form( "hS%d_%d_%d_%d", obs, c, w, m ), "", nb, edges ) : new TH1D( Form( "hS%d_%d_%d_%d", obs, c, w, m ), "", nb, xjed );
                    hS[ m ] -> Sumw2(); keep.push_back( hS[ m ] );
                }
                hM = ( TH1D * ) hS[ 0 ] -> Clone( Form( "hM%d_%d_%d", obs, c, w ) ); hM -> Reset(); keep.push_back( hM );
                for( const int i : wi ) for( int j = 1; j <= i; j++ )
                {
                    const int bin = obs == 0 ? j + 1 : nb - ( i - j );   // x_J bin of index difference k = i - j: [edge(nb-1-k), edge(nb-k)] / pT ref
                    for( int m = 0; m < 2; m++ )
                    {
                        hS[ m ] -> SetBinContent( bin, hS[ m ] -> GetBinContent( bin ) + S[ m ][ i ][ j ] );
                        hS[ m ] -> SetBinError( bin, std::sqrt( std::pow( hS[ m ] -> GetBinError( bin ), 2 ) + V[ m ][ i ][ j ] + MMe2[ i ][ j ] ) );
                    }
                    hM -> SetBinContent( bin, hM -> GetBinContent( bin ) + MM[ i ][ j ] );
                    hM -> SetBinError( bin, std::sqrt( std::pow( hM -> GetBinError( bin ), 2 ) + MMe2[ i ][ j ] ) );
                }
                // chi2 of S - MM with sigma^2 = non-MM window + background terms (bins with MM > 0)
                double chi2[ 2 ] = { 0, 0 }; int ndf = 0;
                for( int b = 1; b <= nb; b++ )
                {
                    if( !( hM -> GetBinContent( b ) > 0 ) ) continue;
                    ndf++;
                    for( int m = 0; m < 2; m++ )
                    {
                        double var = 0;
                        for( const int i : wi ) for( int j = 1; j <= i; j++ )
                        {
                            const int bin = obs == 0 ? j + 1 : nb - ( i - j );
                            if( bin == b ) var += V[ m ][ i ][ j ];
                        }
                        if( var > 0 ) chi2[ m ] += std::pow( hS[ m ] -> GetBinContent( b ) - hM -> GetBinContent( b ), 2 ) / var;
                    }
                }
                // per unit width
                for( auto * h : { hS[ 0 ], hS[ 1 ], hM } ) h -> Scale( 1.0, "width" );
                for( int m = 0; m < 2; m++ ) { hR[ m ] = ( TH1D * ) hS[ m ] -> Clone( Form( "hR%d_%d_%d_%d", obs, c, w, m ) ); hR[ m ] -> Divide( hM ); keep.push_back( hR[ m ] ); }

                const double x0 = w / 3.0, x1 = ( w + 1 ) / 3.0;
                auto * pt = new TPad( Form( "pt%d_%d_%d", obs, c, w ), "", x0, 0.30, x1, 1.0 ); keep.push_back( pt );
                auto * pb = new TPad( Form( "pb%d_%d_%d", obs, c, w ), "", x0, 0.0, x1, 0.30 ); keep.push_back( pb );
                pt -> SetBottomMargin( 0.02 ); pt -> SetTopMargin( 0.05 ); pt -> SetRightMargin( 0.04 ); pt -> SetLeftMargin( 0.18 ); pt -> SetLogy();
                pb -> SetBottomMargin( 0.35 ); pb -> SetTopMargin( 0.02 ); pb -> SetRightMargin( 0.04 ); pb -> SetLeftMargin( 0.18 );
                cv -> cd(); pt -> Draw(); pb -> Draw();
                pt -> cd();
                const double xa = obs == 0 ? edges[ 1 ] : edges[ 15 - ( wi.back() ) ] / xj_ref, xb = obs == 0 ? edges[ wi.back() + 1 ] : 1.0;
                double ymax = 0, ymin = 1e30;
                for( int b = 1; b <= nb; b++ ) if( hM -> GetBinContent( b ) > 0 ) { ymax = std::max( ymax, hM -> GetBinContent( b ) ); ymin = std::min( ymin, hM -> GetBinContent( b ) ); }
                if( ymax <= 0 ) ymax = 1, ymin = 1e-3;
                auto * fr = pt -> DrawFrame( xa, ymin * 0.2, xb, ymax * 3000 );
                fr -> SetTitle( obs == 0 ? ";;dN_{pair}/dp_{T,2} [a.u. / GeV]" : ";;dN_{pair}/dx_{J} [a.u.]" );
                fr -> GetXaxis() -> SetLabelSize( 0 );
                fr -> GetYaxis() -> SetTitleSize( 0.06 ); fr -> GetYaxis() -> SetLabelSize( 0.055 ); fr -> GetYaxis() -> SetTitleOffset( 1.3 );
                hM -> SetFillColorAlpha( kAzure + 2, 0.35 ); hM -> SetLineColor( kAzure + 2 ); hM -> SetMarkerSize( 0 ); hM -> Draw( "E2 same" );
                hS[ 0 ] -> SetMarkerStyle( 20 ); hS[ 0 ] -> SetMarkerColor( kBlack ); hS[ 0 ] -> SetLineColor( kBlack ); hS[ 0 ] -> Draw( "PE same" );
                hS[ 1 ] -> SetMarkerStyle( 24 ); hS[ 1 ] -> SetMarkerColor( kRed + 1 ); hS[ 1 ] -> SetLineColor( kRed + 1 ); hS[ 1 ] -> Draw( "PE same" );
                const double plo = edges[ wi.front() ], phi = edges[ wi.back() + 1 ];
                label( 0.22, 0.88, c, Form( "%.1f < p_{T,1} < %.1f GeV", plo, phi ), 0.055 );
                auto * lg = new TLegend( 0.22, 0.47, 0.95, 0.66 ); keep.push_back( lg );
                lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextSize( 0.045 );
                lg -> AddEntry( hM, "truth-matched (MM)", "f" );
                lg -> AddEntry( hS[ 0 ], Form( "subtr., data v_{n}: #chi^{2}/ndf %.1f/%d", chi2[ 0 ], ndf ), "pe" );
                lg -> AddEntry( hS[ 1 ], Form( "subtr., sim. own v_{n}: #chi^{2}/ndf %.1f/%d", chi2[ 1 ], ndf ), "pe" );
                lg -> Draw();
                pt -> RedrawAxis();
                pb -> cd();
                auto * frr = pb -> DrawFrame( xa, 0.5, xb, 1.5 );
                frr -> SetTitle( obs == 0 ? ";p_{T,2} [GeV];subtr. / MM" : ";x_{J};subtr. / MM" );
                frr -> GetXaxis() -> SetTitleSize( 0.13 ); frr -> GetXaxis() -> SetLabelSize( 0.11 ); frr -> GetXaxis() -> SetTitleOffset( 1.1 );
                frr -> GetYaxis() -> SetTitleSize( 0.11 ); frr -> GetYaxis() -> SetLabelSize( 0.10 ); frr -> GetYaxis() -> SetTitleOffset( 0.7 ); frr -> GetYaxis() -> SetNdivisions( 505 );
                auto * one = new TLine( xa, 1, xb, 1 ); one -> SetLineStyle( 2 ); one -> SetLineColor( kGray + 2 ); one -> Draw(); keep.push_back( one );
                hR[ 0 ] -> Draw( "PE same" ); hR[ 1 ] -> Draw( "PE same" );
                pb -> RedrawAxis();
                txt << Form( "%s c%d window %.1f-%.1f: chi2/ndf data trend %.2f/%d, own trend %.2f/%d\n", obs == 0 ? "pT2" : "xJ", c, plo, phi, chi2[ 0 ], ndf, chi2[ 1 ], ndf );
            }
            cv -> SaveAs( page( obs == 0 ? p_pt2 : p_xj, c ).c_str() );
        }

        // fraction page and integrated numbers
        c_fr -> cd(); c_fr -> Clear(); c_fr -> Divide( 3, 1 );
        for( int w = 0; w < 3; w++ )
        {
            const auto & wi = wins[ w ];
            auto mk = [ & ]( const char * n ) { auto * h = new TH1D( Form( "%s_%d_%d", n, c, w ), "", nb, edges ); keep.push_back( h ); return h; };
            auto * hfd = mk( "hfd" ), * hfs = mk( "hfs" ), * hfo = mk( "hfo" ), * hft = mk( "hft" );
            double sw = 0, smm = 0, sb0 = 0, sb1 = 0, sm12 = 0, dw = 0, db = 0, ss0 = 0, ss1 = 0;
            for( int j = 1; j <= wi.back(); j++ )
            {
                double w_ = 0, mm_ = 0, b0 = 0, b1 = 0, fw = 0, fb = 0;
                for( const int i : wi ) { if( j > i ) continue; w_ += WIN[ i ][ j ]; mm_ += MM[ i ][ j ]; b0 += B[ 0 ][ i ][ j ]; b1 += B[ 1 ][ i ][ j ];
                    fw += FD[ i ][ j ]; fb += BD[ i ][ j ]; sm12 += M12[ i ][ j ]; ss0 += S[ 0 ][ i ][ j ]; ss1 += S[ 1 ][ i ][ j ]; }
                if( w_ > 0 ) { hfs -> SetBinContent( j + 1, b0 / w_ ); hfo -> SetBinContent( j + 1, b1 / w_ ); hft -> SetBinContent( j + 1, 1 - mm_ / w_ ); }
                if( fw > 0 ) { hfd -> SetBinContent( j + 1, fb / fw ); hfd -> SetBinError( j + 1, std::sqrt( fb ) / fw ); }
                if( j >= 2 ) { sw += w_; smm += mm_; sb0 += b0; sb1 += b1; dw += fw; db += fb; }
            }
            c_fr -> cd( w + 1 );
            gPad -> SetLeftMargin( 0.18 ); gPad -> SetRightMargin( 0.04 ); gPad -> SetTopMargin( 0.05 );
            auto * fr = gPad -> DrawFrame( edges[ 1 ], 0, edges[ wi.back() + 1 ], 1.35 );
            fr -> SetTitle( ";p_{T,2} [GeV];background / pairs in #Delta#phi > 7#pi/8" );
            hfd -> SetMarkerStyle( 20 ); hfd -> SetMarkerColor( kBlack ); hfd -> SetLineColor( kBlack ); hfd -> Draw( "PE same" );
            hfs -> SetMarkerStyle( 24 ); hfs -> SetMarkerColor( kAzure + 2 ); hfs -> SetLineColor( kAzure + 2 ); hfs -> Draw( "P same" );
            hfo -> SetMarkerStyle( 25 ); hfo -> SetMarkerColor( kRed + 1 ); hfo -> SetLineColor( kRed + 1 ); hfo -> Draw( "P same" );
            hft -> SetLineColor( kGreen + 3 ); hft -> SetLineWidth( 2 ); hft -> Draw( "HIST same" );
            label( 0.22, 0.88, c, Form( "%.1f < p_{T,1} < %.1f GeV", edges[ wi.front() ], edges[ wi.back() + 1 ] ), 0.045 );
            auto * lg = new TLegend( 0.22, 0.50, 0.95, 0.69 ); keep.push_back( lg );
            lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextSize( 0.035 );
            lg -> AddEntry( hfd, "data, data trend", "pe" );
            lg -> AddEntry( hfs, "sim., data trend", "p" );
            lg -> AddEntry( hfo, "sim., own trend", "p" );
            lg -> AddEntry( hft, "sim. true (1 - MM / all)", "l" );
            lg -> Draw();
            txt << Form( "fraction c%d window %.1f-%.1f (pT2 >= 10.07): sim window %.4g MM %.4g M12 %.4g | true comb %.3f | est dt %.3f own %.3f | "
                         "S/MM dt %.3f own %.3f | data window %.0f bkg %.0f frac %.3f\n",
                         c, edges[ wi.front() ], edges[ wi.back() + 1 ], sw, smm, sm12, sw > 0 ? 1 - smm / sw : 0, sw > 0 ? sb0 / sw : 0, sw > 0 ? sb1 / sw : 0,
                         smm > 0 ? ss0 / smm : 0, smm > 0 ? ss1 / smm : 0, dw, db, dw > 0 ? db / dw : 0 );
        }
        c_fr -> SaveAs( page( p_fr, c ).c_str() );
        if( fd ) fd -> Close();
    }
    txt.close();
    std::cout << "Wrote " << outdir << "/comb_closure_{pt2,xj,fraction,vn}_<class>.pdf and comb_closure_summary.txt" << std::endl;
    return 0;
}
#endif
