#ifndef _COMB_BKG_CHECKS_V2_C_
#define _COMB_BKG_CHECKS_V2_C_
// comb_bkg_checks_v2.C (2026-12-23): comb_bkg_checks_v1.C with the figures corrected (statistical errors in the ratio panel, legends clear of the
// labels and points); tables unchanged. Header of v1: checks of the combinatoric background of the chain "final_v2" on the stored delta-phi
// histograms, for the questions on Fig. 1 of the paper draft (J. Nagle, 12-23, items 1, 3, 4). Nothing of the result is changed.
// The background of a (pT1, pT2) bin is rebuilt as in makeUnfoldingHists_v3.C: shape 1 + 2 v22 cos 2x + 2 v33 cos 3x (+ 2 v44 cos 4x),
// level from the exclusive pairs in the sideband 0.8-2.5. Four shapes are compared:
//   trend      v22, v33 from the pT2 trends of the config (the result)
//   trend+v4   v22, v33 from the trends, v44 fitted per bin to the |Delta eta| > 0.8 inclusive pairs over 0-2.5 (FLOW_FIT_V4: 1)
//   free       v22, v33 fitted per bin (limits 0-0.5, as the chain without the trend keys)
//   free+v4    v22, v33, v44 fitted per bin
// Parts:
//   1. band: change of the background in the signal window (delta phi >= 7 pi / 8) for the level, v22 and v33 variations of the
//      systematic uncertainty, and the residual of the exclusive pairs to the background in the sideband (rms, chi2);
//   2. signal S = window pairs - background, background B and S / B per (pT1, pT2) bin and summed, for the four shapes;
//   3. figures: S / B against pT2 and against the reco x_J of the bin centers; delta-phi distributions of the lowest pT2 bins.
// Inputs : histdir  <store>/runs/nominal/unfolding_hists (unfolding_hists_preload_AA_cent_<c>_r03_nominal.root: h_dphi_exclusive_<i>_<j>,
//                   h_dphi_eta_inclusive_<i>_<j>)
//          confdir  configs/unfolding_final_v2 (binning_AA.config and the COMBFIT / COMBLVL variations)
// Outputs: <outdir>/comb_bkg_checks.txt, sb_vs_pt2.pdf, sb_vs_xj.pdf, dphi_lowpt2_cent<c>.pdf, dphi_sum_cent<c>.pdf
//   root -l -b -q 'comb_bkg_checks_v2.C("<histdir>","<confdir>","<outdir>")'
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
#include <TSystem.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

int comb_bkg_checks_v2( const std::string & histdir, const std::string & confdir, const std::string & outdir = "plots/comb_bkg_checks" )
{
    SetsPhenixStyle();
    TH1::AddDirectory( kFALSE );
    gSystem -> Exec( ( "mkdir -p " + outdir ).c_str() );

    const int k_ncent = 4;
    const double k_pi = TMath::Pi();
    const double k_side_lo = 0.8, k_side_hi = 2.5;
    const char * k_cent[ k_ncent ] = { "0-10%", "10-30%", "30-50%", "50-90%" };
    const int k_col[ k_ncent ] = { kBlack, kAzure + 2, kRed + 1, kGreen + 3 };
    const std::vector< std::string > k_vars = { "COMBFIT2Up", "COMBFIT2Dn", "COMBFIT3Up", "COMBFIT3Dn", "COMBLVLUp", "COMBLVLDown" };
    const char * k_mode[ 4 ] = { "trend", "trend+v4", "free", "free+v4" };

    struct Conf
    {
        bool ok { false };
        int nb { 15 };
        double ptmin { 7 }, alpha { 1.19951 }, dcut { 7 * TMath::Pi() / 8 }, low_fit { 0 }, high_fit { 2.5 };
        double err_shift { 0 }, lvl_shift { 0 };
        int err_which { 0 };
        double a2[ 4 ][ 2 ] {}, a3[ 4 ][ 2 ] {}, c2[ 4 ][ 3 ] {}, c3[ 4 ][ 3 ] {}, m2[ 4 ] {}, m3[ 4 ] {};
    };
    auto read_conf = [ & ]( const std::string & name ) -> Conf
    {
        Conf c;
        const std::string path = confdir + "/" + name;
        if ( gSystem -> AccessPathName( path.c_str() ) )
        {
            std::cout << "comb_bkg_checks_v2 - missing config " << path << std::endl;
            return c;
        }
        TEnv e( path.c_str() );
        c.ok = true;
        c.nb = e.GetValue( "nbins", 15 );
        c.ptmin = e.GetValue( "minimum", 7.0 );
        c.alpha = e.GetValue( "alpha", 1.19951 );
        c.dcut = e.GetValue( "dphi_top", 1.0 ) * k_pi / e.GetValue( "dphi_bottom", 2.0 );
        c.low_fit = e.GetValue( "FLOW_FIT_LOW", 0.0 );
        c.high_fit = e.GetValue( "FLOW_FIT_HIGH", 2.5 );
        c.err_shift = e.GetValue( "FLOW_ERR_SHIFT", 0.0 );
        c.err_which = e.GetValue( "FLOW_ERR_WHICH", 0 );
        c.lvl_shift = e.GetValue( "FLOW_LEVEL_SHIFT", 0.0 );
        for ( int k = 0; k < k_ncent; ++k )
        {
            sscanf( e.GetValue( Form( "FLOW_A2_TREND_C%d", k ), "0:0" ), "%lf:%lf", &c.a2[ k ][ 0 ], &c.a2[ k ][ 1 ] );
            sscanf( e.GetValue( Form( "FLOW_A3_TREND_C%d", k ), "0:0" ), "%lf:%lf", &c.a3[ k ][ 0 ], &c.a3[ k ][ 1 ] );
            sscanf( e.GetValue( Form( "FLOW_A2_TREND_COV_C%d", k ), "0:0:0" ), "%lf:%lf:%lf", &c.c2[ k ][ 0 ], &c.c2[ k ][ 1 ], &c.c2[ k ][ 2 ] );
            sscanf( e.GetValue( Form( "FLOW_A3_TREND_COV_C%d", k ), "0:0:0" ), "%lf:%lf:%lf", &c.c3[ k ][ 0 ], &c.c3[ k ][ 1 ], &c.c3[ k ][ 2 ] );
            c.m2[ k ] = e.GetValue( Form( "FLOW_A2_TREND_MAX_C%d", k ), 1e9 );
            c.m3[ k ] = e.GetValue( Form( "FLOW_A3_TREND_MAX_C%d", k ), 1e9 );
        }
        return c;
    };
    const Conf nom = read_conf( "binning_AA.config" );
    if ( !nom.ok ) return 1;
    std::vector< Conf > var_conf;
    for ( const auto & v : k_vars ) var_conf.push_back( read_conf( "binning_" + v + "_AA.config" ) );
    std::vector< double > ptb( nom.nb + 1 );
    for ( int i = 0; i <= nom.nb; ++i ) ptb[ i ] = nom.ptmin * std::pow( nom.alpha, i );

    auto shape_int = []( double v2, double v3, double v4, double a, double b )
    {
        return ( b - a ) + v2 * ( std::sin( 2 * b ) - std::sin( 2 * a ) ) + 2.0 / 3.0 * v3 * ( std::sin( 3 * b ) - std::sin( 3 * a ) )
               + 0.5 * v4 * ( std::sin( 4 * b ) - std::sin( 4 * a ) );
    };
    auto * ffit = new TF1( "ffit", "[0] * ( 1 + 2 * [1] * cos( 2.0 * x ) + 2 * [2] * cos( 3.0 * x ) + 2 * [3] * cos( 4.0 * x ) )", 0, 2.5 );
    // harmonics of one bin for a shape mode (0 trend, 1 trend + v4, 2 free, 3 free + v4) and a configuration (trend variations)
    auto harmonics = [ & ]( const Conf & cf, int mode, int c, int j, TH1D * g, double v[ 3 ] ) -> bool
    {
        v[ 0 ] = v[ 1 ] = v[ 2 ] = 0;
        const int b_lo = g -> FindBin( cf.low_fit ), b_hi = g -> FindBin( cf.high_fit );
        if ( g -> Integral( b_lo, b_hi ) < b_hi - b_lo ) return true;   // too few pairs: flat background, as the chain
        const double ptc = 0.5 * ( ptb[ j ] + ptb[ j + 1 ] ), p2 = std::min( ptc, cf.m2[ c ] ), p3 = std::min( ptc, cf.m3[ c ] );
        double v2 = std::min( 0.5, std::max( 0.0, cf.a2[ c ][ 0 ] + cf.a2[ c ][ 1 ] * p2 ) );
        double v3 = std::min( 0.5, std::max( 0.0, cf.a3[ c ][ 0 ] + cf.a3[ c ][ 1 ] * p3 ) );
        if ( mode > 0 )
        {
            ffit -> SetRange( cf.low_fit, cf.high_fit );
            for ( int p = 0; p < 4; ++p ) ffit -> ReleaseParameter( p );
            ffit -> SetParameters( g -> Integral( b_lo, b_hi ) / ( b_hi - b_lo + 1 ), 0, 0, 0 );
            ffit -> SetParLimits( 0, 0, 1e9 );
            if ( mode >= 2 )
            {
                ffit -> SetParLimits( 1, 0, 0.5 );
                ffit -> SetParLimits( 2, 0, 0.5 );
            }
            else
            {
                ffit -> FixParameter( 1, v2 );
                ffit -> FixParameter( 2, v3 );
            }
            if ( mode == 1 || mode == 3 ) ffit -> SetParLimits( 3, -0.5, 0.5 );
            else ffit -> FixParameter( 3, 0 );
            g -> Fit( ffit, "0RLQ" );
            v2 = ffit -> GetParameter( 1 );
            v3 = ffit -> GetParameter( 2 );
            v[ 2 ] = ffit -> GetParameter( 3 );
        }
        if ( std::fabs( cf.err_shift ) > 1e-6 )
        {
            const double e2 = std::sqrt( std::max( 0.0, cf.c2[ c ][ 0 ] + 2 * p2 * cf.c2[ c ][ 1 ] + p2 * p2 * cf.c2[ c ][ 2 ] ) );
            const double e3 = std::sqrt( std::max( 0.0, cf.c3[ c ][ 0 ] + 2 * p3 * cf.c3[ c ][ 1 ] + p3 * p3 * cf.c3[ c ][ 2 ] ) );
            if ( cf.err_which != 3 ) v2 = std::min( 0.5, std::max( 0.0, v2 + cf.err_shift * e2 ) );
            if ( cf.err_which == 3 ) v3 = std::min( 0.5, std::max( 0.0, v3 + cf.err_shift * e3 ) );
        }
        v[ 0 ] = v2;
        v[ 1 ] = v3;
        return true;
    };
    auto make_bkg = [ & ]( const Conf & cf, int mode, int c, int j, TH1D * h, TH1D * g, TH1D * out ) -> bool
    {
        out -> Reset();
        double v[ 3 ];
        harmonics( cf, mode, c, j, g, v );
        const int s0 = h -> FindBin( k_side_lo ), s1 = h -> FindBin( k_side_hi );
        const double side_sum = h -> Integral( s0, s1 ), side_mean = side_sum / ( s1 - s0 + 1 );
        const double shape_side = shape_int( v[ 0 ], v[ 1 ], v[ 2 ], k_side_lo, k_side_hi ) / ( k_side_hi - k_side_lo );
        if ( !( shape_side > 0 ) ) return false;
        double level = side_mean / shape_side;
        if ( std::fabs( cf.lvl_shift ) > 1e-6 && side_sum > 0 ) level *= 1.0 + cf.lvl_shift / std::sqrt( side_sum );
        const double bw = h -> GetBinWidth( 1 );
        for ( int k = 1; k <= out -> GetNbinsX(); ++k )
        {
            const double a = out -> GetBinLowEdge( k ), b = a + out -> GetBinWidth( k );
            out -> SetBinContent( k, level * shape_int( v[ 0 ], v[ 1 ], v[ 2 ], a, b ) / bw );
        }
        return true;
    };

    std::ofstream txt( ( outdir + "/comb_bkg_checks.txt" ).c_str() );
    txt << "# comb_bkg_checks_v2: combinatoric background of final_v2 on the stored delta-phi histograms (" << histdir << ")\n";
    txt << "# window = delta phi >= 7 pi / 8; sideband 0.8-2.5; pT bins [GeV]:";
    for ( int i = 1; i <= 11; ++i ) txt << Form( " %.2f", ptb[ i ] );
    txt << "\n";

    const int k_i0 = 7, k_i1 = 10, k_j0 = 1;   // leading bins 25-30, 30-36, 36-43.2 GeV; sub-leading from 8.4 GeV
    TGraphErrors * g_sb_pt2[ k_ncent ][ 3 ] {}, * g_sb_xj[ k_ncent ][ 3 ] {};
    for ( int c = 0; c < k_ncent; ++c )
    {
        const std::string infile = histdir + Form( "/unfolding_hists_preload_AA_cent_%d_r03_nominal.root", c );
        auto * f = TFile::Open( infile.c_str() );
        if ( !f || f -> IsZombie() )
        {
            std::cout << "comb_bkg_checks_v2 - cannot open " << infile << std::endl;
            return 1;
        }
        txt << "\n===== Au+Au " << k_cent[ c ] << " =====\n";
        TH1D * h_ex[ 2 ] {}, * h_gap[ 2 ] {}, * h_b[ 2 ][ 4 ] {};          // sums: 0 = leading >= 25 GeV (figure), 1 = leading 30-43.2 GeV (measurement)
        std::vector< TH1D * > h_bv[ 2 ];
        TH1D * tmp = nullptr;
        for ( int i = k_i0; i < nom.nb; ++i )
        {
            for ( int j = k_j0; j <= i; ++j )
            {
                auto * h = static_cast< TH1D * >( f -> Get( Form( "h_dphi_exclusive_%d_%d", i, j ) ) );
                auto * g = static_cast< TH1D * >( f -> Get( Form( "h_dphi_eta_inclusive_%d_%d", i, j ) ) );
                if ( !h || !g ) continue;
                if ( !tmp )
                {
                    tmp = static_cast< TH1D * >( h -> Clone( "tmp" ) );
                    for ( int s = 0; s < 2; ++s )
                    {
                        h_ex[ s ] = static_cast< TH1D * >( h -> Clone( Form( "h_ex_%d_%d", c, s ) ) );
                        h_ex[ s ] -> Reset();
                        h_gap[ s ] = static_cast< TH1D * >( h_ex[ s ] -> Clone( Form( "h_gap_%d_%d", c, s ) ) );
                        for ( int m = 0; m < 4; ++m ) h_b[ s ][ m ] = static_cast< TH1D * >( h_ex[ s ] -> Clone( Form( "h_b_%d_%d_%d", c, s, m ) ) );
                        for ( size_t v = 0; v < k_vars.size(); ++v ) h_bv[ s ].push_back( static_cast< TH1D * >( h_ex[ s ] -> Clone( Form( "h_bv_%d_%d_%zu", c, s, v ) ) ) );
                    }
                }
                const int s0 = h -> FindBin( k_side_lo ), s1 = h -> FindBin( k_side_hi );
                auto * gs = static_cast< TH1D * >( g -> Clone( "gs" ) );   // inclusive pairs scaled to the exclusive sideband of the bin
                if ( gs -> Integral( s0, s1 ) > 0 ) gs -> Scale( h -> Integral( s0, s1 ) / gs -> Integral( s0, s1 ) );
                for ( int s = 0; s < 2; ++s )
                {
                    if ( s == 1 && ( i < 8 || i > 9 ) ) continue;
                    h_ex[ s ] -> Add( h );
                    h_gap[ s ] -> Add( gs );
                    for ( int m = 0; m < 4; ++m ) if ( make_bkg( nom, m, c, j, h, g, tmp ) ) h_b[ s ][ m ] -> Add( tmp );
                    for ( size_t v = 0; v < k_vars.size(); ++v ) if ( var_conf[ v ].ok && make_bkg( var_conf[ v ], 0, c, j, h, g, tmp ) ) h_bv[ s ][ v ] -> Add( tmp );
                }
                delete gs;
            }
        }
        if ( !tmp )
        {
            std::cout << "comb_bkg_checks_v2 - no delta-phi histograms in " << infile << std::endl;
            return 1;
        }
        const int w0 = h_ex[ 0 ] -> FindBin( nom.dcut + 1e-6 ), wn = h_ex[ 0 ] -> GetNbinsX();
        const int s0 = h_ex[ 0 ] -> FindBin( k_side_lo ), s1 = h_ex[ 0 ] -> FindBin( k_side_hi );
        for ( int s = 0; s < 2; ++s )
        {
            txt << ( s == 0 ? "-- sum over leading >= 25 GeV, sub-leading >= 8.4 GeV (selection of Fig. 1)\n" : "-- sum over leading 30-43.2 GeV, sub-leading >= 8.4 GeV\n" );
            const double nwin = h_ex[ s ] -> Integral( w0, wn ), bnom = h_b[ s ][ 0 ] -> Integral( w0, wn );
            txt << Form( "  window pairs %.0f, background %.1f, signal %.1f, S/B %.4f\n", nwin, bnom, nwin - bnom, ( nwin - bnom ) / bnom );
            double q2 = 0;
            for ( size_t v = 0; v + 1 < k_vars.size(); v += 2 )
            {
                const double up = h_bv[ s ][ v ] -> Integral( w0, wn ) / bnom - 1, dn = h_bv[ s ][ v + 1 ] -> Integral( w0, wn ) / bnom - 1;
                txt << Form( "  %-11s %+.3f %%   %-11s %+.3f %%  of the window background\n", k_vars[ v ].c_str(), 100 * up, k_vars[ v + 1 ].c_str(), 100 * dn );
                q2 += std::pow( std::max( std::fabs( up ), std::fabs( dn ) ), 2 );
            }
            txt << Form( "  band (level, v22, v33 in quadrature): %.2f %% of the window background, %.2f %% of the signal\n", 100 * std::sqrt( q2 ), 100 * std::sqrt( q2 ) * bnom / ( nwin - bnom ) );
            // sideband residual of the exclusive pairs and of the scaled inclusive pairs to the background
            for ( int m = 0; m < 4; ++m )
            {
                double chi2 = 0, r2 = 0, e2 = 0, chi2g = 0, r2g = 0;
                int n = 0;
                for ( int k = s0; k <= s1; ++k )
                {
                    const double b = h_b[ s ][ m ] -> GetBinContent( k ), y = h_ex[ s ] -> GetBinContent( k ), ey = h_ex[ s ] -> GetBinError( k );
                    const double yg = h_gap[ s ] -> GetBinContent( k ), eg = h_gap[ s ] -> GetBinError( k );
                    if ( b <= 0 || ey <= 0 ) continue;
                    chi2 += std::pow( ( y - b ) / ey, 2 );
                    r2 += std::pow( y / b - 1, 2 );
                    e2 += std::pow( ey / b, 2 );
                    if ( eg > 0 ) chi2g += std::pow( ( yg - b ) / eg, 2 );
                    r2g += std::pow( yg / b - 1, 2 );
                    ++n;
                }
                txt << Form( "  sideband, shape %-9s: exclusive / background - 1 rms %.2f %% (stat rms %.2f %%), chi2 / n %.1f / %d; scaled inclusive rms %.2f %%, chi2 %.1f\n",
                             k_mode[ m ], 100 * std::sqrt( r2 / n ), 100 * std::sqrt( e2 / n ), chi2, n, 100 * std::sqrt( r2g / n ), chi2g );
            }
            for ( int m = 1; m < 4; ++m )
            {
                const double bm = h_b[ s ][ m ] -> Integral( w0, wn );
                txt << Form( "  shape %-9s: window background %+.2f %%, signal %+.2f %% against the trend\n", k_mode[ m ], 100 * ( bm / bnom - 1 ), 100 * ( ( nwin - bm ) / ( nwin - bnom ) - 1 ) );
            }
        }
        // per-bin table and S / B graphs
        txt << "-- per (pT1, pT2) bin: window pairs N, background B (trend), S = N - B, S/B, and S of the other shapes relative to the trend\n";
        txt << "   pT1 bin     pT2 bin        N        B        S     S/B    dS/S(trend+v4)  dS/S(free)  dS/S(free+v4)   v44(trend+v4)\n";
        for ( int i = k_i0; i < k_i1; ++i )
        {
            g_sb_pt2[ c ][ i - k_i0 ] = new TGraphErrors();
            g_sb_xj[ c ][ i - k_i0 ] = new TGraphErrors();
            for ( int j = k_j0; j <= i; ++j )
            {
                auto * h = static_cast< TH1D * >( f -> Get( Form( "h_dphi_exclusive_%d_%d", i, j ) ) );
                auto * g = static_cast< TH1D * >( f -> Get( Form( "h_dphi_eta_inclusive_%d_%d", i, j ) ) );
                if ( !h || !g ) continue;
                const double n = h -> Integral( w0, wn );
                double b[ 4 ] {};
                for ( int m = 0; m < 4; ++m ) if ( make_bkg( nom, m, c, j, h, g, tmp ) ) b[ m ] = tmp -> Integral( w0, wn );
                double v[ 3 ];
                harmonics( nom, 1, c, j, g, v );
                const double s = n - b[ 0 ];
                txt << Form( "   %5.1f-%-5.1f %5.1f-%-5.1f %8.0f %8.1f %8.1f %7.3f   %+8.1f %%    %+8.1f %%   %+8.1f %%      %+.4f\n", ptb[ i ], ptb[ i + 1 ], ptb[ j ], ptb[ j + 1 ],
                             n, b[ 0 ], s, b[ 0 ] > 0 ? s / b[ 0 ] : 0.0, s != 0 ? 100 * ( ( n - b[ 1 ] ) / s - 1 ) : 0.0, s != 0 ? 100 * ( ( n - b[ 2 ] ) / s - 1 ) : 0.0,
                             s != 0 ? 100 * ( ( n - b[ 3 ] ) / s - 1 ) : 0.0, v[ 2 ] );
                if ( b[ 0 ] <= 0 || n <= 0 ) continue;
                const double ptc2 = 0.5 * ( ptb[ j ] + ptb[ j + 1 ] ), ptc1 = 0.5 * ( ptb[ i ] + ptb[ i + 1 ] ), esb = std::sqrt( n ) / b[ 0 ];
                const int p = g_sb_pt2[ c ][ i - k_i0 ] -> GetN();
                g_sb_pt2[ c ][ i - k_i0 ] -> SetPoint( p, ptc2, s / b[ 0 ] );
                g_sb_pt2[ c ][ i - k_i0 ] -> SetPointError( p, 0, esb );
                g_sb_xj[ c ][ i - k_i0 ] -> SetPoint( p, ptc2 / ptc1, s / b[ 0 ] );
                g_sb_xj[ c ][ i - k_i0 ] -> SetPointError( p, 0, esb );
            }
        }
        // figure: summed delta-phi distribution of the selection of Fig. 1 with the four shapes and the band
        for ( int s = 0; s < 2; ++s )
        {
            auto * cv = new TCanvas( Form( "c_dphi_sum_%d_%d", c, s ), "", 600, 700 );
            auto * p1 = new TPad( "p1", "", 0, 0.32, 1, 1 );
            auto * p2 = new TPad( "p2", "", 0, 0, 1, 0.32 );
            p1 -> SetBottomMargin( 0.02 );
            p2 -> SetTopMargin( 0.03 );
            p2 -> SetBottomMargin( 0.35 );
            p1 -> Draw();
            p2 -> Draw();
            p1 -> cd();
            const double ymax = h_b[ s ][ 0 ] -> GetMaximum() > 0 ? 3.0 * std::max( h_b[ s ][ 0 ] -> GetMaximum(), h_ex[ s ] -> GetMaximum() ) : 1;
            auto * fr = p1 -> DrawFrame( 0, 0, k_pi, ymax, ";#Delta#phi [rad];Pairs / (#pi/32)" );
            fr -> GetXaxis() -> SetLabelSize( 0 );
            auto * band = static_cast< TH1D * >( h_b[ s ][ 0 ] -> Clone( "band" ) );
            for ( int k = 1; k <= band -> GetNbinsX(); ++k )
            {
                double q = 0;
                for ( size_t v = 0; v + 1 < k_vars.size(); v += 2 )
                {
                    q += std::pow( std::max( std::fabs( h_bv[ s ][ v ] -> GetBinContent( k ) - band -> GetBinContent( k ) ), std::fabs( h_bv[ s ][ v + 1 ] -> GetBinContent( k ) - band -> GetBinContent( k ) ) ), 2 );
                }
                band -> SetBinError( k, std::sqrt( q ) );
            }
            band -> SetFillColorAlpha( kRed + 1, 0.35 );
            band -> SetMarkerSize( 0 );
            band -> Draw( "E2 SAME" );
            const int mcol[ 4 ] = { kRed + 1, kViolet - 1, kGreen + 3, kOrange + 7 };
            for ( int m = 0; m < 4; ++m )
            {
                h_b[ s ][ m ] -> SetLineColor( mcol[ m ] );
                h_b[ s ][ m ] -> SetLineStyle( m == 0 ? 1 : 2 );
                h_b[ s ][ m ] -> SetLineWidth( 2 );
                h_b[ s ][ m ] -> Draw( "HIST C SAME" );
            }
            h_gap[ s ] -> SetMarkerStyle( 25 );
            h_gap[ s ] -> SetMarkerColor( kAzure + 2 );
            h_gap[ s ] -> SetLineColor( kAzure + 2 );
            h_gap[ s ] -> Draw( "PE SAME" );
            h_ex[ s ] -> SetMarkerStyle( 20 );
            h_ex[ s ] -> Draw( "PE SAME" );
            TLatex lx;
            lx.SetNDC();
            lx.SetTextSize( 0.05 );
            lx.DrawLatex( 0.20, 0.88, "#it{#bf{sPHENIX}} Internal" );
            lx.SetTextSize( 0.04 );
            lx.DrawLatex( 0.20, 0.83, Form( "Au+Au #sqrt{s_{NN}} = 200 GeV, %s", k_cent[ c ] ) );
            lx.DrawLatex( 0.20, 0.78, s == 0 ? "p_{T,1} #geq 25 GeV, p_{T,2} #geq 8.4 GeV" : "30 #leq p_{T,1} < 43.2 GeV, p_{T,2} #geq 8.4 GeV" );
            auto * lg = new TLegend( 0.20, 0.50, 0.70, 0.75 );
            lg -> SetBorderSize( 0 );
            lg -> SetFillStyle( 0 );
            lg -> SetTextSize( 0.035 );
            lg -> AddEntry( h_ex[ s ], "Exclusive pairs", "PE" );
            lg -> AddEntry( h_gap[ s ], "Inclusive, |#Delta#eta| > 0.8 (scaled)", "PE" );
            lg -> AddEntry( band, "Background (trend) #pm 1#sigma", "LF" );
            lg -> AddEntry( h_b[ s ][ 1 ], "trend + v_{4,4}", "L" );
            lg -> AddEntry( h_b[ s ][ 2 ], "v_{2,2}, v_{3,3} free per bin", "L" );
            lg -> AddEntry( h_b[ s ][ 3 ], "v_{2,2}, v_{3,3}, v_{4,4} free", "L" );
            lg -> Draw();
            p2 -> cd();
            auto * fr2 = p2 -> DrawFrame( 0, 0.8, k_pi, 1.2, ";#Delta#phi [rad];Ratio to background" );
            fr2 -> GetXaxis() -> SetLabelSize( 0.10 );
            fr2 -> GetXaxis() -> SetTitleSize( 0.12 );
            fr2 -> GetYaxis() -> SetLabelSize( 0.10 );
            fr2 -> GetYaxis() -> SetTitleSize( 0.10 );
            fr2 -> GetYaxis() -> SetTitleOffset( 0.65 );
            fr2 -> GetYaxis() -> SetNdivisions( 505 );
            auto * rb = static_cast< TH1D * >( band -> Clone( "rb" ) );
            rb -> Divide( h_b[ s ][ 0 ] );
            for ( int k = 1; k <= rb -> GetNbinsX(); ++k )
            {
                rb -> SetBinContent( k, 1 );
                rb -> SetBinError( k, band -> GetBinError( k ) / band -> GetBinContent( k ) );
            }
            rb -> Draw( "E2 SAME" );
            for ( int m = 1; m < 4; ++m )
            {
                auto * rm = static_cast< TH1D * >( h_b[ s ][ m ] -> Clone( Form( "rm%d", m ) ) );
                rm -> Divide( h_b[ s ][ 0 ] );
                rm -> Draw( "HIST C SAME" );
            }
            auto * rg = static_cast< TH1D * >( h_gap[ s ] -> Clone( "rg" ) );
            auto * rx = static_cast< TH1D * >( h_ex[ s ] -> Clone( "rx" ) );
            for ( int k = 1; k <= rx -> GetNbinsX(); ++k )
            {
                const double b = h_b[ s ][ 0 ] -> GetBinContent( k ), n = h_ex[ s ] -> GetBinContent( k ), g = h_gap[ s ] -> GetBinContent( k );
                rx -> SetBinContent( k, b > 0 ? n / b : 0.0 );
                rx -> SetBinError( k, b > 0 ? std::sqrt( n ) / b : 0.0 );
                rg -> SetBinContent( k, b > 0 ? g / b : 0.0 );
                rg -> SetBinError( k, 0.0 );
            }
            rg -> Draw( "P SAME" );
            rx -> Draw( "PE SAME" );
            TLine ln;
            ln.SetLineStyle( 2 );
            ln.SetLineColor( kGray + 2 );
            ln.DrawLine( 0, 1, k_pi, 1 );
            ln.DrawLine( k_side_lo, 0.8, k_side_lo, 1.2 );
            ln.DrawLine( k_side_hi, 0.8, k_side_hi, 1.2 );
            cv -> SaveAs( ( outdir + Form( "/dphi_sum_%s_cent%d.pdf", s == 0 ? "lead25" : "lead30-43", c ) ).c_str() );
        }
        // figure: the three lowest sub-leading bins, leading 30-36 GeV
        {
            auto * cv = new TCanvas( Form( "c_dphi_low_%d", c ), "", 1800, 620 );
            cv -> Divide( 3, 1, 0.001, 0.001 );
            for ( int j = 1; j <= 3; ++j )
            {
                cv -> cd( j );
                gPad -> SetRightMargin( 0.03 );
                auto * h = static_cast< TH1D * >( f -> Get( "h_dphi_exclusive_8_" + TString::Itoa( j, 10 ) ) );
                auto * g = static_cast< TH1D * >( f -> Get( "h_dphi_eta_inclusive_8_" + TString::Itoa( j, 10 ) ) );
                if ( !h || !g ) continue;
                h = static_cast< TH1D * >( h -> Clone( Form( "hl_%d_%d", c, j ) ) );
                g = static_cast< TH1D * >( g -> Clone( Form( "gl_%d_%d", c, j ) ) );
                auto * gfit = static_cast< TH1D * >( g -> Clone( Form( "gf_%d_%d", c, j ) ) );
                const int t0 = h -> FindBin( k_side_lo ), t1 = h -> FindBin( k_side_hi );
                if ( g -> Integral( t0, t1 ) > 0 ) g -> Scale( h -> Integral( t0, t1 ) / g -> Integral( t0, t1 ) );
                TH1D * hb[ 4 ];
                for ( int m = 0; m < 4; ++m )
                {
                    hb[ m ] = static_cast< TH1D * >( h -> Clone( Form( "hbl_%d_%d_%d", c, j, m ) ) );
                    make_bkg( nom, m, c, j, h, gfit, hb[ m ] );
                }
                auto * fr = gPad -> DrawFrame( 0, 0, k_pi, 2.6 * h -> GetMaximum(), ";#Delta#phi [rad];Pairs / (#pi/32)" );
                fr -> GetYaxis() -> SetTitleOffset( 1.5 );
                const int mcol[ 4 ] = { kRed + 1, kViolet - 1, kGreen + 3, kOrange + 7 };
                for ( int m = 0; m < 4; ++m )
                {
                    hb[ m ] -> SetLineColor( mcol[ m ] );
                    hb[ m ] -> SetLineStyle( m == 0 ? 1 : 2 );
                    hb[ m ] -> SetLineWidth( 2 );
                    hb[ m ] -> Draw( "HIST C SAME" );
                }
                g -> SetMarkerStyle( 25 );
                g -> SetMarkerColor( kAzure + 2 );
                g -> SetLineColor( kAzure + 2 );
                g -> Draw( "PE SAME" );
                h -> SetMarkerStyle( 20 );
                h -> Draw( "PE SAME" );
                TLatex lx;
                lx.SetNDC();
                lx.SetTextSize( 0.05 );
                if ( j == 1 ) lx.DrawLatex( 0.20, 0.88, "#it{#bf{sPHENIX}} Internal" );
                lx.SetTextSize( 0.04 );
                if ( j == 1 ) lx.DrawLatex( 0.20, 0.83, Form( "Au+Au #sqrt{s_{NN}} = 200 GeV, %s", k_cent[ c ] ) );
                lx.DrawLatex( 0.20, j == 1 ? 0.78 : 0.88, Form( "30 #leq p_{T,1} < 36 GeV, %.1f #leq p_{T,2} < %.1f GeV", ptb[ j ], ptb[ j + 1 ] ) );
                const int w0l = h -> FindBin( nom.dcut + 1e-6 );
                const double nw = h -> Integral( w0l, h -> GetNbinsX() ), bw0 = hb[ 0 ] -> Integral( w0l, h -> GetNbinsX() );
                lx.DrawLatex( 0.20, j == 1 ? 0.73 : 0.83, Form( "window: N = %.0f, B = %.0f, S/B = %.3f", nw, bw0, bw0 > 0 ? ( nw - bw0 ) / bw0 : 0.0 ) );
                if ( j == 3 )
                {
                    auto * lg = new TLegend( 0.20, 0.55, 0.75, 0.79 );
                    lg -> SetBorderSize( 0 );
                    lg -> SetFillStyle( 0 );
                    lg -> SetTextSize( 0.035 );
                    lg -> AddEntry( h, "Exclusive pairs", "PE" );
                    lg -> AddEntry( g, "Inclusive, |#Delta#eta| > 0.8 (scaled)", "PE" );
                    lg -> AddEntry( hb[ 0 ], "Background (trend)", "L" );
                    lg -> AddEntry( hb[ 1 ], "trend + v_{4,4}", "L" );
                    lg -> AddEntry( hb[ 2 ], "v_{2,2}, v_{3,3} free", "L" );
                    lg -> AddEntry( hb[ 3 ], "v_{2,2}, v_{3,3}, v_{4,4} free", "L" );
                    lg -> Draw();
                }
            }
            cv -> SaveAs( ( outdir + Form( "/dphi_lowpt2_cent%d.pdf", c ) ).c_str() );
        }
        f -> Close();
    }
    txt.close();

    // S / B figures: leading 30-36 GeV (closed) and 36-43.2 GeV (open), four classes
    for ( int w = 0; w < 2; ++w )
    {
        auto * cv = new TCanvas( w == 0 ? "c_sb_pt2" : "c_sb_xj", "", 600, 600 );
        cv -> SetLogy();
        auto * fr = cv -> DrawFrame( w == 0 ? 7 : 0.2, 3e-2, w == 0 ? 45 : 1.05, 3e5, w == 0 ? ";p_{T,2}^{reco} [GeV];Signal / background in the window" : ";x_{J}^{reco} (bin centers);Signal / background in the window" );
        fr -> GetYaxis() -> SetTitleOffset( 1.4 );
        auto * lg = new TLegend( 0.70, 0.72, 0.93, 0.92 );
        lg -> SetBorderSize( 0 );
        lg -> SetFillStyle( 0 );
        lg -> SetTextSize( 0.035 );
        for ( int c = 0; c < k_ncent; ++c )
        {
            for ( int i = 1; i < 3; ++i )
            {
                auto * g = w == 0 ? g_sb_pt2[ c ][ i ] : g_sb_xj[ c ][ i ];
                if ( !g ) continue;
                g -> SetMarkerStyle( i == 1 ? 20 : 24 );
                g -> SetMarkerColor( k_col[ c ] );
                g -> SetLineColor( k_col[ c ] );
                g -> Draw( "PE SAME" );
                if ( i == 1 ) lg -> AddEntry( g, k_cent[ c ], "P" );
            }
        }
        lg -> Draw();
        TLine ln;
        ln.SetLineStyle( 2 );
        ln.SetLineColor( kGray + 2 );
        ln.DrawLine( w == 0 ? 7 : 0.2, 1, w == 0 ? 45 : 1.05, 1 );
        TLatex lx;
        lx.SetNDC();
        lx.SetTextSize( 0.05 );
        lx.DrawLatex( 0.20, 0.88, "#it{#bf{sPHENIX}} Internal" );
        lx.SetTextSize( 0.035 );
        lx.DrawLatex( 0.20, 0.83, "Au+Au #sqrt{s_{NN}} = 200 GeV" );
        lx.DrawLatex( 0.20, 0.78, "#Delta#phi #geq 7#pi/8" );
        lx.DrawLatex( 0.56, 0.24, "closed: 30 #leq p_{T,1} < 36 GeV" );
        lx.DrawLatex( 0.56, 0.19, "open: 36 #leq p_{T,1} < 43.2 GeV" );
        cv -> SaveAs( ( outdir + ( w == 0 ? "/sb_vs_pt2.pdf" : "/sb_vs_xj.pdf" ) ).c_str() );
    }
    std::cout << "Wrote " << outdir << "/comb_bkg_checks.txt and figures" << std::endl;
    return 0;
}

#endif
