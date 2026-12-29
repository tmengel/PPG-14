#ifndef _OVERLAY_CLOSURE_ANA_V3_C_
#define _OVERLAY_CLOSURE_ANA_V3_C_
// overlay_closure_ana_v3.C (2026-12-29): v2 plus the closure in GROUPS of sub-leading bins (10.1-14.5 GeV and 14.5 GeV to the leading bin), for the
// leading ranges 25-30 and 30-43.2 GeV: ratio of the summed subtracted yield to the summed matched yield, lines "GROUP" of the text file.
// Header of v2 (there named overlay_closure_ana_v2.C, 2026-12-28): overlay_closure_ana_v1.C with a fourth argument <lead>: 1 = pairs of a truth-matched leading jet (v1),
// 0 = ALL exclusive pairs, i.e. including leading jets that come from the minimum-bias data event itself (fluctuations and its own jets).
// With lead = 0 the window is background dominated as in data; MM (both jets truth matched) stays the reference. Header of v1: closure of the combinatoric subtraction on PYTHIA jets embedded into minimum-bias Au+Au data
// (fill: overlay_closure_fill_v1.C, condor/sim/overlay_closure_fill_v1.{sh,job}). The pairs of a truth-matched leading jet are treated
// as data: background shape x level from the exclusive sideband 0.8-2.5, subtracted in the window delta phi >= 7 pi / 8; the result S
// is compared with MM, the pairs in which both jets are truth matched. Shapes:
//   (a) own trend   v22, v33 linear in the sub-leading pT, fitted in the overlay itself (per-pT2 free fits of the eta-gap inclusive
//                   pairs summed over the leading bins, then a straight line; a constant when fewer than three points)
//   (b) own trend + v44 fitted per (pT1, pT2) bin to the eta-gap pairs over 0-2.5
//   (c) data trend  the trend constants of the result (configs/unfolding_final_v2/binning_AA.config), for comparison
// Sample weights: cross section / selected events of the sample (h_nevt bin 2), truth-leading windows applied at the fill.
// Uncertainty of S / MM: sqrt( var( N_win - MM_win ) + var( B ) ) / MM with var( B ) from the sideband count; the uncertainty of the
// trend and of v44 is not propagated.
// Inputs : <filldir> with <Sample>/part_*.root for Jet10, Jet20, Jet30; <config> binning_AA.config of the result
// Outputs: <outdir>/overlay_closure.txt, sm_vs_pt2_lead<bin>.pdf, dphi_sum_cent<c>.pdf, dphi_lowpt2_cent<c>.pdf
//   root -l -b -q 'overlay_closure_ana_v3.C("<filldir>","<config>","<outdir>")'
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
#include <TSystemDirectory.h>

#include <cmath>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

int overlay_closure_ana_v3( const std::string & filldir, const std::string & config, const std::string & outdir = "plots/overlay_closure", const int lead = 1 )
{
    SetsPhenixStyle();
    TH1::AddDirectory( kFALSE );
    gSystem -> Exec( ( "mkdir -p " + outdir ).c_str() );
    const int k_nb = 15, k_nc = 4, k_i0 = 7, k_ncat = 5, ke = lead ? 1 : 0, kg = lead ? 4 : 3;
    const double k_pi = TMath::Pi(), k_slo = 0.8, k_shi = 2.5, k_cut = 7 * TMath::Pi() / 8;
    const char * k_cent[ k_nc ] = { "0-10%", "10-30%", "30-50%", "50-90%" };
    const char * cat[ k_ncat ] = { "ex_all", "ex_L", "ex_LMM", "gap_all", "gap_L" };
    const char * sname[ 3 ] = { "Jet10", "Jet20", "Jet30" };
    const double xsec[ 3 ] = { 3.997e-6, 6.218e-8, 2.505e-9 };
    std::vector< double > ptb( k_nb + 1 );
    for ( int i = 0; i <= k_nb; ++i ) ptb[ i ] = 7.0 * std::pow( 1.19951, i );

    // weighted sum of the samples
    TH1D * h[ k_ncat ][ k_nc ][ k_nb ][ k_nb ] {};
    std::ofstream txt( outdir + "/overlay_closure.txt" );
    txt << "# overlay_closure_ana_v3: closure of the combinatoric subtraction, PYTHIA jets embedded into minimum-bias Au+Au data (" << filldir << ")\n";
    txt << ( lead ? "# reco pT = raw pT x constant scale (fill); leading jet truth matched; S = window - background, MM = both jets truth matched\n" : "# reco pT = raw pT x constant scale (fill); ALL leading jets (matched or not); S = window - background, MM = both jets truth matched\n" );
    for ( int s = 0; s < 3; ++s )
    {
        double nsel = 0;
        std::vector< TFile * > files;
        TSystemDirectory dir( "d", ( filldir + "/" + sname[ s ] ).c_str() );
        auto * lst = dir.GetListOfFiles();
        if ( !lst )
        {
            std::cout << "overlay_closure_ana_v3 - no directory for " << sname[ s ] << std::endl;
            return 1;
        }
        for ( auto * o : *lst )
        {
            const std::string n = o -> GetName();
            if ( n.size() < 6 || n.substr( n.size() - 5 ) != ".root" ) continue;
            auto * f = TFile::Open( ( filldir + "/" + sname[ s ] + "/" + n ).c_str() );
            if ( !f || f -> IsZombie() ) continue;
            files.push_back( f );
            nsel += static_cast< TH1 * >( f -> Get( "h_nevt" ) ) -> GetBinContent( 2 );
        }
        const double w = xsec[ s ] / nsel;
        txt << "# " << sname[ s ] << ": " << files.size() << " parts, " << nsel << " selected events, weight " << w << "\n";
        for ( auto * f : files )
        {
            for ( int k = 0; k < k_ncat; ++k )
            {
                for ( int c = 0; c < k_nc; ++c )
                {
                    for ( int i = k_i0; i < k_nb; ++i )
                    {
                        for ( int j = 0; j <= i; ++j )
                        {
                            auto * hh = static_cast< TH1D * >( f -> Get( Form( "h_%s_c%d_%d_%d", cat[ k ], c, i, j ) ) );
                            if ( !hh ) continue;
                            if ( !h[ k ][ c ][ i ][ j ] )
                            {
                                h[ k ][ c ][ i ][ j ] = static_cast< TH1D * >( hh -> Clone( Form( "s_%s_c%d_%d_%d", cat[ k ], c, i, j ) ) );
                                h[ k ][ c ][ i ][ j ] -> Reset();
                            }
                            h[ k ][ c ][ i ][ j ] -> Add( hh, w );
                        }
                    }
                }
            }
            f -> Close();
        }
    }
    const int s0 = h[ ke ][ 0 ][ k_i0 ][ 1 ] -> FindBin( k_slo ), s1 = h[ ke ][ 0 ][ k_i0 ][ 1 ] -> FindBin( k_shi );
    const int w0 = h[ ke ][ 0 ][ k_i0 ][ 1 ] -> FindBin( k_cut + 1e-6 ), wn = 32;
    auto neff = []( TH1D * g, int a, int b )
    {
        double s = 0, s2 = 0;
        for ( int k = a; k <= b; ++k )
        {
            s += g -> GetBinContent( k );
            s2 += g -> GetBinError( k ) * g -> GetBinError( k );
        }
        return s2 > 0 ? s * s / s2 : 0.0;
    };
    auto shape_int = []( const double v[ 3 ], double a, double b )
    {
        return ( b - a ) + v[ 0 ] * ( std::sin( 2 * b ) - std::sin( 2 * a ) ) + 2.0 / 3.0 * v[ 1 ] * ( std::sin( 3 * b ) - std::sin( 3 * a ) ) + 0.5 * v[ 2 ] * ( std::sin( 4 * b ) - std::sin( 4 * a ) );
    };
    auto * ffit = new TF1( "ffit", "[0] * ( 1 + 2 * [1] * cos( 2.0 * x ) + 2 * [2] * cos( 3.0 * x ) + 2 * [3] * cos( 4.0 * x ) )", 0, 2.5 );

    // own trend per class
    double tr2[ k_nc ][ 2 ] {}, tr3[ k_nc ][ 2 ] {}, dt2[ k_nc ][ 2 ] {}, dt3[ k_nc ][ 2 ] {}, dmax2[ k_nc ], dmax3[ k_nc ];
    TEnv env( config.c_str() );
    for ( int c = 0; c < k_nc; ++c )
    {
        sscanf( env.GetValue( Form( "FLOW_A2_TREND_C%d", c ), "0:0" ), "%lf:%lf", &dt2[ c ][ 0 ], &dt2[ c ][ 1 ] );
        sscanf( env.GetValue( Form( "FLOW_A3_TREND_C%d", c ), "0:0" ), "%lf:%lf", &dt3[ c ][ 0 ], &dt3[ c ][ 1 ] );
        dmax2[ c ] = env.GetValue( Form( "FLOW_A2_TREND_MAX_C%d", c ), 1e9 );
        dmax3[ c ] = env.GetValue( Form( "FLOW_A3_TREND_MAX_C%d", c ), 1e9 );
        TGraphErrors g2, g3;
        txt << "\n===== " << k_cent[ c ] << " =====\n-- per-pT2 free fits of the eta-gap pairs of a matched leading jet (leading >= 25 GeV): pT2 center, N_eff, v22, v33\n";
        for ( int j = 1; j < 9; ++j )
        {
            TH1D * g = nullptr;
            for ( int i = std::max( k_i0, j ); i < k_nb; ++i )
            {
                if ( !h[ kg ][ c ][ i ][ j ] ) continue;
                if ( !g ) g = static_cast< TH1D * >( h[ kg ][ c ][ i ][ j ] -> Clone( "gsum" ) );
                else g -> Add( h[ kg ][ c ][ i ][ j ] );
            }
            if ( !g ) continue;
            const double ne = neff( g, 1, g -> FindBin( 2.5 ) );
            if ( ne < 200 )
            {
                delete g;
                continue;
            }
            for ( int p = 0; p < 4; ++p ) ffit -> ReleaseParameter( p );
            ffit -> SetParameters( g -> Integral( 1, 25 ) / 25, 0.05, 0.02, 0 );
            ffit -> SetParLimits( 1, 0, 0.5 );
            ffit -> SetParLimits( 2, 0, 0.5 );
            ffit -> FixParameter( 3, 0 );
            g -> Fit( ffit, "0RQ" );
            const double pc = 0.5 * ( ptb[ j ] + ptb[ j + 1 ] );
            g2.SetPoint( g2.GetN(), pc, ffit -> GetParameter( 1 ) );
            g2.SetPointError( g2.GetN() - 1, 0, std::max( 1e-4, ffit -> GetParError( 1 ) ) );
            g3.SetPoint( g3.GetN(), pc, ffit -> GetParameter( 2 ) );
            g3.SetPointError( g3.GetN() - 1, 0, std::max( 1e-4, ffit -> GetParError( 2 ) ) );
            txt << Form( "   %5.1f  %8.0f  %.4f +- %.4f  %.4f +- %.4f\n", pc, ne, ffit -> GetParameter( 1 ), ffit -> GetParError( 1 ), ffit -> GetParameter( 2 ), ffit -> GetParError( 2 ) );
            delete g;
        }
        for ( int n = 0; n < 2; ++n )
        {
            auto & g = n == 0 ? g2 : g3;
            double * tr = n == 0 ? tr2[ c ] : tr3[ c ];
            if ( g.GetN() >= 3 )
            {
                TF1 l( "l", "pol1", 7, 45 );
                g.Fit( &l, "0Q" );
                tr[ 0 ] = l.GetParameter( 0 );
                tr[ 1 ] = l.GetParameter( 1 );
            }
            else if ( g.GetN() > 0 )
            {
                TF1 l( "l", "pol0", 7, 45 );
                g.Fit( &l, "0Q" );
                tr[ 0 ] = l.GetParameter( 0 );
            }
        }
        txt << Form( "-- own trend: v22 = %.4f %+.5f pT2, v33 = %.4f %+.5f pT2 (%d points); data trend: v22 = %.4f %+.5f pT2, v33 = %.4f %+.5f pT2\n", tr2[ c ][ 0 ], tr2[ c ][ 1 ], tr3[ c ][ 0 ],
                     tr3[ c ][ 1 ], g2.GetN(), dt2[ c ][ 0 ], dt2[ c ][ 1 ], dt3[ c ][ 0 ], dt3[ c ][ 1 ] );
    }
    // harmonics of a bin for a shape (0 own trend, 1 own trend + v44, 2 data trend)
    auto harm = [ & ]( int m, int c, int i, int j, double v[ 3 ] )
    {
        const double pc = 0.5 * ( ptb[ j ] + ptb[ j + 1 ] );
        v[ 2 ] = 0;
        if ( m == 2 )
        {
            v[ 0 ] = std::min( 0.5, std::max( 0.0, dt2[ c ][ 0 ] + dt2[ c ][ 1 ] * std::min( pc, dmax2[ c ] ) ) );
            v[ 1 ] = std::min( 0.5, std::max( 0.0, dt3[ c ][ 0 ] + dt3[ c ][ 1 ] * std::min( pc, dmax3[ c ] ) ) );
            return;
        }
        v[ 0 ] = std::min( 0.5, std::max( 0.0, tr2[ c ][ 0 ] + tr2[ c ][ 1 ] * pc ) );
        v[ 1 ] = std::min( 0.5, std::max( 0.0, tr3[ c ][ 0 ] + tr3[ c ][ 1 ] * pc ) );
        TH1D * g = h[ kg ][ c ][ i ][ j ];
        if ( m == 1 && g && neff( g, 1, g -> FindBin( 2.5 ) ) >= 100 )
        {
            for ( int p = 0; p < 4; ++p ) ffit -> ReleaseParameter( p );
            ffit -> SetParameters( g -> Integral( 1, 25 ) / 25, v[ 0 ], v[ 1 ], 0 );
            ffit -> FixParameter( 1, v[ 0 ] );
            ffit -> FixParameter( 2, v[ 1 ] );
            ffit -> SetParLimits( 3, -0.5, 0.5 );
            g -> Fit( ffit, "0RQ" );
            v[ 2 ] = ffit -> GetParameter( 3 );
        }
    };
    auto bkg = [ & ]( int m, int c, int i, int j, TH1D * out ) -> double
    {
        TH1D * e = h[ ke ][ c ][ i ][ j ];
        if ( out ) out -> Reset();
        if ( !e ) return 0;
        double v[ 3 ];
        harm( m, c, i, j, v );
        const double side = e -> Integral( s0, s1 ) / ( s1 - s0 + 1 ), ss = shape_int( v, k_slo, k_shi ) / ( k_shi - k_slo );
        if ( !( ss > 0 ) ) return 0;
        const double level = side / ss, bw = e -> GetBinWidth( 1 );
        double win = 0;
        for ( int k = 1; k <= 32; ++k )
        {
            const double a = e -> GetBinLowEdge( k ), val = level * shape_int( v, a, a + bw ) / bw;
            if ( out ) out -> SetBinContent( k, val );
            if ( k >= w0 ) win += val;
        }
        return win;
    };

    const char * mname[ 3 ] = { "own trend", "own trend + v44", "data trend" };
    TGraphErrors * gr[ 3 ][ k_nc ][ 3 ] {};
    for ( int c = 0; c < k_nc; ++c )
    {
        txt << "\n===== " << k_cent[ c ] << ": S / MM per bin =====\n";
        txt << "   pT1 bin     pT2 bin     N_eff(win)   B/W(a)    MM/W     S/MM (a) own trend    (b) + v44          (c) data trend     v44(b)   true bkg / B(a)\n";
        double tn[ 3 ] {}, tmm = 0, tv = 0;
        double gn[ 2 ][ 2 ][ 3 ] {}, gmm[ 2 ][ 2 ] {}, gv[ 2 ][ 2 ] {};   // [leading range 25-30 | 30-43.2][pT2 group 10.1-14.5 | >= 14.5][shape]
        for ( int i = k_i0; i < 10; ++i )
        {
            for ( int m = 0; m < 3; ++m ) gr[ m ][ c ][ i - k_i0 ] = new TGraphErrors();
            for ( int j = 1; j <= i; ++j )
            {
                TH1D * e = h[ ke ][ c ][ i ][ j ], * mmh = h[ 2 ][ c ][ i ][ j ];
                if ( !e || !mmh ) continue;
                double en = 0, em = 0;
                const double nw = e -> IntegralAndError( w0, wn, en ), mm = mmh -> IntegralAndError( w0, wn, em );
                if ( mm <= 0 || nw <= 0 ) continue;
                double es = 0;
                const double sb = e -> IntegralAndError( s0, s1, es );
                double b[ 3 ], v[ 3 ];
                for ( int m = 0; m < 3; ++m ) b[ m ] = bkg( m, c, i, j, nullptr );
                harm( 1, c, i, j, v );
                const double var = std::max( 0.0, en * en - em * em ) + ( sb > 0 ? std::pow( b[ 0 ] * es / sb, 2 ) : 0.0 );
                txt << Form( "   %5.1f-%-5.1f %5.1f-%-5.1f %9.0f   %7.3f  %7.3f ", ptb[ i ], ptb[ i + 1 ], ptb[ j ], ptb[ j + 1 ], neff( e, w0, wn ), b[ 0 ] / nw, mm / nw );
                for ( int m = 0; m < 3; ++m )
                {
                    const double r = ( nw - b[ m ] ) / mm, er = std::sqrt( var ) / mm;
                    txt << Form( "   %6.3f +- %5.3f", r, er );
                    const int p = gr[ m ][ c ][ i - k_i0 ] -> GetN();
                    gr[ m ][ c ][ i - k_i0 ] -> SetPoint( p, 0.5 * ( ptb[ j ] + ptb[ j + 1 ] ) + 0.25 * ( m - 1 ), r );
                    gr[ m ][ c ][ i - k_i0 ] -> SetPointError( p, 0, er );
                }
                txt << Form( "   %+.4f   %6.3f\n", v[ 2 ], b[ 0 ] > 0 ? ( nw - mm ) / b[ 0 ] : 0.0 );
                if ( i >= 7 && i <= 9 && j >= 2 )
                {
                    const int w = ( i == 7 ? 0 : 1 ), g = ( j <= 3 ? 0 : 1 );
                    for ( int m = 0; m < 3; ++m ) gn[ w ][ g ][ m ] += nw - b[ m ];
                    gmm[ w ][ g ] += mm; gv[ w ][ g ] += var;
                }
                if ( i >= 8 && i <= 9 && j >= 2 )
                {
                    for ( int m = 0; m < 3; ++m ) tn[ m ] += nw - b[ m ];
                    tmm += mm;
                    tv += var;
                }
            }
        }
        for ( int w = 0; w < 2; ++w ) for ( int g = 0; g < 2; ++g )
        {
            if ( gmm[ w ][ g ] <= 0 ) continue;
            txt << Form( "GROUP c%d leading %s GeV, pT2 %s GeV: S/MM (a) %.3f, (b) %.3f, (c) %.3f, +- %.3f\n", c, w == 0 ? "25-30" : "30-43.2", g == 0 ? "10.1-14.5" : ">= 14.5",
                         gn[ w ][ g ][ 0 ] / gmm[ w ][ g ], gn[ w ][ g ][ 1 ] / gmm[ w ][ g ], gn[ w ][ g ][ 2 ] / gmm[ w ][ g ], std::sqrt( gv[ w ][ g ] ) / gmm[ w ][ g ] );
        }
        txt << Form( "-- integrated, leading 30-43.2 GeV, pT2 >= 10.1 GeV: S/MM (a) %.3f, (b) %.3f, (c) %.3f, +- %.3f\n", tn[ 0 ] / tmm, tn[ 1 ] / tmm, tn[ 2 ] / tmm, std::sqrt( tv ) / tmm );
    }
    txt.close();

    const int mcol[ 3 ] = { kBlack, kRed + 1, kAzure + 2 }, mmark[ 3 ] = { 20, 25, 27 };
    for ( int w = 0; w < 3; ++w )
    {
        auto * cv = new TCanvas( Form( "c_sm_%d", w ), "", 1100, 900 );
        cv -> Divide( 2, 2, 0.001, 0.001 );
        for ( int c = 0; c < k_nc; ++c )
        {
            cv -> cd( c + 1 );
            auto * fr = gPad -> DrawFrame( 7, 0.2, 45, 1.8, ";p_{T,2}^{reco} [GeV];S / MM" );
            fr -> GetYaxis() -> SetTitleOffset( 1.4 );
            TLine ln;
            ln.SetLineStyle( 2 );
            ln.SetLineColor( kGray + 2 );
            ln.DrawLine( 7, 1, 45, 1 );
            auto * lg = new TLegend( 0.55, 0.20, 0.92, 0.38 );
            lg -> SetBorderSize( 0 );
            lg -> SetFillStyle( 0 );
            lg -> SetTextSize( 0.04 );
            for ( int m = 0; m < 3; ++m )
            {
                auto * g = gr[ m ][ c ][ w ];
                if ( !g ) continue;
                g -> SetMarkerStyle( mmark[ m ] );
                g -> SetMarkerColor( mcol[ m ] );
                g -> SetLineColor( mcol[ m ] );
                g -> Draw( "PE SAME" );
                lg -> AddEntry( g, mname[ m ], "PE" );
            }
            lg -> Draw();
            TLatex lx;
            lx.SetNDC();
            lx.SetTextSize( 0.05 );
            lx.DrawLatex( 0.20, 0.88, "#it{#bf{sPHENIX}} Internal" );
            lx.SetTextSize( 0.04 );
            lx.DrawLatex( 0.20, 0.83, Form( "PYTHIA 8 embedded in Au+Au data, %s", k_cent[ c ] ) );
            lx.DrawLatex( 0.20, 0.78, Form( lead ? "%.0f #leq p_{T,1}^{reco} < %.1f GeV, matched leading jet" : "%.0f #leq p_{T,1}^{reco} < %.1f GeV, all leading jets", ptb[ k_i0 + w ], ptb[ k_i0 + w + 1 ] ) );
        }
        cv -> SaveAs( ( outdir + Form( "/sm_vs_pt2_lead%.0f-%.0f.pdf", ptb[ k_i0 + w ], ptb[ k_i0 + w + 1 ] ) ).c_str() );
    }
    // delta-phi figures: sum over leading >= 25 GeV and pT2 >= 8.4 GeV, and the three lowest pT2 bins of leading 30-36 GeV
    auto draw = [ & ]( int c, const std::vector< std::pair< int, int > > & bins, const std::string & label, const std::string & name )
    {
        TH1D * e = nullptr, * mm = nullptr, * g = nullptr, * b[ 3 ] {};
        auto * tmp = static_cast< TH1D * >( h[ ke ][ 0 ][ k_i0 ][ 1 ] -> Clone( "tmpb" ) );
        for ( const auto & ij : bins )
        {
            const int i = ij.first, j = ij.second;
            if ( !h[ ke ][ c ][ i ][ j ] ) continue;
            if ( !e )
            {
                e = static_cast< TH1D * >( h[ ke ][ c ][ i ][ j ] -> Clone( "e" ) );
                e -> Reset();
                mm = static_cast< TH1D * >( e -> Clone( "mm" ) );
                g = static_cast< TH1D * >( e -> Clone( "g" ) );
                for ( int m = 0; m < 3; ++m ) b[ m ] = static_cast< TH1D * >( e -> Clone( Form( "b%d", m ) ) );
            }
            e -> Add( h[ ke ][ c ][ i ][ j ] );
            mm -> Add( h[ 2 ][ c ][ i ][ j ] );
            auto * gs = static_cast< TH1D * >( h[ kg ][ c ][ i ][ j ] -> Clone( "gs" ) );
            if ( gs -> Integral( s0, s1 ) > 0 ) gs -> Scale( h[ ke ][ c ][ i ][ j ] -> Integral( s0, s1 ) / gs -> Integral( s0, s1 ) );
            g -> Add( gs );
            delete gs;
            for ( int m = 0; m < 3; ++m )
            {
                bkg( m, c, i, j, tmp );
                b[ m ] -> Add( tmp );
            }
        }
        if ( !e ) return;
        auto * u = static_cast< TH1D * >( e -> Clone( "u" ) );
        u -> Add( mm, -1 );
        auto * cv = new TCanvas( ( "c_" + name ).c_str(), "", 600, 700 );
        auto * p1 = new TPad( "p1", "", 0, 0.32, 1, 1 );
        auto * p2 = new TPad( "p2", "", 0, 0, 1, 0.32 );
        p1 -> SetBottomMargin( 0.02 );
        p2 -> SetTopMargin( 0.03 );
        p2 -> SetBottomMargin( 0.35 );
        p1 -> Draw();
        p2 -> Draw();
        p1 -> cd();
        auto * fr = p1 -> DrawFrame( 0, 0, k_pi, 2.8 * e -> GetMaximum(), ";#Delta#phi [rad];Weighted pairs / (#pi/32)" );
        fr -> GetXaxis() -> SetLabelSize( 0 );
        mm -> SetFillColorAlpha( kViolet - 1, 0.35 );
        mm -> SetLineColor( kViolet - 1 );
        mm -> Draw( "HIST SAME" );
        const int bc[ 3 ] = { kRed + 1, kGreen + 3, kAzure + 2 };
        for ( int m = 0; m < 3; ++m )
        {
            b[ m ] -> SetLineColor( bc[ m ] );
            b[ m ] -> SetLineStyle( m == 0 ? 1 : 2 );
            b[ m ] -> SetLineWidth( 2 );
            b[ m ] -> Draw( "HIST C SAME" );
        }
        u -> SetLineColor( kOrange + 7 );
        u -> SetLineWidth( 2 );
        u -> Draw( "HIST SAME" );
        g -> SetMarkerStyle( 25 );
        g -> SetMarkerColor( kAzure + 2 );
        g -> SetLineColor( kAzure + 2 );
        g -> Draw( "PE SAME" );
        e -> SetMarkerStyle( 20 );
        e -> Draw( "PE SAME" );
        TLatex lx;
        lx.SetNDC();
        lx.SetTextSize( 0.05 );
        lx.DrawLatex( 0.20, 0.88, "#it{#bf{sPHENIX}} Internal" );
        lx.SetTextSize( 0.04 );
        lx.DrawLatex( 0.20, 0.83, Form( "PYTHIA 8 embedded in Au+Au data, %s", k_cent[ c ] ) );
        lx.DrawLatex( 0.20, 0.78, label.c_str() );
        auto * lg = new TLegend( 0.20, 0.47, 0.72, 0.75 );
        lg -> SetBorderSize( 0 );
        lg -> SetFillStyle( 0 );
        lg -> SetTextSize( 0.033 );
        lg -> AddEntry( e, lead ? "Exclusive pairs (matched leading jet)" : "Exclusive pairs (all leading jets)", "PE" );
        lg -> AddEntry( g, "Inclusive, |#Delta#eta| > 0.8 (scaled)", "PE" );
        lg -> AddEntry( b[ 0 ], "Background, own trend", "L" );
        lg -> AddEntry( b[ 1 ], "own trend + v_{4,4}", "L" );
        lg -> AddEntry( b[ 2 ], "data trend", "L" );
        lg -> AddEntry( u, "True background (exclusive - MM)", "L" );
        lg -> AddEntry( mm, "MM (both truth matched)", "F" );
        lg -> Draw();
        p2 -> cd();
        auto * fr2 = p2 -> DrawFrame( 0, 0.6, k_pi, 1.4, ";#Delta#phi [rad];Ratio to own trend" );
        fr2 -> GetXaxis() -> SetLabelSize( 0.10 );
        fr2 -> GetXaxis() -> SetTitleSize( 0.12 );
        fr2 -> GetYaxis() -> SetLabelSize( 0.10 );
        fr2 -> GetYaxis() -> SetTitleSize( 0.10 );
        fr2 -> GetYaxis() -> SetTitleOffset( 0.65 );
        fr2 -> GetYaxis() -> SetNdivisions( 505 );
        auto ratio = [ & ]( TH1D * a, const char * opt, bool err )
        {
            auto * r = static_cast< TH1D * >( a -> Clone( Form( "r_%s", a -> GetName() ) ) );
            for ( int k = 1; k <= 32; ++k )
            {
                const double d = b[ 0 ] -> GetBinContent( k );
                r -> SetBinContent( k, d > 0 ? a -> GetBinContent( k ) / d : 0.0 );
                r -> SetBinError( k, d > 0 && err ? a -> GetBinError( k ) / d : 0.0 );
            }
            r -> Draw( opt );
        };
        ratio( b[ 1 ], "HIST C SAME", false );
        ratio( b[ 2 ], "HIST C SAME", false );
        ratio( u, "HIST SAME", false );
        ratio( g, "P SAME", false );
        ratio( e, "PE SAME", true );
        TLine ln;
        ln.SetLineStyle( 2 );
        ln.SetLineColor( kGray + 2 );
        ln.DrawLine( 0, 1, k_pi, 1 );
        cv -> SaveAs( ( outdir + "/" + name + ".pdf" ).c_str() );
    };
    for ( int c = 0; c < k_nc; ++c )
    {
        std::vector< std::pair< int, int > > all;
        for ( int i = k_i0; i < k_nb; ++i ) for ( int j = 1; j <= i; ++j ) all.emplace_back( i, j );
        draw( c, all, "p_{T,1} #geq 25 GeV, p_{T,2} #geq 8.4 GeV", Form( "dphi_sum_cent%d", c ) );
        for ( int j = 1; j <= 3; ++j ) draw( c, { { 8, j } }, Form( "30 #leq p_{T,1} < 36 GeV, %.1f #leq p_{T,2} < %.1f GeV", ptb[ j ], ptb[ j + 1 ] ), Form( "dphi_lead30-36_pt2bin%d_cent%d", j, c ) );
    }
    std::cout << "Wrote " << outdir << "/overlay_closure.txt and figures" << std::endl;
    return 0;
}

#endif
