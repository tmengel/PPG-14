// proj_correction_v1.C: projection correction of the unfolded x_J in the form of the PPG-08 analysis (D. Lis,
// plotting/drawConeRatios.C and plotting/software/Corrections.cc there), and the nominal result before and after it.
// The result is the x_J projection of the unfolded (pT1, pT2) histogram; a (pT1, pT2) cell that an x_J bin edge crosses is shared
// between two x_J bins. PPG-08 corrects this with the DATA: the same data unfolded (a) onto a truth grid 2 times finer, (b) 3 times
// finer, (c) directly in cells split at the x_J edge; correction = mean of the three ratios to the nominal projection, uncertainty =
// RMS of the three; low-x_J bins are merged where the methods disagree; the unfolded x_J and its errors are multiplied by the
// correction and normalised again.
//   inputs   <projdir>/{x2,x3}/finebin_cent<c>.root (h_xj_fine, h_xj_nom), <projdir>/direct/direct_cent<c>.root (h_xj_direct):
//            condor/analysis/proj_correction_v1.sh; unit sum over x_J 0.28-1, truth pT1 30-43.2 GeV
//            <nomrun>/response_matrices/response_matrix_AA_cent_<c>_r03_nominal.root: simulation truth x_J filled directly
//            (h_truth_xj) and projected (h_xj_truth), shown next to the data-driven correction (stored width factors undone as in
//            xj_projection_v3.C); not used in the correction
//            <sysfile> = sys/unfold_sys_v3.root of the nominal run: h_xj_cent<c> (stat), g_sys_cent<c>, mean_*_cent<c>
//   merging  as merged_average of drawConeRatios.C (threshold 0.10, cap 0.6 there): among the bins with centre below <cap> the
//            highest one whose RMS exceeds <threshold> is merged with all bins below it, and the merged bin grows upward until the
//            RMS of the ratios of the summed yields is at or below the threshold (or the cap is reached). Every bin of the merged
//            span takes the merged correction and RMS.
//   applied  y -> y x corr, stat and systematic errors x corr, then unit area over 0.28-1. Projection uncertainty per bin = RMS / corr,
//            shown added in quadrature to the systematic boxes of the corrected result. <x_J> with bin centres, as unfold_sys_v3.C;
//            its projection uncertainty = half the difference of <x_J> with corr + RMS and corr - RMS (sys_proj = +-1 of Corrections).
//            The fine and direct unfoldings have no toys: the correction carries no statistical uncertainty here.
// Outputs <outdir>/proj_correction_v1.{root,txt}, proj_correction_ratios.pdf, xj_before_after.pdf.
//   root -l -b -q 'proj_correction_v1.C("<projdir>","<nomrun>","<sysfile>","<outdir>",0.10,0.6)'
#ifndef _PROJ_CORRECTION_V1_C_
#define _PROJ_CORRECTION_V1_C_

#include <sPhenixStyle.C>

#include <TBox.h>
#include <TCanvas.h>
#include <TFile.h>
#include <TGraphAsymmErrors.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TParameter.h>
#include <TSystem.h>

#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <vector>

int proj_correction_v1( const std::string & projdir = "", const std::string & nomrun = "", const std::string & sysfile = "", const std::string & outdir = "plots/proj_correction",
                        const double threshold = 0.10, const double cap = 0.6 )
{
    SetsPhenixStyle();
    const int k_nx = 7, k_first = 9, k_nm = 3;   // x_J bins 0.28-1 = bins 9-15 of the 15-bin x_J axis
    const char * cl[4] = { "0-10 %", "10-30 %", "30-50 %", "50-90 %" };
    const char * mname[k_nm] = { "x2", "x3", "direct" }, * mlabel[k_nm] = { "truth grid #times 2 / nominal", "truth grid #times 3 / nominal", "direct x_{J} cells / nominal" };
    const int mcol[k_nm] = { kAzure + 2, kGreen + 3, kOrange + 7 }, mmark[k_nm] = { 24, 25, 27 };
    gSystem -> Exec( Form( "mkdir -p %s", outdir.c_str() ) );
    auto * f_sys = TFile::Open( sysfile.c_str() );
    if ( !f_sys || f_sys -> IsZombie() ) { std::cerr << "ERROR: cannot open " << sysfile << std::endl; return 1; }
    auto * f_out = TFile::Open( ( outdir + "/proj_correction_v1.root" ).c_str(), "RECREATE" );
    if ( !f_out || f_out -> IsZombie() ) { std::cerr << "ERROR: cannot write into " << outdir << std::endl; return 1; }
    std::ofstream txt( outdir + "/proj_correction_v1.txt" );
    txt << "# proj_correction_v1.C: " << projdir << "; nominal " << nomrun << "; " << sysfile << "; merge threshold " << threshold << ", cap " << cap << "\n" << std::fixed;
    auto * c_rat = new TCanvas( "c_proj_correction_ratios", "", 2000, 560 );
    auto * c_xj = new TCanvas( "c_xj_before_after", "", 2000, 700 );
    auto label = [&]( const int c, const double x, const double y, const double s, const bool second )
    {
        TLatex l; l.SetNDC(); l.SetTextFont( 42 ); l.SetTextSize( s );
        l.DrawLatex( x, y, "#it{#bf{sPHENIX}} Internal" );
        l.DrawLatex( x, y - 1.25 * s, Form( "Au+Au #sqrt{s_{NN}} = 200 GeV, %s", cl[c] ) );
        if ( second ) { l.DrawLatex( x, y - 2.5 * s, "anti-k_{t} R = 0.3" ); l.DrawLatex( x, y - 3.75 * s, "30 < p_{T,1} < 43.2 GeV" ); }
    };
    std::vector< std::string > meanlines;
    for ( int c = 0; c < 4; ++c )
    {
        // ---- the three unfoldings and the nominal projection (yields per x_J bin, unit sum over 0.28-1)
        TH1D * h_m[k_nm] = { nullptr, nullptr, nullptr }; TH1D * h_nom = nullptr;
        bool present = true;   // a class without the three unfoldings is left out (its pads stay empty)
        for ( int m = 0; m < k_nm; ++m ) if ( gSystem -> AccessPathName( Form( "%s/%s/%s_cent%d.root", projdir.c_str(), mname[m], m == 2 ? "direct" : "finebin", c ) ) ) present = false;
        if ( !present ) { std::cout << "WARNING: class " << c << " has not all of x2, x3, direct in " << projdir << "; left out" << std::endl; txt << "class " << c << ": inputs missing, left out\n"; continue; }
        for ( int m = 0; m < k_nm; ++m )
        {
            const bool direct = ( m == 2 );
            auto * f = TFile::Open( Form( "%s/%s/%s_cent%d.root", projdir.c_str(), mname[m], direct ? "direct" : "finebin", c ) );
            if ( !f || f -> IsZombie() ) { std::cerr << "ERROR: cannot open " << mname[m] << " of class " << c << " in " << projdir << std::endl; return 1; }
            h_m[m] = (TH1D *) f -> Get( direct ? "h_xj_direct" : "h_xj_fine" ); auto * hn = (TH1D *) f -> Get( "h_xj_nom" );
            if ( !h_m[m] || !hn ) { std::cerr << "ERROR: missing histograms of " << mname[m] << " class " << c << std::endl; return 1; }
            if ( !h_nom ) h_nom = hn;
            for ( int b = 0; b < k_nx; ++b ) if ( std::fabs( hn -> GetBinContent( k_first + b ) - h_nom -> GetBinContent( k_first + b ) ) > 1e-6 ) { std::cerr << "ERROR: the nominal of " << mname[m] << " class " << c << " differs" << std::endl; return 1; }
        }
        std::vector< double > xe( k_nx + 1 ); for ( int b = 0; b <= k_nx; ++b ) xe[b] = h_nom -> GetBinLowEdge( k_first + b );
        // mean and RMS of the method / nominal ratios of the yields summed over a set of bins
        auto evaluate = [&]( const std::vector< int > & set, double & mean, double & rms, double * rat )
        {
            double nc = 0; for ( const int b : set ) nc += h_nom -> GetBinContent( k_first + b );
            mean = 0; for ( int m = 0; m < k_nm; ++m ) { double n = 0; for ( const int b : set ) n += h_m[m] -> GetBinContent( k_first + b ); rat[m] = nc > 0 ? n / nc : 0; mean += rat[m] / k_nm; }
            double var = 0; for ( int m = 0; m < k_nm; ++m ) var += ( rat[m] - mean ) * ( rat[m] - mean ); rms = std::sqrt( var / k_nm );
        };
        double r[k_nm];
        std::vector< double > corr_u( k_nx ), rms_u( k_nx ), corr( k_nx ), rms( k_nx ); std::vector< std::vector< double > > ratio( k_nm, std::vector< double >( k_nx ) );
        int kbad = -1, last = -1;
        for ( int b = 0; b < k_nx; ++b )
        {
            evaluate( { b }, corr_u[b], rms_u[b], r ); for ( int m = 0; m < k_nm; ++m ) ratio[m][b] = r[m];
            if ( 0.5 * ( xe[b] + xe[b + 1] ) < cap ) { last = b; if ( rms_u[b] > threshold ) kbad = b; }
        }
        int nmerge = 0;
        if ( kbad >= 0 )
        {
            nmerge = last + 1;
            for ( int j = std::max( kbad, 1 ); j <= last; ++j ) { std::vector< int > set; for ( int b = 0; b <= j; ++b ) set.push_back( b ); double m, rr; evaluate( set, m, rr, r ); if ( rr <= threshold ) { nmerge = j + 1; break; } }
        }
        corr = corr_u; rms = rms_u;
        if ( nmerge > 0 ) { std::vector< int > set; for ( int b = 0; b < nmerge; ++b ) set.push_back( b ); double m, rr; evaluate( set, m, rr, r ); for ( int b = 0; b < nmerge; ++b ) { corr[b] = m; rms[b] = rr; } }

        // ---- simulation truth: filled directly / projected (stored width factors undone, unit sum over 0.28-1)
        std::vector< double > mc( k_nx, 0.0 );
        auto * f_r = TFile::Open( Form( "%s/response_matrices/response_matrix_AA_cent_%d_r03_nominal.root", nomrun.c_str(), c ) );
        auto * h_td = f_r ? (TH1D *) f_r -> Get( "h_truth_xj" ) : nullptr; auto * h_tp = f_r ? (TH1D *) f_r -> Get( "h_xj_truth" ) : nullptr;
        const bool has_mc = ( h_td && h_tp );
        if ( has_mc )
        {
            double sd = 0, sp = 0; std::vector< double > d( k_nx ), p( k_nx );
            for ( int b = 0; b < k_nx; ++b ) { const int ib = h_td -> FindBin( 0.5 * ( xe[b] + xe[b + 1] ) ); const double w = h_td -> GetBinWidth( ib ); d[b] = h_td -> GetBinContent( ib ) * w * w; p[b] = h_tp -> GetBinContent( ib ) * w; sd += d[b]; sp += p[b]; }
            for ( int b = 0; b < k_nx; ++b ) mc[b] = ( p[b] > 0 && sd > 0 ) ? ( d[b] / sd ) / ( p[b] / sp ) : 0;
        }

        // ---- nominal result before and after
        auto * h_x = (TH1D *) f_sys -> Get( Form( "h_xj_cent%d", c ) ); auto * g_sy = (TGraphAsymmErrors *) f_sys -> Get( Form( "g_sys_cent%d", c ) );
        auto * p_m = (TParameter< double > *) f_sys -> Get( Form( "mean_cent%d", c ) ); auto * p_st = (TParameter< double > *) f_sys -> Get( Form( "mean_stat_cent%d", c ) ); auto * p_sy = (TParameter< double > *) f_sys -> Get( Form( "mean_sys_cent%d", c ) );
        if ( !h_x || !g_sy || !p_m || !p_st || !p_sy || h_x -> GetNbinsX() != k_nx ) { std::cerr << "ERROR: missing result of class " << c << " in " << sysfile << std::endl; return 1; }
        std::vector< double > y0( k_nx ), st0( k_nx ), sy0( k_nx ), y1( k_nx ), st1( k_nx ), sy1( k_nx ), pj1( k_nx );
        auto mean = [&]( const std::vector< double > & v ) { double s = 0, sx = 0; for ( int b = 0; b < k_nx; ++b ) { const double w = v[b] * ( xe[b + 1] - xe[b] ); s += w; sx += w * 0.5 * ( xe[b] + xe[b + 1] ); } return s > 0 ? sx / s : -1.0; };
        double area = 0;
        for ( int b = 0; b < k_nx; ++b )
        {
            y0[b] = h_x -> GetBinContent( b + 1 ); st0[b] = h_x -> GetBinError( b + 1 ); sy0[b] = g_sy -> GetEYhigh()[b];
            if ( std::fabs( g_sy -> GetX()[b] - h_x -> GetBinCenter( b + 1 ) ) > 0.02 || std::fabs( h_x -> GetBinLowEdge( b + 1 ) - xe[b] ) > 1e-3 ) { std::cerr << "ERROR: x_J bins of " << sysfile << " do not match" << std::endl; return 1; }
            y1[b] = y0[b] * corr[b]; area += y1[b] * ( xe[b + 1] - xe[b] );
        }
        std::vector< double > yup( k_nx ), ydn( k_nx ), ym[k_nm];
        for ( int b = 0; b < k_nx; ++b )
        {
            y1[b] /= area; st1[b] = st0[b] * corr[b] / area; sy1[b] = sy0[b] * corr[b] / area; pj1[b] = y1[b] * rms[b] / corr[b];
            yup[b] = y0[b] * ( corr[b] + rms[b] ); ydn[b] = y0[b] * ( corr[b] - rms[b] );
            for ( int m = 0; m < k_nm; ++m ) ym[m].push_back( y0[b] * ratio[m][b] );
        }
        const double m0 = mean( y0 ), m1 = mean( y1 ), mproj = 0.5 * std::fabs( mean( yup ) - mean( ydn ) ), msys1 = std::sqrt( p_sy -> GetVal() * p_sy -> GetVal() + mproj * mproj );

        // ---- text and ROOT output
        txt << std::setprecision( 4 ) << "class " << c << " (" << cl[c] << "): bins merged below x_J " << ( nmerge > 0 ? xe[nmerge] : 0.0 ) << "\n";
        txt << "  x_J bin       x2/nom  x3/nom  direct/nom | mean   RMS   | merged corr  RMS   | MC filled/projected | x_J before  after   (stat, sys, proj after)\n";
        for ( int b = 0; b < k_nx; ++b )
            txt << "  " << std::setprecision( 3 ) << xe[b] << "-" << xe[b + 1] << "   " << std::setprecision( 4 ) << ratio[0][b] << "  " << ratio[1][b] << "  " << ratio[2][b] << "     | " << corr_u[b] << " " << rms_u[b] << " | " << corr[b] << "       " << rms[b]
                << " | " << mc[b] << "              | " << y0[b] << "      " << y1[b] << "  (" << st1[b] << ", " << sy1[b] << ", " << pj1[b] << ")\n";
        std::ostringstream ml; ml << std::fixed << std::setprecision( 4 ) << cl[c] << "  before " << m0 << " (file " << p_m -> GetVal() << ") +- " << p_st -> GetVal() << " (stat) +- " << p_sy -> GetVal() << " (sys) | after " << m1 << " +- " << p_st -> GetVal()
                                  << " (stat) +- " << msys1 << " (sys with projection " << mproj << ") | shift " << std::showpos << m1 - m0 << std::noshowpos << " | single methods: x2 " << mean( ym[0] ) << ", x3 " << mean( ym[1] ) << ", direct " << mean( ym[2] );
        meanlines.push_back( ml.str() );
        f_out -> cd();
        auto * h_corr = new TH1D( Form( "h_corr_cent%d", c ), ";x_{J};projection correction (error = RMS of the methods)", k_nx, xe.data() ); auto * h_corr_u = (TH1D *) h_corr -> Clone( Form( "h_corr_unmerged_cent%d", c ) );
        auto * h_mc = (TH1D *) h_corr -> Clone( Form( "h_mc_filled_over_projected_cent%d", c ) ); auto * h_b = (TH1D *) h_corr -> Clone( Form( "h_xj_before_cent%d", c ) ); auto * h_a = (TH1D *) h_corr -> Clone( Form( "h_xj_after_cent%d", c ) );
        auto * g_sb = new TGraphAsymmErrors( k_nx ), * g_sa = new TGraphAsymmErrors( k_nx ), * g_sap = new TGraphAsymmErrors( k_nx ); auto * g_box = new TGraphAsymmErrors();
        g_sb -> SetName( Form( "g_sys_before_cent%d", c ) ); g_sa -> SetName( Form( "g_sys_after_cent%d", c ) ); g_sap -> SetName( Form( "g_sys_proj_after_cent%d", c ) ); g_box -> SetName( Form( "g_corr_cent%d", c ) );
        TH1D * h_r[k_nm];
        for ( int m = 0; m < k_nm; ++m ) { h_r[m] = (TH1D *) h_corr -> Clone( Form( "h_ratio_%s_cent%d", mname[m], c ) ); for ( int b = 0; b < k_nx; ++b ) { h_r[m] -> SetBinContent( b + 1, ratio[m][b] ); h_r[m] -> SetBinError( b + 1, 0 ); } }
        for ( int b = 0; b < k_nx; ++b )
        {
            const double x = 0.5 * ( xe[b] + xe[b + 1] ), ex = 0.5 * ( xe[b + 1] - xe[b] ), tot = std::sqrt( sy1[b] * sy1[b] + pj1[b] * pj1[b] );
            h_corr -> SetBinContent( b + 1, corr[b] ); h_corr -> SetBinError( b + 1, rms[b] ); h_corr_u -> SetBinContent( b + 1, corr_u[b] ); h_corr_u -> SetBinError( b + 1, rms_u[b] );
            h_mc -> SetBinContent( b + 1, mc[b] ); h_mc -> SetBinError( b + 1, 0 );
            h_b -> SetBinContent( b + 1, y0[b] ); h_b -> SetBinError( b + 1, st0[b] ); h_a -> SetBinContent( b + 1, y1[b] ); h_a -> SetBinError( b + 1, st1[b] );
            g_sb -> SetPoint( b, x, y0[b] ); g_sb -> SetPointError( b, ex, ex, sy0[b], sy0[b] ); g_sa -> SetPoint( b, x, y1[b] ); g_sa -> SetPointError( b, ex, ex, sy1[b], sy1[b] );
            g_sap -> SetPoint( b, x, y1[b] ); g_sap -> SetPointError( b, ex, ex, tot, tot );
            if ( b >= nmerge ) { const int n = g_box -> GetN(); g_box -> SetPoint( n, x, corr[b] ); g_box -> SetPointError( n, ex, ex, rms[b], rms[b] ); }
        }
        if ( nmerge > 0 ) { const int n = g_box -> GetN(); const double x = 0.5 * ( xe[0] + xe[nmerge] ); g_box -> SetPoint( n, x, corr[0] ); g_box -> SetPointError( n, x - xe[0], xe[nmerge] - x, rms[0], rms[0] ); }
        TParameter< double >( Form( "mean_before_cent%d", c ), m0 ).Write(); TParameter< double >( Form( "mean_after_cent%d", c ), m1 ).Write(); TParameter< double >( Form( "mean_proj_unc_cent%d", c ), mproj ).Write();
        TParameter< double >( Form( "merge_edge_cent%d", c ), nmerge > 0 ? xe[nmerge] : 0.0 ).Write();
        for ( auto * g : { g_sb, g_sa, g_sap, g_box } ) g -> Write();

        // ---- figure 1: the ratios and the correction
        c_rat -> cd();
        auto * p = new TPad( Form( "p_rat_%d", c ), "", 0.25 * c, 0, 0.25 * ( c + 1 ), 1 ); p -> SetLeftMargin( 0.19 ); p -> SetRightMargin( 0.03 ); p -> SetTopMargin( 0.04 ); p -> SetBottomMargin( 0.15 ); p -> Draw(); p -> cd();
        auto * fr = p -> DrawFrame( 0.28, 0.2, 1.0, 2.6, ";x_{J};Ratio to the nominal projection" ); fr -> GetXaxis() -> SetNdivisions( 505 ); fr -> GetYaxis() -> SetTitleOffset( 1.5 );
        g_box -> SetFillColorAlpha( kGray + 1, 0.45 ); g_box -> SetLineColor( kBlack ); g_box -> SetMarkerStyle( 20 ); g_box -> SetMarkerSize( 1.0 ); g_box -> Draw( "2 SAME" );
        TLine un; un.SetLineStyle( 2 ); un.SetLineColor( kGray + 2 ); un.DrawLine( 0.28, 1, 1.0, 1 );
        if ( has_mc ) { h_mc -> SetLineColor( kRed + 1 ); h_mc -> SetLineWidth( 2 ); h_mc -> Draw( "HIST SAME" ); }
        for ( int m = 0; m < k_nm; ++m ) { h_r[m] -> SetMarkerStyle( mmark[m] ); h_r[m] -> SetMarkerColor( mcol[m] ); h_r[m] -> SetLineColor( mcol[m] ); h_r[m] -> SetMarkerSize( 1.1 ); h_r[m] -> Draw( "P HIST SAME" ); }
        auto * g_pt = new TGraphErrors(); for ( int i = 0; i < g_box -> GetN(); ++i ) g_pt -> SetPoint( i, g_box -> GetX()[i], g_box -> GetY()[i] );
        g_pt -> SetMarkerStyle( 20 ); g_pt -> SetMarkerSize( 0.9 ); g_pt -> Draw( "P SAME" );
        label( c, 0.23, 0.90, 0.045, true );
        if ( c == 0 )
        {
            auto * lg = new TLegend( 0.23, 0.46, 0.95, 0.70 ); lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextSize( 0.037 );
            for ( int m = 0; m < k_nm; ++m ) lg -> AddEntry( h_r[m], mlabel[m], "p" );
            lg -> AddEntry( g_box, "mean, box = RMS of the three", "pf" ); if ( has_mc ) lg -> AddEntry( h_mc, "simulation truth: filled / projected", "l" );
            lg -> Draw();
        }
        if ( nmerge > 0 ) { TLatex l; l.SetNDC(); l.SetTextFont( 42 ); l.SetTextSize( 0.037 ); l.DrawLatex( 0.23, 0.19, Form( "bins merged below x_{J} = %.3f", xe[nmerge] ) ); }
        p -> RedrawAxis();

        // ---- figure 2: the result before and after
        c_xj -> cd();
        auto * p1 = new TPad( Form( "p1_%d", c ), "", 0.25 * c, 0.34, 0.25 * ( c + 1 ), 1.0 ); p1 -> SetBottomMargin( 0.02 ); p1 -> SetLeftMargin( 0.19 ); p1 -> SetRightMargin( 0.03 ); p1 -> SetTopMargin( 0.05 ); p1 -> Draw();
        auto * p2 = new TPad( Form( "p2_%d", c ), "", 0.25 * c, 0.0, 0.25 * ( c + 1 ), 0.34 ); p2 -> SetTopMargin( 0.03 ); p2 -> SetBottomMargin( 0.34 ); p2 -> SetLeftMargin( 0.19 ); p2 -> SetRightMargin( 0.03 ); p2 -> Draw();
        p1 -> cd();
        auto * f1 = p1 -> DrawFrame( 0.28, 0, 1.0, 4.2, ";x_{J};(1/N) dN/dx_{J}" ); f1 -> GetXaxis() -> SetLabelSize( 0 ); f1 -> GetYaxis() -> SetTitleSize( 0.065 ); f1 -> GetYaxis() -> SetLabelSize( 0.055 ); f1 -> GetYaxis() -> SetTitleOffset( 1.3 );
        g_sb -> SetFillColorAlpha( kGray + 1, 0.40 ); g_sb -> SetLineColor( kGray + 2 ); g_sb -> Draw( "2 SAME" );
        g_sap -> SetFillColorAlpha( kRed + 1, 0.30 ); g_sap -> SetLineColor( kRed + 1 ); g_sap -> Draw( "2 SAME" );
        h_b -> SetMarkerStyle( 24 ); h_b -> SetMarkerColor( kBlack ); h_b -> SetLineColor( kBlack ); h_b -> Draw( "P E X0 SAME" );
        h_a -> SetMarkerStyle( 20 ); h_a -> SetMarkerColor( kRed + 1 ); h_a -> SetLineColor( kRed + 1 ); h_a -> Draw( "P E X0 SAME" );
        label( c, 0.23, 0.87, 0.055, true );
        { TLatex l; l.SetNDC(); l.SetTextFont( 42 ); l.SetTextSize( 0.048 ); l.DrawLatex( 0.23, 0.585, Form( "#LTx_{J}#GT %.4f #rightarrow %.4f", m0, m1 ) ); }
        if ( c == 0 )
        {
            auto * lg = new TLegend( 0.23, 0.36, 0.95, 0.55 ); lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextSize( 0.045 );
            lg -> AddEntry( h_b, "nominal (bars stat., boxes sys.)", "p" ); lg -> AddEntry( h_a, "with projection correction", "p" ); lg -> AddEntry( g_sap, "sys. #oplus projection (RMS)", "f" );
            lg -> Draw();
        }
        p1 -> RedrawAxis();
        p2 -> cd();
        auto * f2 = p2 -> DrawFrame( 0.28, 0.4, 1.0, 1.6, ";x_{J};After / before" ); f2 -> GetXaxis() -> SetNdivisions( 505 ); f2 -> GetYaxis() -> SetNdivisions( 505 );
        f2 -> GetXaxis() -> SetTitleSize( 0.12 ); f2 -> GetXaxis() -> SetLabelSize( 0.10 ); f2 -> GetYaxis() -> SetTitleSize( 0.11 ); f2 -> GetYaxis() -> SetLabelSize( 0.10 ); f2 -> GetYaxis() -> SetTitleOffset( 0.75 );
        auto * g_rb = new TGraphAsymmErrors( k_nx ); auto * g_rr = new TGraphAsymmErrors( k_nx );
        for ( int b = 0; b < k_nx; ++b )
        {
            const double x = 0.5 * ( xe[b] + xe[b + 1] ), ex = 0.5 * ( xe[b + 1] - xe[b] ), rr = y0[b] > 0 ? y1[b] / y0[b] : 0, e0 = y0[b] > 0 ? sy0[b] / y0[b] : 0;
            g_rb -> SetPoint( b, x, 1 ); g_rb -> SetPointError( b, ex, ex, e0, e0 ); g_rr -> SetPoint( b, x, rr ); g_rr -> SetPointError( b, 0, 0, rr * rms[b] / corr[b], rr * rms[b] / corr[b] );
        }
        g_rb -> SetFillColorAlpha( kGray + 1, 0.40 ); g_rb -> Draw( "2 SAME" ); un.DrawLine( 0.28, 1, 1.0, 1 );
        g_rr -> SetMarkerStyle( 20 ); g_rr -> SetMarkerColor( kRed + 1 ); g_rr -> SetLineColor( kRed + 1 ); g_rr -> Draw( "P SAME" );
        if ( c == 0 ) { TLatex l; l.SetNDC(); l.SetTextFont( 42 ); l.SetTextSize( 0.075 ); l.DrawLatex( 0.23, 0.86, "band: nominal sys., bars: RMS of the methods" ); }
        p2 -> RedrawAxis();
    }
    txt << "# <x_J> over 0.28-1 with bin centres\n"; for ( const auto & l : meanlines ) { txt << l << "\n"; std::cout << l << std::endl; }
    txt.close();
    c_rat -> SaveAs( ( outdir + "/proj_correction_ratios.pdf" ).c_str() ); c_xj -> SaveAs( ( outdir + "/xj_before_after.pdf" ).c_str() );   // before the file is closed: it owns the histograms
    f_out -> Write(); f_out -> Close();
    std::cout << "Wrote " << outdir << "/proj_correction_v1.{root,txt}, proj_correction_ratios.pdf, xj_before_after.pdf" << std::endl;
    return 0;
}
#endif
