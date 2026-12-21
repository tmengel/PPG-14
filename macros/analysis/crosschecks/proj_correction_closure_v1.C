// proj_correction_closure_v1.C (2026-12-18): closure of the projection correction on the simulation truth. The truth of the
// response (the prior of the unfolding) is known pair by pair, so the x_J filled directly (pT2 / pT1 per pair, h_truth_xj of the
// response file) is the reference. The same truth binned on the nominal (pT1, pT2) grid and projected is what the analysis
// reports; the projection correction built from that truth (mean of the 2 times finer grid, the 3 times finer grid and the direct
// x_J cells over the nominal projection, as proj_correction_v2.C builds it from the unfolded data) must bring the projection
// back to the direct fill. Done for the truth with the weights of the result (<var> = nominal: updated prior) and for the
// simulation shape (<var> = PRIMER2_nominal).
//   inputs   <projdir>/<x2|x3|direct>/vars/<finebin|direct>_cent<c>_<var>.root: h_xj_prior_fine | h_xj_prior_direct, h_xj_prior_nom
//            <nomrun>/response_matrices/response_matrix_AA_cent_<c>_r03_<var>.root: h_truth_xj (stored divided by the bin width
//            twice, see xj_projection_v3.C; turned back into counts here)
//   outputs  <outdir>/proj_correction_closure_<var>.{pdf,txt}
//   root -l -b -q 'proj_correction_closure_v1.C("<projdir>","<nomrun>","<outdir>","nominal")'
#ifndef _PROJ_CORRECTION_CLOSURE_V1_C_
#define _PROJ_CORRECTION_CLOSURE_V1_C_

#include <sPhenixStyle.C>

#include <TCanvas.h>
#include <TFile.h>
#include <TH1D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TSystem.h>

#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>

int proj_correction_closure_v1( const std::string & projdir = "", const std::string & nomrun = "", const std::string & outdir = "plots/proj_correction_closure", const std::string & var = "nominal" )
{
    SetsPhenixStyle();
    const int k_nx = 7, k_first = 9, k_nm = 3;   // x_J 0.28-1 = bins 9-15 of the 15-bin axis
    const double xe[k_nx + 1] = { 0.28, 0.336, 0.403, 0.483, 0.579, 0.695, 0.834, 1.0 };
    const char * cl[4] = { "0-10 %", "10-30 %", "30-50 %", "50-90 %" };
    const char * mname[k_nm] = { "x2", "x3", "direct" };
    gSystem -> Exec( Form( "mkdir -p %s", outdir.c_str() ) );
    std::ofstream txt( outdir + "/proj_correction_closure_" + var + ".txt" );
    txt << "# proj_correction_closure_v1.C: " << projdir << "; " << nomrun << "; truth of " << var << "\n"
        << "# per x_J bin: projection / direct fill before the correction, the correction from the truth, after / direct fill; then the three methods / direct fill\n" << std::fixed;
    auto mean = [&]( const double * v ) { double s = 0, sx = 0; for ( int b = 0; b < k_nx; ++b ) { s += v[b]; sx += v[b] * 0.5 * ( xe[b] + xe[b + 1] ); } return s > 0 ? sx / s : -1.0; };
    auto * c_cl = new TCanvas( "c_proj_closure", "", 1000, 1000 );
    for ( int c = 0; c < 4; ++c )
    {
        double meth[k_nm][k_nx], nom[k_nx], dir[k_nx], corr[k_nx], after[k_nx];
        for ( int m = 0; m < k_nm; ++m )
        {
            const bool direct = ( m == 2 );
            auto * f = TFile::Open( Form( "%s/%s/vars/%s_cent%d_%s.root", projdir.c_str(), mname[m], direct ? "direct" : "finebin", c, var.c_str() ) );
            if ( !f || f -> IsZombie() ) { std::cerr << "ERROR: missing " << mname[m] << " file of class " << c << std::endl; return 1; }
            auto * h = (TH1D *) f -> Get( direct ? "h_xj_prior_direct" : "h_xj_prior_fine" ); auto * hn = (TH1D *) f -> Get( "h_xj_prior_nom" );
            if ( !h || !hn ) { std::cerr << "ERROR: missing prior histograms" << std::endl; return 1; }
            for ( int b = 0; b < k_nx; ++b )
            {
                if ( std::fabs( hn -> GetBinLowEdge( k_first + b ) - xe[b] ) > 2e-3 ) { std::cerr << "ERROR: x_J edges differ" << std::endl; return 1; }
                meth[m][b] = h -> GetBinContent( k_first + b );
                if ( m == 0 ) nom[b] = hn -> GetBinContent( k_first + b );
                else if ( std::fabs( hn -> GetBinContent( k_first + b ) - nom[b] ) > 1e-6 ) { std::cerr << "ERROR: the nominal projection differs between the methods" << std::endl; return 1; }
            }
            f -> Close();
        }
        auto * f = TFile::Open( Form( "%s/response_matrices/response_matrix_AA_cent_%d_r03_%s.root", nomrun.c_str(), c, var.c_str() ) );
        if ( !f || f -> IsZombie() ) { std::cerr << "ERROR: missing response file of class " << c << std::endl; return 1; }
        auto * hd = (TH1D *) f -> Get( "h_truth_xj" );
        if ( !hd || hd -> GetNbinsX() != k_first + k_nx - 1 ) { std::cerr << "ERROR: h_truth_xj missing or not on the 15-bin axis" << std::endl; return 1; }
        double sd = 0, sa = 0;
        for ( int b = 0; b < k_nx; ++b ) { const double w = hd -> GetBinWidth( k_first + b ); dir[b] = hd -> GetBinContent( k_first + b ) * w * w; sd += dir[b]; }
        for ( int b = 0; b < k_nx; ++b )
        {
            dir[b] /= sd; corr[b] = 0; for ( int m = 0; m < k_nm; ++m ) corr[b] += meth[m][b] / nom[b] / k_nm;
            after[b] = nom[b] * corr[b]; sa += after[b];
        }
        for ( int b = 0; b < k_nx; ++b ) after[b] /= sa;
        txt << "class " << c << " (" << cl[c] << ")\n";
        for ( int b = 0; b < k_nx; ++b )
        {
            txt << std::setprecision( 3 ) << "  " << xe[b] << "-" << xe[b + 1] << std::setprecision( 4 ) << "  before " << nom[b] / dir[b] << "  correction " << corr[b] << "  after " << after[b] / dir[b] << "  |";
            for ( int m = 0; m < k_nm; ++m ) txt << "  " << mname[m] << " " << meth[m][b] / dir[b];
            txt << "\n";
        }
        txt << "  <x_J> direct fill " << mean( dir ) << "  projection " << mean( nom ) << "  corrected " << mean( after ) << "  | x2 " << mean( meth[0] ) << "  x3 " << mean( meth[1] ) << "  direct cells " << mean( meth[2] ) << "\n";
        std::cout << std::fixed << std::setprecision( 4 ) << cl[c] << " " << var << ": <x_J> direct fill " << mean( dir ) << " projection " << mean( nom ) << " corrected " << mean( after ) << std::endl;

        c_cl -> cd();
        auto * pad = new TPad( Form( "pad_%d", c ), "", ( c % 2 ) * 0.5, c < 2 ? 0.5 : 0.0, ( c % 2 ) * 0.5 + 0.5, c < 2 ? 1.0 : 0.5 );
        pad -> SetLeftMargin( 0.17 ); pad -> SetBottomMargin( 0.16 ); pad -> SetRightMargin( 0.04 ); pad -> SetTopMargin( 0.05 ); pad -> Draw(); pad -> cd();
        auto * fr = pad -> DrawFrame( 0.28, 0.4, 1.0, 2.6 ); fr -> SetTitle( ";x_{J};Ratio to the truth x_{J} filled per pair" ); fr -> GetYaxis() -> SetNdivisions( 505 );
        auto * h_b = new TH1D( Form( "h_before_%d", c ), "", k_nx, xe ); auto * h_a = new TH1D( Form( "h_after_%d", c ), "", k_nx, xe );
        for ( int b = 0; b < k_nx; ++b ) { h_b -> SetBinContent( b + 1, nom[b] / dir[b] ); h_a -> SetBinContent( b + 1, after[b] / dir[b] ); h_b -> SetBinError( b + 1, 1e-9 ); h_a -> SetBinError( b + 1, 1e-9 ); }
        h_b -> SetDirectory( nullptr ); h_a -> SetDirectory( nullptr );
        h_b -> SetMarkerStyle( 24 ); h_b -> SetMarkerColor( kAzure + 2 ); h_b -> SetLineColor( kAzure + 2 ); h_a -> SetMarkerStyle( 20 ); h_a -> SetMarkerColor( kBlack ); h_a -> SetLineColor( kBlack );
        auto * l1 = new TLine( 0.28, 1, 1.0, 1 ); l1 -> SetLineStyle( 2 ); l1 -> SetLineColor( kGray + 2 ); l1 -> Draw();
        h_b -> Draw( "P SAME" ); h_a -> Draw( "P SAME" );
        TLatex t; t.SetNDC(); t.SetTextFont( 42 ); t.SetTextSize( 0.05 ); t.DrawLatex( 0.21, 0.88, "#it{#bf{sPHENIX}} Simulation" );
        t.SetTextSize( 0.04 ); t.DrawLatex( 0.21, 0.82, Form( "PYTHIA 8 in HIJING Au+Au, %s", cl[c] ) ); t.DrawLatex( 0.21, 0.77, "anti-k_{t} R = 0.3, truth p_{T,1} 30-43.2 GeV" );
        if ( c == 0 )
        {
            auto * lg = new TLegend( 0.21, 0.60, 0.93, 0.74 ); lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextSize( 0.038 );
            lg -> AddEntry( h_b, "(p_{T,1}, p_{T,2}) projection", "p" ); lg -> AddEntry( h_a, "with the projection correction", "p" ); lg -> Draw();
        }
        pad -> RedrawAxis();
        f -> Close();
    }
    txt.close();
    const std::string pdf = outdir + "/proj_correction_closure_" + var + ".pdf";
    c_cl -> SaveAs( pdf.c_str() );
    std::cout << "Wrote " << pdf << std::endl << "Wrote " << outdir << "/proj_correction_closure_" << var << ".txt" << std::endl;
    return 0;
}
#endif
