// pp_stat_prior_per_toy.C (2026-12-29): p+p reference with the statistical uncertainty of the toys that re-derive the prior per data
// toy (condor/analysis/pp_stat_prior_per_toy.sh, proj_correction_stat_v1.C with rederive = true), so p+p and Au+Au are treated alike.
// The published p+p file carries the relative statistical uncertainty of the fixed-prior toys (sys_binning_correction.C takes
// h_xj_after relative errors and mean_stat_after; pp_mbd_apply.C scales errors with the values, relative errors unchanged).
// This macro therefore keeps every central value and box of the published file and replaces only
//   h_final_xj_pp_unfold_range_1_iter_1 bin errors = content x relative error of h_xj_after of the per-toy file, and mean_stat_pp.
// Checks: the fixed-prior toy file reproduces the published relative errors and mean_stat_pp; the central values of the toy files
// agree with the published distribution before the MBD correction (shape check through h_corr_mbd_pp is not attempted).
// Inputs : ppfile   pp_final_hists_aajes_projcorr.root with the fixed-prior statistical errors (output of pp_mbd_apply.C; in
//                   macros/analysis/make_final_results.sh the chain's own, so the fixed-prior check is against the chain)
//          fixfile  proj_correction_stat_pp_fixed.root, ptfile proj_correction_stat_pp_pertoy.root
//          aafile   unfold_sys_v3_projcorr.root of the Au+Au result (mean_cent<c>, mean_stat_cent<c>)
// Outputs: <outdir>/pp_final_hists_aajes_projcorr.root (same object names, plus mean_stat_pp_fixedprior, h_stat_rel_pp_fixedprior,
//          h_stat_rel_pp_pertoy [%], h_corr_data_toys_pp_{fixed,pertoy}); <outdir>/pp_stat_prior_per_toy.txt (table)
//   root -l -b -q 'pp_stat_prior_per_toy.C+("<ppfile>","<fixfile>","<ptfile>","<aafile>","<outdir>")'
#ifndef _PP_STAT_PRIOR_PER_TOY_C_
#define _PP_STAT_PRIOR_PER_TOY_C_

#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TKey.h>
#include <TParameter.h>
#include <TSystem.h>
#include <TTree.h>

#include <cmath>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

int pp_stat_prior_per_toy( const std::string & ppfile, const std::string & fixfile, const std::string & ptfile, const std::string & aafile, const std::string & outdir )
{
    const int k_nx = 7;
    auto * fp = TFile::Open( ppfile.c_str() ); auto * ff = TFile::Open( fixfile.c_str() ); auto * ft = TFile::Open( ptfile.c_str() ); auto * fa = TFile::Open( aafile.c_str() );
    if ( !fp || fp -> IsZombie() || !ff || ff -> IsZombie() || !ft || ft -> IsZombie() || !fa || fa -> IsZombie() ) { std::cout << "pp_stat_prior_per_toy - cannot open the inputs" << std::endl; return 1; }
    auto par = []( TFile * f, const char * n ) { auto * p = dynamic_cast< TParameter< double > * >( f -> Get( n ) ); return p ? p -> GetVal() : std::nan( "" ); };
    auto * h = dynamic_cast< TH1D * >( fp -> Get( "h_final_xj_pp_unfold_range_1_iter_1" ) );
    auto * hf = dynamic_cast< TH1D * >( ff -> Get( "h_xj_after" ) ); auto * ht = dynamic_cast< TH1D * >( ft -> Get( "h_xj_after" ) );
    auto * tf = dynamic_cast< TTree * >( ff -> Get( "toys" ) ); auto * tt = dynamic_cast< TTree * >( ft -> Get( "toys" ) );
    if ( !h || !hf || !ht || !tf || !tt || h -> GetNbinsX() != k_nx || hf -> GetNbinsX() != k_nx || ht -> GetNbinsX() != k_nx ) { std::cout << "pp_stat_prior_per_toy - missing objects" << std::endl; return 1; }
    const double ms_pub = par( fp, "mean_stat_pp" ), ms_fix = par( ff, "mean_stat_after" ), ms_pt = par( ft, "mean_stat_after" ), m_pp = par( fp, "mean_pp" );
    const double msd_fix = par( ff, "mean_stat_data_after" ), msd_pt = par( ft, "mean_stat_data_after" ), msr_fix = par( ff, "mean_stat_resp_after" ), msr_pt = par( ft, "mean_stat_resp_after" );

    // ---- checks: published relative errors from the fixed-prior toys, toy central values identical in both modes
    std::vector< double > rp( k_nx ), rf( k_nx ), rt( k_nx );
    double dpub = 0, dcen = 0;
    for ( int b = 0; b < k_nx; ++b )
    {
        rp[b] = h -> GetBinError( b + 1 ) / h -> GetBinContent( b + 1 ); rf[b] = hf -> GetBinError( b + 1 ) / hf -> GetBinContent( b + 1 ); rt[b] = ht -> GetBinError( b + 1 ) / ht -> GetBinContent( b + 1 );
        dpub = std::max( dpub, std::fabs( rf[b] / rp[b] - 1 ) ); dcen = std::max( dcen, std::fabs( ht -> GetBinContent( b + 1 ) / hf -> GetBinContent( b + 1 ) - 1 ) );
    }
    std::cout << "CHECK fixed-prior toys vs published: max |relative error ratio - 1| " << dpub << ", <x_J> stat " << ms_fix << " vs " << ms_pub << std::endl;
    std::cout << "CHECK toy central values, per toy vs fixed: max |ratio - 1| " << dcen << std::endl;
    if ( dpub > 1e-6 || std::fabs( ms_fix - ms_pub ) > 1e-7 || dcen > 1e-9 ) { std::cout << "pp_stat_prior_per_toy - checks failed" << std::endl; return 1; }

    // ---- bin-to-bin correlation of the corrected result over the data toys (mean of x2, x3, direct, unit sum), both modes
    auto corr = [&]( TTree * t, const char * name )
    {
        int type = 0; double x[3][7]; t -> SetBranchAddress( "type", &type ); t -> SetBranchAddress( "x_x2", x[0] ); t -> SetBranchAddress( "x_x3", x[1] ); t -> SetBranchAddress( "x_direct", x[2] );
        std::vector< std::vector< double > > v;
        for ( Long64_t i = 0; i < t -> GetEntries(); ++i )
        {
            t -> GetEntry( i ); if ( type != 0 ) continue;
            std::vector< double > a( k_nx ); double s = 0; for ( int b = 0; b < k_nx; ++b ) { a[b] = ( x[0][b] + x[1][b] + x[2][b] ) / 3.0; s += a[b]; } for ( auto & y : a ) y /= s; v.push_back( a );
        }
        std::vector< double > mu( k_nx, 0 ); for ( const auto & a : v ) for ( int b = 0; b < k_nx; ++b ) mu[b] += a[b] / v.size();
        auto * hc = new TH2D( name, ";x_{J} bin;x_{J} bin;correlation (data toys)", k_nx, 0, k_nx, k_nx, 0, k_nx ); hc -> SetDirectory( nullptr );
        std::vector< double > cv( k_nx * k_nx, 0 ); for ( const auto & a : v ) for ( int i = 0; i < k_nx; ++i ) for ( int j = 0; j < k_nx; ++j ) cv[i * k_nx + j] += ( a[i] - mu[i] ) * ( a[j] - mu[j] );
        for ( int i = 0; i < k_nx; ++i ) for ( int j = 0; j < k_nx; ++j ) hc -> SetBinContent( i + 1, j + 1, cv[i * k_nx + j] / std::sqrt( cv[i * k_nx + i] * cv[j * k_nx + j] ) );
        std::cout << name << ": " << v.size() << " data toys" << std::endl;
        return hc;
    };
    auto * hc_fix = corr( tf, "h_corr_data_toys_pp_fixed" ); auto * hc_pt = corr( tt, "h_corr_data_toys_pp_pertoy" );

    // ---- output file: published objects, statistical errors and mean_stat_pp replaced
    gSystem -> Exec( Form( "mkdir -p %s", outdir.c_str() ) );
    const std::string outfile = outdir + "/pp_final_hists_aajes_projcorr.root";
    auto * hn = dynamic_cast< TH1D * >( h -> Clone() ); hn -> SetDirectory( nullptr ); for ( int b = 0; b < k_nx; ++b ) hn -> SetBinError( b + 1, h -> GetBinContent( b + 1 ) * rt[b] );
    auto * hrf = new TH1D( "h_stat_rel_pp_fixedprior", ";x_{J};relative statistical uncertainty, prior fixed [%]", k_nx, h -> GetXaxis() -> GetXbins() -> GetArray() );
    auto * hrt = new TH1D( "h_stat_rel_pp_pertoy", ";x_{J};relative statistical uncertainty, prior per toy [%]", k_nx, h -> GetXaxis() -> GetXbins() -> GetArray() );
    hrf -> SetDirectory( nullptr ); hrt -> SetDirectory( nullptr ); for ( int b = 0; b < k_nx; ++b ) { hrf -> SetBinContent( b + 1, 100 * rf[b] ); hrt -> SetBinContent( b + 1, 100 * rt[b] ); }
    auto * fo = TFile::Open( outfile.c_str(), "RECREATE" ); if ( !fo || fo -> IsZombie() ) { std::cout << "pp_stat_prior_per_toy - cannot write " << outfile << std::endl; return 1; }
    for ( auto * ko : *fp -> GetListOfKeys() )
    {
        const std::string n = ko -> GetName(); fo -> cd();
        if ( n == "h_final_xj_pp_unfold_range_1_iter_1" ) hn -> Write( n.c_str() );
        else if ( n == "mean_stat_pp" ) TParameter< double >( "mean_stat_pp", ms_pt ).Write();
        else dynamic_cast< TKey * >( ko ) -> ReadObj() -> Write( n.c_str() );
    }
    TParameter< double >( "mean_stat_pp_fixedprior", ms_pub ).Write(); hrf -> Write(); hrt -> Write(); hc_fix -> Write(); hc_pt -> Write();
    fo -> Close();

    // ---- table
    std::ofstream txt( outdir + "/pp_stat_prior_per_toy.txt" );
    txt << "# pp_stat_prior_per_toy.C: p+p x_J (binning-corrected, MBD efficiency applied, unit area over 0.28-1) with the statistical uncertainty\n"
        << "# from 200 data toys (prior fixed / re-derived per toy, same toys, seed 4357) (+) 100 response toys per method\n"
        << "# x_J bin       value    stat fixed  stat per toy  ratio   (relative: fixed %, per toy %)\n";
    for ( int b = 0; b < k_nx; ++b )
    {
        const double y = h -> GetBinContent( b + 1 );
        txt << Form( "%.3f-%.3f   %.4f   %.4f      %.4f        %.3f   (%.2f, %.2f)\n", h -> GetBinLowEdge( b + 1 ), h -> GetBinLowEdge( b + 2 ), y, y * rf[b], y * rt[b], rt[b] / rf[b], 100 * rf[b], 100 * rt[b] );
    }
    txt << Form( "<x_J> %.4f   stat fixed %.4f (data %.4f, response %.4f)   per toy %.4f (data %.4f, response %.4f)   ratio %.3f\n", m_pp, ms_fix, msd_fix, msr_fix, ms_pt, msd_pt, msr_pt, ms_pt / ms_fix );
    txt << "# correlation of the x_J bins over the data toys (rows / columns = x_J bins 1-7), prior fixed | prior per toy\n";
    for ( int i = 0; i < k_nx; ++i )
    {
        for ( int j = 0; j < k_nx; ++j ) txt << Form( "%+6.2f", hc_fix -> GetBinContent( i + 1, j + 1 ) );
        txt << "  |"; for ( int j = 0; j < k_nx; ++j ) txt << Form( "%+6.2f", hc_pt -> GetBinContent( i + 1, j + 1 ) ); txt << "\n";
    }
    txt << "# Delta<x_J> = <x_J>(Au+Au) - <x_J>(p+p), statistical uncertainty = Au+Au stat (+) p+p stat\n# class    Delta    AA stat   with p+p fixed   with p+p per toy\n";
    const char * cn[4] = { "0-10 %", "10-30 %", "30-50 %", "50-90 %" };
    for ( int c = 0; c < 4; ++c )
    {
        const double ma = par( fa, Form( "mean_cent%d", c ) ), sa = par( fa, Form( "mean_stat_cent%d", c ) );
        txt << Form( "%-8s  %+.4f  %.4f    %.4f           %.4f\n", cn[c], ma - m_pp, sa, std::hypot( sa, ms_fix ), std::hypot( sa, ms_pt ) );
    }
    txt.close();
    std::cout << Form( "<x_J> p+p %.4f: stat fixed %.4f, per toy %.4f", m_pp, ms_fix, ms_pt ) << std::endl << "Wrote " << outfile << std::endl;
    return 0;
}
#endif
