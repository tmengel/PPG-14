#ifndef _XJSYSTEMATICS_C_
#define _XJSYSTEMATICS_C_
// xjSystematics.C: unfolded x_J with statistical and systematic uncertainties, and <x_J>, in a leading-jet window per class.
// Reads the unfolded pT1 x pT2 histograms of the nominal and of every variation in a run directory
// (h_flat_unfold_pt1pt2_<it>; it = config key BAYES_ITERATIONS - 1, the same in all classes) and projects them on x_J
// in the window; no new unfolding is needed.
// Systematics, per x_J bin, d_v = variation / nominal - 1 of the normalised x_J:
//   JES, JER  per side: max(0, d_up, d_dn) and max(0, -d_up, -d_dn), not symmetrized;
//   prior     |d_PRIOR| (half-strength reweighting), symmetric;
//   comb      shape (max of NSB, NR20, NR04) (+) level (mean of |LVLUp|, |LVLDown|) (+) v22 fit (mean) (+) v33 fit (mean);
//   total     per side in quadrature. <x_J> over 0.28-1.0 with the same rules applied to the <x_J> shifts of the variations.
// Cross check, not in the total: the non-closure of the combinatoric subtraction in pT2 (COMBPT2Up / Dn in ncdir, relative to the
// nominal of ncdir), mean of |up| and |down|, listed and added in quadrature in a second total (tot+nc).
// Statistical uncertainty: response toys (+) data toys that re-derive the prior. Where the data toys with the prior re-derived
// are not stored for the iteration, the data toys with the prior fixed are used and this is printed. Three methods:
//   exact  - the window equals a measurement region of the config: the toy profiles of that region;
//   union  - the window is a union of consecutive regions: data toys combined toy by toy from the toys tree with the nominal
//            yield fractions of the regions, response toys combined linearly (fully correlated);
//   cells  - otherwise: toy spread per pT1 x pT2 cell (prior fixed), cells uncorrelated, propagated through the projection.
// Usage (driver: plotting/make_results.sh):
//   root -l -b -q 'xjSystematics.C+("<rundir>","<config>","<out prefix>","8,10;8,10;8,10;8,10","<ncdir or empty>","<toys>")'
// The window is "first,last" leading-pT bin per class; "8,10" = 30-43.2 GeV, the nominal.
// <toys> (optional) "2=<dir>@<config>;3=<dir>@<config>": statistical toys of a class from a copy of the run directory remade with
// measurement regions that end at the window.
// Outputs: <out prefix>.txt (per-bin table, <x_J>, stat-method comparison) and <out prefix>.root (h_xj_cent<c>, g_stat_cent<c>,
// g_sys_cent<c> absolute, h_rel_<source>_cent<c> in percent, TParameter mean values).
#include <dijetana/read_binning.h>
#include <dijetana/histo_opps.h>

#include <TFile.h>
#include <TGraphAsymmErrors.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TMath.h>
#include <TObjString.h>
#include <TParameter.h>
#include <TProfile.h>
#include <TSystem.h>
#include <TTree.h>

#include <cmath>
#include <cstdio>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

int xjSystematics( const std::string & rundir,
                   const std::string & config,
                   const std::string & outprefix,
                   const std::string & windows = "8,10;8,10;8,10;8,10",
                   const std::string & ncdir = "",
                   const std::string & toys = "" )
{
    read_binning rb( config.c_str() );
    const int nbins = rb.get_nbins();
    float fpt[64], fxj[64]; rb.get_pt_bins( fpt ); rb.get_xj_bins( fxj );
    std::vector<double> ptb( nbins + 1 ), xjb( nbins + 1 );
    for ( int i = 0; i <= nbins; ++i ) { ptb[i] = fpt[i]; xjb[i] = fxj[i]; }
    const int mbins = rb.get_measure_bins(), sub_bin = rb.get_measure_subleading_bin();
    std::vector<int> mreg( mbins + 1 ); for ( int i = 0; i <= mbins; ++i ) mreg[i] = rb.get_measure_region( i );
    const int ncent = 4, ce[5] = { 0, 10, 30, 50, 90 };
    // toys "c=dir@config;...": the statistical toys of class c from another run directory whose config has other measurement regions
    // the unfolded histograms always come from rundir
    std::vector<std::string> tdir( ncent, rundir ); std::vector<std::vector<int>> tmreg( ncent, mreg );
    { std::stringstream ss( toys ); std::string tok;
      while ( std::getline( ss, tok, ';' ) )
      {
          const size_t e = tok.find( '=' ), a = tok.find( '@' ); if ( e == std::string::npos || a == std::string::npos ) continue;
          const int c = atoi( tok.substr( 0, e ).c_str() ); if ( c < 0 || c >= ncent ) continue;
          tdir[c] = tok.substr( e + 1, a - e - 1 ); read_binning rbt( tok.substr( a + 1 ).c_str() );
          float fptt[64]; rbt.get_pt_bins( fptt );   // read_binning fills the measurement regions only in get_pt_bins
          tmreg[c].assign( rbt.get_measure_bins() + 1, 0 ); for ( int i = 0; i <= rbt.get_measure_bins(); ++i ) tmreg[c][i] = rbt.get_measure_region( i );
      } }
    // index (from 0) of the Bayes iteration of the result: config key BAYES_ITERATIONS, the same in all classes
    const int iter_index = rb.get_bayes_iterations() - 1;
    auto itc = [&]( int /*c*/ ) -> int { return iter_index; };

    // windows "lo,hi;lo,hi;..." in leading-bin indices (edges ptb[lo]..ptb[hi])
    std::vector<int> wlo( ncent ), whi( ncent );
    { std::stringstream ss( windows ); std::string tok; int c = 0;
      while ( std::getline( ss, tok, ';' ) && c < ncent ) { if ( sscanf( tok.c_str(), "%d,%d", &wlo[c], &whi[c] ) != 2 ) { std::cerr << "xjSystematics: bad window " << tok << std::endl; return 1; } ++c; }
      if ( c != ncent ) { std::cerr << "xjSystematics: need four windows" << std::endl; return 1; } }

    // unfolded x_J of one variation in the window of class c; norm: (1/N) dN/dx_J; errors from the cell errors given in h2err (optional)
    auto project = [&]( TH2D * h2, int c, const char * name, bool norm ) -> TH1D *
    {
        TH1D * hx = new TH1D( name, "", nbins, xjb.data() ); hx -> SetDirectory( 0 );
        histo_opps::project_xj( h2, hx, nbins, wlo[c], whi[c], sub_bin, nbins - 2 );
        if ( norm ) { double s = 0; for ( int b = 1; b <= nbins; ++b ) s += hx -> GetBinContent( b );
                      if ( s > 0 ) for ( int b = 1; b <= nbins; ++b ) { hx -> SetBinContent( b, hx -> GetBinContent( b ) / ( s * hx -> GetBinWidth( b ) ) ); hx -> SetBinError( b, hx -> GetBinError( b ) / ( s * hx -> GetBinWidth( b ) ) ); } }
        return hx;
    };
    auto read_flat = [&]( const std::string & fn, int c ) -> TH2D *
    {
        TFile * f = TFile::Open( fn.c_str() ); if ( !f || f -> IsZombie() ) return nullptr;
        auto * hf = (TH1 *) f -> Get( Form( "h_flat_unfold_pt1pt2_%d", itc( c ) ) ); if ( !hf ) { f -> Close(); return nullptr; }
        TH2D * h2 = new TH2D( Form( "h2_%s", gSystem -> BaseName( fn.c_str() ) ), "", nbins, ptb.data(), nbins, ptb.data() ); h2 -> SetDirectory( 0 );
        for ( int ib = 0; ib < nbins * nbins; ++ib ) { const int b = h2 -> GetBin( ib / nbins + 1, ib % nbins + 1 ); h2 -> SetBinContent( b, hf -> GetBinContent( ib + 1 ) ); h2 -> SetBinError( b, 0 ); }
        f -> Close(); return h2;
    };
    auto get_xj = [&]( const std::string & dir, const char * var, int c ) -> TH1D *
    {
        TH2D * h2 = read_flat( Form( "%s/unfolding_hists/unfolding_hists_AA_cent_%d_r03_%s.root", dir.c_str(), c, var ), c ); if ( !h2 ) return nullptr;
        TH1D * hx = project( h2, c, Form( "hx_%s_%d_%zu", var, c, dir.size() ), true ); delete h2; return hx;
    };

    // ---- statistical uncertainty, three methods
    auto prof = [&]( const std::string & fn, const char * pname ) -> TProfile *
    {
        TFile * f = TFile::Open( fn.c_str() ); if ( !f || f -> IsZombie() ) return nullptr;
        auto * p = (TProfile *) f -> Get( pname ); if ( p ) { p = (TProfile *) p -> Clone( Form( "%s_%zu", pname, fn.size() ) ); p -> SetDirectory( 0 ); } f -> Close(); return p;
    };
    auto fn_resp = [&]( int c ) { return tdir[c] + Form( "/uncertainties/uncertainties_AA_cent_%d_r03_nominal.root", c ); };
    auto fn_ds = [&]( int c ) { return tdir[c] + Form( "/uncertainties/datastat_AA_cent_%d_r03_nominal.root", c ); };
    auto fn_dsp = [&]( int c ) -> std::string
    {
        const std::string fn = tdir[c] + Form( "/uncertainties/datastatprior_AA_cent_%d_r03_nominal%s.root", c, itc( c ) == 1 ? "" : Form( "_it%d", itc( c ) + 1 ) );
        if ( !gSystem -> AccessPathName( fn.c_str() ) ) return fn;
        std::cout << "xjSystematics: " << fn << " missing; data toys with the prior fixed (datastat) for class " << c << std::endl;
        return fn_ds( c );
    };
    // exact: relative stat per x_J bin of region r
    auto stat_exact = [&]( int c, int r, std::vector<double> & rel ) -> bool
    {
        rel.assign( nbins + 1, 0. ); bool ok = false;
        for ( const auto & fn : { fn_resp( c ), fn_dsp( c ) } )
        {
            TProfile * p = prof( fn, Form( "hp_xj_range_%d_%d", r, itc( c ) ) ); if ( !p ) continue; ok = true;
            for ( int b = 1; b <= nbins; ++b ) if ( p -> GetBinContent( b ) > 0 ) rel[b] += std::pow( p -> GetBinError( b ) / p -> GetBinContent( b ), 2 );
            delete p;
        }
        for ( auto & v : rel ) v = std::sqrt( v ); return ok;
    };
    // union of regions r0..r1: weights = nominal unfolded yields of the regions
    TH2D * h2nom_cache[ncent] = { nullptr, nullptr, nullptr, nullptr };
    auto region_yield = [&]( int c, int r ) -> double
    {
        if ( !h2nom_cache[c] ) h2nom_cache[c] = read_flat( rundir + Form( "/unfolding_hists/unfolding_hists_AA_cent_%d_r03_nominal.root", c ), c );
        const int slo = wlo[c], shi = whi[c]; wlo[c] = tmreg[c][r]; whi[c] = tmreg[c][r + 1];
        TH1D * hx = project( h2nom_cache[c], c, Form( "hy_%d_%d", c, r ), false ); wlo[c] = slo; whi[c] = shi;
        double s = 0; for ( int b = 1; b <= nbins; ++b ) s += hx -> GetBinContent( b ); delete hx; return s;
    };
    auto stat_union = [&]( int c, int r0, int r1, const TH1D * hn, std::vector<double> & rel ) -> bool
    {
        rel.assign( nbins + 1, 0. );
        std::vector<double> f; double ft = 0; for ( int r = r0; r <= r1; ++r ) { f.push_back( region_yield( c, r ) ); ft += f.back(); }
        for ( auto & x : f ) x /= ft;
        // data toys, toy by toy
        TFile * fd = TFile::Open( fn_dsp( c ).c_str() ); if ( !fd || fd -> IsZombie() ) return false;
        auto * t = (TTree *) fd -> Get( "toys" ); if ( !t ) { fd -> Close(); return false; }
        int toy = 0, range = 0, nb = 0; double v[64];
        t -> SetBranchAddress( "toy", &toy ); t -> SetBranchAddress( "range", &range ); t -> SetBranchAddress( "nb", &nb ); t -> SetBranchAddress( "v", v );
        std::map<int, std::vector<double>> comb;
        for ( Long64_t i = 0; i < t -> GetEntries(); ++i )
        {
            t -> GetEntry( i ); if ( range < r0 || range > r1 ) continue;
            auto & cv = comb[toy]; if ( cv.empty() ) cv.assign( nbins + 1, 0. );
            for ( int b = 1; b <= nbins && b - 1 < nb; ++b ) cv[b] += f[range - r0] * v[b - 1];
        }
        fd -> Close();
        std::vector<double> s1( nbins + 1, 0. ), s2( nbins + 1, 0. ); int n = 0;
        for ( const auto & kv : comb ) { ++n; for ( int b = 1; b <= nbins; ++b ) { s1[b] += kv.second[b]; s2[b] += kv.second[b] * kv.second[b]; } }
        if ( n < 2 ) return false;
        for ( int b = 1; b <= nbins; ++b ) { const double m = s1[b] / n, var = s2[b] / n - m * m; rel[b] = m > 0 && var > 0 ? var / ( m * m ) : 0.; }
        // response toys, regions fully correlated
        std::vector<double> num( nbins + 1, 0. ), den( nbins + 1, 0. );
        for ( int r = r0; r <= r1; ++r )
        {
            TProfile * p = prof( fn_resp( c ), Form( "hp_xj_range_%d_%d", r, itc( c ) ) ); if ( !p ) return false;
            for ( int b = 1; b <= nbins; ++b ) { num[b] += f[r - r0] * p -> GetBinError( b ); den[b] += f[r - r0] * p -> GetBinContent( b ); }
            delete p;
        }
        for ( int b = 1; b <= nbins; ++b ) { const double rr = den[b] > 0 ? num[b] / den[b] : 0.; rel[b] = std::sqrt( rel[b] + rr * rr ); }
        (void) hn; return true;
    };
    // cells: per-cell toy spreads, cells uncorrelated
    auto stat_cells = [&]( int c, std::vector<double> & rel ) -> bool
    {
        rel.assign( nbins + 1, 0. );
        if ( !h2nom_cache[c] ) h2nom_cache[c] = read_flat( rundir + Form( "/unfolding_hists/unfolding_hists_AA_cent_%d_r03_nominal.root", c ), c );
        if ( !h2nom_cache[c] ) return false;
        TProfile * pr = prof( fn_resp( c ), Form( "hp_pt1pt2_%d", itc( c ) ) ), * pd = prof( fn_ds( c ), Form( "hp_pt1pt2_%d", itc( c ) ) );
        if ( !pr || !pd ) return false;
        TH2D * h2 = (TH2D *) h2nom_cache[c] -> Clone( Form( "h2cells_%d", c ) ); h2 -> SetDirectory( 0 );
        for ( int ib = 0; ib < nbins * nbins; ++ib )
        {
            const int b = h2 -> GetBin( ib / nbins + 1, ib % nbins + 1 ); double r2 = 0;
            for ( auto * p : { pr, pd } ) if ( p -> GetBinContent( ib + 1 ) > 0 ) r2 += std::pow( p -> GetBinError( ib + 1 ) / p -> GetBinContent( ib + 1 ), 2 );
            h2 -> SetBinError( b, h2 -> GetBinContent( b ) * std::sqrt( r2 ) );
        }
        TH1D * hx = project( h2, c, Form( "hcells_%d", c ), false );
        for ( int b = 1; b <= nbins; ++b ) rel[b] = hx -> GetBinContent( b ) > 0 ? hx -> GetBinError( b ) / hx -> GetBinContent( b ) : 0.;
        delete hx; delete h2; delete pr; delete pd; return true;
    };

    // ---- per class
    const int nvar = 16;
    const char * vn[nvar] = { "nominal", "posJES", "negJES", "posJER", "negJER", "PRIOR", "COMBNSB", "COMBNR20", "COMBNR04", "COMBLVLUp", "COMBLVLDown", "COMBFIT2Up", "COMBFIT2Dn", "COMBFIT3Up", "COMBFIT3Dn", "PRIMER2_nominal" };
    FILE * txt = fopen( ( outprefix + ".txt" ).c_str(), "w" );
    if ( !txt ) { std::cerr << "xjSystematics: cannot write " << outprefix << ".txt" << std::endl; return 1; }
    TFile * fout = TFile::Open( ( outprefix + ".root" ).c_str(), "RECREATE" );
    fprintf( txt, "xjSystematics: run directory %s\nprior half strength, comb fit errors, JES and JER per-side envelope, iteration index %d/%d/%d/%d%s\n\n",
             rundir.c_str(), itc( 0 ), itc( 1 ), itc( 2 ), itc( 3 ), ncdir.empty() ? "" : Form( "; comb non-closure from %s", ncdir.c_str() ) );
    FILE * mtxt = fopen( ( outprefix + "_mean.txt" ).c_str(), "w" );
    if ( !mtxt ) { std::cerr << "xjSystematics: cannot write " << outprefix << "_mean.txt" << std::endl; return 1; }
    fprintf( mtxt, "class  window[GeV]   <x_J>   stat    sys+    sys-   | JES+   JES-   JER+   JER-   prior  comb   nc     | sys+nc+ sys+nc-  stat-method  <x_J>-stat-method (uncorrelated value)\n" );
    for ( int c = 0; c < ncent; ++c )
    {
        TH1D * h[nvar]; for ( int v = 0; v < nvar; ++v ) h[v] = get_xj( rundir, vn[v], c );
        if ( !h[0] ) { fprintf( txt, "cent %d: no nominal\n", c ); continue; }
        TH1D * hncu = nullptr, * hncd = nullptr, * hnc0 = nullptr;
        if ( !ncdir.empty() ) { hncu = get_xj( ncdir, "COMBPT2Up", c ); hncd = get_xj( ncdir, "COMBPT2Dn", c ); hnc0 = get_xj( ncdir, "nominal", c ); }
        const bool have_nc = hncu && hncd && hnc0;
        // stat: method choice
        int rmatch = -1, ru0 = -1, ru1 = -1;
        const std::vector<int> & mr = tmreg[c]; const int mb = (int) mr.size() - 1;
        for ( int r = 0; r < mb; ++r ) if ( mr[r] == wlo[c] && mr[r + 1] == whi[c] ) rmatch = r;
        for ( int r0 = 0; r0 < mb; ++r0 ) for ( int r1 = r0 + 1; r1 < mb; ++r1 ) if ( mr[r0] == wlo[c] && mr[r1 + 1] == whi[c] ) { ru0 = r0; ru1 = r1; }
        std::vector<double> rel_ex, rel_un, rel_ce;
        const bool okex = rmatch >= 0 && stat_exact( c, rmatch, rel_ex ), okun = ru0 >= 0 && stat_union( c, ru0, ru1, h[0], rel_un ), okce = stat_cells( c, rel_ce );
        const std::vector<double> & rel = okex ? rel_ex : okun ? rel_un : rel_ce; const char * smeth = okex ? "exact" : okun ? "union" : "cells";
        TH1D * hn = (TH1D *) h[0] -> Clone( Form( "h_xj_cent%d", c ) ); hn -> SetDirectory( 0 );
        for ( int b = 1; b <= nbins; ++b ) hn -> SetBinError( b, hn -> GetBinContent( b ) * rel[b] );

        const char * src[9] = { "jes_up", "jes_dn", "jer_up", "jer_dn", "prior", "comb", "nc", "tot_up", "tot_dn" };
        TH1D * hr[9]; for ( int k = 0; k < 9; ++k ) { hr[k] = new TH1D( Form( "h_rel_%s_cent%d", src[k], c ), ";x_{J};relative uncertainty [%]", nbins, xjb.data() ); hr[k] -> SetDirectory( 0 ); }
        TH1D * hrs = new TH1D( Form( "h_rel_stat_cent%d", c ), ";x_{J};relative uncertainty [%]", nbins, xjb.data() ); hrs -> SetDirectory( 0 );
        TGraphAsymmErrors * gs = new TGraphAsymmErrors(), * gst = new TGraphAsymmErrors(), * gsn = new TGraphAsymmErrors();
        gs -> SetName( Form( "g_sys_cent%d", c ) ); gst -> SetName( Form( "g_stat_cent%d", c ) ); gsn -> SetName( Form( "g_sysnc_cent%d", c ) );
        fprintf( txt, "cent %d-%d %%, leading %.1f-%.1f GeV (bins %d-%d), p_T,2 > %.1f GeV; stat method %s\n", ce[c], ce[c + 1], ptb[wlo[c]], ptb[whi[c]], wlo[c], whi[c], ptb[sub_bin], smeth );
        fprintf( txt, "   x_J   (1/N)dN/dx_J   stat   JES+   JES-   JER+   JER-  prior   comb     nc   tot+   tot-  | stat: exact  union  cells | PRIMER2/nom-1\n" );
        for ( int b = 1; b <= nbins; ++b )
        {
            const double n = h[0] -> GetBinContent( b ); const double x = h[0] -> GetBinCenter( b );
            if ( !( n > 0 ) || x < 0.28 ) continue;
            auto d = [&]( int v ) { return ( h[v] && h[v] -> GetBinContent( b ) > 0 ) ? h[v] -> GetBinContent( b ) / n - 1. : 0.; };
            const double jes_p = TMath::Max( 0., TMath::Max( d( 1 ), d( 2 ) ) ), jes_m = TMath::Max( 0., TMath::Max( -d( 1 ), -d( 2 ) ) );
            const double jer_p = TMath::Max( 0., TMath::Max( d( 3 ), d( 4 ) ) ), jer_m = TMath::Max( 0., TMath::Max( -d( 3 ), -d( 4 ) ) );
            const double pri = std::fabs( d( 5 ) );
            const double cshape = TMath::Max( std::fabs( d( 6 ) ), TMath::Max( std::fabs( d( 7 ) ), std::fabs( d( 8 ) ) ) );
            const double clvl = 0.5 * ( std::fabs( d( 9 ) ) + std::fabs( d( 10 ) ) ), cf2 = 0.5 * ( std::fabs( d( 11 ) ) + std::fabs( d( 12 ) ) ), cf3 = 0.5 * ( std::fabs( d( 13 ) ) + std::fabs( d( 14 ) ) );
            const double cmb = std::sqrt( cshape * cshape + clvl * clvl + cf2 * cf2 + cf3 * cf3 );
            double nc = 0.; if ( have_nc && hnc0 -> GetBinContent( b ) > 0 ) nc = 0.5 * ( std::fabs( hncu -> GetBinContent( b ) / hnc0 -> GetBinContent( b ) - 1. ) + std::fabs( hncd -> GetBinContent( b ) / hnc0 -> GetBinContent( b ) - 1. ) );
            const double sym2 = pri * pri + cmb * cmb;
            const double tp = std::sqrt( jes_p * jes_p + jer_p * jer_p + sym2 ), tm = std::sqrt( jes_m * jes_m + jer_m * jer_m + sym2 );
            const double vals[9] = { jes_p, jes_m, jer_p, jer_m, pri, cmb, nc, tp, tm };
            for ( int k = 0; k < 9; ++k ) hr[k] -> SetBinContent( b, 100. * vals[k] ); hrs -> SetBinContent( b, 100. * rel[b] );
            const int i = gs -> GetN(); const double ex = 0.5 * h[0] -> GetBinWidth( b );
            gs -> SetPoint( i, x, n ); gs -> SetPointError( i, ex, ex, n * TMath::Min( tm, 1. ), n * tp );
            gsn -> SetPoint( i, x, n ); gsn -> SetPointError( i, ex, ex, n * TMath::Min( std::sqrt( tm * tm + nc * nc ), 1. ), n * std::sqrt( tp * tp + nc * nc ) );
            gst -> SetPoint( i, x, n ); gst -> SetPointError( i, 0., 0., n * rel[b], n * rel[b] );
            fprintf( txt, "  %.3f  %9.4f  %6.1f %6.1f %6.1f %6.1f %6.1f %6.1f %6.1f %6.1f %6.1f %6.1f  | %6s %6s %6.1f | %+6.1f\n", x, n, 100 * rel[b], 100 * jes_p, 100 * jes_m, 100 * jer_p, 100 * jer_m, 100 * pri, 100 * cmb, 100 * nc, 100 * tp, 100 * tm,
                     okex ? Form( "%.1f", 100 * rel_ex[b] ) : "-", okun ? Form( "%.1f", 100 * rel_un[b] ) : "-", okce ? 100 * rel_ce[b] : -1., 100 * d( 15 ) );
        }
        // <x_J> over 0.28-1.0 with the same rules on the mean shifts
        auto xmean = [&]( const TH1D * hh, double * stat ) -> double
        {
            if ( !hh ) return -1.; double s = 0, sx = 0;
            for ( int b = 1; b <= nbins; ++b ) { const double x = hh -> GetBinCenter( b ); if ( x < 0.28 || x > 1.0 ) continue; const double w = hh -> GetBinContent( b ) * hh -> GetBinWidth( b ); s += w; sx += w * x; }
            if ( !( s > 0 ) ) return -1.; const double m = sx / s;
            if ( stat ) { double v = 0; for ( int b = 1; b <= nbins; ++b ) { const double x = hh -> GetBinCenter( b ); if ( x < 0.28 || x > 1.0 ) continue; v += std::pow( ( x - m ) * hn -> GetBinError( b ) * hh -> GetBinWidth( b ) / s, 2 ); } *stat = std::sqrt( v ); }
            return m;
        };
        double mst = 0; const double m0 = xmean( hn, &mst );
        // the per-bin propagation above treats the x_J bins as uncorrelated
        const double mst_unc = mst; const char * mstm = "uncorr";
        auto dv = [&]( int v ) { const double m = xmean( h[v], nullptr ); return m >= 0 ? m - m0 : 0.; };
        const double mjp = TMath::Max( 0., TMath::Max( dv( 1 ), dv( 2 ) ) ), mjm = TMath::Max( 0., TMath::Max( -dv( 1 ), -dv( 2 ) ) );
        const double mrp = TMath::Max( 0., TMath::Max( dv( 3 ), dv( 4 ) ) ), mrm = TMath::Max( 0., TMath::Max( -dv( 3 ), -dv( 4 ) ) );
        const double mpri = std::fabs( dv( 5 ) );
        const double mcs = TMath::Max( std::fabs( dv( 6 ) ), TMath::Max( std::fabs( dv( 7 ) ), std::fabs( dv( 8 ) ) ) ), mcl = 0.5 * ( std::fabs( dv( 9 ) ) + std::fabs( dv( 10 ) ) );
        const double mc2 = 0.5 * ( std::fabs( dv( 11 ) ) + std::fabs( dv( 12 ) ) ), mc3 = 0.5 * ( std::fabs( dv( 13 ) ) + std::fabs( dv( 14 ) ) );
        const double mcmb = std::sqrt( mcs * mcs + mcl * mcl + mc2 * mc2 + mc3 * mc3 );
        double mnc = 0.; if ( have_nc ) { const double mn0 = xmean( hnc0, nullptr ); mnc = 0.5 * ( std::fabs( xmean( hncu, nullptr ) - mn0 ) + std::fabs( xmean( hncd, nullptr ) - mn0 ) ); }
        const double sym2 = mpri * mpri + mcmb * mcmb;
        const double msp = std::sqrt( mjp * mjp + mrp * mrp + sym2 ), msm = std::sqrt( mjm * mjm + mrm * mrm + sym2 );
        const double mspn = std::sqrt( msp * msp + mnc * mnc ), msmn = std::sqrt( msm * msm + mnc * mnc );
        fprintf( txt, "   <x_J> (0.28-1.0) = %.4f +- %.4f (stat) +%.4f -%.4f (sys; JES +%.4f/-%.4f, JER +%.4f/-%.4f, prior %.4f, comb %.4f); comb non-closure %s; PRIMER2 shift %+.4f\n\n",
                 m0, mst, msp, msm, mjp, mjm, mrp, mrm, mpri, mcmb, have_nc ? Form( "%.4f", mnc ) : "n/a", dv( 15 ) );
        fprintf( mtxt, "%2d-%2d%%  %5.1f-%5.1f  %.4f  %.4f  %.4f  %.4f | %.4f %.4f %.4f %.4f %.4f %.4f %s | %.4f  %.4f   %s  %s (%.4f)\n", ce[c], ce[c + 1], ptb[wlo[c]], ptb[whi[c]], m0, mst, msp, msm, mjp, mjm, mrp, mrm, mpri, mcmb,
                 have_nc ? Form( "%.4f", mnc ) : "  n/a ", mspn, msmn, smeth, mstm, mst_unc );
        fout -> cd(); hn -> Write(); gs -> Write(); gst -> Write(); gsn -> Write(); hrs -> Write(); for ( int k = 0; k < 9; ++k ) hr[k] -> Write();
        TParameter<double>( Form( "mean_cent%d", c ), m0 ).Write(); TParameter<double>( Form( "mean_stat_cent%d", c ), mst ).Write(); TParameter<double>( Form( "mean_stat_uncorr_cent%d", c ), mst_unc ).Write();
        TParameter<double>( Form( "mean_sysup_cent%d", c ), msp ).Write(); TParameter<double>( Form( "mean_sysdn_cent%d", c ), msm ).Write();
        TParameter<double>( Form( "mean_nc_cent%d", c ), have_nc ? mnc : -1. ).Write();
        TParameter<double>( Form( "win_lo_cent%d", c ), ptb[wlo[c]] ).Write(); TParameter<double>( Form( "win_hi_cent%d", c ), ptb[whi[c]] ).Write();
        TObjString( smeth ).Write( Form( "stat_method_cent%d", c ) );
    }
    fout -> Close(); fclose( txt ); fclose( mtxt );
    std::cout << "Wrote " << outprefix << ".txt, " << outprefix << "_mean.txt, " << outprefix << ".root" << std::endl;
    return 0;
}

#endif
