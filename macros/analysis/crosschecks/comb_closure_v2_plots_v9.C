// comb_closure_v2_plots_v9.C (worker 3 of the ppg14 CEO, 2026-12-17; note figure flow_trend_data127 remade on A2W_AAJES_IS).
// v8 unchanged except one extra output: <outdir>/points_<tag>.txt with the fitted v22 / v33 points drawn on the flow page
// (grp = merged p_T,2 groups g2all / g3all, nom = single-bin nominal points g2nom / g3nom; columns: kind class harmonic pT2 v err),
// read by macros/analysis/figures/note_flow_trend_aajes_v1.C.
// comb_closure_v2_plots_v8.C (2026-12-14 night; Tanner: "compare the method currently in the nominal analysis to the method in the closure
// slides. Remake all the plots to have the nominal method fits for comparison"). v7 plus a third estimate on every plot:
//   (iii) the nominal as run by makeUnfoldingHists_v2.C: per (p_T,1, p_T,2) bin v22 / v33 from the LINEAR trend in p_T,2 (no plateau),
//         clamped to [0, 0.5], level from the bin's exclusive sideband [0.8, 2.5], flat when the inclusive bin has fewer counts than fit bins.
//         Trend of (iii): data = FLOW_A2_TREND_C<c> / FLOW_A3_TREND_C<c> of CC_NOMCFG (default: the config argument);
//         sim = the nominal derivation (macros/analysis/combinatoric/a3_trend_allpt1.C + v22_trend.C) applied to the simulation:
//         single p_T,2 bins 8.4-30.1 GeV, inclusive pairs summed over p_T,1 >= 25 GeV, points with N_eff >= 300 (0-10, 10-30 %) or 100
//         (30-50 %); v33 from the joint fit (v22, v33 free), pol1 over 8.4-30.1 GeV (constant below 3 points); then v22 with v33 fixed to
//         that trend, pol1 over 8-26 GeV; 50-90 % takes the 30-50 % trend. Differences from the data derivation: 30-50 % uses p_T,1 >= 25
//         GeV (data: >= 17.4 GeV; the fills start at 25 GeV), N_eff instead of counts; CC_NOMNEFF overrides the 300 / 100 (single weighted
//         bins of the simulation rarely reach 300). The same single-bin points are drawn for data.
//         Data only: COMB_EXTERNAL of CC_NOMCFG (classes <= COMB_EXTERNAL_MAXCLASS, leading bins COMB_EXTERNAL_LEAD_LO..HI): the window
//         background of the analysis is h_bkg_con of the constrained delta-phi fit; here the per-bin curve of (iii) is scaled so that its
//         window integral equals h_bkg_con (bins where h_nwin differs from the window count by > 0.5 keep the trend, as ext_bkg). $(COMB_DIR)
//         from the environment. Sim has no constrained fit: (iii) of the simulation is the trend part only.
//   (ii) stays the closure-deck method (trend refit from merged p_T,2 points, held constant above the last point).
// comb_closure_v2_plots_v7.C (comb worker, 2026-12-14; Tanner's four points of 12-14 on the v3 deck). v6 with options, all off by default
// (default output identical to v6):
//   CC_FLO / CC_FHI   fit range of the inclusive harmonic fit (fit-range scan);
//   CC_FULL=1         fit the whole 0-pi range: flow + Gaussian away-side peak at pi (free amplitude and width 0.15-1.2 rad); CC_FLO sets the start (default 0);
//   CC_NSIG=<n>       drop a harmonic from the trend also when its value is below n standard deviations;
//   CC_FLATC=<list>   classes (digits, e.g. "3") with a flat background: v22 = v33 = 0 in both estimates;
//   CC_TOY=<trend file of data> [CC_TOYREF=<trend file of sim>] (sim only): toy injection of combinatoric flow. The truth-unmatched
//                     exclusive pairs and the inclusive pairs are reweighted per (p_T,1, p_T,2) bin by w = 1 + 2 d2 cos 2x + 2 d3 cos 3x with
//                     d_n = max( 0, data trend - sim trend ) at the bin's p_T,2; all = M12 + X3 + UN w. Assumes the inclusive and the
//                     exclusive combinatorics get the same extra modulation; the whole inclusive histogram is reweighted (its away-side
//                     dijet peak lies outside the default fit range).
//   data mode: the remaining file lists the signal-window counts of the exclusive pairs and of both estimates (summed p_T,1, p_T,2).
// comb_closure_v2_plots_v6.C (comb worker, 2026-12-14; Tanner 12-14: "Use the truth-unmatched def that shows what we are trying to remove
//   with the comb sub. i.e. comb jets that are not correlated to the true dijet pair.").
// Changes against v5:
//   - truth-unmatched = all - MM (at least one reco leg matched to no truth jet: the combinatoric pairs the subtraction removes);
//   - truth-matched stays M12 (legs = truth leading and sub-leading jets);
//   - third class "other truth jet" = MM - M12 (both legs real jets, at least one not t0/t1; correlated with the hard scattering, not
//     combinatoric), drawn on the truth-split pages so that all = M12 + other + unmatched.
// comb_closure_v2_plots_v5.C (comb worker, 2026-12-14; Tanner 12-14: "truth-matched" = matched to the actual leading and sub-leading truth jets).
// Changes against v4:
//   - truth-matched = M12 (both reco legs matched to the two highest-pT truth jets, h_ex_M12 of the fill; v4: MM = legs matched to any truth jet);
//     truth-unmatched = all - M12 (includes MM pairs matched to a third truth jet), error^2 = err_all^2 - err_M12^2 (disjoint subsets);
//   - low-count threshold exactly as makeUnfoldingHists_v2.C: counts in bins FindBin(low)..FindBin(high) < FindBin(high) - FindBin(low)
//     (v4 required one bin more);
//   - only the _s0 histograms of the fill are read (no injected flow; Tanner 12-14: no jet flow injected).
// comb_closure_v2_plots_v4.C (comb worker, 2026-12-14; Tanner's list of 12-14 late evening on slides/comb_closure_v2_20261214).
// Changes against v3 (header of v3 below still describes the pages):
//   - low-count check of the analysis (makeUnfoldingHists_v2.C): an inclusive histogram with fewer (effective) counts in the fit range than
//     bins there gets a flat fit (v22 = v33 = 0), in the group fits and per original bin in estimate (ii); flat fits are not trend points;
//   - trend points from p_T,2 bins merged until the inclusive N_eff in the fit range >= CC_TNEFF (default 400) instead of single bins with
//     N_eff >= 50 (the single high-p_T,2 bins of the weighted simulation carried errors of 0.1 and more);
//   - data: the trend is fit to the data points the same way as in simulation and held constant above the last point (v3 drew the config
//     trend, which has no plateau and runs to unphysical v22 / v33); flow y range from the points;
//   - axis title on the remaining-combinatoric plot; legend names "sim" / "data".
// v3: (comb worker, 2026-12-14; Tanner's plotting list of 12-14 evening on slides/comb_closure_v2_20261214).
// Purpose: the plots of the comb-subtraction closure deck, now SUMMED OVER p_T,1 >= 25 GeV (leading bins ilo..ihi) instead of per leading bin:
//   an overview summed over p_T,1 and p_T,2 >= 8.4 GeV, then binned in p_T,2 where the statistics permit (adjacent p_T,2 bins merged until the
//   exclusive all pairs in the sideband [0.8, 2.5] have N_eff >= CC_NEFF, default 100, or the whole histogram 2 CC_NEFF; a remainder below that joins the previous group).
//   Per class and per p_T,2 group: exclusive delta-phi with the truth split (simulation), the inclusive |delta eta| > 0.8 delta-phi with its
//   harmonic fit and chi2/ndf, the exclusive delta-phi with the two background estimates (zoom and full range), truth-unmatched / estimate
//   (simulation) or exclusive - estimate (data), the remaining combinatoric (U - est) / U in the signal window per group, and v22 / v33 of the
//   inclusive fits against p_T,2 with the linear trend. Linear y axes everywhere (Tanner 12-14).
// Changes against v2: summed-p_T,1 pages replace the per-leading-bin pages; merged low-statistics p_T,2 bins; chi2/ndf on every fit; no log y;
//   flow and trend-compare x axes end a few GeV above the last trend point (the trend is held constant above it, v2 drew it out to 75 GeV).
// Estimates (unchanged method, both normalised to the mean of the exclusive histogram over the sideband [0.8, 2.5], FLOW_NORM_MODE 1):
//   (i)  harmonic fit of the inclusive pairs of the same group (free amplitude, v22, v33 in [0, 0.5]) scaled to the exclusive sideband of the group;
//   (ii) the nominal method: per original (p_T,1, p_T,2) bin, v22 and v33 from the linear trend in p_T,2, magnitude scaled to that bin's sideband,
//        then summed over the bins of the group (the subtraction is done per bin in the analysis).
//   Trend: simulation = linear fit to the per-p_T,2 harmonics of the inclusive pairs summed over p_T,1 >= 25 GeV (points at a bound dropped,
//   N_eff >= 50), held constant above the last valid point; data = FLOW_A2_TREND / FLOW_A3_TREND keys of the config.
// Modes and inputs as v2: "sim" <dir of fills> <config> <outdir> <tag> <label>; "data" <preload dir> ...; "compare" <tag1,tag2,...> "" <outdir>.
// Outputs: <outdir>/{sum_split,sum_incl,sum_lines,sum_full,sum_ratio,sum_sub}_<tag>_cent<c>.{pdf,png}, incl_sumfit_<tag>_cent<c>, flow_<tag>,
//          remain_<tag>, trend_<tag>.txt, groups_<tag>.txt, trend_compare_{v22,v33}.
// Run (v6): root -l -b -q 'comb_closure_v2_plots_v6.C+("sim","<indir>","<config>","<outdir>","sim","PYTHIA 8 + HIJING embedding")'
#ifndef _COMB_CLOSURE_V2_PLOTS_V9_C_
#define _COMB_CLOSURE_V2_PLOTS_V9_C_

#include <sPhenixStyle.C>

#include <read_binning.h>

#include <TBox.h>
#include <TCanvas.h>
#include <TEnv.h>
#include <TF1.h>
#include <TFitResult.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TMath.h>
#include <TStyle.h>
#include <TSystem.h>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

int comb_closure_v2_plots_v9( const std::string & mode = "sim",
                              const std::string & indir = "",
                              const std::string & config = "",
                              const std::string & outdir = "plots",
                              const std::string & tag = "A1_scaled",
                              const std::string & label = "HIJING embedding, scaled (A1)" )
{
    SetsPhenixStyle();
    gStyle -> SetOptStat( 0 ); gStyle -> SetOptTitle( 0 ); gStyle -> SetEndErrorSize( 0 );
    gSystem -> Exec( Form( "mkdir -p %s", outdir.c_str() ) );
    const int ncl = 4;
    const std::vector< std::string > clname = { "0-10 %", "10-30 %", "30-50 %", "50-90 %" };
    const int colset[ 4 ] = { kBlack, kAzure + 2, kRed + 1, kGreen + 3 };
    const double pi = TMath::Pi();

    // ------------------------------------------------------------------ compare mode
    if( mode == "compare" )
    {
        std::vector< std::string > tags; { std::stringstream ss( indir ); std::string t; while( std::getline( ss, t, ',' ) ) tags.push_back( t ); }
        std::map< std::string, std::vector< std::vector< double > > > par; double xend = 0;
        for( const auto & t : tags )
        {
            std::ifstream in( outdir + "/trend_" + t + ".txt" ); std::string l; par[ t ] = std::vector< std::vector< double > >( 4, std::vector< double >( 6, 0 ) );
            while( std::getline( in, l ) ) { double xt; if( sscanf( l.c_str(), "xend %lf", &xt ) == 1 ) { xend = std::max( xend, xt ); continue; } int c; double a, b, d, e, m2 = 999, m3 = 999; if( sscanf( l.c_str(), "c %d v22 %lf %lf v33 %lf %lf max %lf %lf", &c, &a, &b, &d, &e, &m2, &m3 ) >= 5 && c >= 0 && c < 4 ) par[ t ][ c ] = { a, b, d, e, m2, m3 }; }
        }
        if( xend <= 0 ) xend = 45;
        for( int h = 0; h < 2; h++ )
        {
            // y range from the curves at the axis end (the data trend of the config has no plateau and reaches ~0.8 in 30-50 %)
            double ytop = 0;
            for( const auto & t : tags ) for( int c = 0; c < ncl; c++ ) { const auto & p = par[ t ][ c ]; const double p0 = h == 0 ? p[ 0 ] : p[ 2 ], p1 = h == 0 ? p[ 1 ] : p[ 3 ], pm = h == 0 ? p[ 4 ] : p[ 5 ]; for( double x : { 8.4, xend } ) ytop = std::max( ytop, p0 + p1 * std::min( x, pm ) ); }
            ytop = std::max( ytop * 1.4, h == 0 ? 0.25 : 0.12 );
            auto * cn = new TCanvas( Form( "c_trend_cmp_%d", h ), "", 1600, 450 ); cn -> Divide( 4, 1, 0, 0 );
            for( int c = 0; c < ncl; c++ )
            {
                cn -> cd( c + 1 ); gPad -> SetLeftMargin( c == 0 ? 0.20 : 0.02 ); gPad -> SetRightMargin( 0.03 ); gPad -> SetBottomMargin( 0.22 ); gPad -> SetTopMargin( 0.05 );
                auto * fr = gPad -> DrawFrame( 7, 0, xend, ytop ); fr -> SetTitle( h == 0 ? ";p_{T,2} [GeV];v_{22}" : ";p_{T,2} [GeV];v_{33}" );
                fr -> GetXaxis() -> SetNdivisions( 505 ); fr -> GetXaxis() -> SetTitleSize( 0.07 ); fr -> GetXaxis() -> SetLabelSize( 0.06 ); fr -> GetYaxis() -> SetTitleSize( 0.07 ); fr -> GetYaxis() -> SetLabelSize( 0.06 ); fr -> GetYaxis() -> SetTitleOffset( 1.3 );
                if( c > 0 ) { fr -> GetYaxis() -> SetLabelSize( 0 ); fr -> GetYaxis() -> SetTitleSize( 0 ); fr -> GetXaxis() -> ChangeLabel( 1, -1, 0 ); }
                TLatex l; l.SetNDC(); l.SetTextSize( 0.07 ); l.DrawLatex( c == 0 ? 0.24 : 0.07, 0.87, clname[ c ].c_str() );
                for( size_t k = 0; k < tags.size(); k++ )
                {
                    const auto & p = par[ tags[ k ] ][ c ]; const double p0 = h == 0 ? p[ 0 ] : p[ 2 ], p1 = h == 0 ? p[ 1 ] : p[ 3 ], pm = h == 0 ? p[ 4 ] : p[ 5 ];
                    auto * f = new TF1( Form( "ftr_%d_%d_%zu", h, c, k ), "[0]+[1]*TMath::Min(x,[2])", 8.4, xend ); f -> SetParameters( p0, p1, pm ); f -> SetNpx( 400 );
                    f -> SetLineColor( colset[ std::min< size_t >( k, 3 ) ] ); f -> SetLineWidth( 3 ); f -> SetLineStyle( k == 0 ? 1 : ( k == 1 ? 2 : 7 ) ); f -> Draw( "same" );
                }
                if( c == 0 )
                {
                    auto * lg = new TLegend( 0.24, 0.60, 0.95, 0.82 ); lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextSize( 0.05 );
                    for( size_t k = 0; k < tags.size(); k++ ) { auto * d = new TLine(); d -> SetLineColor( colset[ std::min< size_t >( k, 3 ) ] ); d -> SetLineWidth( 3 ); d -> SetLineStyle( k == 0 ? 1 : ( k == 1 ? 2 : 7 ) ); const std::string & tk = tags[ k ]; const std::string nm = tk == "sim" ? "sim" : tk == "A1_scaled" ? "HIJING embedding, scaled (A1)" : tk == "A2_unscaled" ? "HIJING embedding, unscaled (A2)" : tk == "A2w_sumet" ? "A2, sum-E_{T} weight (A2w)" : tk == "data" ? "data" : tk; lg -> AddEntry( d, nm.c_str(), "l" ); }
                    lg -> Draw();
                }
            }
            for( const char * e : { "pdf", "png" } ) cn -> SaveAs( Form( "%s/trend_compare_%s.%s", outdir.c_str(), h == 0 ? "v22" : "v33", e ) );
        }
        return 0;
    }

    // ------------------------------------------------------------------ sim / data inputs
    const bool sim = ( mode == "sim" );
    const double tneff = gSystem -> Getenv( "CC_TNEFF" ) ? atof( gSystem -> Getenv( "CC_TNEFF" ) ) : 400.;
    const double neffmin = gSystem -> Getenv( "CC_NEFF" ) ? atof( gSystem -> Getenv( "CC_NEFF" ) ) : 100.;
    read_binning rb( config.c_str() );
    const int nb = 15;
    float fedges[ 64 ]; rb.get_pt_bins( fedges );
    double edges[ nb + 1 ]; for( int k = 0; k <= nb; k++ ) edges[ k ] = fedges[ k ];
    const double cut = rb.get_dphicut(), flo = getenv( "CC_FLO" ) ? atof( getenv( "CC_FLO" ) ) : rb.get_flow_fit_low(), fhi = getenv( "CC_FHI" ) ? atof( getenv( "CC_FHI" ) ) : rb.get_flow_fit_high();   // CC_FLO / CC_FHI: fit-range checks only
    const double slo = 0.8, shi = 2.5;
    const int ilo = 7, ihi = 12;
    auto ptc = [ & ]( int j ) { return 0.5 * ( edges[ j ] + edges[ j + 1 ] ); };
    const bool full = getenv( "CC_FULL" ) && atoi( getenv( "CC_FULL" ) ) == 1;
    const double nsig = getenv( "CC_NSIG" ) ? atof( getenv( "CC_NSIG" ) ) : 0.;
    bool flatc[ 4 ] = { false, false, false, false };
    if( getenv( "CC_FLATC" ) ) for( const char * p = getenv( "CC_FLATC" ); *p; p++ ) if( *p >= '0' && *p <= '3' ) flatc[ *p - '0' ] = true;
    // trend file: "c <c> v22 p0 p1 v33 p0 p1 max m2 m3"
    auto read_trend = []( const std::string & fn, double p[ 4 ][ 6 ] )
    {
        std::ifstream in( fn ); if( !in ) return false; std::string l;
        while( std::getline( in, l ) ) { int c; double a, b, d, e, m2 = 999, m3 = 999; if( sscanf( l.c_str(), "c %d v22 %lf %lf v33 %lf %lf max %lf %lf", &c, &a, &b, &d, &e, &m2, &m3 ) >= 5 && c >= 0 && c < 4 ) { p[ c ][ 0 ] = a; p[ c ][ 1 ] = b; p[ c ][ 2 ] = d; p[ c ][ 3 ] = e; p[ c ][ 4 ] = m2; p[ c ][ 5 ] = m3; } }
        return true;
    };
    std::cout << "options: full " << full << " nsig " << nsig << " flat classes " << flatc[ 0 ] << flatc[ 1 ] << flatc[ 2 ] << flatc[ 3 ] << " toy " << ( getenv( "CC_TOY" ) ? getenv( "CC_TOY" ) : "-" ) << std::endl;
    auto clampv = []( double v ) { return std::min( 0.5, std::max( 0.0, v ) ); };
    const std::string status = sim ? "#it{#bf{sPHENIX}} Simulation Internal" : "#it{#bf{sPHENIX}} Internal";
    const std::string sysl = sim ? label : "Au+Au #sqrt{s_{NN}} = 200 GeV, 127 runs";
    std::cout << "cut " << cut << " fit " << flo << "-" << fhi << " N_eff min " << neffmin << std::endl;

    std::map< std::string, TH1D * > hs;
    auto key = []( const std::string & k, int c, int i, int j ) { return std::string( Form( "%s_%d_%d_%d", k.c_str(), c, i, j ) ); };
    if( sim )
    {
        void * dir = gSystem -> OpenDirectory( indir.c_str() );
        if( !dir ) { std::cout << "cannot open " << indir << std::endl; return 1; }
        std::vector< std::string > files;
        while( const char * e = gSystem -> GetDirEntry( dir ) ) { std::string s( e ); if( s.size() > 5 && s.substr( s.size() - 5 ) == ".root" ) files.push_back( s ); }
        gSystem -> FreeDirectory( dir ); std::sort( files.begin(), files.end() );
        std::cout << files.size() << " samples in " << indir << std::endl;
        for( const auto & fn : files )
        {
            auto * f = TFile::Open( ( indir + "/" + fn ).c_str() );
            if( !f || f -> IsZombie() ) { std::cout << "bad file " << fn << std::endl; return 1; }
            for( int c = 0; c < ncl; c++ ) for( int i = ilo; i <= ihi; i++ ) for( int j = 0; j <= i; j++ )
            {
                const std::vector< std::pair< std::string, std::vector< std::string > > > src = {
                    { "all", { "all" } }, { "MM", { "M12" } }, { "MA", { "MM" } }, { "in", { "etain" } } };   // v6: MM key holds M12, MA = any-truth MM; UN = all - MA, X3 = MA - M12 below
                for( const auto & s : src ) for( const auto & p : s.second )
                {
                    const std::string nm = ( p == "etain" ) ? Form( "h_etain_c%d_%d_%d_s0", c, i, j ) : Form( "h_ex_%s_c%d_%d_%d_s0", p.c_str(), c, i, j );
                    auto * h = ( TH1D * ) f -> Get( nm.c_str() ); if( !h ) { std::cout << "missing " << nm << " in " << fn << std::endl; return 1; }
                    const std::string k = key( s.first, c, i, j );
                    if( !hs.count( k ) ) { hs[ k ] = ( TH1D * ) h -> Clone(); hs[ k ] -> SetDirectory( nullptr ); if( hs[ k ] -> GetSumw2N() == 0 ) hs[ k ] -> Sumw2(); } else hs[ k ] -> Add( h );
                }
            }
            f -> Close();
        }
        // v6: truth-unmatched = all - MA, other truth jet = MA - M12 (nested subsets: error^2 = difference of error^2)
        auto diff = [ & ]( TH1D * a, TH1D * m )
        {
            auto * u = ( TH1D * ) a -> Clone(); u -> SetDirectory( nullptr );
            for( int b = 1; b <= u -> GetNbinsX(); b++ )
            {
                u -> SetBinContent( b, a -> GetBinContent( b ) - m -> GetBinContent( b ) );
                u -> SetBinError( b, std::sqrt( std::max( 0., std::pow( a -> GetBinError( b ), 2 ) - std::pow( m -> GetBinError( b ), 2 ) ) ) );
            }
            return u;
        };
        for( int c = 0; c < ncl; c++ ) for( int i = ilo; i <= ihi; i++ ) for( int j = 0; j <= i; j++ )
        {
            if( !hs.count( key( "all", c, i, j ) ) || !hs.count( key( "MM", c, i, j ) ) || !hs.count( key( "MA", c, i, j ) ) ) continue;
            hs[ key( "UN", c, i, j ) ] = diff( hs[ key( "all", c, i, j ) ], hs[ key( "MA", c, i, j ) ] );
            hs[ key( "X3", c, i, j ) ] = diff( hs[ key( "MA", c, i, j ) ], hs[ key( "MM", c, i, j ) ] );
        }
        // v7 toy: data-like combinatoric flow injected into the truth-unmatched and the inclusive pairs
        if( getenv( "CC_TOY" ) )
        {
            double dp[ 4 ][ 6 ] = { { 0 } }, rp[ 4 ][ 6 ] = { { 0 } };
            if( !read_trend( getenv( "CC_TOY" ), dp ) ) { std::cout << "cannot read " << getenv( "CC_TOY" ) << std::endl; return 1; }
            if( getenv( "CC_TOYREF" ) && !read_trend( getenv( "CC_TOYREF" ), rp ) ) { std::cout << "cannot read " << getenv( "CC_TOYREF" ) << std::endl; return 1; }
            auto tr = [ & ]( double p[ 4 ][ 6 ], int c, int h, double x ) { return clampv( p[ c ][ 2 * h ] + p[ c ][ 2 * h + 1 ] * std::min( x, p[ c ][ 4 + h ] ) ); };
            auto wt = []( double x, double d2, double d3 ) { return 1 + 2 * d2 * std::cos( 2 * x ) + 2 * d3 * std::cos( 3 * x ); };
            std::ofstream toyf( outdir + "/toy_" + tag + ".txt" );
            for( int c = 0; c < ncl; c++ ) for( int j = 1; j <= ihi; j++ )
            {
                const double d2 = std::max( 0., tr( dp, c, 0, ptc( j ) ) - tr( rp, c, 0, ptc( j ) ) ), d3 = std::max( 0., tr( dp, c, 1, ptc( j ) ) - tr( rp, c, 1, ptc( j ) ) );
                toyf << Form( "c%d pT2 %.1f d22 %.4f d33 %.4f\n", c, ptc( j ), d2, d3 );
                for( int i = std::max( ilo, j ); i <= ihi; i++ )
                {
                    auto iu = hs.find( key( "UN", c, i, j ) ), ia = hs.find( key( "all", c, i, j ) ), ii = hs.find( key( "in", c, i, j ) );
                    if( iu == hs.end() || ia == hs.end() ) continue;
                    TH1D * un = iu -> second, * al = ia -> second;
                    for( int b = 1; b <= un -> GetNbinsX(); b++ )
                    {
                        const double w = wt( un -> GetBinCenter( b ), d2, d3 ), u = un -> GetBinContent( b );
                        al -> SetBinContent( b, al -> GetBinContent( b ) + ( w - 1 ) * u );
                        al -> SetBinError( b, std::sqrt( std::max( 0., std::pow( al -> GetBinError( b ), 2 ) + ( w * w - 1 ) * std::pow( un -> GetBinError( b ), 2 ) ) ) );
                        un -> SetBinContent( b, w * u ); un -> SetBinError( b, w * un -> GetBinError( b ) );
                    }
                    if( ii != hs.end() ) { TH1D * in = ii -> second; for( int b = 1; b <= in -> GetNbinsX(); b++ ) { const double w = wt( in -> GetBinCenter( b ), d2, d3 ); in -> SetBinContent( b, w * in -> GetBinContent( b ) ); in -> SetBinError( b, w * in -> GetBinError( b ) ); } }
                }
            }
            toyf.close();
        }
    }
    else
    {
        for( int c = 0; c < ncl; c++ )
        {
            auto * f = TFile::Open( Form( "%s/unfolding_hists_preload_AA_cent_%d_r03_nominal.root", indir.c_str(), c ) );
            if( !f || f -> IsZombie() ) { std::cout << "missing preload of class " << c << std::endl; return 1; }
            for( int i = ilo; i <= ihi; i++ ) for( int j = 0; j <= i; j++ )
            {
                auto * a = ( TH1D * ) f -> Get( Form( "h_dphi_exclusive_%d_%d", i, j ) ), * b = ( TH1D * ) f -> Get( Form( "h_dphi_eta_inclusive_%d_%d", i, j ) );
                if( !a || !b ) { std::cout << "missing data hist " << i << "," << j << std::endl; return 1; }
                hs[ key( "all", c, i, j ) ] = ( TH1D * ) a -> Clone(); hs[ key( "in", c, i, j ) ] = ( TH1D * ) b -> Clone();
                hs[ key( "all", c, i, j ) ] -> SetDirectory( nullptr ); hs[ key( "in", c, i, j ) ] -> SetDirectory( nullptr );
                if( hs[ key( "all", c, i, j ) ] -> GetSumw2N() == 0 ) hs[ key( "all", c, i, j ) ] -> Sumw2();
                if( hs[ key( "in", c, i, j ) ] -> GetSumw2N() == 0 ) hs[ key( "in", c, i, j ) ] -> Sumw2();
            }
            f -> Close();
        }
    }
    auto H = [ & ]( const std::string & k, int c, int i, int j ) -> TH1D * { auto it = hs.find( key( k, c, i, j ) ); return it == hs.end() ? nullptr : it -> second; };

    // ------------------------------------------------------------------ helpers
    static int fcount = 0;
    struct Fit { double B { 0 }, a2 { 0 }, a3 { 0 }, e2 { 0 }, e3 { 0 }, chi2 { 0 }, G { 0 }, sg { 0.5 }; int ndf { 0 }; bool ok { false }, bound { false }, bad2 { false }, bad3 { false }, flat { false }; };
    const char * ffull = "[0]*(1+2*[1]*cos(2*x)+2*[2]*cos(3*x))+[3]*exp(-0.5*((x-TMath::Pi())/[4])^2)";   // v7 CC_FULL: flow + away-side Gaussian
    // simulation: chi2 fit of the weighted histogram; data: likelihood fit (chi2 shown = Baker-Cousins likelihood ratio)
    // (effective) counts in the fit range; data: counts, simulation: (sum w)^2 / sum w^2
    auto fit_neff = [ & ]( TH1D * h )
    {
        const int b1 = h -> FindBin( flo + 1e-4 ), b2 = h -> FindBin( fhi - 1e-4 );
        double s = 0, e2 = 0; for( int b = b1; b <= b2; b++ ) { s += h -> GetBinContent( b ); e2 += std::pow( h -> GetBinError( b ), 2 ); }
        return sim ? ( e2 > 0 ? s * s / e2 : 0. ) : s;
    };
    // low-count check of makeUnfoldingHists_v2.C: fewer counts than bins in the fit range -> flat (v22 = v33 = 0)
    auto low_count = [ & ]( TH1D * h ) { return !h || fit_neff( h ) < h -> FindBin( fhi ) - h -> FindBin( flo ); };   // v5: as the analysis
    auto fit_incl = [ & ]( TH1D * h )
    {
        Fit r; if( !h ) return r;
        const int b1 = h -> FindBin( flo + 1e-4 ), b2 = h -> FindBin( fhi - 1e-4 );
        const double n = h -> Integral( b1, b2 );
        if( n <= 0 ) return r;
        const double m = n / ( b2 - b1 + 1 );
        if( low_count( h ) )
        {
            TF1 f0( Form( "f0%d", fcount++ ), "[0]", flo, fhi ); f0.SetParameter( 0, m ); h -> Fit( &f0, sim ? "0RQ" : "0RLQ" );
            r.ok = true; r.flat = true; r.B = f0.GetParameter( 0 ); r.ndf = f0.GetNDF(); r.chi2 = f0.GetChisquare();
            r.bad2 = r.bad3 = r.bound = true; return r;
        }
        TF1 fv( Form( "fv%d", fcount++ ), full ? ffull : "[0]*(1+2*[1]*cos(2*x)+2*[2]*cos(3*x))", flo, full ? pi : fhi );
        fv.SetParameters( m, 0.01, 0.01 ); fv.SetParLimits( 0, 0, 100 * m + 1 ); fv.SetParLimits( 1, 0, 0.5 ); fv.SetParLimits( 2, 0, 0.5 );
        if( full )
        {
            const double peak = std::max( 0., h -> GetBinContent( h -> GetNbinsX() ) - m );
            fv.SetParameter( 3, peak ); fv.SetParLimits( 3, 0, 100 * ( h -> GetMaximum() + m ) + 1 ); fv.SetParameter( 4, 0.4 ); fv.SetParLimits( 4, 0.15, 1.2 );
        }
        h -> Fit( &fv, sim ? "0RQ" : "0RLQ" );
        r.ok = true; r.B = fv.GetParameter( 0 ); r.a2 = fv.GetParameter( 1 ); r.a3 = fv.GetParameter( 2 ); r.e2 = fv.GetParError( 1 ); r.e3 = fv.GetParError( 2 );
        if( full ) { r.G = fv.GetParameter( 3 ); r.sg = fv.GetParameter( 4 ); }
        r.ndf = fv.GetNDF(); r.chi2 = fv.GetChisquare();
        if( sim && r.ndf > 0 && r.chi2 > r.ndf ) { const double s = std::sqrt( r.chi2 / r.ndf ); r.e2 *= s; r.e3 *= s; }
        const bool few = r.ndf < 10;
        r.bad2 = few || r.e2 < 1e-3 || r.e2 > 0.2 || r.a2 < 1e-3 || r.a2 > 0.499 || r.a2 < nsig * r.e2;
        r.bad3 = few || r.e3 < 1e-3 || r.e3 > 0.2 || r.a3 < 1e-3 || r.a3 > 0.499 || r.a3 < nsig * r.e3;
        r.bound = r.bad2 || r.bad3;
        return r;
    };
    auto shape = [ & ]( double x, double a2, double a3 ) { return 1 + 2 * a2 * std::cos( 2 * x ) + 2 * a3 * std::cos( 3 * x ); };
    auto bkg_hist = [ & ]( TH1D * hex, double a2, double a3 )
    {
        auto * hb = ( TH1D * ) hex -> Clone( Form( "bk%d", fcount++ ) ); hb -> Reset(); hb -> SetDirectory( nullptr );
        const int b1 = hex -> FindBin( slo + 1e-4 ), b2 = hex -> FindBin( shi - 1e-4 );
        const double side = hex -> Integral( b1, b2 ) / ( b2 - b1 + 1 );
        double sh = 0; for( int b = b1; b <= b2; b++ ) sh += shape( hex -> GetBinCenter( b ), a2, a3 ); sh /= ( b2 - b1 + 1 );
        const double B = sh > 0 ? side / sh : 0;
        for( int b = 1; b <= hb -> GetNbinsX(); b++ ) { hb -> SetBinContent( b, B * shape( hb -> GetBinCenter( b ), a2, a3 ) ); hb -> SetBinError( b, 0 ); }
        return hb;
    };
    auto window = [ & ]( TH1D * h, double & err )
    {
        double s = 0, e2 = 0; for( int b = h -> FindBin( cut + 1e-4 ); b <= h -> GetNbinsX(); b++ ) { s += h -> GetBinContent( b ); e2 += std::pow( h -> GetBinError( b ), 2 ); }
        err = std::sqrt( e2 ); return s;
    };
    auto sty = [ & ]( TH1D * h, int col, int mk, double ms )
    {
        h -> SetLineColor( col ); h -> SetMarkerColor( col ); h -> SetMarkerStyle( mk ); h -> SetMarkerSize( ms ); h -> SetLineWidth( 1 );
    };
    auto addto = [ & ]( TH1D *& sum, TH1D * h )
    {
        if( !h ) return;
        if( !sum ) { sum = ( TH1D * ) h -> Clone( Form( "sm%d", fcount++ ) ); sum -> SetDirectory( nullptr ); } else sum -> Add( h );
    };
    auto fitlabel = [ & ]( const Fit & r, double x, double y, double sz )
    {
        TLatex l; l.SetNDC(); l.SetTextSize( sz );
        if( r.flat ) { l.SetTextColor( kOrange + 7 ); l.DrawLatex( x, y, "flat fit (counts < bins)" ); l.SetTextColor( kBlack ); l.DrawLatex( x, y - 1.15 * sz, Form( "#chi^{2}/ndf = %.1f / %d", r.chi2, r.ndf ) ); return; }
        l.DrawLatex( x, y, Form( "v_{22} = %.3f #pm %.3f%s", r.a2, r.e2, r.bad2 ? " (dropped)" : "" ) );
        l.DrawLatex( x, y - 1.15 * sz, Form( "v_{33} = %.3f #pm %.3f%s", r.a3, r.e3, r.bad3 ? " (dropped)" : "" ) );
        l.DrawLatex( x, y - 2.3 * sz, Form( "#chi^{2}/ndf = %.1f / %d", r.chi2, r.ndf ) );
    };
    auto drawfit = [ & ]( const Fit & r, int col, std::vector< TObject * > & keep )
    {
        auto * f1 = new TF1( Form( "fd%d", fcount++ ), ffull, flo, full ? pi : fhi ); f1 -> SetParameters( r.B, r.a2, r.a3, r.G, r.sg );
        f1 -> SetLineColor( col ); f1 -> SetLineWidth( 3 ); f1 -> Draw( "same" );
        auto * f2 = new TF1( Form( "fd%d", fcount++ ), "[0]*(1+2*[1]*cos(2*x)+2*[2]*cos(3*x))", 0, pi ); f2 -> SetParameters( r.B, r.a2, r.a3 );   // flow part (the background)
        f2 -> SetLineColor( col ); f2 -> SetLineWidth( 2 ); f2 -> SetLineStyle( 3 ); f2 -> Draw( "same" );
        keep.push_back( f1 ); keep.push_back( f2 );
    };
    // summed over p_T,1 >= 25 GeV: S(k, c, j) = sum over i = max(ilo, j)..ihi
    auto S = [ & ]( const std::string & k, int c, int j ) -> TH1D *
    {
        TH1D * s = nullptr; for( int i = std::max( ilo, j ); i <= ihi; i++ ) addto( s, H( k, c, i, j ) ); return s;
    };

    // ------------------------------------------------------------------ trend per class (fits of the inclusive pairs per original p_T,2 bin)
    double tp[ 4 ][ 4 ] = { { 0 } };
    double tcov[ 4 ][ 6 ] = { { 0 } };   // 2026-12-14: covariance of the pol1 trends (v22: 00 01 11, v33: 00 01 11), unscaled chi2 errors -> trendcov_<tag>.txt
    double tmax[ 4 ][ 2 ] = { { 1e9, 1e9 }, { 1e9, 1e9 }, { 1e9, 1e9 }, { 1e9, 1e9 } };
    std::vector< TGraphErrors * > g2all( ncl ), g3all( ncl );
    double xlast = 0;   // highest p_T,2 of a trend point (any class): the p_T,2 axes end a few GeV above it
    std::ofstream ttxt( outdir + "/trend_" + tag + ".txt" );
    for( int c = 0; c < ncl; c++ )
    {
        auto * g2 = new TGraphErrors(), * g3 = new TGraphErrors();
        auto * cf = new TCanvas( Form( "c_sumfit_%d", c ), "", 1600, 1000 ); cf -> Divide( 4, 3, 0.002, 0.002 ); int npf = 0;
        std::vector< TObject * > keepf;
        // trend points: adjacent p_T,2 bins merged until the inclusive N_eff in the fit range >= tneff (remainder joins the previous point)
        std::vector< std::pair< int, int > > tg;
        {
            int j0 = 1;
            while( j0 <= ihi )
            {
                int j1 = j0; TH1D * acc = nullptr;
                for( ; j1 <= ihi; j1++ ) { addto( acc, S( "in", c, j1 ) ); if( acc && fit_neff( acc ) >= tneff ) break; }
                const bool ok = acc && fit_neff( acc ) >= tneff; if( j1 > ihi ) j1 = ihi;
                if( acc && acc -> GetEntries() > 0 ) { if( !ok && !tg.empty() ) tg.back().second = j1; else tg.push_back( { j0, j1 } ); }
                delete acc; j0 = j1 + 1;
            }
        }
        for( const auto & t : tg )
        {
            TH1D * hsum = nullptr; for( int j = t.first; j <= t.second; j++ ) addto( hsum, S( "in", c, j ) );
            if( !hsum ) continue;
            const double xlo = edges[ t.first ], xhi = edges[ t.second + 1 ], xe = 0.;
            // point at the N_eff-weighted mean p_T,2 of the group (the spectrum falls steeply; the group centre overstates p_T,2)
            double sw = 0., swx = 0.; for( int j = t.first; j <= t.second; j++ ) { auto * hj = S( "in", c, j ); const double w = hj ? fit_neff( hj ) : 0.; sw += w; swx += w * ptc( j ); delete hj; }
            const double xm = sw > 0 ? swx / sw : 0.5 * ( xlo + xhi );
            Fit r = fit_incl( hsum );
            if( r.ok && !r.bad2 ) { const int n = g2 -> GetN(); g2 -> SetPoint( n, xm, r.a2 ); g2 -> SetPointError( n, xe, r.e2 ); }
            if( r.ok && !r.bad3 ) { const int n = g3 -> GetN(); g3 -> SetPoint( n, xm, r.a3 ); g3 -> SetPointError( n, xe, r.e3 ); }
            if( npf >= 11 ) { delete hsum; continue; }
            cf -> cd( ++npf ); gPad -> SetLeftMargin( 0.17 ); gPad -> SetRightMargin( 0.03 ); gPad -> SetTopMargin( 0.09 ); gPad -> SetBottomMargin( 0.15 );
            hsum -> SetTitle( sim ? ";#Delta#phi [rad];weighted pairs / bin" : ";#Delta#phi [rad];pairs / bin" );
            sty( hsum, kBlack, 20, 0.8 ); hsum -> SetMinimum( 0 ); hsum -> SetMaximum( 1.7 * hsum -> GetMaximum() );
            const double sz = 0.06; hsum -> GetXaxis() -> SetTitleSize( sz ); hsum -> GetXaxis() -> SetLabelSize( sz ); hsum -> GetYaxis() -> SetTitleSize( sz ); hsum -> GetYaxis() -> SetLabelSize( sz );
            hsum -> GetYaxis() -> SetTitleOffset( 1.4 ); hsum -> GetXaxis() -> SetNdivisions( 505 ); hsum -> GetYaxis() -> SetNdivisions( 505 ); hsum -> GetYaxis() -> SetMaxDigits( 3 );
            hsum -> Draw( "PE" ); keepf.push_back( hsum );
            TLatex l; l.SetNDC(); l.SetTextSize( 0.06 ); l.DrawLatex( 0.21, 0.85, Form( "p_{T,2} = %.1f-%.1f GeV", xlo, xhi ) );
            drawfit( r, r.flat ? kOrange + 7 : ( r.bad2 || r.bad3 ) ? kGray + 2 : kGreen + 3, keepf );
            fitlabel( r, 0.21, 0.78, 0.052 );
        }
        if( npf < 12 )
        {
            cf -> cd( ++npf ); TLatex l; l.SetNDC(); l.SetTextSize( 0.07 );
            l.DrawLatex( 0.08, 0.82, status.c_str() );
            l.SetTextSize( 0.06 );
            l.DrawLatex( 0.08, 0.72, sysl.c_str() );
            l.DrawLatex( 0.08, 0.62, Form( "%s, anti-k_{t} R = 0.3", clname[ c ].c_str() ) );
            l.DrawLatex( 0.08, 0.52, "inclusive, |#Delta#eta| > 0.8, p_{T,1} #geq 25 GeV summed" );
            l.SetTextColor( kGreen + 3 ); l.DrawLatex( 0.08, 0.40, full ? Form( "fit %.1f < #Delta#phi < #pi, flow + Gaussian at #pi; dotted: flow part", flo ) : Form( "fit range %.1f < #Delta#phi < %.1f, dotted: extension", flo, fhi ) );
            l.SetTextColor( kGray + 2 ); l.DrawLatex( 0.08, 0.30, "grey: a harmonic dropped from the trend" );
        }
        if( npf > 0 ) { const std::string b = Form( "%s/incl_sumfit_%s_cent%d", outdir.c_str(), tag.c_str(), c ); cf -> SaveAs( ( b + ".pdf" ).c_str() ); cf -> SaveAs( ( b + ".png" ).c_str() ); }
        delete cf; for( auto * o : keepf ) delete o;
        g2all[ c ] = g2; g3all[ c ] = g3;
        {
            if( g2 -> GetN() >= 2 ) { auto * f2 = new TF1( Form( "tr2_%d", c ), "pol1", 0, 80 ); auto r2 = g2 -> Fit( f2, "0QS" ); tp[ c ][ 0 ] = f2 -> GetParameter( 0 ); tp[ c ][ 1 ] = f2 -> GetParameter( 1 ); if( r2.Get() ) { tcov[ c ][ 0 ] = r2 -> CovMatrix( 0, 0 ); tcov[ c ][ 1 ] = r2 -> CovMatrix( 0, 1 ); tcov[ c ][ 2 ] = r2 -> CovMatrix( 1, 1 ); } }
            else if( g2 -> GetN() == 1 ) { tp[ c ][ 0 ] = g2 -> GetY()[ 0 ]; tcov[ c ][ 0 ] = std::pow( g2 -> GetEY()[ 0 ], 2 ); }
            if( g3 -> GetN() >= 2 ) { auto * f3 = new TF1( Form( "tr3_%d", c ), "pol1", 0, 80 ); auto r3 = g3 -> Fit( f3, "0QS" ); tp[ c ][ 2 ] = f3 -> GetParameter( 0 ); tp[ c ][ 3 ] = f3 -> GetParameter( 1 ); if( r3.Get() ) { tcov[ c ][ 3 ] = r3 -> CovMatrix( 0, 0 ); tcov[ c ][ 4 ] = r3 -> CovMatrix( 0, 1 ); tcov[ c ][ 5 ] = r3 -> CovMatrix( 1, 1 ); } }
            else if( g3 -> GetN() == 1 ) { tp[ c ][ 2 ] = g3 -> GetY()[ 0 ]; tcov[ c ][ 3 ] = std::pow( g3 -> GetEY()[ 0 ], 2 ); }
            if( flatc[ c ] ) { for( int k = 0; k < 4; k++ ) tp[ c ][ k ] = 0; for( int k = 0; k < 6; k++ ) tcov[ c ][ k ] = 0; }   // v7 CC_FLATC
            if( g2 -> GetN() > 0 ) tmax[ c ][ 0 ] = TMath::MaxElement( g2 -> GetN(), g2 -> GetX() );
            if( g3 -> GetN() > 0 ) tmax[ c ][ 1 ] = TMath::MaxElement( g3 -> GetN(), g3 -> GetX() );
            std::cout << "trend c" << c << ": " << g2 -> GetN() << " v22 points, " << g3 -> GetN() << " v33 points" << std::endl;
        }
        for( auto * g : { g2, g3 } ) if( g -> GetN() > 0 ) xlast = std::max( xlast, TMath::MaxElement( g -> GetN(), g -> GetX() ) );
    }
    // axis end: upper edge of the p_T,2 bin above the last trend point
    double xend = 45; for( int j = 1; j < nb; j++ ) if( ptc( j ) > xlast ) { xend = edges[ j + 1 ]; break; }
    xend = 5. * std::ceil( xend / 5. ) + 2.;   // keep the last tick label off the pad edge
    ttxt << "xend " << xend << std::endl;
    for( int c = 0; c < ncl; c++ )
        ttxt << Form( "c %d v22 %.6f %.6f v33 %.6f %.6f max %.1f %.1f", c, tp[ c ][ 0 ], tp[ c ][ 1 ], tp[ c ][ 2 ], tp[ c ][ 3 ], std::min( tmax[ c ][ 0 ], 999. ), std::min( tmax[ c ][ 1 ], 999. ) ) << "\n";
    {   // 2026-12-14: config lines of makeUnfoldingHists_v3.C (FLOW_A*_TREND_C, _COV_C, _MAX_C) from this trend
        std::ofstream tc( outdir + "/trendcov_" + tag + ".txt" );
        tc << "# estimate (ii) trends of " << tag << ": pol1 over the merged-p_T,2 points (N_eff >= " << tneff << "), unscaled fit covariance, plateau at the last point\n";
        for( int c = 0; c < ncl; c++ )
        {
            tc << Form( "FLOW_A2_TREND_C%d: %.6f:%.6f\nFLOW_A2_TREND_COV_C%d: %.4e:%.4e:%.4e\nFLOW_A2_TREND_MAX_C%d: %.2f\n", c, tp[ c ][ 0 ], tp[ c ][ 1 ], c, tcov[ c ][ 0 ], tcov[ c ][ 1 ], tcov[ c ][ 2 ], c, std::min( tmax[ c ][ 0 ], 999. ) );
            tc << Form( "FLOW_A3_TREND_C%d: %.6f:%.6f\nFLOW_A3_TREND_COV_C%d: %.4e:%.4e:%.4e\nFLOW_A3_TREND_MAX_C%d: %.2f\n", c, tp[ c ][ 2 ], tp[ c ][ 3 ], c, tcov[ c ][ 3 ], tcov[ c ][ 4 ], tcov[ c ][ 5 ], c, std::min( tmax[ c ][ 1 ], 999. ) );
        }
    }
    ttxt.close();
    auto a2t = [ & ]( int c, int j ) { return clampv( tp[ c ][ 0 ] + tp[ c ][ 1 ] * std::min( ptc( j ), tmax[ c ][ 0 ] ) ); };
    auto a3t = [ & ]( int c, int j ) { return clampv( tp[ c ][ 2 ] + tp[ c ][ 3 ] * std::min( ptc( j ), tmax[ c ][ 1 ] ) ); };

    // ------------------------------------------------------------------ v8: (iii) nominal trend, linear, no plateau
    double tn[ 4 ][ 4 ] = { { 0 } };   // v22 p0 p1, v33 p0 p1
    std::vector< TGraphErrors * > g2nom( ncl ), g3nom( ncl );
    for( int c = 0; c < ncl; c++ ) { g2nom[ c ] = new TGraphErrors(); g3nom[ c ] = new TGraphErrors(); }
    const std::string nomcfg = getenv( "CC_NOMCFG" ) ? getenv( "CC_NOMCFG" ) : config;
    if( !sim )
    {
        TEnv env( nomcfg.c_str() );
        for( int c = 0; c < ncl; c++ )
        {
            const std::string s2 = env.GetValue( Form( "FLOW_A2_TREND_C%d", c ), "" ), s3 = env.GetValue( Form( "FLOW_A3_TREND_C%d", c ), "" );
            if( sscanf( s2.c_str(), "%lf:%lf", &tn[ c ][ 0 ], &tn[ c ][ 1 ] ) != 2 || sscanf( s3.c_str(), "%lf:%lf", &tn[ c ][ 2 ], &tn[ c ][ 3 ] ) != 2 )
            { std::cout << "no FLOW_A2/A3_TREND_C" << c << " in " << nomcfg << std::endl; return 1; }
        }
    }
    {
        // single-bin points as a3_trend_allpt1.C / v22_trend.C (sim: these define the trend; data: drawn only)
        const int s0 = 1, s1 = 7;
        for( int c = 0; c < 3; c++ )
        {
            const double minp = getenv( "CC_NOMNEFF" ) ? atof( getenv( "CC_NOMNEFF" ) ) : ( c < 2 ? 300. : 100. );   // CC_NOMNEFF: sim, where single weighted bins rarely reach 300
            TF1 fj( Form( "fnj%d", c ), "[0]*(1+2*[1]*cos(2*x)+2*[2]*cos(3*x))", flo, fhi ); fj.SetParLimits( 1, 0, 0.5 ); fj.SetParLimits( 2, 0, 0.5 );
            std::vector< TH1D * > hj( s1 + 1, nullptr );
            for( int j = s0; j <= s1; j++ )
            {
                hj[ j ] = S( "in", c, j ); if( !hj[ j ] ) continue;
                std::cout << Form( "nominal point c%d pT2 %.1f N_eff %.0f", c, ptc( j ), fit_neff( hj[ j ] ) ) << std::endl;
                if( fit_neff( hj[ j ] ) < minp ) { delete hj[ j ]; hj[ j ] = nullptr; continue; }
                const int b1 = hj[ j ] -> FindBin( flo + 1e-4 ), b2 = hj[ j ] -> FindBin( fhi - 1e-4 );
                const double m = hj[ j ] -> Integral( b1, b2 ) / ( b2 - b1 + 1 );
                fj.SetParameters( m, 0.05, 0.02 ); fj.SetParLimits( 0, 0, 100 * m + 1 ); hj[ j ] -> Fit( &fj, sim ? "0RQ" : "0RLQ" );
                const int n = g3nom[ c ] -> GetN(); g3nom[ c ] -> SetPoint( n, ptc( j ), fj.GetParameter( 2 ) ); g3nom[ c ] -> SetPointError( n, 0, fj.GetParError( 2 ) );
            }
            if( sim )
            {
                TF1 t3( Form( "fnt3%d", c ), "pol1", edges[ s0 ], edges[ s1 + 1 ] );
                if( g3nom[ c ] -> GetN() >= 3 ) { g3nom[ c ] -> Fit( &t3, "Q0R" ); tn[ c ][ 2 ] = t3.GetParameter( 0 ); tn[ c ][ 3 ] = t3.GetParameter( 1 ); }
                else if( g3nom[ c ] -> GetN() >= 1 ) { double s = 0, w = 0; for( int k = 0; k < g3nom[ c ] -> GetN(); k++ ) { const double e = g3nom[ c ] -> GetEY()[ k ], wk = e > 0 ? 1 / ( e * e ) : 1; s += wk * g3nom[ c ] -> GetY()[ k ]; w += wk; } tn[ c ][ 2 ] = s / w; }
            }
            TF1 fv( Form( "fnv%d", c ), "[0]*(1+2*[1]*cos(2*x)+2*[2]*cos(3*x))", flo, fhi ); fv.SetParLimits( 1, 0, 0.5 );
            for( int j = s0; j <= s1; j++ )
            {
                if( !hj[ j ] ) continue;
                const int b1 = hj[ j ] -> FindBin( flo + 1e-4 ), b2 = hj[ j ] -> FindBin( fhi - 1e-4 );
                const double m = hj[ j ] -> Integral( b1, b2 ) / ( b2 - b1 + 1 );
                fv.SetParameters( m, 0.05, 0 ); fv.SetParLimits( 0, 0, 100 * m + 1 ); fv.FixParameter( 2, clampv( tn[ c ][ 2 ] + tn[ c ][ 3 ] * ptc( j ) ) ); hj[ j ] -> Fit( &fv, sim ? "0RQ" : "0RLQ" );
                const int n = g2nom[ c ] -> GetN(); g2nom[ c ] -> SetPoint( n, ptc( j ), fv.GetParameter( 1 ) ); g2nom[ c ] -> SetPointError( n, 0, fv.GetParError( 1 ) );
                delete hj[ j ];
            }
            if( sim )
            {
                TF1 t2( Form( "fnt2%d", c ), "pol1", 8, 26 );
                if( g2nom[ c ] -> GetN() >= 2 ) { g2nom[ c ] -> Fit( &t2, "Q0R" ); tn[ c ][ 0 ] = t2.GetParameter( 0 ); tn[ c ][ 1 ] = t2.GetParameter( 1 ); }
                else if( g2nom[ c ] -> GetN() == 1 ) tn[ c ][ 0 ] = g2nom[ c ] -> GetY()[ 0 ];
            }
            std::cout << "nominal points c" << c << ": " << g3nom[ c ] -> GetN() << " v33, " << g2nom[ c ] -> GetN() << " v22" << std::endl;
        }
        if( sim ) for( int k = 0; k < 4; k++ ) tn[ 3 ][ k ] = tn[ 2 ][ k ];
    }
    for( int c = 0; c < ncl; c++ ) if( flatc[ c ] ) for( int k = 0; k < 4; k++ ) tn[ c ][ k ] = 0;
    {
        std::ofstream ntxt( outdir + "/trend_nominal_" + tag + ".txt" );
        ntxt << "# (iii) nominal trend, linear, no plateau, clamp [0, 0.5]; " << ( sim ? std::string( "derived from the simulation as a3_trend_allpt1.C + v22_trend.C" ) : "config " + nomcfg ) << "\n";
        for( int c = 0; c < ncl; c++ ) ntxt << Form( "c %d v22 %.6f %.6f v33 %.6f %.6f max 999 999", c, tn[ c ][ 0 ], tn[ c ][ 1 ], tn[ c ][ 2 ], tn[ c ][ 3 ] ) << "\n";
    }
    {
        std::ofstream ptxt( outdir + "/points_" + tag + ".txt" );
        ptxt << "# kind class harmonic pT2 v err (grp = merged p_T,2 groups, nom = single-bin nominal points)\n";
        for( int c = 0; c < ncl; c++ )
        {
            TGraphErrors * gs[ 4 ] = { g2all[ c ], g3all[ c ], g2nom[ c ], g3nom[ c ] };
            const char * kind[ 4 ] = { "grp", "grp", "nom", "nom" }; const int hn[ 4 ] = { 2, 3, 2, 3 };
            for( int q = 0; q < 4; q++ ) if( gs[ q ] ) for( int k = 0; k < gs[ q ] -> GetN(); k++ )
                ptxt << Form( "%s %d %d %.4f %.6f %.6f", kind[ q ], c, hn[ q ], gs[ q ] -> GetX()[ k ], gs[ q ] -> GetY()[ k ], gs[ q ] -> GetEY()[ k ] ) << "\n";
        }
    }
    auto a2n = [ & ]( int c, int j ) { return clampv( tn[ c ][ 0 ] + tn[ c ][ 1 ] * ptc( j ) ); };
    auto a3n = [ & ]( int c, int j ) { return clampv( tn[ c ][ 2 ] + tn[ c ][ 3 ] * ptc( j ) ); };
    // data: constrained window background of the analysis (COMB_EXTERNAL), exclusive family
    TH2D * h_con[ 4 ] = { nullptr, nullptr, nullptr, nullptr }, * h_nw[ 4 ] = { nullptr, nullptr, nullptr, nullptr }; int con_lo = 99, con_hi = -1;
    if( !sim && !getenv( "CC_NOEXT" ) )
    {
        TEnv env( nomcfg.c_str() ); std::string pat = env.GetValue( "COMB_EXTERNAL", "" );
        if( !pat.empty() )
        {
            const std::string tokn = "$(COMB_DIR)"; const size_t at = pat.find( tokn );
            if( at != std::string::npos ) { const char * cd = getenv( "COMB_DIR" ); if( !cd ) { std::cout << "COMB_EXTERNAL needs COMB_DIR in the environment" << std::endl; return 1; } pat.replace( at, tokn.size(), cd ); }
            con_lo = env.GetValue( "COMB_EXTERNAL_LEAD_LO", 8 ); con_hi = env.GetValue( "COMB_EXTERNAL_LEAD_HI", 9 );
            for( int c = 0; c <= std::min( 3, env.GetValue( "COMB_EXTERNAL_MAXCLASS", 3 ) ); c++ )
            {
                auto * f = TFile::Open( Form( pat.c_str(), "exclusive", c ) ); if( !f || f -> IsZombie() ) { std::cout << "missing COMB_EXTERNAL file of class " << c << std::endl; return 1; }
                h_con[ c ] = ( TH2D * ) f -> Get( "h_bkg_con" ) -> Clone( Form( "h_con_%d", c ) ); h_con[ c ] -> SetDirectory( nullptr );
                h_nw[ c ] = ( TH2D * ) f -> Get( "h_nwin" ) -> Clone( Form( "h_nw_%d", c ) ); h_nw[ c ] -> SetDirectory( nullptr ); f -> Close();
            }
            std::cout << "(iii) constrained window background, leading bins " << con_lo << "-" << con_hi << ", classes <= " << env.GetValue( "COMB_EXTERNAL_MAXCLASS", 3 ) << std::endl;
        }
    }
    std::ofstream etxt( outdir + "/external_" + tag + ".txt" );
    etxt << "# (iii) data: per-bin window background, trend vs constrained (h_bkg_con), exclusive\n";

    // ------------------------------------------------------------------ p_T,2 groups per class (merged until sideband N_eff of the exclusive all pairs >= neffmin)
    // N_eff = (sum w)^2 / sum w^2 of the exclusive pairs in the sideband: the level the estimates are scaled to
    // (the whole-histogram N_eff is dominated by the back-to-back peak at high p_T,2 and kept empty-sideband bins apart)
    auto side_neff = [ & ]( TH1D * h )
    {
        double s = 0, e2 = 0; for( int b = h -> FindBin( slo + 1e-4 ); b <= h -> FindBin( shi - 1e-4 ); b++ ) { s += h -> GetBinContent( b ); e2 += std::pow( h -> GetBinError( b ), 2 ); }
        return e2 > 0 ? s * s / e2 : 0.;
    };
    // enough: sideband N_eff >= neffmin; for data also when the whole histogram has N_eff >= 2 neffmin (peripheral data: the sideband is nearly
    // empty, the shape is not). Sim needs the sideband criterion: its peripheral back-to-back peak otherwise keeps sparse bins apart (Tanner 12-14: merge)
    auto enough_stat = [ & ]( TH1D * h ) { return side_neff( h ) >= neffmin || ( !sim && h -> GetEffectiveEntries() >= 2 * neffmin ); };
    std::vector< std::vector< std::pair< int, int > > > groups( ncl );
    std::ofstream gtxt( outdir + "/groups_" + tag + ".txt" );
    for( int c = 0; c < ncl; c++ )
    {
        int jtop = 0; for( int j = 1; j <= ihi; j++ ) { auto * h = S( "all", c, j ); if( h && h -> Integral() > 0 ) jtop = j; delete h; }
        int j0 = 1;
        while( j0 <= jtop )
        {
            int j1 = j0; TH1D * acc = nullptr;
            for( ; j1 <= jtop; j1++ ) { auto * h = S( "all", c, j1 ); addto( acc, h ); delete h; if( acc && enough_stat( acc ) ) break; }
            const bool enough = acc && enough_stat( acc );
            if( j1 > jtop ) j1 = jtop;
            if( !enough && !groups[ c ].empty() ) groups[ c ].back().second = j1;   // remainder joins the previous group
            else groups[ c ].push_back( { j0, j1 } );
            delete acc; j0 = j1 + 1;
        }
        gtxt << "c" << c; for( const auto & g : groups[ c ] ) gtxt << Form( "  %.1f-%.1f", edges[ g.first ], edges[ g.second + 1 ] ); gtxt << "\n";
    }
    gtxt.close();

    // ------------------------------------------------------------------ summed-p_T,1 pages: panel 1 = overview (all p_T,2), then one panel per group
    std::ofstream rtxt( outdir + "/remain_" + tag + ".txt" );
    rtxt << "# remaining combinatoric R = (U - est)/U in dphi >= " << cut << ", U = truth-unmatched; p_T,1 >= 25 GeV summed; per class and p_T,2 group; set " << tag << "\n";
    std::vector< TGraphErrors * > grem1( ncl ), grem2( ncl ), grem3( ncl );
    double rall[ 4 ][ 6 ] = { { 0 } };   // summed p_T,1 >= 25, p_T,2 >= 8.4 GeV: R(i), e(i), R(ii), e(ii), R(iii), e(iii)
    auto newcanvas = [ & ]( const std::string & nm )
    {
        auto * cn = new TCanvas( nm.c_str(), "", 2000, 1000 ); cn -> Divide( 5, 3, 0.002, 0.002 );
        for( int p = 1; p <= 15; p++ ) { cn -> cd( p ); gPad -> SetLeftMargin( 0.19 ); gPad -> SetRightMargin( 0.03 ); gPad -> SetTopMargin( 0.08 ); gPad -> SetBottomMargin( 0.15 ); }
        return cn;
    };
    auto frame = [ & ]( double ymin, double ymax, const char * ytit, const std::string & ptl )
    {
        auto * fr = gPad -> DrawFrame( 0, ymin, pi, ymax ); fr -> SetTitle( Form( ";#Delta#phi [rad];%s", ytit ) );
        const double sz = 0.06; fr -> GetXaxis() -> SetTitleSize( sz ); fr -> GetXaxis() -> SetLabelSize( sz ); fr -> GetYaxis() -> SetTitleSize( sz ); fr -> GetYaxis() -> SetLabelSize( sz );
        fr -> GetXaxis() -> SetTitleOffset( 1.1 ); fr -> GetYaxis() -> SetTitleOffset( 1.55 ); fr -> GetXaxis() -> SetNdivisions( 505 ); fr -> GetYaxis() -> SetNdivisions( 505 ); fr -> GetYaxis() -> SetMaxDigits( 3 );
        TLatex l; l.SetNDC(); l.SetTextSize( 0.06 ); l.DrawLatex( 0.23, 0.85, ptl.c_str() );
        return fr;
    };
    auto save = [ & ]( TCanvas * cn, const std::string & base )
    {
        cn -> SaveAs( ( base + ".pdf" ).c_str() ); cn -> SaveAs( ( base + ".png" ).c_str() ); std::cout << "Wrote " << base << ".pdf" << std::endl; delete cn;
    };
    auto ymaxof = [ & ]( std::initializer_list< TH1D * > hl, bool robust )
    {
        double y = 0; for( auto * h : hl ) { if( !h ) continue; for( int b = 1; b <= h -> GetNbinsX(); b++ ) { const double v = h -> GetBinContent( b ), e = h -> GetBinError( b ); if( v > 0 && ( !robust || e < 0.5 * v || e == 0 ) ) y = std::max( y, v + ( robust ? 0 : e ) ); } }
        return y;
    };

    for( int c = 0; c < ncl; c++ )
    {
        const std::string sfx = Form( "%s_cent%d", tag.c_str(), c );
        TCanvas * c_split = sim ? newcanvas( "c_split_" + sfx ) : nullptr, * c_incl = newcanvas( "c_incl_" + sfx ), * c_lines = newcanvas( "c_lines_" + sfx );
        TCanvas * c_full = newcanvas( "c_full_" + sfx ), * c_ratio = sim ? newcanvas( "c_ratio_" + sfx ) : nullptr, * c_sub = sim ? nullptr : newcanvas( "c_sub_" + sfx );
        std::vector< TObject * > keep;
        grem1[ c ] = new TGraphErrors(); grem2[ c ] = new TGraphErrors(); grem3[ c ] = new TGraphErrors();
        // per group sums; group index -1 = overview (all groups)
        struct GS { TH1D * all { nullptr }, * mm { nullptr }, * un { nullptr }, * x3 { nullptr }, * in { nullptr }, * b1 { nullptr }, * b2 { nullptr }; TH1D * b3 { nullptr }; std::string ptl; double lo { 0 }, hi { 0 }, sw { 0 }, swx { 0 }; };
        std::vector< GS > gs;
        GS ov; ov.ptl = Form( "p_{T,2} #geq %.1f GeV (all)", edges[ 1 ] );
        for( const auto & g : groups[ c ] )
        {
            GS x; x.lo = edges[ g.first ]; x.hi = edges[ g.second + 1 ]; x.ptl = Form( "p_{T,2} = %.1f-%.1f GeV", x.lo, x.hi );
            for( int j = g.first; j <= g.second; j++ )
            {
                auto * a = S( "all", c, j ); if( !a ) continue;
                { const double w = a -> GetEffectiveEntries(); x.sw += w; x.swx += w * ptc( j ); }   // N_eff-weighted mean p_T,2 of the group
                addto( x.all, a ); addto( x.in, S( "in", c, j ) );
                if( sim ) { addto( x.mm, S( "MM", c, j ) ); addto( x.un, S( "UN", c, j ) ); addto( x.x3, S( "X3", c, j ) ); }
                // (ii) per original bin: trend harmonics, magnitude from the bin's own sideband; summed over the leading bins and the group
                for( int i = std::max( ilo, j ); i <= ihi; i++ ) { auto * hij = H( "all", c, i, j ); if( !hij || hij -> Integral() <= 0 ) continue; const bool fl = low_count( H( "in", c, i, j ) ); auto * b = bkg_hist( hij, fl ? 0 : a2t( c, j ), fl ? 0 : a3t( c, j ) ); addto( x.b2, b ); delete b;
                    // (iii) nominal: linear trend without plateau; data 0-30 %, 30-43 GeV: window from the constrained fit
                    auto * b3 = bkg_hist( hij, fl ? 0 : a2n( c, j ), fl ? 0 : a3n( c, j ) );
                    if( h_con[ c ] && i >= con_lo && i <= con_hi )
                    {
                        double ew = 0; const double win = window( hij, ew ), wn = h_nw[ c ] -> GetBinContent( i + 1, j + 1 ), bc = h_con[ c ] -> GetBinContent( i + 1, j + 1 );
                        double eb = 0; const double wt = window( b3, eb );
                        const bool use = wn > 0 && bc == bc && std::fabs( wn - win ) <= 0.5 && wt > 0;
                        etxt << Form( "c%d i%d j%d window %.0f nwin %.0f trend %.2f con %.2f %s\n", c, i, j, win, wn, wt, bc, use ? "used" : "not used" );
                        if( use ) b3 -> Scale( bc / wt );
                    }
                    addto( x.b3, b3 ); delete b3; }
                delete a;
            }
            if( !x.all ) continue;
            // (i) inclusive fit of the group, scaled to the group's exclusive sideband
            const Fit r = fit_incl( x.in ); x.b1 = bkg_hist( x.all, r.ok && !flatc[ c ] ? r.a2 : 0, r.ok && !flatc[ c ] ? r.a3 : 0 );
            if( !x.b2 ) { x.b2 = ( TH1D * ) x.all -> Clone( Form( "z%d", fcount++ ) ); x.b2 -> Reset(); }
            if( !x.b3 ) { x.b3 = ( TH1D * ) x.all -> Clone( Form( "z%d", fcount++ ) ); x.b3 -> Reset(); }
            gs.push_back( x );
            addto( ov.all, x.all ); addto( ov.in, x.in ); addto( ov.mm, x.mm ); addto( ov.un, x.un ); addto( ov.x3, x.x3 ); addto( ov.b1, x.b1 ); addto( ov.b2, x.b2 ); addto( ov.b3, x.b3 );
        }
        if( !ov.all ) continue;
        gs.insert( gs.begin(), ov );
        for( size_t g = 0; g < gs.size() && g < 14; g++ )
        {
            auto & x = gs[ g ]; const int p = g + 1;
            const char * ytit = sim ? "weighted pairs / bin" : "pairs / bin";
            for( auto * h : { x.all, x.mm, x.un, x.x3, x.in, x.b1, x.b2, x.b3 } ) if( h ) keep.push_back( h );
            sty( x.all, kBlack, 20, 0.8 ); if( x.mm ) sty( x.mm, kAzure + 2, 21, 0.8 ); if( x.un ) sty( x.un, kRed + 1, 33, 1.1 ); if( x.x3 ) sty( x.x3, kGray + 2, 25, 0.8 );
            x.b1 -> SetLineColor( kGreen + 3 ); x.b1 -> SetLineStyle( 2 ); x.b1 -> SetLineWidth( 3 ); x.b2 -> SetLineColor( kViolet - 1 ); x.b2 -> SetLineWidth( 3 ); x.b3 -> SetLineColor( kAzure - 3 ); x.b3 -> SetLineStyle( 9 ); x.b3 -> SetLineWidth( 3 );
            // 1. truth split
            if( sim )
            {
                c_split -> cd( p ); frame( 0, 1.35 * ymaxof( { x.all, x.mm, x.un }, false ), ytit, x.ptl );
                x.all -> Draw( "PE same" ); if( x.mm ) x.mm -> Draw( "PE same" ); if( x.x3 ) x.x3 -> Draw( "PE same" ); if( x.un ) x.un -> Draw( "PE same" );
            }
            // 2. inclusive with its fit and chi2/ndf
            {
                c_incl -> cd( p ); const Fit r = fit_incl( x.in );
                frame( 0, 1.6 * ymaxof( { x.in }, false ), ytit, x.ptl );
                auto * a = ( TH1D * ) x.in -> Clone( Form( "ic%d", fcount++ ) ); keep.push_back( a ); sty( a, kBlack, 20, 0.8 ); a -> Draw( "PE same" );
                if( r.ok ) { drawfit( r, r.flat ? kOrange + 7 : kGreen + 3, keep ); fitlabel( r, 0.23, 0.78, 0.052 ); }
            }
            // 3. exclusive with the estimates: zoom on the background level
            {
                c_lines -> cd( p ); double yl = ymaxof( { x.b1, x.b2, x.b3, x.un }, true ); if( !( yl > 0 ) ) yl = ymaxof( { x.all }, true );
                // keep every sideband point of the exclusive pairs in the frame (a single heavy-weight pair sets the level)
                for( int b = x.all -> FindBin( slo + 1e-4 ); b <= x.all -> FindBin( shi - 1e-4 ); b++ ) yl = std::max( yl, x.all -> GetBinContent( b ) / 1.5 );
                frame( 0, 1.6 * yl, ytit, x.ptl );
                x.all -> Draw( "PE same" ); if( x.mm ) x.mm -> Draw( "PE same" ); if( x.un ) x.un -> Draw( "PE same" );
                x.b1 -> Draw( "hist same" ); x.b2 -> Draw( "hist same" ); x.b3 -> Draw( "hist same" );
            }
            // 4. full range, linear
            {
                c_full -> cd( p ); const double fh = 1.35 * ymaxof( { x.all, x.b1, x.b2, x.b3 }, false );
                frame( 0, fh, ytit, x.ptl );
                auto * bx = new TBox( slo, 0, shi, fh ); bx -> SetFillColorAlpha( kOrange + 1, 0.18 ); bx -> SetLineWidth( 0 ); bx -> Draw(); keep.push_back( bx );
                auto * bs = new TBox( cut, 0, pi, fh ); bs -> SetFillColorAlpha( kAzure + 2, 0.12 ); bs -> SetLineWidth( 0 ); bs -> Draw(); keep.push_back( bs );
                x.all -> Draw( "PE same" ); if( x.mm ) x.mm -> Draw( "PE same" ); if( x.un ) x.un -> Draw( "PE same" );
                x.b1 -> Draw( "hist same" ); x.b2 -> Draw( "hist same" ); x.b3 -> Draw( "hist same" ); gPad -> RedrawAxis();
                if( g == 0 ) { c_full -> cd( 15 ); auto * lg = new TLegend( 0.05, 0.1, 0.98, 0.55 ); lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextSize( 0.06 );
                    lg -> AddEntry( bx, "sideband (level)", "f" ); lg -> AddEntry( bs, "signal region", "f" ); lg -> Draw(); keep.push_back( lg ); }
            }
            // 5. ratio (sim) / subtracted (data)
            if( sim && x.un )
            {
                c_ratio -> cd( p ); frame( 0, 2.0, "truth-unmatched / estimate", x.ptl );
                auto * r1 = ( TH1D * ) x.un -> Clone( Form( "r1%d", fcount++ ) ), * r2 = ( TH1D * ) x.un -> Clone( Form( "r2%d", fcount++ ) ), * r3 = ( TH1D * ) x.un -> Clone( Form( "r3%d", fcount++ ) ); keep.push_back( r1 ); keep.push_back( r2 ); keep.push_back( r3 );
                r1 -> Divide( x.b1 ); r2 -> Divide( x.b2 ); r3 -> Divide( x.b3 ); sty( r1, kGreen + 3, 24, 1.0 ); sty( r2, kViolet - 1, 20, 0.9 ); sty( r3, kAzure - 3, 25, 0.9 );
                r1 -> Draw( "PE same" ); r2 -> Draw( "PE same" ); r3 -> Draw( "PE same" );
                auto * ln = new TLine( 0, 1, pi, 1 ); ln -> SetLineStyle( 2 ); ln -> SetLineColor( kGray + 2 ); ln -> Draw(); keep.push_back( ln );
                auto * ld = new TLine( cut, 0, cut, 2.0 ); ld -> SetLineStyle( 3 ); ld -> SetLineColor( kGray + 1 ); ld -> Draw(); keep.push_back( ld );
                if( g == 0 ) { c_ratio -> cd( 15 ); auto * lg = new TLegend( 0.05, 0.1, 0.98, 0.5 ); lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextSize( 0.065 );
                    lg -> AddEntry( r1, "excl. unmatched / (i)", "pe" ); lg -> AddEntry( r2, "excl. unmatched / (ii)", "pe" ); lg -> AddEntry( r3, "excl. unmatched / (iii) nominal", "pe" ); lg -> Draw(); keep.push_back( lg ); }
            }
            if( !sim )
            {
                c_sub -> cd( p );
                auto * s1 = ( TH1D * ) x.all -> Clone( Form( "s1%d", fcount++ ) ), * s2 = ( TH1D * ) x.all -> Clone( Form( "s2%d", fcount++ ) ), * s3 = ( TH1D * ) x.all -> Clone( Form( "s3%d", fcount++ ) ); keep.push_back( s1 ); keep.push_back( s2 ); keep.push_back( s3 );
                s1 -> Add( x.b1, -1 ); s2 -> Add( x.b2, -1 ); s3 -> Add( x.b3, -1 );
                double smax = 0, smin = 0; for( int b = 1; b <= s1 -> GetNbinsX(); b++ ) for( auto * s : { s1, s2, s3 } ) { smax = std::max( smax, s -> GetBinContent( b ) + s -> GetBinError( b ) ); smin = std::min( smin, s -> GetBinContent( b ) - s -> GetBinError( b ) ); }
                frame( 1.2 * smin, 1.35 * smax, "pairs / bin after subtraction", x.ptl );
                sty( s1, kGreen + 3, 24, 1.0 ); sty( s2, kViolet - 1, 20, 0.9 ); sty( s3, kAzure - 3, 25, 0.9 ); s1 -> Draw( "PE same" ); s2 -> Draw( "PE same" ); s3 -> Draw( "PE same" );
                auto * ln = new TLine( 0, 0, pi, 0 ); ln -> SetLineStyle( 2 ); ln -> SetLineColor( kGray + 2 ); ln -> Draw(); keep.push_back( ln );
                if( g == 0 ) { c_sub -> cd( 15 ); auto * lg = new TLegend( 0.05, 0.1, 0.98, 0.5 ); lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextSize( 0.065 );
                    lg -> AddEntry( s1, "exclusive - (i)", "pe" ); lg -> AddEntry( s2, "exclusive - (ii)", "pe" ); lg -> AddEntry( s3, "exclusive - (iii) nominal", "pe" ); lg -> Draw(); keep.push_back( lg ); }
            }
            // v7 data: signal-window counts of the exclusive pairs and of the estimates
            if( !sim )
            {
                double eA = 0, eB = 0; const double A = window( x.all, eA ), w1 = window( x.b1, eB ), w2 = window( x.b2, eB ), w3 = window( x.b3, eB );
                rtxt << Form( "c%d %s: excl %.6g +- %.4g est(i) %.6g est(ii) %.6g est(iii) %.6g frac(i) %.4f frac(ii) %.4f frac(iii) %.4f\n", c, g == 0 ? "all p_T,2" : Form( "pT2 %.1f-%.1f", x.lo, x.hi ), A, eA, w1, w2, w3, A > 0 ? w1 / A : 0., A > 0 ? w2 / A : 0., A > 0 ? w3 / A : 0. );
            }
            // remaining combinatoric per group (overview printed only)
            if( sim && x.un )
            {
                double eU = 0, eA = 0; const double U = window( x.un, eU ), w1 = window( x.b1, eA ), w2 = window( x.b2, eA ), w3 = window( x.b3, eA );
                const int b1 = x.all -> FindBin( slo + 1e-4 ), b2 = x.all -> FindBin( shi - 1e-4 );
                double sw = x.all -> Integral( b1, b2 ), se2 = 0; for( int b = b1; b <= b2; b++ ) se2 += std::pow( x.all -> GetBinError( b ), 2 );
                const double rs = sw > 0 ? std::sqrt( se2 ) / sw : 0;
                if( U > 0 )
                {
                    const double R1 = ( U - w1 ) / U, R2 = ( U - w2 ) / U, R3 = ( U - w3 ) / U;
                    const double e1 = std::sqrt( eU * eU * std::pow( w1 / U, 2 ) + w1 * w1 * rs * rs ) / U, e2 = std::sqrt( eU * eU * std::pow( w2 / U, 2 ) + w2 * w2 * rs * rs ) / U, e3 = std::sqrt( eU * eU * std::pow( w3 / U, 2 ) + w3 * w3 * rs * rs ) / U;
                    rtxt << Form( "c%d %s: U %.4g R(i) %.4f +- %.4f R(ii) %.4f +- %.4f R(iii) %.4f +- %.4f\n", c, g == 0 ? "all p_T,2" : Form( "pT2 %.1f-%.1f", x.lo, x.hi ), U, R1, e1, R2, e2, R3, e3 );
                    if( g == 0 ) { rall[ c ][ 0 ] = R1; rall[ c ][ 1 ] = e1; rall[ c ][ 2 ] = R2; rall[ c ][ 3 ] = e2; rall[ c ][ 4 ] = R3; rall[ c ][ 5 ] = e3; }
                    if( g > 0 )
                    {
                        const double xm = x.sw > 0 ? x.swx / x.sw : 0.5 * ( x.lo + x.hi ), xe = 0.;
                        int n = grem1[ c ] -> GetN(); grem1[ c ] -> SetPoint( n, xm, R1 ); grem1[ c ] -> SetPointError( n, xe, e1 );
                        n = grem2[ c ] -> GetN(); grem2[ c ] -> SetPoint( n, xm, R2 ); grem2[ c ] -> SetPointError( n, xe, e2 );
                        n = grem3[ c ] -> GetN(); grem3[ c ] -> SetPoint( n, xm, R3 ); grem3[ c ] -> SetPointError( n, xe, e3 );
                    }
                }
            }
        }
        // legends and labels in panel 15
        auto lab = [ & ]( TCanvas * cn, const std::string & what, bool split, bool est )
        {
            if( !cn ) return;
            cn -> cd( 15 ); TLatex l; l.SetNDC(); l.SetTextSize( 0.065 ); l.DrawLatex( 0.05, 0.90, status.c_str() );
            l.SetTextSize( 0.055 ); l.DrawLatex( 0.05, 0.81, sysl.c_str() );
            l.DrawLatex( 0.05, 0.73, Form( "%s, anti-k_{t} R = 0.3, p_{T,1} #geq 25 GeV", clname[ c ].c_str() ) );
            l.DrawLatex( 0.05, 0.65, what.c_str() );
            if( !split && !est ) return;
            auto * lg = new TLegend( 0.05, est ? 0.02 : 0.25, 0.98, 0.60 ); lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextSize( 0.055 );
            lg -> AddEntry( gs[ 0 ].all, "exclusive: all pairs", "pe" );
            if( sim && gs[ 0 ].mm ) { lg -> AddEntry( gs[ 0 ].mm, "exclusive: legs = truth lead. + sublead.", "pe" );
                if( split && gs[ 0 ].x3 ) lg -> AddEntry( gs[ 0 ].x3, "exclusive: other truth jet", "pe" );
                lg -> AddEntry( gs[ 0 ].un, "exclusive: truth-unmatched (comb.)", "pe" ); }
            if( est ) { lg -> AddEntry( gs[ 0 ].b1, "(i) incl. fit, scaled", "l" ); lg -> AddEntry( gs[ 0 ].b2, "(ii) closure deck: trend, plateau", "l" ); lg -> AddEntry( gs[ 0 ].b3, sim ? "(iii) nominal: linear trend" : "(iii) nominal as run", "l" ); }
            lg -> Draw(); keep.push_back( lg );
        };
        lab( c_split, "exclusive, truth split", true, false ); lab( c_incl, "inclusive |#Delta#eta| > 0.8, fit", false, false ); lab( c_lines, "exclusive, estimates (zoom)", true, true );
        lab( c_full, "exclusive, full #Delta#phi", false, false ); lab( c_ratio, "truth-unmatched / estimate", false, false ); lab( c_sub, "exclusive after subtraction", false, false );
        if( c_split ) save( c_split, outdir + "/sum_split_" + sfx ); save( c_incl, outdir + "/sum_incl_" + sfx ); save( c_lines, outdir + "/sum_lines_" + sfx );
        save( c_full, outdir + "/sum_full_" + sfx ); if( c_ratio ) save( c_ratio, outdir + "/sum_ratio_" + sfx ); if( c_sub ) save( c_sub, outdir + "/sum_sub_" + sfx );
        for( auto * o : keep ) delete o;
    }
    rtxt.close(); etxt.close();

    // ------------------------------------------------------------------ harmonics vs p_T,2 with the trend
    {
        auto * cn = new TCanvas( "c_flow", "", 1600, 900 ); cn -> Divide( 4, 2, 0, 0 );
        for( int h = 0; h < 2; h++ ) for( int c = 0; c < ncl; c++ )
        {
            cn -> cd( h * 4 + c + 1 ); gPad -> SetLeftMargin( c == 0 ? 0.2 : 0.02 ); gPad -> SetRightMargin( c == 3 ? 0.03 : 0.0 ); gPad -> SetTopMargin( 0.04 ); gPad -> SetBottomMargin( h == 1 ? 0.2 : 0.02 );
            double ytop = h == 0 ? 0.35 : 0.25;
            for( int cc = 0; cc < ncl; cc++ ) { auto * gg = h == 0 ? g2all[ cc ] : g3all[ cc ]; for( int k = 0; k < gg -> GetN(); k++ ) ytop = std::max( ytop, 1.15 * ( gg -> GetY()[ k ] + std::min( gg -> GetEY()[ k ], 0.1 ) ) );
                ytop = std::max( ytop, 1.3 * ( tp[ cc ][ h * 2 ] + tp[ cc ][ h * 2 + 1 ] * std::min( xend, tmax[ cc ][ h ] ) ) ); }
            ytop = std::min( ytop, 0.6 );
            auto * fr = gPad -> DrawFrame( 7, -0.02, xend, ytop ); fr -> SetTitle( h == 0 ? ";p_{T,2} [GeV];v_{22}" : ";p_{T,2} [GeV];v_{33}" );
            const double sz = c == 0 ? 0.06 * 0.8 / 0.98 : 0.06;   // first pad is wider in NDC terms: equal absolute text size
            fr -> GetXaxis() -> SetTitleSize( sz ); fr -> GetXaxis() -> SetLabelSize( sz ); fr -> GetYaxis() -> SetTitleSize( sz ); fr -> GetYaxis() -> SetLabelSize( sz ); fr -> GetYaxis() -> SetTitleOffset( 1.25 ); fr -> GetXaxis() -> SetNdivisions( 505 );
            if( c > 0 ) { fr -> GetYaxis() -> SetLabelSize( 0 ); fr -> GetYaxis() -> SetTitleSize( 0 ); fr -> GetXaxis() -> ChangeLabel( 1, -1, 0 ); }
            if( h == 0 ) { fr -> GetXaxis() -> SetLabelSize( 0 ); fr -> GetXaxis() -> SetTitleSize( 0 ); }
            auto * gsum = h == 0 ? g2all[ c ] : g3all[ c ]; gsum -> SetMarkerStyle( 20 ); gsum -> SetMarkerSize( 1.2 ); gsum -> SetMarkerColor( kBlack ); gsum -> SetLineColor( kBlack ); gsum -> Draw( "PE same" );
            auto * ft = new TF1( Form( "ftrend_%d_%d", h, c ), "[0]+[1]*TMath::Min(x,[2])", 8.4, xend ); ft -> SetParameters( tp[ c ][ h * 2 ], tp[ c ][ h * 2 + 1 ], tmax[ c ][ h ] ); ft -> SetNpx( 400 ); ft -> SetLineColor( kViolet - 1 ); ft -> SetLineWidth( 3 ); ft -> Draw( "same" );
            auto * gn = h == 0 ? g2nom[ c ] : g3nom[ c ]; gn -> SetMarkerStyle( 25 ); gn -> SetMarkerSize( 1.1 ); gn -> SetMarkerColor( kAzure - 3 ); gn -> SetLineColor( kAzure - 3 ); if( gn -> GetN() > 0 ) gn -> Draw( "PE same" );
            auto * fn = new TF1( Form( "fnom_%d_%d", h, c ), "TMath::Min(0.5,TMath::Max(0.,[0]+[1]*x))", 8.4, xend ); fn -> SetParameters( tn[ c ][ h * 2 ], tn[ c ][ h * 2 + 1 ] ); fn -> SetNpx( 400 ); fn -> SetLineColor( kAzure - 3 ); fn -> SetLineStyle( 9 ); fn -> SetLineWidth( 3 ); fn -> Draw( "same" );
            TLatex l; l.SetNDC(); l.SetTextSize( 0.065 ); l.DrawLatex( c == 0 ? 0.24 : 0.07, 0.88, clname[ c ].c_str() );
            if( h == 0 && c == 0 ) { l.SetTextSize( 0.055 ); l.DrawLatex( 0.24, 0.80, status.c_str() ); }
            if( h == 0 && c == 3 )
            {
                auto * lg = new TLegend( 0.05, 0.46, 0.98, 0.84 ); lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextSize( 0.05 );
                lg -> AddEntry( gsum, "inclusive, p_{T,1} #geq 25 GeV summed", "pe" ); lg -> AddEntry( ft, "(ii) trend, held above last point", "l" );
                lg -> AddEntry( g2nom[ c ], "nominal points (single p_{T,2} bins)", "pe" ); lg -> AddEntry( fn, sim ? "(iii) nominal linear trend" : "(iii) nominal trend (config)", "l" ); lg -> Draw();
                l.SetTextSize( 0.05 ); l.DrawLatex( 0.07, 0.38, sysl.c_str() );
            }
        }
        cn -> SaveAs( Form( "%s/flow_%s.pdf", outdir.c_str(), tag.c_str() ) ); cn -> SaveAs( Form( "%s/flow_%s.png", outdir.c_str(), tag.c_str() ) ); delete cn;
    }

    // ------------------------------------------------------------------ remaining combinatoric vs p_T,2 (sim), one point per group
    if( sim )
    {
        auto * cn = new TCanvas( "c_remain", "", 1600, 500 ); cn -> Divide( 4, 1, 0, 0 );
        const double xr = 55;   // groups above ~40 GeV have an empty sideband: their points carry no information
        for( int c = 0; c < ncl; c++ )
        {
            cn -> cd( c + 1 ); gPad -> SetLeftMargin( c == 0 ? 0.2 : 0.02 ); gPad -> SetRightMargin( c == 3 ? 0.03 : 0.0 ); gPad -> SetTopMargin( 0.05 ); gPad -> SetBottomMargin( 0.18 );
            auto * fr = gPad -> DrawFrame( 7, -0.8, xr, 1.6 ); fr -> SetTitle( ";p_{T,2} [GeV];(true comb. - estimate) / true comb." );   // top kept free for the labels; true comb. = truth-unmatched, #Delta#phi > 7#pi/8
            const double sz = c == 0 ? 0.06 * 0.8 / 0.98 : 0.06;
            fr -> GetXaxis() -> SetTitleSize( sz ); fr -> GetXaxis() -> SetLabelSize( sz ); fr -> GetYaxis() -> SetTitleSize( sz ); fr -> GetYaxis() -> SetLabelSize( sz ); fr -> GetYaxis() -> SetTitleOffset( 1.25 ); fr -> GetXaxis() -> SetNdivisions( 505 );
            if( c > 0 ) { fr -> GetYaxis() -> SetLabelSize( 0 ); fr -> GetYaxis() -> SetTitleSize( 0 ); fr -> GetXaxis() -> ChangeLabel( 1, -1, 0 ); }
            auto * ln = new TLine( 7, 0, xr, 0 ); ln -> SetLineStyle( 2 ); ln -> SetLineColor( kGray + 2 ); ln -> Draw();
            // summed p_T,2 >= 8.4 GeV: band (stat.) and line per estimate
            for( int e = 0; e < 3; e++ )
            {
                const int col = e == 0 ? kGreen + 3 : e == 1 ? kViolet - 1 : kAzure - 3; const double R = rall[ c ][ 2 * e ], dR = rall[ c ][ 2 * e + 1 ];
                auto * bx = new TBox( 7, R - dR, xr, R + dR ); bx -> SetFillColorAlpha( col, 0.15 ); bx -> SetLineWidth( 0 ); bx -> Draw();
                auto * lr = new TLine( 7, R, xr, R ); lr -> SetLineColor( col ); lr -> SetLineWidth( 2 ); lr -> SetLineStyle( e == 0 ? 2 : e == 1 ? 1 : 9 ); lr -> Draw();
            }
            grem1[ c ] -> SetMarkerStyle( 24 ); grem1[ c ] -> SetMarkerColor( kGreen + 3 ); grem1[ c ] -> SetLineColor( kGreen + 3 ); grem1[ c ] -> Draw( "PE same" );
            grem2[ c ] -> SetMarkerStyle( 20 ); grem2[ c ] -> SetMarkerColor( kViolet - 1 ); grem2[ c ] -> SetLineColor( kViolet - 1 ); grem2[ c ] -> Draw( "PE same" );
            grem3[ c ] -> SetMarkerStyle( 25 ); grem3[ c ] -> SetMarkerColor( kAzure - 3 ); grem3[ c ] -> SetLineColor( kAzure - 3 ); grem3[ c ] -> Draw( "PE same" );
            TLatex l; l.SetNDC(); l.SetTextSize( 0.065 ); l.DrawLatex( c == 0 ? 0.24 : 0.07, 0.87, clname[ c ].c_str() );
            if( c == 0 ) { l.SetTextSize( 0.055 ); l.DrawLatex( 0.24, 0.80, status.c_str() ); l.DrawLatex( 0.24, 0.73, "p_{T,1} #geq 25 GeV summed" ); }
            if( c == 1 ) { l.SetTextSize( 0.055 ); l.DrawLatex( 0.07, 0.80, sysl.c_str() ); l.DrawLatex( 0.07, 0.73, "#Delta#phi > 7#pi/8, true comb. = truth-unmatched" ); }
            if( c == 0 )   // lower part of 0-10 %: empty there (points stay near 0)
            {
                auto * lg = new TLegend( 0.24, 0.21, 0.97, 0.48 ); lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextSize( 0.05 );
                lg -> AddEntry( grem1[ c ], "(i) incl. fit, scaled", "pe" ); lg -> AddEntry( grem2[ c ], "(ii) closure deck", "pe" ); lg -> AddEntry( grem3[ c ], "(iii) nominal", "pe" );
                auto * ll = new TLine(); ll -> SetLineColor( kGray + 2 ); ll -> SetLineWidth( 2 ); lg -> AddEntry( ll, "line: all p_{T,2} #geq 8.4 GeV", "l" ); lg -> Draw();
            }
        }
        cn -> SaveAs( Form( "%s/remain_%s.pdf", outdir.c_str(), tag.c_str() ) ); cn -> SaveAs( Form( "%s/remain_%s.png", outdir.c_str(), tag.c_str() ) ); delete cn;
        // summary: closure per class, summed p_T,1 >= 25 GeV and p_T,2 >= 8.4 GeV
        auto * cs = new TCanvas( "c_remain_summary", "", 500, 500 ); cs -> SetLeftMargin( 0.19 );
        auto * hf = new TH1D( "h_remain_frame", ";;(true comb. - estimate) / true comb.", 4, 0, 4 );
        for( int c = 0; c < ncl; c++ ) hf -> GetXaxis() -> SetBinLabel( c + 1, clname[ c ].c_str() );
        hf -> SetMinimum( -0.6 ); hf -> SetMaximum( 1.0 ); hf -> GetXaxis() -> SetLabelSize( 0.06 ); hf -> GetYaxis() -> SetTitleSize( 0.045 ); hf -> GetYaxis() -> SetTitleOffset( 1.7 ); hf -> Draw( "AXIS" );
        auto * l0 = new TLine( 0, 0, 4, 0 ); l0 -> SetLineStyle( 2 ); l0 -> SetLineColor( kGray + 2 ); l0 -> Draw();
        auto * gs1 = new TGraphErrors(), * gs2 = new TGraphErrors(), * gs3 = new TGraphErrors();
        for( int c = 0; c < ncl; c++ ) { gs1 -> SetPoint( c, c + 0.3, rall[ c ][ 0 ] ); gs1 -> SetPointError( c, 0, rall[ c ][ 1 ] ); gs2 -> SetPoint( c, c + 0.5, rall[ c ][ 2 ] ); gs2 -> SetPointError( c, 0, rall[ c ][ 3 ] ); gs3 -> SetPoint( c, c + 0.7, rall[ c ][ 4 ] ); gs3 -> SetPointError( c, 0, rall[ c ][ 5 ] ); }
        gs1 -> SetMarkerStyle( 24 ); gs1 -> SetMarkerColor( kGreen + 3 ); gs1 -> SetLineColor( kGreen + 3 ); gs1 -> Draw( "PE same" );
        gs2 -> SetMarkerStyle( 20 ); gs2 -> SetMarkerColor( kViolet - 1 ); gs2 -> SetLineColor( kViolet - 1 ); gs2 -> Draw( "PE same" );
        gs3 -> SetMarkerStyle( 25 ); gs3 -> SetMarkerColor( kAzure - 3 ); gs3 -> SetLineColor( kAzure - 3 ); gs3 -> Draw( "PE same" );
        TLatex ls; ls.SetNDC(); ls.SetTextSize( 0.045 ); ls.DrawLatex( 0.23, 0.88, status.c_str() ); ls.SetTextSize( 0.037 );
        ls.DrawLatex( 0.23, 0.83, sysl.c_str() ); ls.DrawLatex( 0.23, 0.78, "anti-k_{t} R = 0.3, p_{T,1} #geq 25 GeV, p_{T,2} #geq 8.4 GeV" ); ls.DrawLatex( 0.23, 0.73, "#Delta#phi > 7#pi/8, true comb. = truth-unmatched" );
        auto * lgs = new TLegend( 0.23, 0.55, 0.80, 0.71 ); lgs -> SetBorderSize( 0 ); lgs -> SetFillStyle( 0 ); lgs -> SetTextSize( 0.037 );
        lgs -> AddEntry( gs1, "(i) incl. fit, scaled", "pe" ); lgs -> AddEntry( gs2, "(ii) closure deck: trend, plateau", "pe" ); lgs -> AddEntry( gs3, "(iii) nominal: linear trend", "pe" ); lgs -> Draw();
        cs -> RedrawAxis();
        cs -> SaveAs( Form( "%s/remain_summary_%s.pdf", outdir.c_str(), tag.c_str() ) ); cs -> SaveAs( Form( "%s/remain_summary_%s.png", outdir.c_str(), tag.c_str() ) ); delete cs;
    }
    std::cout << "Done " << tag << std::endl;
    return 0;
}

#endif
