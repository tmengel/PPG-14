// proj_correction_v4.C: proj_correction_v3.C with the statistical uncertainty of the CORRECTED result taken from the toys of
// proj_correction_stat_v1.C (<statdir>/proj_correction_stat_{c0,c1,c2,c3,pp}.root): the same data and response toys are passed
// through the projection and the three finer unfoldings, so the uncertainty of the correction and its correlation with the
// projection are included. Per x_J bin: relative error of h_xj_after; <x_J>: RMS of the toy means (mean_stat_after), which keeps
// the correlations between the x_J bins (the stored value of the uncorrected result assumes uncorrelated bins and is smaller).
// "Before" keeps the stored uncertainties. Without <statdir> the macro is v3 (stored bars scaled by the correction).
// Text of v3: proj_correction_v2.C plus the export of the corrected result in the formats of the final result files, so
// that the result, note and paper figure macros run on it unchanged: <outdir>/unfold_sys_v3_projcorr.root (objects of
// unfold_sys_v3.root) and <outdir>/pp_final_hists_aajes_projcorr.root (objects of pp_final_hists_aajes.root).
// Text of v2: projection correction in the form of the PPG-08 analysis (see proj_correction_v1.C) with one correction PER
// RESULT: the nominal, every systematic variation and the result without the prior update of Au+Au, and the five p+p runs, are each
// corrected with their own correction (their own data and response unfolded on the 2 times and 3 times finer truth grid and in
// direct x_J cells; correction = mean of the three ratios to that result's projection, RMS = spread, low-x_J bins merged as in v1).
// The systematic uncertainties are then built again from the corrected results with the rules of the final recipe:
//   Au+Au  (unfold_sys_v3.C) JES, JER = mean of the per-side envelopes of the two runs; comb = shape max(NSB, NR20, NR04) (+) level
//          mean(Up, Down) (+) v22 mean (+) v33 mean; prior update = |PRIMER2_nominal / nominal - 1|; total in quadrature; the same
//          rules on the <x_J> shifts (bin centres over 0.28-1).
//   p+p    (note_pp_compare_aajes_v2.C) per side, JER envelope (+) JES envelope.
// "Before" is the final result as stored (<sysfile>, <ppfile>); the rules applied to the uncorrected projections of the same files
// are compared with the stored tables as a check (printed). The RMS of the three methods of the nominal is given as the projection
// uncertainty next to the total; it is NOT part of the recipe and is not added to the boxes.
//   inputs   <projdir>/<x2|x3|direct>/vars/<finebin|direct>_cent<c>_<result>.root      (condor/analysis/proj_correction_v3.sh)
//            <projdir>/pp/<x2|x3|direct>/vars/<finebin|direct>_cent0_<variant>.root   (condor/analysis/proj_correction_pp_v1.sh)
//            histograms h_xj_fine | h_xj_direct and h_xj_nom (unit sum over x_J 0.28-1, truth pT1 30-43.2 GeV)
//            <sysfile> = sys/unfold_sys_v3.root of the nominal run; <ppfile> = pp_final_hists_aajes.root of note_pp_compare_aajes_v2.C
// Outputs <outdir>/proj_correction_v4.{root,txt} and corrections_per_result.pdf, xj_before_after.pdf, sys_before_after.pdf,
//         mean_xj_before_after.pdf, xj_aa_vs_pp_before_after.pdf
//   root -l -b -q 'proj_correction_v4.C("<projdir>","<sysfile>","<ppfile>","<outdir>","<statdir>",0.10,0.6,0.0007)'
#ifndef _PROJ_CORRECTION_V4_C_
#define _PROJ_CORRECTION_V4_C_

#include <sPhenixStyle.C>

#include <TCanvas.h>
#include <TFile.h>
#include <TGraphAsymmErrors.h>
#include <TH1D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TParameter.h>
#include <TSystem.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <string>
#include <vector>

int proj_correction_v4( const std::string & projdir = "", const std::string & sysfile = "", const std::string & ppfile = "", const std::string & outdir = "plots/proj_correction_v4",
                        const std::string & statdir = "", const double threshold = 0.10, const double cap = 0.6, const double pp_mean_stat = 0.0007 )
{
    SetsPhenixStyle();
    const int k_nx = 7, k_first = 9, k_nm = 3, k_ns = 5, k_nq = 5;   // x_J bins 0.28-1 = bins 9-15 of the 15-bin axis; systems = 4 classes + p+p
    const double xe[k_nx + 1] = { 0.28, 0.336, 0.403, 0.483, 0.579, 0.695, 0.834, 1.0 };
    const char * sl[k_ns] = { "Au+Au #sqrt{s_{NN}} = 200 GeV, 0-10 %", "Au+Au #sqrt{s_{NN}} = 200 GeV, 10-30 %", "Au+Au #sqrt{s_{NN}} = 200 GeV, 30-50 %", "Au+Au #sqrt{s_{NN}} = 200 GeV, 50-90 %", "p+p #sqrt{s} = 200 GeV" };
    const char * st[k_ns] = { "Au+Au 0-10 %", "Au+Au 10-30 %", "Au+Au 30-50 %", "Au+Au 50-90 %", "p+p" };
    const char * mname[k_nm] = { "x2", "x3", "direct" };
    const std::vector< std::string > aa = { "nominal", "posJES", "negJES", "posJER", "negJER", "COMBNSB", "COMBNR20", "COMBNR04", "COMBLVLUp", "COMBLVLDown", "COMBFIT2Up", "COMBFIT2Dn", "COMBFIT3Up", "COMBFIT3Dn", "PRIMER2_nominal" };
    const std::vector< std::string > pp = { "nominal", "jesup", "jesdown", "jerup", "jerdown" };
    const char * qn[k_nq] = { "jes", "jer", "comb", "prior_update", "tot" }, * ql[k_nq] = { "JES", "JER", "combinatoric", "prior update", "total" };
    const int qcol[k_nq] = { kRed + 1, kAzure + 2, kGreen + 3, kViolet - 1, kBlack };
    gSystem -> Exec( Form( "mkdir -p %s", outdir.c_str() ) );
    auto * f_sys = TFile::Open( sysfile.c_str() ); auto * f_pp = TFile::Open( ppfile.c_str() );
    if ( !f_sys || f_sys -> IsZombie() || !f_pp || f_pp -> IsZombie() ) { std::cerr << "ERROR: cannot open " << sysfile << " or " << ppfile << std::endl; return 1; }
    auto * f_out = TFile::Open( ( outdir + "/proj_correction_v4.root" ).c_str(), "RECREATE" );
    if ( !f_out || f_out -> IsZombie() ) { std::cerr << "ERROR: cannot write into " << outdir << std::endl; return 1; }
    std::ofstream txt( outdir + "/proj_correction_v4.txt" );
    txt << "# proj_correction_v4.C: " << projdir << "; " << sysfile << "; " << ppfile << "; stat " << ( statdir.empty() ? "stored, scaled" : statdir ) << "; merge threshold " << threshold << ", cap " << cap << "\n" << std::fixed;

    struct Res { bool ok { false }; int nmerge { 0 }; std::vector< double > corr, rms, before, after; };
    auto mean = [&]( const std::vector< double > & v ) { double s = 0, sx = 0; for ( int b = 0; b < k_nx; ++b ) { const double w = v[b] * ( xe[b + 1] - xe[b] ); s += w; sx += w * 0.5 * ( xe[b] + xe[b + 1] ); } return s > 0 ? sx / s : -1.0; };
    // one result: its three unfoldings, its correction (mean, RMS, merging as proj_correction_v1.C), its x_J before and after (unit area)
    auto load = [&]( const std::string & base, const int c, const std::string & name ) -> Res
    {
        Res r; TH1D * h_m[k_nm] = { nullptr, nullptr, nullptr }; TH1D * h_nom = nullptr;
        for ( int m = 0; m < k_nm; ++m )
        {
            const bool direct = ( m == 2 ); const std::string fn = Form( "%s/%s/vars/%s_cent%d_%s.root", base.c_str(), mname[m], direct ? "direct" : "finebin", c, name.c_str() );
            if ( gSystem -> AccessPathName( fn.c_str() ) ) { std::cout << "WARNING: missing " << fn << std::endl; return r; }
            auto * f = TFile::Open( fn.c_str() ); if ( !f || f -> IsZombie() ) { std::cout << "WARNING: cannot open " << fn << std::endl; return r; }
            h_m[m] = (TH1D *) f -> Get( direct ? "h_xj_direct" : "h_xj_fine" ); auto * hn = (TH1D *) f -> Get( "h_xj_nom" );
            if ( !h_m[m] || !hn ) { std::cout << "WARNING: histograms missing in " << fn << std::endl; return r; }
            if ( !h_nom ) h_nom = hn;
            for ( int b = 0; b < k_nx; ++b )
            {
                if ( std::fabs( hn -> GetBinLowEdge( k_first + b ) - xe[b] ) > 2e-3 ) { std::cout << "WARNING: x_J edges of " << fn << " differ" << std::endl; return r; }
                if ( std::fabs( hn -> GetBinContent( k_first + b ) - h_nom -> GetBinContent( k_first + b ) ) > 1e-6 ) { std::cout << "WARNING: the projection in " << fn << " differs between the methods" << std::endl; return r; }
            }
        }
        auto evaluate = [&]( const std::vector< int > & set, double & mn, double & rr )
        {
            double nc = 0; for ( const int b : set ) nc += h_nom -> GetBinContent( k_first + b );
            double rat[k_nm]; mn = 0; for ( int m = 0; m < k_nm; ++m ) { double n = 0; for ( const int b : set ) n += h_m[m] -> GetBinContent( k_first + b ); rat[m] = nc > 0 ? n / nc : 0; mn += rat[m] / k_nm; }
            double var = 0; for ( int m = 0; m < k_nm; ++m ) var += ( rat[m] - mn ) * ( rat[m] - mn ); rr = std::sqrt( var / k_nm );
        };
        r.corr.assign( k_nx, 0 ); r.rms.assign( k_nx, 0 ); r.before.assign( k_nx, 0 ); r.after.assign( k_nx, 0 );
        int kbad = -1, last = -1;
        for ( int b = 0; b < k_nx; ++b ) { evaluate( { b }, r.corr[b], r.rms[b] ); if ( 0.5 * ( xe[b] + xe[b + 1] ) < cap ) { last = b; if ( r.rms[b] > threshold ) kbad = b; } }
        if ( kbad >= 0 )
        {
            r.nmerge = last + 1; double mn, rr;
            for ( int j = std::max( kbad, 1 ); j <= last; ++j ) { std::vector< int > set; for ( int b = 0; b <= j; ++b ) set.push_back( b ); evaluate( set, mn, rr ); if ( rr <= threshold ) { r.nmerge = j + 1; break; } }
            std::vector< int > set; for ( int b = 0; b < r.nmerge; ++b ) set.push_back( b ); evaluate( set, mn, rr ); for ( int b = 0; b < r.nmerge; ++b ) { r.corr[b] = mn; r.rms[b] = rr; }
        }
        double a0 = 0, a1 = 0;
        for ( int b = 0; b < k_nx; ++b ) { const double w = xe[b + 1] - xe[b]; r.before[b] = h_nom -> GetBinContent( k_first + b ) / w; r.after[b] = r.before[b] * r.corr[b]; a0 += r.before[b] * w; a1 += r.after[b] * w; }
        for ( int b = 0; b < k_nx; ++b ) { r.before[b] /= a0; r.after[b] /= a1; }
        r.ok = true; return r;
    };

    // per system: values, statistical errors, systematic boxes (low, high) before and after; components in % (jes, jer, comb, prior update, total)
    std::vector< double > y0[k_ns], s0[k_ns], lo0[k_ns], hi0[k_ns], y1[k_ns], s1[k_ns], lo1[k_ns], hi1[k_ns], pj[k_ns], q0[k_ns][k_nq], q1[k_ns][k_nq];
    double mqa[k_ns][k_nq]; double m0[k_ns], m1[k_ns], mst[k_ns], msa[k_ns], mlo0[k_ns], mhi0[k_ns], mlo1[k_ns], mhi1[k_ns], mpj[k_ns]; bool have[k_ns]; std::map< std::string, Res > all[k_ns];
    for ( int s = 0; s < k_ns; ++s )
    {
        const bool is_pp = ( s == 4 ); const auto & names = is_pp ? pp : aa; have[s] = true;
        for ( const auto & n : names ) { all[s][n] = load( is_pp ? projdir + "/pp" : projdir, is_pp ? 0 : s, n ); if ( !all[s][n].ok ) have[s] = false; }
        if ( !have[s] ) { std::cout << "WARNING: " << st[s] << " incomplete, left out" << std::endl; txt << st[s] << ": inputs missing, left out\n"; continue; }
        auto & R = all[s]; const Res & nom = R["nominal"];
        for ( auto * v : { &y0[s], &s0[s], &lo0[s], &hi0[s], &y1[s], &s1[s], &lo1[s], &hi1[s], &pj[s] } ) v -> assign( k_nx, 0 );
        for ( int q = 0; q < k_nq; ++q ) { q0[s][q].assign( k_nx, 0 ); q1[s][q].assign( k_nx, 0 ); }
        // the rules: per bin (relative, %) and on <x_J> (absolute); after = true takes the corrected results
        double mq[2][k_nq], mside[2][2];   // [before, after][component], p+p: [before, after][low, high]
        auto rules = [&]( const bool after, std::vector< double > * q, std::vector< double > & lo, std::vector< double > & hi, const std::vector< double > & y )
        {
            auto v = [&]( const std::string & n ) -> const std::vector< double > & { return after ? R[n].after : R[n].before; };
            auto env = []( const double a, const double b, double & up, double & dn ) { up = std::max( { 0.0, a, b } ); dn = std::max( { 0.0, -a, -b } ); };
            const int ia = after ? 1 : 0; const double mm = mean( v( "nominal" ) );
            auto dm = [&]( const std::string & n ) { return mean( v( n ) ) - mm; };
            for ( int b = 0; b < k_nx; ++b )
            {
                auto d = [&]( const std::string & n ) { return v( "nominal" )[b] > 0 ? 100.0 * ( v( n )[b] / v( "nominal" )[b] - 1.0 ) : 0.0; };
                double up, dn;
                if ( is_pp )
                {
                    double ju, jd, ru, rd; env( d( "jesup" ), d( "jesdown" ), ju, jd ); env( d( "jerup" ), d( "jerdown" ), ru, rd );
                    q[0][b] = std::max( std::fabs( d( "jesup" ) ), std::fabs( d( "jesdown" ) ) ); q[1][b] = std::max( std::fabs( d( "jerup" ) ), std::fabs( d( "jerdown" ) ) ); q[4][b] = std::hypot( q[0][b], q[1][b] );
                    hi[b] = y[b] * std::hypot( ju, ru ) / 100; lo[b] = y[b] * std::hypot( jd, rd ) / 100;
                    continue;
                }
                env( d( "posJES" ), d( "negJES" ), up, dn ); q[0][b] = 0.5 * ( up + dn );
                env( d( "posJER" ), d( "negJER" ), up, dn ); q[1][b] = 0.5 * ( up + dn );
                const double sh = std::max( { std::fabs( d( "COMBNSB" ) ), std::fabs( d( "COMBNR20" ) ), std::fabs( d( "COMBNR04" ) ) } ), lv = 0.5 * ( std::fabs( d( "COMBLVLUp" ) ) + std::fabs( d( "COMBLVLDown" ) ) );
                const double f2 = 0.5 * ( std::fabs( d( "COMBFIT2Up" ) ) + std::fabs( d( "COMBFIT2Dn" ) ) ), f3 = 0.5 * ( std::fabs( d( "COMBFIT3Up" ) ) + std::fabs( d( "COMBFIT3Dn" ) ) );
                q[2][b] = std::sqrt( sh * sh + lv * lv + f2 * f2 + f3 * f3 ); q[3][b] = std::fabs( d( "PRIMER2_nominal" ) );
                q[4][b] = std::sqrt( q[0][b] * q[0][b] + q[1][b] * q[1][b] + q[2][b] * q[2][b] + q[3][b] * q[3][b] );
                lo[b] = hi[b] = y[b] * q[4][b] / 100;
            }
            double up, dn;
            if ( is_pp )
            {
                double ju, jd, ru, rd; env( dm( "jesup" ), dm( "jesdown" ), ju, jd ); env( dm( "jerup" ), dm( "jerdown" ), ru, rd );
                mq[ia][0] = std::max( ju, jd ); mq[ia][1] = std::max( ru, rd ); mq[ia][2] = mq[ia][3] = 0; mq[ia][4] = std::hypot( mq[ia][0], mq[ia][1] );
                mside[ia][0] = std::hypot( jd, rd ); mside[ia][1] = std::hypot( ju, ru ); return;
            }
            env( dm( "posJES" ), dm( "negJES" ), up, dn ); mq[ia][0] = 0.5 * ( up + dn ); env( dm( "posJER" ), dm( "negJER" ), up, dn ); mq[ia][1] = 0.5 * ( up + dn );
            const double sh = std::max( { std::fabs( dm( "COMBNSB" ) ), std::fabs( dm( "COMBNR20" ) ), std::fabs( dm( "COMBNR04" ) ) } ), lv = 0.5 * ( std::fabs( dm( "COMBLVLUp" ) ) + std::fabs( dm( "COMBLVLDown" ) ) );
            const double f2 = 0.5 * ( std::fabs( dm( "COMBFIT2Up" ) ) + std::fabs( dm( "COMBFIT2Dn" ) ) ), f3 = 0.5 * ( std::fabs( dm( "COMBFIT3Up" ) ) + std::fabs( dm( "COMBFIT3Dn" ) ) );
            mq[ia][2] = std::sqrt( sh * sh + lv * lv + f2 * f2 + f3 * f3 ); mq[ia][3] = std::fabs( dm( "PRIMER2_nominal" ) );
            mq[ia][4] = std::sqrt( mq[ia][0] * mq[ia][0] + mq[ia][1] * mq[ia][1] + mq[ia][2] * mq[ia][2] + mq[ia][3] * mq[ia][3] ); mside[ia][0] = mside[ia][1] = mq[ia][4];
        };
        // ---- before: the stored final result; the rules on the uncorrected projections as a check against it
        TH1D * h_x = nullptr; TGraphAsymmErrors * g_sy = nullptr;
        if ( is_pp ) { h_x = (TH1D *) f_pp -> Get( "h_final_xj_pp_unfold_range_1_iter_1" ); g_sy = (TGraphAsymmErrors *) f_pp -> Get( "g_final_xj_pp_systematics_range_1_iter_1" ); }
        else { h_x = (TH1D *) f_sys -> Get( Form( "h_xj_cent%d", s ) ); g_sy = (TGraphAsymmErrors *) f_sys -> Get( Form( "g_sys_cent%d", s ) ); }
        if ( !h_x || !g_sy || h_x -> GetNbinsX() != k_nx || g_sy -> GetN() != k_nx ) { std::cerr << "ERROR: stored result of " << st[s] << " missing" << std::endl; return 1; }
        std::vector< double > clo( k_nx ), chi( k_nx ), cq[k_nq]; for ( int q = 0; q < k_nq; ++q ) cq[q].assign( k_nx, 0 );
        double dy = 0, dsys = 0;
        for ( int b = 0; b < k_nx; ++b ) { y0[s][b] = h_x -> GetBinContent( b + 1 ); s0[s][b] = h_x -> GetBinError( b + 1 ); lo0[s][b] = g_sy -> GetEYlow()[b]; hi0[s][b] = g_sy -> GetEYhigh()[b]; dy = std::max( dy, std::fabs( nom.before[b] / y0[s][b] - 1 ) ); }
        rules( false, cq, clo, chi, y0[s] );
        for ( int b = 0; b < k_nx; ++b ) dsys = std::max( dsys, 100 * std::max( std::fabs( clo[b] - lo0[s][b] ), std::fabs( chi[b] - hi0[s][b] ) ) / y0[s][b] );
        for ( int q = 0; q < k_nq; ++q )
        {
            auto * h = is_pp ? nullptr : (TH1D *) f_sys -> Get( Form( "h_rel_%s_cent%d", qn[q], s ) );
            for ( int b = 0; b < k_nx; ++b ) q0[s][q][b] = h ? h -> GetBinContent( b + 1 ) : cq[q][b];
        }
        std::cout << st[s] << ": check of the inputs against the stored result: max |x_J / stored - 1| = " << dy << ", max |systematic - stored| = " << dsys << " % of the bin" << std::endl;
        txt << std::setprecision( 4 ) << "\n" << st[s] << "\n  check against the stored result: max |x_J / stored - 1| = " << dy << ", max |total systematic - stored| = " << dsys << " % of the bin\n";
        // ---- after: every result with its own correction, the rules again
        double area = 0; for ( int b = 0; b < k_nx; ++b ) { y1[s][b] = y0[s][b] * nom.corr[b]; area += y1[s][b] * ( xe[b + 1] - xe[b] ); }
        std::vector< double > yup( k_nx ), ydn( k_nx );
        for ( int b = 0; b < k_nx; ++b ) { y1[s][b] /= area; s1[s][b] = s0[s][b] * nom.corr[b] / area; pj[s][b] = 100 * nom.rms[b] / nom.corr[b]; yup[b] = y0[s][b] * ( nom.corr[b] + nom.rms[b] ); ydn[b] = y0[s][b] * ( nom.corr[b] - nom.rms[b] ); }
        rules( true, q1[s], lo1[s], hi1[s], y1[s] );
        for ( int q = 0; q < k_nq; ++q ) mqa[s][q] = mq[1][q];
        m0[s] = mean( y0[s] ); m1[s] = mean( y1[s] ); mpj[s] = 0.5 * std::fabs( mean( yup ) - mean( ydn ) );
        auto * p_st = is_pp ? nullptr : (TParameter< double > *) f_sys -> Get( Form( "mean_stat_cent%d", s ) ); auto * p_sy = is_pp ? nullptr : (TParameter< double > *) f_sys -> Get( Form( "mean_sys_cent%d", s ) );
        mst[s] = p_st ? p_st -> GetVal() : pp_mean_stat; msa[s] = mst[s];
        if ( !statdir.empty() )
        {
            auto * f_st = TFile::Open( Form( "%s/proj_correction_stat_%s.root", statdir.c_str(), is_pp ? "pp" : Form( "c%d", s ) ) );
            if ( !f_st || f_st -> IsZombie() ) { std::cout << "ERROR: no toy file for " << st[s] << " in " << statdir << std::endl; return 1; }
            auto * h_st = (TH1 *) f_st -> Get( "h_xj_after" ); auto * p_ms = (TParameter< double > *) f_st -> Get( "mean_stat_after" );
            if ( !h_st || !p_ms || h_st -> GetNbinsX() != k_nx ) { std::cout << "ERROR: h_xj_after / mean_stat_after missing in the toy file of " << st[s] << std::endl; return 1; }
            for ( int b = 0; b < k_nx; ++b ) s1[s][b] = h_st -> GetBinContent( b + 1 ) > 0 ? y1[s][b] * h_st -> GetBinError( b + 1 ) / h_st -> GetBinContent( b + 1 ) : 0.0;
            msa[s] = p_ms -> GetVal();
            f_st -> Close();
        }
        mlo0[s] = p_sy ? p_sy -> GetVal() : mside[0][0]; mhi0[s] = p_sy ? p_sy -> GetVal() : mside[0][1]; mlo1[s] = mside[1][0]; mhi1[s] = mside[1][1];
        // ---- text
        txt << "  corrections (mean of x2, x3, direct over that result's projection); RMS of the three for the nominal; merged below x_J\n  result            ";
        for ( int b = 0; b < k_nx; ++b ) txt << std::setprecision( 3 ) << " " << xe[b] << "-" << xe[b + 1]; txt << "  merged  <x_J> before  after\n";
        for ( const auto & n : names )
        {
            txt << "  " << std::left << std::setw( 18 ) << n << std::right << std::setprecision( 4 ); for ( int b = 0; b < k_nx; ++b ) txt << "  " << std::setw( 10 ) << R[n].corr[b];
            txt << "  " << std::setprecision( 3 ) << ( R[n].nmerge > 0 ? xe[R[n].nmerge] : 0.0 ) << "   " << std::setprecision( 4 ) << mean( R[n].before ) << "  " << mean( R[n].after ) << "\n";
        }
        txt << "  " << std::left << std::setw( 18 ) << "RMS (nominal)" << std::right; for ( int b = 0; b < k_nx; ++b ) txt << "  " << std::setw( 10 ) << nom.rms[b]; txt << "\n";
        txt << "  x_J bin       x_J before  after  stat after | relative uncertainties in %, before -> after: JES, JER, comb, prior update, total | projection RMS (not in the total)\n";
        for ( int b = 0; b < k_nx; ++b )
        {
            txt << "  " << std::setprecision( 3 ) << xe[b] << "-" << xe[b + 1] << "   " << std::setprecision( 4 ) << y0[s][b] << "      " << y1[s][b] << "  " << s1[s][b] << " |" << std::setprecision( 1 );
            for ( int q = 0; q < k_nq; ++q ) txt << "  " << std::setw( 5 ) << q0[s][q][b] << " -> " << std::setw( 5 ) << q1[s][q][b];
            txt << " | " << pj[s][b] << "\n";
        }
        txt << std::setprecision( 4 ) << "  <x_J> before " << m0[s] << " +- " << mst[s] << " (stat) +" << mhi0[s] << " -" << mlo0[s] << " (sys) | after " << m1[s] << " +- " << msa[s] << " (stat) +" << mhi1[s] << " -" << mlo1[s]
            << " (sys) | shift " << std::showpos << m1[s] - m0[s] << std::noshowpos << " | projection RMS on <x_J> " << mpj[s] << "\n";
        txt << "  <x_J> components (rules on the projections of these files) before -> after:";
        for ( int q = 0; q < k_nq; ++q ) txt << "  " << ql[q] << " " << mq[0][q] << " -> " << mq[1][q];
        txt << "\n";
        std::cout << std::fixed << std::setprecision( 4 ) << st[s] << ": <x_J> " << m0[s] << " +- " << mst[s] << " +" << mhi0[s] << " -" << mlo0[s] << "  ->  " << m1[s] << " +- " << msa[s] << " +" << mhi1[s] << " -" << mlo1[s]
                  << "  (recomputed before: sys " << mq[0][4] << "; projection RMS " << mpj[s] << ")" << std::endl;
        f_out -> cd();
        const std::string tag = is_pp ? "pp" : Form( "cent%d", s );
        for ( const char * w : { "before", "after" } )
        {
            const bool a = ( std::string( w ) == "after" );
            auto * h = new TH1D( Form( "h_xj_%s_%s", w, tag.c_str() ), ";x_{J};(1/N) dN/dx_{J}", k_nx, xe ); auto * g = new TGraphAsymmErrors( k_nx ); g -> SetName( Form( "g_sys_%s_%s", w, tag.c_str() ) );
            for ( int b = 0; b < k_nx; ++b )
            {
                const double x = 0.5 * ( xe[b] + xe[b + 1] ), ex = 0.5 * ( xe[b + 1] - xe[b] ), y = a ? y1[s][b] : y0[s][b];
                h -> SetBinContent( b + 1, y ); h -> SetBinError( b + 1, a ? s1[s][b] : s0[s][b] ); g -> SetPoint( b, x, y ); g -> SetPointError( b, ex, ex, a ? lo1[s][b] : lo0[s][b], a ? hi1[s][b] : hi0[s][b] );
            }
            g -> Write();
            for ( int q = 0; q < k_nq; ++q ) { auto * hq = new TH1D( Form( "h_rel_%s_%s_%s", qn[q], w, tag.c_str() ), ";x_{J};relative uncertainty [%]", k_nx, xe ); for ( int b = 0; b < k_nx; ++b ) hq -> SetBinContent( b + 1, a ? q1[s][q][b] : q0[s][q][b] ); }
            TParameter< double >( Form( "mean_%s_%s", w, tag.c_str() ), a ? m1[s] : m0[s] ).Write(); TParameter< double >( Form( "mean_sys_low_%s_%s", w, tag.c_str() ), a ? mlo1[s] : mlo0[s] ).Write();
            TParameter< double >( Form( "mean_sys_high_%s_%s", w, tag.c_str() ), a ? mhi1[s] : mhi0[s] ).Write();
        }
        TParameter< double >( Form( "mean_stat_%s", tag.c_str() ), mst[s] ).Write(); TParameter< double >( Form( "mean_stat_after_%s", tag.c_str() ), msa[s] ).Write(); TParameter< double >( Form( "mean_proj_rms_%s", tag.c_str() ), mpj[s] ).Write();
        for ( const auto & n : names ) { auto * h = new TH1D( Form( "h_corr_%s_%s", n.c_str(), tag.c_str() ), ";x_{J};projection correction (error = RMS of the methods)", k_nx, xe ); for ( int b = 0; b < k_nx; ++b ) { h -> SetBinContent( b + 1, R[n].corr[b] ); h -> SetBinError( b + 1, R[n].rms[b] ); } }
    }
    txt.close();

    // ---------------------------------------------------------------- figures
    auto label = [&]( const int s, const double x, const double y, const double sz, const bool jets )
    {
        TLatex l; l.SetNDC(); l.SetTextFont( 42 ); l.SetTextSize( sz );
        l.DrawLatex( x, y, "#it{#bf{sPHENIX}} Internal" ); l.DrawLatex( x, y - 1.25 * sz, sl[s] );
        if ( jets ) { l.DrawLatex( x, y - 2.5 * sz, "anti-k_{t} R = 0.3" ); l.DrawLatex( x, y - 3.75 * sz, "30 < p_{T,1} < 43.2 GeV" ); }
    };
    auto graph = [&]( const std::vector< double > & y, const std::vector< double > & lo, const std::vector< double > & hi, const double shift = 0.0 )
    {
        auto * g = new TGraphAsymmErrors( k_nx );
        for ( int b = 0; b < k_nx; ++b ) { const double x = 0.5 * ( xe[b] + xe[b + 1] ), ex = 0.5 * ( xe[b + 1] - xe[b] ); g -> SetPoint( b, x + shift, y[b] ); g -> SetPointError( b, lo.empty() ? 0 : ex, lo.empty() ? 0 : ex, lo.empty() ? 0 : lo[b], hi.empty() ? 0 : hi[b] ); }
        return g;
    };
    auto hist = [&]( const std::vector< double > & y ) { static int n = 0; auto * h = new TH1D( Form( "h_tmp_%d", n++ ), "", k_nx, xe ); h -> SetDirectory( nullptr ); for ( int b = 0; b < k_nx; ++b ) h -> SetBinContent( b + 1, y[b] ); return h; };
    auto pad = [&]( const char * name, const double x1, const double y1p, const double x2, const double y2p, const double bottom, const double top ) { auto * p = new TPad( name, "", x1, y1p, x2, y2p ); p -> SetLeftMargin( 0.19 ); p -> SetRightMargin( 0.03 ); p -> SetTopMargin( top ); p -> SetBottomMargin( bottom ); p -> Draw(); return p; };
    TLine un; un.SetLineStyle( 2 ); un.SetLineColor( kGray + 2 );
    const double pw = 1.0 / k_ns;

    // ---- figure 1: the correction of every result
    auto * c_corr = new TCanvas( "c_corrections_per_result", "", 2500, 560 );
    for ( int s = 0; s < k_ns; ++s )
    {
        if ( !have[s] ) continue;
        c_corr -> cd(); auto * p = pad( Form( "p_corr_%d", s ), pw * s, 0, pw * ( s + 1 ), 1, 0.15, 0.04 ); p -> cd();
        auto * fr = p -> DrawFrame( 0.28, 0.4, 1.0, 3.0, ";x_{J};Projection correction" ); fr -> GetXaxis() -> SetNdivisions( 505 ); fr -> GetYaxis() -> SetTitleOffset( 1.5 );
        const Res & nom = all[s]["nominal"]; std::vector< double > e( k_nx ); for ( int b = 0; b < k_nx; ++b ) e[b] = nom.rms[b];
        auto * g_box = graph( nom.corr, e, e ); g_box -> SetFillColorAlpha( kGray + 1, 0.45 ); g_box -> SetLineColor( kGray + 1 ); g_box -> Draw( "2 SAME" ); un.DrawLine( 0.28, 1, 1.0, 1 );
        auto * lg = new TLegend( 0.23, 0.46, 0.95, 0.69 ); lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextSize( 0.032 );
        auto draw = [&]( const std::string & n, const int col, const int sty, const char * leg ) { auto * h = hist( all[s][n].corr ); h -> SetLineColor( col ); h -> SetLineStyle( sty ); h -> SetLineWidth( 2 ); h -> Draw( "HIST SAME" ); if ( leg ) lg -> AddEntry( h, leg, "l" ); };
        if ( s == 4 ) { draw( "jesup", kRed + 1, 1, "JES up" ); draw( "jesdown", kRed + 1, 2, "JES down" ); draw( "jerup", kAzure + 2, 1, "JER up" ); draw( "jerdown", kAzure + 2, 2, "JER down" ); }
        else
        {
            bool first = true; for ( const auto & n : aa ) if ( n.rfind( "COMB", 0 ) == 0 ) { draw( n, kGreen + 3, 1, first ? "combinatoric variations (9)" : nullptr ); first = false; }
            draw( "posJES", kRed + 1, 1, "JES up" ); draw( "negJES", kRed + 1, 2, "JES down" ); draw( "posJER", kAzure + 2, 1, "JER up" ); draw( "negJER", kAzure + 2, 2, "JER down" ); draw( "PRIMER2_nominal", kViolet - 1, 1, "no prior update" );
        }
        auto * g_pt = graph( nom.corr, {}, {} ); g_pt -> SetMarkerStyle( 20 ); g_pt -> SetMarkerSize( 1.0 ); g_pt -> Draw( "P SAME" );
        lg -> AddEntry( g_pt, "nominal", "p" ); lg -> AddEntry( g_box, "RMS of the three methods (nominal)", "f" ); if ( s == 0 || s == 4 ) lg -> Draw();
        label( s, 0.23, 0.90, 0.045, true );
        if ( nom.nmerge > 0 ) { TLatex l; l.SetNDC(); l.SetTextFont( 42 ); l.SetTextSize( 0.037 ); l.DrawLatex( 0.23, 0.19, Form( "nominal: bins merged below x_{J} = %.3f", xe[nom.nmerge] ) ); }
        p -> RedrawAxis();
    }
    c_corr -> SaveAs( ( outdir + "/corrections_per_result.pdf" ).c_str() );

    // ---- figure 2: the results before and after, systematic boxes of each
    auto * c_xj = new TCanvas( "c_xj_before_after", "", 2500, 700 );
    for ( int s = 0; s < k_ns; ++s )
    {
        if ( !have[s] ) continue;
        c_xj -> cd(); auto * p1 = pad( Form( "p_xj1_%d", s ), pw * s, 0.34, pw * ( s + 1 ), 1.0, 0.02, 0.05 ); c_xj -> cd(); auto * p2 = pad( Form( "p_xj2_%d", s ), pw * s, 0.0, pw * ( s + 1 ), 0.34, 0.34, 0.03 );
        p1 -> cd();
        auto * f1 = p1 -> DrawFrame( 0.28, 0, 1.0, 7.5, ";x_{J};(1/N) dN/dx_{J}" ); f1 -> GetXaxis() -> SetLabelSize( 0 ); f1 -> GetYaxis() -> SetTitleSize( 0.065 ); f1 -> GetYaxis() -> SetLabelSize( 0.055 ); f1 -> GetYaxis() -> SetTitleOffset( 1.3 );
        auto * g_b = graph( y0[s], lo0[s], hi0[s] ), * g_a = graph( y1[s], lo1[s], hi1[s] ), * g_bs = graph( y0[s], {}, {} ), * g_as = graph( y1[s], {}, {} );
        for ( int b = 0; b < k_nx; ++b ) { g_bs -> SetPointError( b, 0, 0, s0[s][b], s0[s][b] ); g_as -> SetPointError( b, 0, 0, s1[s][b], s1[s][b] ); }
        g_b -> SetFillColorAlpha( kGray + 1, 0.40 ); g_b -> SetLineColor( kGray + 2 ); g_b -> Draw( "2 SAME" ); g_a -> SetFillColorAlpha( kRed + 1, 0.30 ); g_a -> SetLineColor( kRed + 1 ); g_a -> Draw( "2 SAME" );
        g_bs -> SetMarkerStyle( 24 ); g_bs -> Draw( "P SAME" ); g_as -> SetMarkerStyle( 20 ); g_as -> SetMarkerColor( kRed + 1 ); g_as -> SetLineColor( kRed + 1 ); g_as -> Draw( "P SAME" );
        label( s, 0.23, 0.87, 0.055, true );
        { TLatex l; l.SetNDC(); l.SetTextFont( 42 ); l.SetTextSize( 0.048 ); l.DrawLatex( 0.23, 0.585, Form( "#LTx_{J}#GT %.4f #rightarrow %.4f", m0[s], m1[s] ) ); }
        if ( s == 4 )
        {
            auto * lg = new TLegend( 0.23, 0.38, 0.95, 0.55 ); lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextSize( 0.045 );
            lg -> AddEntry( g_bs, "final result (bars stat., boxes sys.)", "p" ); lg -> AddEntry( g_as, "projection corrected, sys. redone", "p" ); lg -> Draw();
        }
        p1 -> RedrawAxis();
        p2 -> cd();
        auto * f2 = p2 -> DrawFrame( 0.28, 0.4, 1.0, 1.6, ";x_{J};After / before" ); f2 -> GetXaxis() -> SetNdivisions( 505 ); f2 -> GetYaxis() -> SetNdivisions( 505 );
        f2 -> GetXaxis() -> SetTitleSize( 0.12 ); f2 -> GetXaxis() -> SetLabelSize( 0.10 ); f2 -> GetYaxis() -> SetTitleSize( 0.11 ); f2 -> GetYaxis() -> SetLabelSize( 0.10 ); f2 -> GetYaxis() -> SetTitleOffset( 0.75 );
        std::vector< double > one( k_nx, 1.0 ), el( k_nx ), eh( k_nx ), rr( k_nx ), er( k_nx );
        for ( int b = 0; b < k_nx; ++b ) { el[b] = lo0[s][b] / y0[s][b]; eh[b] = hi0[s][b] / y0[s][b]; rr[b] = y1[s][b] / y0[s][b]; er[b] = rr[b] * pj[s][b] / 100; }
        auto * g_rb = graph( one, el, eh ); g_rb -> SetFillColorAlpha( kGray + 1, 0.40 ); g_rb -> Draw( "2 SAME" ); un.DrawLine( 0.28, 1, 1.0, 1 );
        auto * g_rr = graph( rr, {}, {} ); for ( int b = 0; b < k_nx; ++b ) g_rr -> SetPointError( b, 0, 0, er[b], er[b] );
        g_rr -> SetMarkerStyle( 20 ); g_rr -> SetMarkerColor( kRed + 1 ); g_rr -> SetLineColor( kRed + 1 ); g_rr -> Draw( "P SAME" );
        if ( s == 0 ) { TLatex l; l.SetNDC(); l.SetTextFont( 42 ); l.SetTextSize( 0.075 ); l.DrawLatex( 0.23, 0.86, "band: sys. of the final result, bars: RMS of the methods" ); }
        p2 -> RedrawAxis();
    }
    c_xj -> SaveAs( ( outdir + "/xj_before_after.pdf" ).c_str() );

    // ---- figure 3: the systematic uncertainties before (dashed) and after (solid)
    auto * c_sys = new TCanvas( "c_sys_before_after", "", 2500, 560 );
    for ( int s = 0; s < k_ns; ++s )
    {
        if ( !have[s] ) continue;
        c_sys -> cd(); auto * p = pad( Form( "p_sys_%d", s ), pw * s, 0, pw * ( s + 1 ), 1, 0.15, 0.04 ); p -> cd();
        double mx = 0; for ( int b = 0; b < k_nx; ++b ) mx = std::max( { mx, q0[s][4][b], q1[s][4][b] } );
        auto * fr = p -> DrawFrame( 0.28, 0, 1.0, 2.7 * mx, ";x_{J};Relative uncertainty [%]" ); fr -> GetXaxis() -> SetNdivisions( 505 ); fr -> GetYaxis() -> SetTitleOffset( 1.5 );
        auto * lg = new TLegend( 0.58, 0.46, 0.95, 0.68 ); lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextSize( 0.037 );
        for ( int q = 0; q < k_nq; ++q )
        {
            if ( s == 4 && ( q == 2 || q == 3 ) ) continue;
            auto * hb = hist( q0[s][q] ), * ha = hist( q1[s][q] );
            hb -> SetLineColor( qcol[q] ); hb -> SetLineStyle( 2 ); hb -> SetLineWidth( 2 ); hb -> Draw( "HIST SAME" ); ha -> SetLineColor( qcol[q] ); ha -> SetLineWidth( q == 4 ? 3 : 2 ); ha -> Draw( "HIST SAME" ); lg -> AddEntry( ha, ql[q], "l" );
        }
        if ( s == 0 || s == 4 ) lg -> Draw();
        label( s, 0.23, 0.90, 0.045, false );
        { TLatex l; l.SetNDC(); l.SetTextFont( 42 ); l.SetTextSize( 0.037 ); l.DrawLatex( 0.23, 0.775, "dashed: final result" ); l.DrawLatex( 0.23, 0.73, "solid: projection corrected" ); if ( s == 4 ) l.DrawLatex( 0.23, 0.685, "larger of the two sides" ); }
        p -> RedrawAxis();
    }
    c_sys -> SaveAs( ( outdir + "/sys_before_after.pdf" ).c_str() );

    // ---- figure 4: <x_J> before and after
    auto * c_mean = new TCanvas( "c_mean_xj_before_after", "", 700, 500 ); c_mean -> SetLeftMargin( 0.15 );
    {
        auto * hfr = new TH1D( "h_mean_frame", ";;#LTx_{J}#GT", k_ns, 0, k_ns ); hfr -> SetDirectory( nullptr ); const int order[k_ns] = { 4, 3, 2, 1, 0 }; const char * xl[k_ns] = { "0-10 %", "10-30 %", "30-50 %", "50-90 %", "p+p" };
        for ( int i = 0; i < k_ns; ++i ) hfr -> GetXaxis() -> SetBinLabel( i + 1, xl[order[i]] );
        hfr -> GetXaxis() -> SetLabelSize( 0.06 ); hfr -> GetYaxis() -> SetRangeUser( 0.50, 0.90 ); hfr -> GetYaxis() -> SetTitleOffset( 1.2 ); hfr -> Draw( "AXIS" );
        auto * g_b = new TGraphAsymmErrors(), * g_a = new TGraphAsymmErrors(), * g_bs = new TGraphAsymmErrors(), * g_as = new TGraphAsymmErrors();
        for ( int i = 0; i < k_ns; ++i )
        {
            const int s = order[i]; if ( !have[s] ) continue; const int n = g_b -> GetN();
            g_b -> SetPoint( n, i + 0.38, m0[s] ); g_b -> SetPointError( n, 0.09, 0.09, mlo0[s], mhi0[s] ); g_bs -> SetPoint( n, i + 0.38, m0[s] ); g_bs -> SetPointError( n, 0, 0, mst[s], mst[s] );
            g_a -> SetPoint( n, i + 0.62, m1[s] ); g_a -> SetPointError( n, 0.09, 0.09, mlo1[s], mhi1[s] ); g_as -> SetPoint( n, i + 0.62, m1[s] ); g_as -> SetPointError( n, 0, 0, msa[s], msa[s] );
        }
        g_b -> SetFillColorAlpha( kGray + 1, 0.40 ); g_b -> SetLineColor( kGray + 2 ); g_b -> Draw( "2 SAME" ); g_a -> SetFillColorAlpha( kRed + 1, 0.30 ); g_a -> SetLineColor( kRed + 1 ); g_a -> Draw( "2 SAME" );
        g_bs -> SetMarkerStyle( 24 ); g_bs -> Draw( "P SAME" ); g_as -> SetMarkerStyle( 20 ); g_as -> SetMarkerColor( kRed + 1 ); g_as -> SetLineColor( kRed + 1 ); g_as -> Draw( "P SAME" );
        TLatex l; l.SetNDC(); l.SetTextFont( 42 ); l.SetTextSize( 0.045 ); l.DrawLatex( 0.19, 0.88, "#it{#bf{sPHENIX}} Internal" ); l.SetTextSize( 0.036 ); l.DrawLatex( 0.19, 0.83, "anti-k_{t} R = 0.3, 30 < p_{T,1} < 43.2 GeV, x_{J} > 0.28" );
        auto * lg = new TLegend( 0.19, 0.68, 0.75, 0.80 ); lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextSize( 0.036 );
        lg -> AddEntry( g_bs, "final result (bars stat., boxes sys.)", "p" ); lg -> AddEntry( g_as, "projection corrected, sys. redone", "p" ); lg -> Draw(); gPad -> RedrawAxis();
    }
    c_mean -> SaveAs( ( outdir + "/mean_xj_before_after.pdf" ).c_str() );

    // ---- figure 5: Au+Au against p+p, before (top) and after (bottom)
    auto * c_cmp = new TCanvas( "c_xj_aa_vs_pp_before_after", "", 2000, 1000 );
    for ( int row = 0; row < 2 && have[4]; ++row ) for ( int s = 0; s < 4; ++s )
    {
        if ( !have[s] ) continue;
        c_cmp -> cd(); auto * p = pad( Form( "p_cmp_%d_%d", row, s ), 0.25 * s, 0.5 * ( 1 - row ), 0.25 * ( s + 1 ), 0.5 * ( 2 - row ), 0.15, 0.04 ); p -> cd();
        auto * fr = p -> DrawFrame( 0.28, 0, 1.0, 6.2, ";x_{J};(1/N) dN/dx_{J}" ); fr -> GetXaxis() -> SetNdivisions( 505 ); fr -> GetYaxis() -> SetTitleOffset( 1.3 );
        const auto & ya = row ? y1[s] : y0[s]; const auto & yp = row ? y1[4] : y0[4];
        auto * g_p = graph( yp, row ? lo1[4] : lo0[4], row ? hi1[4] : hi0[4] ), * g_x = graph( ya, row ? lo1[s] : lo0[s], row ? hi1[s] : hi0[s] ), * g_ps = graph( yp, {}, {} ), * g_xs = graph( ya, {}, {} );
        for ( int b = 0; b < k_nx; ++b ) { const double ep = row ? s1[4][b] : s0[4][b], ex = row ? s1[s][b] : s0[s][b]; g_ps -> SetPointError( b, 0, 0, ep, ep ); g_xs -> SetPointError( b, 0, 0, ex, ex ); }
        g_p -> SetFillColorAlpha( kAzure + 2, 0.35 ); g_p -> SetLineColor( kAzure + 2 ); g_p -> Draw( "2 SAME" ); g_x -> SetFillColorAlpha( kGray + 1, 0.45 ); g_x -> SetLineColor( kGray + 2 ); g_x -> Draw( "2 SAME" );
        g_ps -> SetMarkerStyle( 25 ); g_ps -> SetMarkerColor( kAzure + 2 ); g_ps -> SetLineColor( kAzure + 2 ); g_ps -> Draw( "P SAME" ); g_xs -> SetMarkerStyle( 20 ); g_xs -> Draw( "P SAME" );
        label( s, 0.23, 0.90, 0.045, true );
        TLatex l; l.SetNDC(); l.SetTextFont( 42 ); l.SetTextSize( 0.042 ); l.DrawLatex( 0.23, 0.655, row ? "projection corrected, sys. redone" : "final result" );
        l.DrawLatex( 0.23, 0.60, Form( "#LTx_{J}#GT Au+Au %.4f, p+p %.4f", row ? m1[s] : m0[s], row ? m1[4] : m0[4] ) );
        if ( s == 3 ) { auto * lg = new TLegend( 0.23, 0.44, 0.80, 0.57 ); lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextSize( 0.042 ); lg -> AddEntry( g_xs, "Au+Au", "p" ); lg -> AddEntry( g_ps, "p+p", "p" ); lg -> Draw(); }
        p -> RedrawAxis();
    }
    c_cmp -> SaveAs( ( outdir + "/xj_aa_vs_pp_before_after.pdf" ).c_str() );
    // ---- export: the corrected result in the formats of unfold_sys_v3.root and pp_final_hists_aajes.root
    {
        auto * f_aa = TFile::Open( ( outdir + "/unfold_sys_v3_projcorr.root" ).c_str(), "RECREATE" );
        for ( int s = 0; s < 4 && f_aa; ++s )
        {
            if ( !have[s] ) continue;
            f_aa -> cd();
            auto * hx = new TH1D( Form( "h_xj_cent%d", s ), ";x_{J};1/N_{pair} dN_{pair}/dx_{J}", k_nx, xe ); auto * gst = new TGraphAsymmErrors( k_nx ); gst -> SetName( Form( "g_stat_cent%d", s ) );
            auto * gsy = new TGraphAsymmErrors( k_nx ); gsy -> SetName( Form( "g_sys_cent%d", s ) );
            const char * hn[6] = { "jes", "jer", "comb", "prior_update", "tot", "stat" }; TH1D * hrel[6];
            for ( int q = 0; q < 6; ++q ) hrel[q] = new TH1D( Form( "h_rel_%s_cent%d", hn[q], s ), Form( "%s;x_{J};relative uncertainty [%%]", hn[q] ), k_nx, xe );
            for ( int b = 0; b < k_nx; ++b )
            {
                const double x = 0.5 * ( xe[b] + xe[b + 1] ), y = y1[s][b];
                hx -> SetBinContent( b + 1, y ); hx -> SetBinError( b + 1, s1[s][b] ); gst -> SetPoint( b, x, y ); gst -> SetPointError( b, 0, 0, s1[s][b], s1[s][b] );
                gsy -> SetPoint( b, x, y ); gsy -> SetPointError( b, x - xe[b], xe[b + 1] - x, lo1[s][b], hi1[s][b] );
                for ( int q = 0; q < k_nq; ++q ) hrel[q] -> SetBinContent( b + 1, q1[s][q][b] );
                hrel[5] -> SetBinContent( b + 1, y > 0 ? 100 * s1[s][b] / y : 0 );
            }
            gst -> Write(); gsy -> Write();
            TParameter< double >( Form( "mean_cent%d", s ), m1[s] ).Write(); TParameter< double >( Form( "mean_stat_cent%d", s ), msa[s] ).Write(); TParameter< double >( Form( "mean_sys_cent%d", s ), mqa[s][4] ).Write();
            for ( int q = 0; q < 4; ++q ) TParameter< double >( Form( "mean_%s_cent%d", qn[q], s ), mqa[s][q] ).Write();
        }
        if ( f_aa ) { f_aa -> Write(); f_aa -> Close(); }
        auto * f_po = TFile::Open( ( outdir + "/pp_final_hists_aajes_projcorr.root" ).c_str(), "RECREATE" );
        if ( f_po && have[4] )
        {
            auto * h0 = (TH1D *) f_pp -> Get( "h_final_xj_pp_unfold_range_1_iter_1" ); auto * g0 = (TGraphAsymmErrors *) f_pp -> Get( "g_final_xj_pp_systematics_range_1_iter_1" );
            f_po -> cd(); auto * h = (TH1D *) h0 -> Clone( "h_final_xj_pp_unfold_range_1_iter_1" ); auto * g = (TGraphAsymmErrors *) g0 -> Clone( "g_final_xj_pp_systematics_range_1_iter_1" );
            for ( int b = 0; b < k_nx; ++b )
            {
                h -> SetBinContent( b + 1, y1[4][b] ); h -> SetBinError( b + 1, s1[4][b] );
                g -> SetPoint( b, g0 -> GetX()[b], y1[4][b] ); g -> SetPointError( b, g0 -> GetEXlow()[b], g0 -> GetEXhigh()[b], lo1[4][b], hi1[4][b] );
            }
            h -> Write(); g -> Write( "g_final_xj_pp_systematics_range_1_iter_1" );
            TParameter< double >( "mean_pp", m1[4] ).Write(); TParameter< double >( "mean_stat_pp", msa[4] ).Write(); TParameter< double >( "mean_sys_low_pp", mlo1[4] ).Write(); TParameter< double >( "mean_sys_high_pp", mhi1[4] ).Write();
            f_po -> Close();
        }
        std::cout << "Wrote " << outdir << "/unfold_sys_v3_projcorr.root, pp_final_hists_aajes_projcorr.root" << std::endl;
    }
    f_out -> Write(); f_out -> Close();
    std::cout << "Wrote " << outdir << "/proj_correction_v4.{root,txt}, corrections_per_result.pdf, xj_before_after.pdf, sys_before_after.pdf, mean_xj_before_after.pdf, xj_aa_vs_pp_before_after.pdf" << std::endl;
    return 0;
}
#endif
