// proj_correction_v9.C: proj_correction_v8.C with two more parts in the boxes of Au+Au (T. Mengel, 2026-12-22: "D4 yes, B11 yes"):
//   1. comb non-closure (D4): max(|COMBPT2Up|, |COMBPT2Dn|), each with its own correction, added in quadrature to the
//      combinatoric component (it was a what-if term in v5-v8);
//   2. residual Au+Au JES below 25 GeV (B11): the nominal holds c(class, pT, f_EM) at its 25 GeV value below 25 GeV; the variation
//      is "unity" (c = 1 below 25 GeV, data only), |unity / nominal - 1| per bin, added in quadrature to the JES component. "map"
//      (the map followed down to 10 GeV) is a cross check: below about 15 GeV the map in central collisions is not a scale
//      measurement (response of the 10-12.5 GeV truth bin 1.05-1.21 from the reco threshold and upward UE fluctuations).
//      Input <b11dir>/unfolding_hists_AA_cent_<c>_r03_nominal.root (b11_unfold_v1.sh), projected here as the nominal
//      (h_flat_unfold_pt1pt2_1, leading bins 8-10, histo_opps::project_xj), nominal correction of the class (no finer unfolding
//      of this run). <nomdir>: the same file of the nominal; its projection must agree with the nominal of <projdir> (check).
//      Empty <b11dir>: term = 0, warning.
// The two parts are also written on their own: h_rel_{combnc,jeslow}_{before,after}_cent<c>, mean_{combnc,jeslow}_cent<c>.
// File formats of the outputs as v8 (the plot macros of v8 read them unchanged). Below: the header of v8.
// proj_correction_v8.C: proj_correction_v7.C with the iteration term as decided by T. Mengel on 2026-12-22 ("Use +-1 iterations from the
// iterations selected in the iteration scan"): the envelope (largest |change|) of the scan points one iteration below and above the
// selected one, same number in both passes: (N_prior, N_final) = (1, 1) and (3, 3) against (2, 2). Au+Au and p+p. Same day: the closure
// generator of the boxes is "perbindata" (the default here); "xjdata" (J. Nagle's construction) is a cross check.
// Below: the header of v7 (its point 2 is replaced by the above).
// proj_correction_v8.C: proj_correction_v6.C with the three changes of 2026-12-22 (T. Mengel: "Do what is best for these instances";
// the definitions are the CEO's choice):
//   1. one-sided shifts: JES, JER and the comb level / v22 / v33 terms of Au+Au are the LARGER of |up|, |down| (per x_J bin and on
//      <x_J>), no longer the mean of the per-side envelopes, which halved a shift that has one direction only;
//   2. iterations: envelope (largest |change|) of the six neighbours of the nominal (N_prior, N_final) = (2, 2): (1,1), (3,3),
//      (1,2), (3,2), (2,1), (2,3); also for p+p (<ppiterdir>, class 0 of the same scan on the stored p+p run), symmetric;
//   3. closure: eighth component "closure" (Au+Au): the non-closure of the full chain (prior update, 2 / 2 iterations) on pseudo-data
//      made from the simulation with the truth reweighted to the data, generator <closgen> of prior_scheme_scan_v6/v7.C
//      (<closdir>/c<c>.root: h_cxj_<closgen>_perbin_it2 against h_ctrue_<closgen>, unit area over 0.28-1; |ratio - 1| per bin,
//      |difference| on <x_J>). Closure and prior update measure the same thing (dependence on the assumed truth), so the total takes
//      the LARGER of the two per bin (and on <x_J>), not both. Empty <closdir>: term = 0, warning.
// Below: the header of v6.
// proj_correction_v6.C: proj_correction_v5.C plus the iteration term (T. Mengel, 2026-12-21: "Iterations become a term"; the
// definition, his "Whatever is best", is the CEO's choice): seventh component "iterations", Au+Au only, in the total in quadrature.
// It is the larger of the two changes of the result when the FINAL pass runs 1 or 3 Bayes iterations instead of 2, with the prior
// pass kept at 2 (the prior pass is covered by the prior-update term; varying both passes would count part of that twice). Input:
// <iterdir>/np2/perbin/c<c>.root of prior_scheme_scan_v6.C (iterscan_npnf_run_all_v2.sh), histograms h_xj_np2_nf{1,2,3}; the
// projections get the nominal correction of the class (no finer unfolding per iteration number). Empty <iterdir>: term = 0, warning.
// p+p has no iteration term here (its unfolding is not scanned).
// Below: the header of v5. proj_correction_v4.C for the result of 12-21 (store final_v2_20261221), with three changes decided by
// T. Mengel on 2026-12-21 after J. Nagle's review:
//   1. the shape part of the combinatoric term is the sideband RANGE, max(|COMBSB20|, |COMBSB22|); COMBNSB, COMBNR20 and COMBNR04
//      are no longer used (they changed the pair definition, not the sideband);
//   2. the spread (RMS) of the three projection-correction methods of the nominal is a sixth component, "method", added in
//      quadrature to the total of Au+Au and of p+p, per x_J bin and on <x_J> (in v4 it was quoted next to the total). On <x_J>
//      it is the RMS of the <x_J> of the three methods' own distributions; v4 moved every bin by its RMS in the same direction,
//      which cancels in the mean after normalisation and was 2-5 times smaller;
//   3. every Au+Au variation has its own prior update (final_v2_chain_v1.sh), so "before" (the uncorrected projection) is taken
//      from the projections of <projdir> itself and the rules applied to them; <sysfile> may be empty. Its statistical
//      uncertainties are those of the toy file (h_xj_before, mean_stat_before). With <sysfile> given the macro compares with it
//      as v4 did. p+p is unchanged ("before" from <ppfile>).
// What-if terms (NOT in the total; printed and written as h_rel_whatif_<name>_cent<c>, mean_whatif_<name>_cent<c>): results of
// <projdir> that are present in addition to the list of the recipe, at present COMBPT2Up / COMBPT2Dn (comb non-closure, mean of
// the two |shifts|), each with its own correction.
// Rules: Au+Au JES, JER = mean of the per-side envelopes of the two runs; comb = sideband range max(SB20, SB22) (+) level
//        mean(Up, Down) (+) v22 mean (+) v33 mean; prior update = |PRIMER2_nominal / nominal - 1|; method = RMS of the three
//        methods / correction; total in quadrature; the same on <x_J> (bin centres over 0.28-1).
//        p+p per side JER envelope (+) JES envelope (+) method.
//   inputs   <projdir>/<x2|x3|direct>/vars/<finebin|direct>_cent<c>_<result>.root      (condor/analysis/proj_correction_v3.sh)
//            <projdir>/pp/<x2|x3|direct>/vars/<finebin|direct>_cent0_<variant>.root   (condor/analysis/proj_correction_pp_v1.sh)
//            <statdir>/proj_correction_stat_{c0,c1,c2,c3,pp}.root                      (proj_correction_stat_v1.C)
//            <ppfile> = pp_final_hists_aajes.root of note_pp_compare_aajes_v2.C
// Outputs <outdir>/proj_correction_v9.{root,txt}, the five figures of v4, and the corrected result in the formats of the result
//         files: unfold_sys_v3_projcorr.root (+ h_rel_method_cent<c>, mean_method_cent<c>), pp_final_hists_aajes_projcorr.root
//   root -l -b -q 'proj_correction_v6.C("<projdir>","","<ppfile>","<outdir>","<statdir>",0.10,0.6,0.0007,"<iterdir>")'
#ifndef _PROJ_CORRECTION_V9_C_
#define _PROJ_CORRECTION_V9_C_

#include "histo_opps.h"

#include <sPhenixStyle.C>

#include <TCanvas.h>
#include <TFile.h>
#include <TGraphAsymmErrors.h>
#include <TH1D.h>
#include <TH2D.h>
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

int proj_correction_v9( const std::string & projdir = "", const std::string & sysfile = "", const std::string & ppfile = "", const std::string & outdir = "plots/proj_correction_v9",
                        const std::string & statdir = "", const double threshold = 0.10, const double cap = 0.6, const double pp_mean_stat = 0.0007,
                        const std::string & iterdir = "", const std::string & ppiterdir = "", const std::string & closdir = "", const std::string & closgen = "perbindata",
                        const std::string & b11dir = "", const std::string & nomdir = "" )
{
    SetsPhenixStyle();
    const int k_nx = 7, k_first = 9, k_nm = 3, k_ns = 5, k_nq = 8;   // x_J bins 0.28-1 = bins 9-15 of the 15-bin axis; systems = 4 classes + p+p
    const double xe[k_nx + 1] = { 0.28, 0.336, 0.403, 0.483, 0.579, 0.695, 0.834, 1.0 };
    const char * sl[k_ns] = { "Au+Au #sqrt{s_{NN}} = 200 GeV, 0-10 %", "Au+Au #sqrt{s_{NN}} = 200 GeV, 10-30 %", "Au+Au #sqrt{s_{NN}} = 200 GeV, 30-50 %", "Au+Au #sqrt{s_{NN}} = 200 GeV, 50-90 %", "p+p #sqrt{s} = 200 GeV" };
    const char * st[k_ns] = { "Au+Au 0-10 %", "Au+Au 10-30 %", "Au+Au 30-50 %", "Au+Au 50-90 %", "p+p" };
    const char * mname[k_nm] = { "x2", "x3", "direct" };
    const std::vector< std::string > aa = { "nominal", "posJES", "negJES", "posJER", "negJER", "COMBSB20", "COMBSB22", "COMBLVLUp", "COMBLVLDown", "COMBFIT2Up", "COMBFIT2Dn", "COMBFIT3Up", "COMBFIT3Dn", "COMBPT2Up", "COMBPT2Dn", "PRIMER2_nominal" };
    const std::vector< std::string > pp = { "nominal", "jesup", "jesdown", "jerup", "jerdown" };
    const char * qn[k_nq] = { "jes", "jer", "comb", "prior_update", "tot", "method", "iterations", "closure" }, * ql[k_nq] = { "JES", "JER", "combinatoric", "prior update", "total", "correction method", "iterations", "closure" };   // total stays at index 4
    const int qcol[k_nq] = { kRed + 1, kAzure + 2, kGreen + 3, kViolet - 1, kBlack, kOrange + 7, kCyan + 2, kGray + 2 };
    gSystem -> Exec( Form( "mkdir -p %s", outdir.c_str() ) );
    auto * f_sys = sysfile.empty() ? nullptr : TFile::Open( sysfile.c_str() ); auto * f_pp = TFile::Open( ppfile.c_str() );
    if ( ( !sysfile.empty() && ( !f_sys || f_sys -> IsZombie() ) ) || !f_pp || f_pp -> IsZombie() ) { std::cerr << "ERROR: cannot open " << sysfile << " or " << ppfile << std::endl; return 1; }
    auto * f_out = TFile::Open( ( outdir + "/proj_correction_v9.root" ).c_str(), "RECREATE" );
    if ( sysfile.empty() && statdir.empty() ) { std::cerr << "ERROR: without <sysfile> the toy files (<statdir>) are needed" << std::endl; return 1; }
    if ( !f_out || f_out -> IsZombie() ) { std::cerr << "ERROR: cannot write into " << outdir << std::endl; return 1; }
    std::ofstream txt( outdir + "/proj_correction_v9.txt" );
    txt << "# proj_correction_v9.C: JES below 25 GeV " << b11dir << "; iterations " << iterdir << ", p+p " << ppiterdir << "; closure " << closdir << " generator " << closgen << "\n# " << projdir << "; " << sysfile << "; " << ppfile << "; stat " << ( statdir.empty() ? "stored, scaled" : statdir ) << "; merge threshold " << threshold << ", cap " << cap << "\n" << std::fixed;

    struct Res { bool ok { false }; int nmerge { 0 }; double mrms { 0 }; std::vector< double > corr, rms, before, after; };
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
        // spread of <x_J> between the three methods: RMS of the means of their own x_J distributions (no merging, no averaging)
        double mm[k_nm], ma = 0; for ( int m = 0; m < k_nm; ++m ) { std::vector< double > d( k_nx ); for ( int b = 0; b < k_nx; ++b ) d[b] = h_m[m] -> GetBinContent( k_first + b ) / ( xe[b + 1] - xe[b] ); mm[m] = mean( d ); ma += mm[m] / k_nm; }
        for ( int m = 0; m < k_nm; ++m ) r.mrms += ( mm[m] - ma ) * ( mm[m] - ma ) / k_nm; r.mrms = std::sqrt( r.mrms );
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
        // residual JES below 25 GeV ("unity"): projection of that run, nominal correction of the class
        std::vector< double > jlv[2] = { std::vector< double >( k_nx, 0.0 ), std::vector< double >( k_nx, 0.0 ) }, ncv[2] = { std::vector< double >( k_nx, 0.0 ), std::vector< double >( k_nx, 0.0 ) }; double jlm[2] = { 0, 0 }, ncm[2] = { 0, 0 };
        R["B11"] = nom;
        if ( !is_pp && b11dir.empty() ) std::cout << "WARNING: no <b11dir>, the JES term below 25 GeV of " << st[s] << " is 0" << std::endl;
        if ( !is_pp && !b11dir.empty() )
        {
            auto project = [&]( const std::string & dir, std::vector< double > & out ) -> bool
            {
                const int n = 15; const double alpha = std::pow( 30.0 / 7.0, 1.0 / 8 );
                auto * f = TFile::Open( Form( "%s/unfolding_hists_AA_cent_%d_r03_nominal.root", dir.c_str(), s ) ); if ( !f || f -> IsZombie() ) return false;
                auto * hf = (TH1 *) f -> Get( "h_flat_unfold_pt1pt2_1" ); if ( !hf ) return false;
                std::vector< double > pe( n + 1 ), xx( n + 1 ); for ( int i = 0; i <= n; ++i ) { pe[i] = 7.0 * std::pow( alpha, i ); xx[i] = std::pow( alpha, i - n ); }
                TH2D h2( "h2_b11", "", n, pe.data(), n, pe.data() ); h2.SetDirectory( nullptr ); TH1D hx( "hx_b11", "", n, xx.data() ); hx.SetDirectory( nullptr );
                for ( int ib = 0; ib < n * n; ++ib ) h2.SetBinContent( ib / n + 1, ib % n + 1, hf -> GetBinContent( ib + 1 ) );
                histo_opps::project_xj( &h2, &hx, n, 8, 10, 2, 13 );
                out.assign( k_nx, 0 ); double ar = 0;
                for ( int b = 0; b < k_nx; ++b ) { if ( std::fabs( hx.GetBinLowEdge( k_first + b ) - xe[b] ) > 2e-3 ) return false; out[b] = hx.GetBinContent( k_first + b ) / ( xe[b + 1] - xe[b] ); ar += hx.GetBinContent( k_first + b ); }
                for ( int b = 0; b < k_nx; ++b ) out[b] /= ar;
                f -> Close(); return ar > 0;
            };
            std::vector< double > pn, pb;
            if ( !project( nomdir, pn ) || !project( b11dir, pb ) ) { std::cerr << "ERROR: cannot project the runs of " << b11dir << " / " << nomdir << " for " << st[s] << std::endl; return 1; }
            double dev = 0; for ( int b = 0; b < k_nx; ++b ) dev = std::max( dev, std::fabs( pn[b] / nom.before[b] - 1 ) );
            std::cout << st[s] << ": JES below 25 GeV, max |projection of <nomdir> / nominal projection - 1| = " << dev << std::endl;
            txt << "\n" << st[s] << ": JES below 25 GeV " << b11dir << ", max |projection of <nomdir> / nominal projection - 1| = " << dev << "\n";
            if ( dev > 1e-3 ) { std::cerr << "ERROR: <nomdir> is not the nominal of <projdir> for " << st[s] << std::endl; return 1; }
            Res & rb = R["B11"]; double a1 = 0;
            for ( int b = 0; b < k_nx; ++b ) { rb.before[b] = pb[b]; rb.after[b] = pb[b] * nom.corr[b]; a1 += rb.after[b] * ( xe[b + 1] - xe[b] ); }
            for ( int b = 0; b < k_nx; ++b ) rb.after[b] /= a1;
        }
        for ( auto * v : { &y0[s], &s0[s], &lo0[s], &hi0[s], &y1[s], &s1[s], &lo1[s], &hi1[s], &pj[s] } ) v -> assign( k_nx, 0 );
        for ( int q = 0; q < k_nq; ++q ) { q0[s][q].assign( k_nx, 0 ); q1[s][q].assign( k_nx, 0 ); }
        // iteration term: final pass with 1 and 3 iterations against 2 (prior pass 2), before and after the nominal correction
        std::vector< double > itv[2] = { std::vector< double >( k_nx, 0.0 ), std::vector< double >( k_nx, 0.0 ) }; double itm[2] = { 0, 0 };
        const std::string itd = is_pp ? ppiterdir : iterdir;
        if ( itd.empty() ) std::cout << "WARNING: no <iterdir>, the iteration term of " << st[s] << " is 0" << std::endl;
        if ( !itd.empty() )
        {
            auto * f_it = TFile::Open( Form( "%s/np2/perbin/c%d.root", itd.c_str(), is_pp ? 0 : s ) );
            if ( !f_it || f_it -> IsZombie() ) { std::cerr << "ERROR: no iteration scan for " << st[s] << " in " << itd << std::endl; return 1; }
            const int k_ni = 3; const int ip[k_ni] = { 2, 1, 3 }, jf[k_ni] = { 2, 1, 3 };   // nominal first, then one iteration less and one more in both passes
            std::vector< double > xi[2][k_ni];   // [before, after][point]
            for ( int n = 0; n < k_ni; ++n )
            {
                auto * h = (TH1 *) f_it -> Get( Form( "h_xj_np%d_nf%d", ip[n], jf[n] ) );
                if ( !h || h -> GetNbinsX() < k_first + k_nx - 1 || std::fabs( h -> GetBinLowEdge( k_first ) - xe[0] ) > 2e-3 ) { std::cerr << "ERROR: h_xj_np" << ip[n] << "_nf" << jf[n] << " missing or with other bins in the scan of " << st[s] << std::endl; return 1; }
                for ( int a = 0; a < 2; ++a )
                {
                    xi[a][n].assign( k_nx, 0 ); double ar = 0;
                    for ( int b = 0; b < k_nx; ++b ) { xi[a][n][b] = h -> GetBinContent( k_first + b ) * ( a ? nom.corr[b] : 1.0 ); ar += xi[a][n][b] * ( xe[b + 1] - xe[b] ); }
                    for ( int b = 0; b < k_nx; ++b ) xi[a][n][b] /= ar;
                }
            }
            double dev = 0; for ( int b = 0; b < k_nx; ++b ) dev = std::max( dev, std::fabs( xi[0][0][b] / nom.before[b] - 1 ) );
            std::cout << st[s] << ": iteration scan, max |(2, 2) of the scan / nominal projection - 1| = " << dev << std::endl;
            txt << "\n" << st[s] << ": iteration scan " << itd << ", max |(2, 2) of the scan / nominal projection - 1| = " << dev << "\n";
            if ( dev > 0.01 ) { std::cerr << "ERROR: the iteration scan of " << st[s] << " is not a scan of this nominal" << std::endl; return 1; }
            for ( int a = 0; a < 2; ++a )
            {
                for ( int n = 1; n < k_ni; ++n )
                {
                    for ( int b = 0; b < k_nx; ++b ) itv[a][b] = std::max( itv[a][b], 100.0 * std::fabs( xi[a][n][b] / xi[a][0][b] - 1 ) );
                    itm[a] = std::max( itm[a], std::fabs( mean( xi[a][n] ) - mean( xi[a][0] ) ) );
                    if ( a ) txt << "  iterations (" << ip[n] << ", " << jf[n] << "): shift of <x_J> after the correction " << std::setprecision( 4 ) << std::showpos << mean( xi[a][n] ) - mean( xi[a][0] ) << std::noshowpos << "\n";
                }
            }
            f_it -> Close();
        }
        // closure term: unfolded / true of the reweighted-truth closure (the same relative size before and after the correction)
        std::vector< double > clv( k_nx, 0.0 ); double clm = 0;
        if ( !is_pp && closdir.empty() ) std::cout << "WARNING: no <closdir>, the closure term of " << st[s] << " is 0" << std::endl;
        if ( !is_pp && !closdir.empty() )
        {
            auto * f_cl = TFile::Open( Form( "%s/c%d.root", closdir.c_str(), s ) );
            if ( !f_cl || f_cl -> IsZombie() ) { std::cerr << "ERROR: no closure file for " << st[s] << " in " << closdir << std::endl; return 1; }
            auto * h_u = (TH1 *) f_cl -> Get( Form( "h_cxj_%s_perbin_it2", closgen.c_str() ) ); auto * h_t = (TH1 *) f_cl -> Get( Form( "h_ctrue_%s", closgen.c_str() ) );
            if ( !h_u || !h_t || h_u -> GetNbinsX() < k_first + k_nx - 1 || std::fabs( h_u -> GetBinLowEdge( k_first ) - xe[0] ) > 2e-3 ) { std::cerr << "ERROR: closure histograms of " << closgen << " missing or with other bins for " << st[s] << std::endl; return 1; }
            std::vector< double > cu( k_nx ), ct( k_nx ); double au = 0, at = 0;
            for ( int b = 0; b < k_nx; ++b ) { cu[b] = h_u -> GetBinContent( k_first + b ); ct[b] = h_t -> GetBinContent( k_first + b ); au += cu[b] * ( xe[b + 1] - xe[b] ); at += ct[b] * ( xe[b + 1] - xe[b] ); }
            txt << "\n" << st[s] << ": closure " << closdir << ", generator " << closgen << ", unfolded / true per bin:" << std::setprecision( 3 );
            for ( int b = 0; b < k_nx; ++b ) { cu[b] /= au; ct[b] /= at; clv[b] = ct[b] > 0 ? 100.0 * std::fabs( cu[b] / ct[b] - 1 ) : 0.0; txt << " " << ( ct[b] > 0 ? cu[b] / ct[b] : 0.0 ); }
            clm = std::fabs( mean( cu ) - mean( ct ) );
            txt << std::setprecision( 4 ) << "; <x_J> true " << mean( ct ) << ", unfolded - true " << std::showpos << mean( cu ) - mean( ct ) << std::noshowpos << "\n";
            f_cl -> Close();
        }
        // the rules: per bin (relative, %) and on <x_J> (absolute); after = true takes the corrected results
        double mq[2][k_nq], mside[2][2];   // [before, after][component], p+p: [before, after][low, high]
        auto rules = [&]( const bool after, std::vector< double > * q, std::vector< double > & lo, std::vector< double > & hi, const std::vector< double > & y, const double mmeth )
        {
            auto v = [&]( const std::string & n ) -> const std::vector< double > & { return after ? R[n].after : R[n].before; };
            auto env = []( const double a, const double b, double & up, double & dn ) { up = std::max( { 0.0, a, b } ); dn = std::max( { 0.0, -a, -b } ); };
            const int ia = after ? 1 : 0; const double mm = mean( v( "nominal" ) );
            auto dm = [&]( const std::string & n ) { return mean( v( n ) ) - mm; };
            for ( int b = 0; b < k_nx; ++b )
            {
                auto d = [&]( const std::string & n ) { return v( "nominal" )[b] > 0 ? 100.0 * ( v( n )[b] / v( "nominal" )[b] - 1.0 ) : 0.0; };
                double up, dn; q[5][b] = after ? pj[s][b] : 0.0; q[6][b] = itv[after ? 1 : 0][b]; q[7][b] = clv[b];
                if ( is_pp )
                {
                    double ju, jd, ru, rd; env( d( "jesup" ), d( "jesdown" ), ju, jd ); env( d( "jerup" ), d( "jerdown" ), ru, rd );
                    q[0][b] = std::max( std::fabs( d( "jesup" ) ), std::fabs( d( "jesdown" ) ) ); q[1][b] = std::max( std::fabs( d( "jerup" ) ), std::fabs( d( "jerdown" ) ) ); q[4][b] = std::sqrt( q[0][b] * q[0][b] + q[1][b] * q[1][b] + q[5][b] * q[5][b] + q[6][b] * q[6][b] );
                    hi[b] = y[b] * std::sqrt( ju * ju + ru * ru + q[5][b] * q[5][b] + q[6][b] * q[6][b] ) / 100; lo[b] = y[b] * std::sqrt( jd * jd + rd * rd + q[5][b] * q[5][b] + q[6][b] * q[6][b] ) / 100;
                    continue;
                }
                env( d( "posJES" ), d( "negJES" ), up, dn ); jlv[ia][b] = std::fabs( d( "B11" ) ); q[0][b] = std::hypot( std::max( up, dn ), jlv[ia][b] );
                env( d( "posJER" ), d( "negJER" ), up, dn ); q[1][b] = std::max( up, dn );
                const double sh = std::max( std::fabs( d( "COMBSB20" ) ), std::fabs( d( "COMBSB22" ) ) ), lv = std::max( std::fabs( d( "COMBLVLUp" ) ), std::fabs( d( "COMBLVLDown" ) ) );
                const double f2 = std::max( std::fabs( d( "COMBFIT2Up" ) ), std::fabs( d( "COMBFIT2Dn" ) ) ), f3 = std::max( std::fabs( d( "COMBFIT3Up" ) ), std::fabs( d( "COMBFIT3Dn" ) ) );
                ncv[ia][b] = std::max( std::fabs( d( "COMBPT2Up" ) ), std::fabs( d( "COMBPT2Dn" ) ) );
                q[2][b] = std::sqrt( sh * sh + lv * lv + f2 * f2 + f3 * f3 + ncv[ia][b] * ncv[ia][b] ); q[3][b] = std::fabs( d( "PRIMER2_nominal" ) );
                const double pc = std::max( q[3][b], q[7][b] );   // prior update and closure: the larger
                q[4][b] = std::sqrt( q[0][b] * q[0][b] + q[1][b] * q[1][b] + q[2][b] * q[2][b] + pc * pc + q[5][b] * q[5][b] + q[6][b] * q[6][b] );
                lo[b] = hi[b] = y[b] * q[4][b] / 100;
            }
            double up, dn; mq[ia][5] = after ? mmeth : 0.0; mq[ia][6] = itm[ia]; mq[ia][7] = clm;
            if ( is_pp )
            {
                double ju, jd, ru, rd; env( dm( "jesup" ), dm( "jesdown" ), ju, jd ); env( dm( "jerup" ), dm( "jerdown" ), ru, rd );
                mq[ia][0] = std::max( ju, jd ); mq[ia][1] = std::max( ru, rd ); mq[ia][2] = mq[ia][3] = 0; mq[ia][4] = std::sqrt( mq[ia][0] * mq[ia][0] + mq[ia][1] * mq[ia][1] + mq[ia][5] * mq[ia][5] + mq[ia][6] * mq[ia][6] );
                mside[ia][0] = std::sqrt( jd * jd + rd * rd + mq[ia][5] * mq[ia][5] + mq[ia][6] * mq[ia][6] ); mside[ia][1] = std::sqrt( ju * ju + ru * ru + mq[ia][5] * mq[ia][5] + mq[ia][6] * mq[ia][6] ); return;
            }
            env( dm( "posJES" ), dm( "negJES" ), up, dn ); jlm[ia] = std::fabs( dm( "B11" ) ); mq[ia][0] = std::hypot( std::max( up, dn ), jlm[ia] ); env( dm( "posJER" ), dm( "negJER" ), up, dn ); mq[ia][1] = std::max( up, dn );
            const double sh = std::max( std::fabs( dm( "COMBSB20" ) ), std::fabs( dm( "COMBSB22" ) ) ), lv = std::max( std::fabs( dm( "COMBLVLUp" ) ), std::fabs( dm( "COMBLVLDown" ) ) );
            const double f2 = std::max( std::fabs( dm( "COMBFIT2Up" ) ), std::fabs( dm( "COMBFIT2Dn" ) ) ), f3 = std::max( std::fabs( dm( "COMBFIT3Up" ) ), std::fabs( dm( "COMBFIT3Dn" ) ) );
            ncm[ia] = std::max( std::fabs( dm( "COMBPT2Up" ) ), std::fabs( dm( "COMBPT2Dn" ) ) );
            mq[ia][2] = std::sqrt( sh * sh + lv * lv + f2 * f2 + f3 * f3 + ncm[ia] * ncm[ia] ); mq[ia][3] = std::fabs( dm( "PRIMER2_nominal" ) );
            const double mpc = std::max( mq[ia][3], mq[ia][7] );
            mq[ia][4] = std::sqrt( mq[ia][0] * mq[ia][0] + mq[ia][1] * mq[ia][1] + mq[ia][2] * mq[ia][2] + mpc * mpc + mq[ia][5] * mq[ia][5] + mq[ia][6] * mq[ia][6] ); mside[ia][0] = mside[ia][1] = mq[ia][4];
        };
        // ---- before: the uncorrected projection. p+p (and Au+Au when <sysfile> is given): the stored result. Au+Au without <sysfile>:
        //      the projection of the nominal in <projdir>, statistical uncertainties from the toy file, the rules on the projections.
        const bool stored = is_pp || f_sys; TH1D * h_x = nullptr; TGraphAsymmErrors * g_sy = nullptr;
        if ( is_pp ) { h_x = (TH1D *) f_pp -> Get( "h_final_xj_pp_unfold_range_1_iter_1" ); g_sy = (TGraphAsymmErrors *) f_pp -> Get( "g_final_xj_pp_systematics_range_1_iter_1" ); }
        else if ( f_sys ) { h_x = (TH1D *) f_sys -> Get( Form( "h_xj_cent%d", s ) ); g_sy = (TGraphAsymmErrors *) f_sys -> Get( Form( "g_sys_cent%d", s ) ); }
        if ( stored && ( !h_x || !g_sy || h_x -> GetNbinsX() != k_nx || g_sy -> GetN() != k_nx ) ) { std::cerr << "ERROR: stored result of " << st[s] << " missing" << std::endl; return 1; }
        TFile * f_st = nullptr; TH1 * h_sta = nullptr, * h_stb = nullptr; TParameter< double > * p_msa = nullptr, * p_msb = nullptr;
        if ( !statdir.empty() )
        {
            f_st = TFile::Open( Form( "%s/proj_correction_stat_%s.root", statdir.c_str(), is_pp ? "pp" : Form( "c%d", s ) ) );
            if ( !f_st || f_st -> IsZombie() ) { std::cout << "ERROR: no toy file for " << st[s] << " in " << statdir << std::endl; return 1; }
            h_sta = (TH1 *) f_st -> Get( "h_xj_after" ); p_msa = (TParameter< double > *) f_st -> Get( "mean_stat_after" ); h_stb = (TH1 *) f_st -> Get( "h_xj_before" ); p_msb = (TParameter< double > *) f_st -> Get( "mean_stat_before" );
            if ( !h_sta || !p_msa || !h_stb || !p_msb || h_sta -> GetNbinsX() != k_nx || h_stb -> GetNbinsX() != k_nx ) { std::cout << "ERROR: h_xj_{before,after} / mean_stat_{before,after} missing in the toy file of " << st[s] << std::endl; return 1; }
        }
        std::vector< double > clo( k_nx ), chi( k_nx ), cq[k_nq]; for ( int q = 0; q < k_nq; ++q ) cq[q].assign( k_nx, 0 );
        double dy = 0, dsys = 0, dtoy = 0;
        for ( int b = 0; b < k_nx; ++b )
        {
            if ( stored ) { y0[s][b] = h_x -> GetBinContent( b + 1 ); s0[s][b] = h_x -> GetBinError( b + 1 ); lo0[s][b] = g_sy -> GetEYlow()[b]; hi0[s][b] = g_sy -> GetEYhigh()[b]; }
            else { y0[s][b] = nom.before[b]; s0[s][b] = h_stb -> GetBinContent( b + 1 ) > 0 ? y0[s][b] * h_stb -> GetBinError( b + 1 ) / h_stb -> GetBinContent( b + 1 ) : 0.0; }
            dy = std::max( dy, std::fabs( nom.before[b] / y0[s][b] - 1 ) );
            if ( h_stb && h_stb -> GetBinContent( b + 1 ) > 0 ) dtoy = std::max( dtoy, std::fabs( nom.before[b] / h_stb -> GetBinContent( b + 1 ) - 1 ) );
        }
        // the corrected nominal and the spread of the three methods (needed by the rules)
        double area = 0; for ( int b = 0; b < k_nx; ++b ) { y1[s][b] = y0[s][b] * nom.corr[b]; area += y1[s][b] * ( xe[b + 1] - xe[b] ); }
                for ( int b = 0; b < k_nx; ++b ) { y1[s][b] /= area; s1[s][b] = s0[s][b] * nom.corr[b] / area; pj[s][b] = 100 * nom.rms[b] / nom.corr[b]; }
        m0[s] = mean( y0[s] ); m1[s] = mean( y1[s] ); mpj[s] = nom.mrms;
        rules( false, cq, clo, chi, y0[s], mpj[s] );
        if ( !stored ) { lo0[s] = clo; hi0[s] = chi; }
        for ( int b = 0; b < k_nx; ++b ) dsys = std::max( dsys, 100 * std::max( std::fabs( clo[b] - lo0[s][b] ), std::fabs( chi[b] - hi0[s][b] ) ) / y0[s][b] );
        for ( int q = 0; q < k_nq; ++q )
        {
            auto * h = ( is_pp || !f_sys ) ? nullptr : (TH1D *) f_sys -> Get( Form( "h_rel_%s_cent%d", qn[q], s ) );
            for ( int b = 0; b < k_nx; ++b ) q0[s][q][b] = h ? h -> GetBinContent( b + 1 ) : cq[q][b];
        }
        std::cout << st[s] << ": check of the inputs: max |projection / " << ( stored ? "stored" : "itself" ) << " - 1| = " << dy << ", max |systematic - stored| = " << dsys << " % of the bin, max |projection / toy-file projection - 1| = " << dtoy << std::endl;
        txt << std::setprecision( 4 ) << "\n" << st[s] << "\n  before = " << ( stored ? "stored result" : "projection of the nominal in the input directory, rules on the projections" ) << "; max |projection / before - 1| = " << dy
            << ", max |total systematic - before| = " << dsys << " % of the bin, max |projection / toy-file projection - 1| = " << dtoy << "\n";
        // ---- after: every result with its own correction, the rules again
        rules( true, q1[s], lo1[s], hi1[s], y1[s], mpj[s] );
        for ( int q = 0; q < k_nq; ++q ) mqa[s][q] = mq[1][q];
        auto * p_st = f_sys && !is_pp ? (TParameter< double > *) f_sys -> Get( Form( "mean_stat_cent%d", s ) ) : nullptr; auto * p_sy = f_sys && !is_pp ? (TParameter< double > *) f_sys -> Get( Form( "mean_sys_cent%d", s ) ) : nullptr;
        mst[s] = p_st ? p_st -> GetVal() : ( is_pp ? pp_mean_stat : p_msb -> GetVal() ); msa[s] = mst[s];
        if ( f_st )
        {
            for ( int b = 0; b < k_nx; ++b ) s1[s][b] = h_sta -> GetBinContent( b + 1 ) > 0 ? y1[s][b] * h_sta -> GetBinError( b + 1 ) / h_sta -> GetBinContent( b + 1 ) : 0.0;
            msa[s] = p_msa -> GetVal();
            f_st -> Close();
        }
        mlo0[s] = p_sy ? p_sy -> GetVal() : mside[0][0]; mhi0[s] = p_sy ? p_sy -> GetVal() : mside[0][1]; mlo1[s] = mside[1][0]; mhi1[s] = mside[1][1];
        if ( !is_pp )
        {
            f_out -> cd();
            for ( int a = 0; a < 2; ++a )
            {
                auto * hj = new TH1D( Form( "h_rel_jeslow_%s_cent%d", a ? "after" : "before", s ), ";x_{J};relative uncertainty [%]", k_nx, xe ); auto * hc = new TH1D( Form( "h_rel_combnc_%s_cent%d", a ? "after" : "before", s ), ";x_{J};relative uncertainty [%]", k_nx, xe );
                for ( int b = 0; b < k_nx; ++b ) { hj -> SetBinContent( b + 1, jlv[a][b] ); hc -> SetBinContent( b + 1, ncv[a][b] ); }
            }
            TParameter< double >( Form( "mean_jeslow_cent%d", s ), jlm[1] ).Write(); TParameter< double >( Form( "mean_combnc_cent%d", s ), ncm[1] ).Write();
            txt << "  in the JES component: JES below 25 GeV (unity), % per bin after:" << std::setprecision( 1 ); for ( int b = 0; b < k_nx; ++b ) txt << " " << jlv[1][b];
            txt << std::setprecision( 4 ) << "; on <x_J> " << jlm[1] << " (signed " << std::showpos << mean( R["B11"].after ) - mean( nom.after ) << std::noshowpos << ")\n  in the combinatoric component: non-closure max(|COMBPT2Up|, |COMBPT2Dn|), % per bin after:" << std::setprecision( 1 );
            for ( int b = 0; b < k_nx; ++b ) txt << " " << ncv[1][b]; txt << std::setprecision( 4 ) << "; on <x_J> " << ncm[1] << "\n";
        }
        // ---- text
        txt << "  corrections (mean of x2, x3, direct over that result's projection); RMS of the three for the nominal; merged below x_J\n  result            ";
        for ( int b = 0; b < k_nx; ++b ) txt << std::setprecision( 3 ) << " " << xe[b] << "-" << xe[b + 1]; txt << "  merged  <x_J> before  after\n";
        for ( const auto & n : names )
        {
            txt << "  " << std::left << std::setw( 18 ) << n << std::right << std::setprecision( 4 ); for ( int b = 0; b < k_nx; ++b ) txt << "  " << std::setw( 10 ) << R[n].corr[b];
            txt << "  " << std::setprecision( 3 ) << ( R[n].nmerge > 0 ? xe[R[n].nmerge] : 0.0 ) << "   " << std::setprecision( 4 ) << mean( R[n].before ) << "  " << mean( R[n].after ) << "\n";
        }
        txt << "  " << std::left << std::setw( 18 ) << "RMS (nominal)" << std::right; for ( int b = 0; b < k_nx; ++b ) txt << "  " << std::setw( 10 ) << nom.rms[b]; txt << "\n";
        txt << "  x_J bin       x_J before  after  stat after | relative uncertainties in %, before -> after: JES, JER, comb, prior update, total, method (in the total), iterations (in the total), closure (the larger of prior update and closure is in the total)\n";
        for ( int b = 0; b < k_nx; ++b )
        {
            txt << "  " << std::setprecision( 3 ) << xe[b] << "-" << xe[b + 1] << "   " << std::setprecision( 4 ) << y0[s][b] << "      " << y1[s][b] << "  " << s1[s][b] << " |" << std::setprecision( 1 );
            for ( int q = 0; q < k_nq; ++q ) txt << "  " << std::setw( 5 ) << q0[s][q][b] << " -> " << std::setw( 5 ) << q1[s][q][b];
            txt << "\n";
        }
        txt << std::setprecision( 4 ) << "  <x_J> before " << m0[s] << " +- " << mst[s] << " (stat) +" << mhi0[s] << " -" << mlo0[s] << " (sys) | after " << m1[s] << " +- " << msa[s] << " (stat) +" << mhi1[s] << " -" << mlo1[s]
            << " (sys) | shift " << std::showpos << m1[s] - m0[s] << std::noshowpos << " | method spread on <x_J> (in the sys after) " << mpj[s] << "\n";
        txt << "  <x_J> components (rules on the projections of these files) before -> after:";
        for ( int q = 0; q < k_nq; ++q ) txt << "  " << ql[q] << " " << mq[0][q] << " -> " << mq[1][q];
        txt << "\n";
        std::cout << std::fixed << std::setprecision( 4 ) << st[s] << ": <x_J> " << m0[s] << " +- " << mst[s] << " +" << mhi0[s] << " -" << mlo0[s] << "  ->  " << m1[s] << " +- " << msa[s] << " +" << mhi1[s] << " -" << mlo1[s]
                  << "  (recomputed before: sys " << mq[0][4] << "; method spread, in the sys after, " << mpj[s] << ")" << std::endl;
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
        lg -> AddEntry( g_pt, "nominal", "p" ); lg -> AddEntry( g_box, "RMS of the three methods (in the total)", "f" ); if ( s == 0 || s == 4 ) lg -> Draw();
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
            lg -> AddEntry( g_bs, "projection (bars stat., boxes sys.)", "p" ); lg -> AddEntry( g_as, "projection corrected, sys. redone", "p" ); lg -> Draw();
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
        if ( s == 0 ) { TLatex l; l.SetNDC(); l.SetTextFont( 42 ); l.SetTextSize( 0.075 ); l.DrawLatex( 0.23, 0.86, "band: sys. of the projection, bars: RMS of the methods" ); }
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
        auto * lg = new TLegend( 0.52, 0.38, 0.95, 0.68 ); lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextSize( 0.037 );
        for ( int q = 0; q < k_nq; ++q )
        {
            if ( s == 4 && ( q == 2 || q == 3 || q == 7 ) ) continue;
            auto * hb = hist( q0[s][q] ), * ha = hist( q1[s][q] );
            hb -> SetLineColor( qcol[q] ); hb -> SetLineStyle( 2 ); hb -> SetLineWidth( 2 ); if ( q != 5 ) hb -> Draw( "HIST SAME" ); ha -> SetLineColor( qcol[q] ); ha -> SetLineWidth( q == 4 ? 3 : 2 ); ha -> Draw( "HIST SAME" ); lg -> AddEntry( ha, ql[q], "l" );
        }
        if ( s == 0 || s == 4 ) lg -> Draw();
        label( s, 0.23, 0.90, 0.045, false );
        { TLatex l; l.SetNDC(); l.SetTextFont( 42 ); l.SetTextSize( 0.037 ); l.DrawLatex( 0.23, 0.775, "dashed: projection" ); l.DrawLatex( 0.23, 0.73, "solid: projection corrected" ); if ( s == 4 ) l.DrawLatex( 0.23, 0.685, "larger of the two sides" ); }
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
        lg -> AddEntry( g_bs, "projection (bars stat., boxes sys.)", "p" ); lg -> AddEntry( g_as, "projection corrected, sys. redone", "p" ); lg -> Draw(); gPad -> RedrawAxis();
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
        TLatex l; l.SetNDC(); l.SetTextFont( 42 ); l.SetTextSize( 0.042 ); l.DrawLatex( 0.23, 0.655, row ? "projection corrected, sys. redone" : "projection" );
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
            auto * hmeth = new TH1D( Form( "h_rel_method_cent%d", s ), "method;x_{J};relative uncertainty [%]", k_nx, xe );
            auto * hiter = new TH1D( Form( "h_rel_iterations_cent%d", s ), "iterations;x_{J};relative uncertainty [%]", k_nx, xe );
            auto * hclos = new TH1D( Form( "h_rel_closure_cent%d", s ), "closure;x_{J};relative uncertainty [%]", k_nx, xe );
            for ( int b = 0; b < k_nx; ++b )
            {
                const double x = 0.5 * ( xe[b] + xe[b + 1] ), y = y1[s][b];
                hx -> SetBinContent( b + 1, y ); hx -> SetBinError( b + 1, s1[s][b] ); gst -> SetPoint( b, x, y ); gst -> SetPointError( b, 0, 0, s1[s][b], s1[s][b] );
                gsy -> SetPoint( b, x, y ); gsy -> SetPointError( b, x - xe[b], xe[b + 1] - x, lo1[s][b], hi1[s][b] );
                for ( int q = 0; q < 5; ++q ) hrel[q] -> SetBinContent( b + 1, q1[s][q][b] );
                hmeth -> SetBinContent( b + 1, q1[s][5][b] ); hiter -> SetBinContent( b + 1, q1[s][6][b] ); hclos -> SetBinContent( b + 1, q1[s][7][b] );
                hrel[5] -> SetBinContent( b + 1, y > 0 ? 100 * s1[s][b] / y : 0 );
            }
            gst -> Write(); gsy -> Write();
            TParameter< double >( Form( "mean_cent%d", s ), m1[s] ).Write(); TParameter< double >( Form( "mean_stat_cent%d", s ), msa[s] ).Write(); TParameter< double >( Form( "mean_sys_cent%d", s ), mqa[s][4] ).Write();
            for ( const int q : { 0, 1, 2, 3, 5, 6, 7 } ) TParameter< double >( Form( "mean_%s_cent%d", qn[q], s ), mqa[s][q] ).Write();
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
            TParameter< double >( "mean_pp", m1[4] ).Write(); TParameter< double >( "mean_stat_pp", msa[4] ).Write(); TParameter< double >( "mean_sys_low_pp", mlo1[4] ).Write(); TParameter< double >( "mean_sys_high_pp", mhi1[4] ).Write(); TParameter< double >( "mean_method_pp", mqa[4][5] ).Write(); TParameter< double >( "mean_iterations_pp", mqa[4][6] ).Write();
            f_po -> Close();
        }
        std::cout << "Wrote " << outdir << "/unfold_sys_v3_projcorr.root, pp_final_hists_aajes_projcorr.root" << std::endl;
    }
    f_out -> Write(); f_out -> Close();
    std::cout << "Wrote " << outdir << "/proj_correction_v9.{root,txt}, corrections_per_result.pdf, xj_before_after.pdf, sys_before_after.pdf, mean_xj_before_after.pdf, xj_aa_vs_pp_before_after.pdf" << std::endl;
    return 0;
}
#endif
