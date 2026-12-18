#ifndef _COMB_CLOSURE_FILL_V11_C_
#define _COMB_CLOSURE_FILL_V11_C_
// comb_closure_fill_v11.C (PPG-14, 2026-12-17): verbatim port of desks/work-sphnxuser03/condor_kappasim/comb_closure_fill_v11desk.C, the fill
// of the A2wv16 closure halves (condor/sim/kappasim_A2wv16.sh). Changed: function and guard names, and read_binning.h is found through
// ROOT_INCLUDE_PATH (macros/analysis/pp; identical to the header the desk used). Original header below.
// v11desk (desk work-sphnxuser03, 2026-12-16 evening): v10desk + CC_CENTMODE=3 = the 12-16 response weighting: centrality CLASS CUT x z-vertex
//   x sum-E_T reweight of the run directory (as createResponse DESK_RESP_WEIGHT=classsumet); for the A2w halves (HIJING-only sum E_T in the
//   matched tree, reweights of the MIRROR_A2WN run). Other modes unchanged.
// v10desk (desk work-sphnxuser03, 2026-12-16; Tanner: "Can you submit that test to condor", the embedded METHOD CLOSURE of the mirrored
//   response): v9desk with an event split, env CC_PARITY = 0 keeps the even, 1 the odd entries of the matched tree (unset: all). The even
//   half builds the response, the odd half is the pseudo-data (statistically independent). Nothing else changes; the sample weights are
//   those of the whole sample in both halves (shapes only are compared).
// v9desk (desk work-sphnxuser03, 2026-12-15; Tanner: "Try it", the go / no-go of putting the correlated pairs into the response):
//   comb_closure_fill_v8.C plus a response built from ALL reco jets (the reco pair exactly as the data, unmatched legs included) with
//   the uncorrelated part removed the way the data removes it: per class, h_resp_win_c<c> (exclusive pairs with dphi > 7pi/8) and
//   h_resp_sb_c<c> (0.8 < dphi < 2.5), x = reco cell i * nbins + j, y = truth cell; the response is win - r x sb with r the template
//   ratio of the simulation's own flow (later, from h_etain). Truth pair (extended): truth jets t0, t1 (two hardest), both in the eta
//   acceptance, |dphi| > 7pi/8, pT,1 >= 8.4 GeV, pT,2 >= 3.38 GeV (the reco bin scheme continued 4 bins down: 7 / alpha^4);
//   truth cell a * NE + b on the extended edges (NE = nbins + 4, index 4 = 7 GeV); last cell = no truth pair. h_truth_c<c>: weight of
//   every event in the sample window per truth cell, whatever the reco side (normalisation of the response, misses included).
//   h_respM_c<c>: the LEAST INVASIVE variant, the reco pair as the nominal response builds it (dijet_pair_matching.C: the two hardest
//   truth-MATCHED reco jets in the acceptance with E > 0, pT > reco_min, leading >= reco leading cut, |dphi| >= 7pi/8; unmatched reco
//   jets ignored) against the same extended truth cell: only the truth axis below 7 GeV changes.
//   Original v8 header follows.
// v8 (2026-12-14): v7 plus OVERLAP diagnostics for the exclusive pairs that are not M12 (the truth-unmatched part U = all - M12 that the
//   comb estimate has to describe). Question (D. Perepelitsa / B. Seidlitz, 12-14): does the per-pT,2 closure pattern (low pT,2
//   oversubtracted, high pT,2 undersubtracted) come from a fake sub-leading jet overlapping the true partner (merging within R, clipping
//   within 2R)? Truth partner P of the leading leg: t1 if l1 is matched to t0, t0 if l1 is matched to t1, else t1. Partner status:
//     0 none: no second truth jet;
//     1 below threshold: P has truth pT < reco sub-leading cut or is outside the eta acceptance;
//     2 outranked: P is reconstructed (matched reco jet) but that jet is not l2;
//     3 lost: P is in acceptance above threshold and has no reco match (merged into a neighbour, clipped below 8 GeV, or not found).
//     4 l2 is P (possible for non-M12 only when l1 is unmatched).
//   near: l2 within dR < 2R = 0.6 of P. New histograms (scale index 0 only; the v7 histograms are unchanged):
//     h_exU_near_c<c>_<i>_<j>, h_exU_st<s>_c<c>_<i>_<j>: delta phi of the non-M12 pairs with l2 near P, and per partner status;
//     h_drst_sig_c<c>_<j>, h_drst_sb_c<c>_<j>: dR(l2, P) x status of the non-M12 pairs in the signal window (dphi > 7pi/8) and the
//       sideband (0.8 < dphi < 2.5), summed over the leading bins; dR = 9.5 when there is no partner.
//   Matching radius of the tree: 0.75 R = 0.225 (sim_match_calib_v3.C, greedy in truth pT).
// v7 (comb worker, 2026-12-14): v6 plus an event cut against single-pair weight spikes (Tanner 12-14: "Remove the problematic single
//   pairs and one event spike ... reinclude jet5"): an event is dropped when the leading reco jet pT,1 > CC_MAXRATIO x truth-leading pT
//   (default 2.5; 0 = off). These are low-pT-hat events whose leading reco jet is a UE fluctuation (often unmatched or matched to a
//   < 1 GeV truth jet); they get the large weight of a low sample and fill single pairs. The genuine jets of jet10 / jet10m have
//   pT,1 / truth leading <= 2.1 (event dump, 4 files each). h_cut counts the events with a leading jet >= reco_lead before / after the cut;
//   the 10 largest weights per pair after the cut are printed. CC_MAXRATIO=0: v6 exactly.
// v6 (comb worker, 2026-12-14): v5 plus CC_CENTMODE=2 = the A2w weight of createResponse_exclusive_v5_AA.cxx (RESP_EVENT_WEIGHT=centsumet;
//   Tanner 12-14: "Apply the ppg22 sum eT weight to your delta phi plots"): centrality cut and z-vertex x centrality residual weights as
//   CC_CENTMODE=1, times w_PPG22( sumeT ) from the min-bias table CC_PPG22_FILE (default lead 24's ue_mb_mb_unscaled_weight.txt, column w),
//   bins with >= CC_PPG22_MINSIM (20) sim entries, end bins outside, nearest used bin in a gap (same lookup as the response). The matched
//   tree must come from sim_match_calib_v10.C with the HIJING-only sum E_T friends, so that its sumeT is the HIJING sum E_T.
//   CC_CENTMODE unset / 1: v5 exactly.
// v5 (comb worker, 2026-12-13): v4 plus the centrality-weight mode of the unscaled-tower response (environment CC_CENTMODE=1, as
//   RESP_EVENT_WEIGHT=cent of createResponse_exclusive_v3_AA.cxx): the simulation is cut to the class by its own centrality (branch cent,
//   class edges of the config) and the weight is sample weight x z-vertex reweight x centrality reweight (centrality/centrality_reweight_AA_cent_<c>_r03_nominal.root,
//   h_centrality_reweight); no sum-ET weight. Without CC_CENTMODE it is v4 exactly (sum-ET mode).
// Reco-level closure of the combinatoric subtraction, fill step v4 (comb worker, 2026-12-12): comb_closure_fill_v3.C plus an INJECTED FLOW.
//   One simulation sample per call. With scale 0 the output is identical to v3 (check). For scale s > 0 the weight of every uncorrelated pair
//   is multiplied by 1 + 2 v22 cos 2dphi + 2 v33 cos 3dphi with v22,v33 = s x (data trend of the config, FLOW_A2/A3_TREND_C<c> in pT of the
//   sub-leading jet of the pair, clamped to 0..0.5): the eta-gap pairs (all of them, as the data fit treats them) and the exclusive pairs with
//   at least one unmatched leg (MU, UM, UU). The truth-matched pairs (MM, M12) are not modulated: they are the reference. The modulation is
//   applied on top of the flow the simulation already has, so the injected increment is the difference to scale 0. One pass fills all scales
//   given in <scales> (comma separated, default 0,1,2); histograms get the suffix _s<k>, k = position in the list.
//   (Original v3 header follows.)
// Reco-level closure of the combinatoric subtraction, fill step (lead 23, 2026-12-12). One simulation sample per call.
// Input: the matched tree of sim_match_calib_v3.C made with the nominal arguments of the FULL response sets (cand_match_v3.sh, set nom,
//   JES emf, rhonf, sigma 0.107 + UE term), which keeps ALL reco jets (calibrated pT >= 5 GeV) with their truth match index. The response
//   pair trees cannot be used: they are built from the slimmed trees (matched reco jets only), so they have no combinatoric pairs.
// Selection = data (makeUnfoldingHists.C): |z| < 60, jets with pT >= RECO_PT_MIN (8 GeV), E >= 0, unsub E >= 0, jet_accept_eta;
//   an event with an accepted jet above the maximum reco bin is dropped; exclusive pair = two highest-pT accepted jets,
//   leading pT >= reco leading cut (25.01 GeV), sub-leading >= reco sub-leading cut (8.40 GeV). Eta-gap pairs = leading with every
//   other accepted jet, |delta eta| > 0.8 (the shape source of the data fit).
// Weights = createResponse_exclusive_v2_AA.cxx: combined sample weight of the truth leading pT (no acceptance), sample window veto,
//   per-class vertex and sumeT reweights of the FULL run directory (an event outside the reweight ranges is skipped for that class).
//   The class is selected only through the sumeT reweight, as in the response (DO_CENT_CUT false).
// Pair categories (reco legs matched / unmatched to a truth jet): MM, MU (leading matched), UM, UU; M12 = legs matched to the two
//   highest-pT truth jets (subset of MM). Truth-matched dijets (the closure reference) = MM.
// Output: per class c and reco bin (i, j): h_ex_<cat>_c<c>_<i>_<j> (32 bins over 0..pi) and h_etain_c<c>_<i>_<j>.
//   root -l -b -q 'comb_closure_fill_v4.C+("matched.root","jet10e","binning_AA.config","nevents.txt","rwdir","out.root",-1,"0,1,2")'

#include <read_binning.h>

#include <TFile.h>
#include <TEnv.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TSystem.h>

#include <cstdlib>
#include <TMath.h>
#include <TTree.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

int comb_closure_fill_v11( const std::string & infile = "matched.root",
                          const std::string & sample = "jet10e",
                          const std::string & config = "binning_AA.config",
                          const std::string & neventsfile = "nevents.txt",
                          const std::string & rwdir = ".",
                          const std::string & outfile = "comb_closure_fill.root",
                          const long maxev = -1,
                          const std::string & scales = "0,1,2" )
{
    read_binning rb( config.c_str() );
    const int nbins = rb.get_nbins();
    float ipt_bins[64]; rb.get_pt_bins( ipt_bins );
    const int ncls = rb.get_number_centrality_bins();
    const float reco_lead = rb.get_reco_leading_cut(), reco_sub = rb.get_reco_subleading_cut(), reco_min = rb.get_reco_pt_min_cut();
    const float etacut_bkg = rb.get_eta_cut_bkg();
    std::vector< double > scl;
    { std::string cur; for ( char ch : scales + "," ) { if ( ch == ',' ) { if ( !cur.empty() ) scl.push_back( atof( cur.c_str() ) ); cur.clear(); } else cur += ch; } }
    if ( scl.empty() ) { std::cout << "ERROR: no scales" << std::endl; return 1; }
    const int nsc = scl.size();
    const int max_reco_bin = rb.get_maximum_reco_bin(), lead_bin0 = rb.get_reco_leading_bin(), sub_bin0 = rb.get_reco_subleading_bin();
    const double vtx_cut = rb.get_vtx_cut();
    const std::string cmode = gSystem->Getenv( "CC_CENTMODE" ) ? gSystem->Getenv( "CC_CENTMODE" ) : "";
    const bool ppg22_mode = cmode == "2";
    const bool cent_mode = cmode == "1" || ppg22_mode;
    const bool classcut_mode = cmode == "3";   // v11desk
    if ( classcut_mode ) std::cout << "CC_CENTMODE 3: class cut x z-vertex x sum-E_T reweight" << std::endl;
    // PPG22 min-bias weight table (createResponse_exclusive_v5_AA.cxx)
    std::vector< double > p_lo, p_hi, p_w;
    if ( ppg22_mode )
    {
        const std::string wf = gSystem->Getenv( "CC_PPG22_FILE" ) ? gSystem->Getenv( "CC_PPG22_FILE" )
                             : std::string( gSystem->Getenv( "DIJET_ANA" ) ? gSystem->Getenv( "DIJET_ANA" ) : "." ) + "/output/ue_smearing/ue_mb_lead24_20261213/ue_mb_mb_unscaled_weight.txt";
        const double minsim = gSystem->Getenv( "CC_PPG22_MINSIM" ) ? atof( gSystem->Getenv( "CC_PPG22_MINSIM" ) ) : 20.0;
        std::ifstream wt( wf ); if ( !wt ) { std::cout << "ERROR: cannot read " << wf << std::endl; return 1; }
        std::string l;
        while ( std::getline( wt, l ) )
        {
            if ( l.empty() || l[0] == '#' ) continue;
            double xlo = 0, xhi = 0, nd = 0, nsim = 0, w = 0;
            if ( sscanf( l.c_str(), "%lf %lf %lf %lf %lf", &xlo, &xhi, &nd, &nsim, &w ) != 5 ) continue;
            if ( nsim < minsim || !( w > 0 ) ) continue;
            p_lo.push_back( xlo ); p_hi.push_back( xhi ); p_w.push_back( w );
        }
        if ( p_w.size() < 2 ) { std::cout << "ERROR: " << wf << " has " << p_w.size() << " usable bins" << std::endl; return 1; }
        std::cout << "PPG22 weight table " << wf << ": " << p_w.size() << " bins, sum E_T " << p_lo.front() << " .. " << p_hi.back() << " GeV" << std::endl;
    }
    auto ppg22_weight = [&]( double x ) -> double
    {
        if ( x < p_lo.front() ) return p_w.front();
        if ( x >= p_hi.back() ) return p_w.back();
        for ( size_t k = 0; k < p_w.size(); ++k ) if ( x >= p_lo[k] && x < p_hi[k] ) return p_w[k];
        size_t kb = 0; double db = 1e30;
        for ( size_t k = 0; k < p_w.size(); ++k ) { const double d = std::fabs( x - 0.5 * ( p_lo[k] + p_hi[k] ) ); if ( d < db ) { db = d; kb = k; } }
        return p_w[kb];
    };
    float cedge[16]; rb.get_centrality_bins( cedge );
    std::cout << "weight mode: " << ( ppg22_mode ? "PPG22 sum eT x " : "" ) << ( cent_mode ? "centrality (cut on cent, z-vertex x centrality weight)" : "sum eT (v4)" ) << std::endl;
    std::cout << "reco cuts " << reco_lead << " / " << reco_sub << ", jet min " << reco_min << ", max reco bin " << max_reco_bin << " (" << ipt_bins[max_reco_bin] << ")" << std::endl;

    // ---- sample weights (createResponse_exclusive_v2_AA.cxx, combined mode) ----
    const int ns = rb.get_n_samples(), iref = rb.get_sample_ref();
    std::vector< double > nev( ns ), cs( ns ), smax( ns, -1. ); std::vector< float > sb( ns + 1 );
    std::vector< std::vector< std::array< double, 3 > > > turnon( ns );
    int isample = -1;
    {
        std::string dir = neventsfile.substr( 0, neventsfile.find_last_of( '/' ) );
        if ( neventsfile.find( '/' ) == std::string::npos ) dir = ".";
        for ( int k = 0; k < ns; ++k ) { nev[k] = rb.get_n_events( k, dir ); cs[k] = rb.get_xsec( k ); if ( rb.get_sample_name( k ) == sample ) isample = k; }
        for ( int k = 0; k <= ns; ++k ) sb[k] = rb.get_sample_boundary( k );
        auto split = []( const std::string & s, char c ) { std::vector< std::string > o; std::string cur; for ( char ch : s ) { if ( ch == c ) { o.push_back( cur ); cur.clear(); } else cur += ch; } if ( !cur.empty() ) o.push_back( cur ); return o; };
        TEnv env( config.c_str() );
        for ( const auto & it : split( env.GetValue( "SAMPLE_MAX", "" ), ',' ) ) { auto f = split( it, ':' ); if ( f.size() == 2 ) for ( int k = 0; k < ns; ++k ) if ( rb.get_sample_name( k ) == f[0] ) smax[k] = atof( f[1].c_str() ); }
        for ( const auto & it : split( env.GetValue( "SAMPLE_TURNON", "" ), ',' ) ) { auto f = split( it, ':' ); if ( f.size() == 4 ) for ( int k = 0; k < ns; ++k ) if ( rb.get_sample_name( k ) == f[0] ) turnon[k].push_back( { atof( f[1].c_str() ), atof( f[2].c_str() ), atof( f[3].c_str() ) } ); }
    }
    if ( isample < 0 ) { std::cout << "ERROR: sample " << sample << " not in SAMPLES" << std::endl; return 1; }
    for ( int k = 0; k < ns; ++k ) if ( !( nev[k] > 0 ) ) { std::cout << "ERROR: no event count for " << rb.get_sample_name( k ) << std::endl; return 1; }
    auto s_eff = [&]( int k, float pt ) { for ( const auto & t : turnon[k] ) if ( pt >= t[0] && pt < t[1] ) return t[2]; return 1.0; };
    auto in_window = [&]( float pt ) { return sb[isample] > 0 && pt >= sb[isample] && pt < sb[ns] && ( smax[isample] < 0 || pt < smax[isample] ); };
    auto sample_weight = [&]( float pt )
    {
        double lumi = 0; for ( int k = 0; k < ns; ++k ) if ( sb[k] > 0 && pt >= sb[k] && ( smax[k] < 0 || pt < smax[k] ) ) lumi += s_eff( k, pt ) * nev[k] / cs[k];
        return lumi > 0 ? ( nev[iref] / cs[iref] ) / lumi : 0.0;
    };
    std::cout << "sample " << sample << " (" << isample << "), window from " << sb[isample] << ( smax[isample] > 0 ? Form( " to %g", smax[isample] ) : "" ) << ", N = " << nev[isample] << std::endl;

    // ---- per-class reweights ----
    std::vector< TH1D * > h_vtx( ncls, nullptr ), h_se( ncls, nullptr ), h_ce( ncls, nullptr );
    for ( int c = 0; c < ncls; ++c )
    {
        if ( cent_mode )
        {
            TFile fc( Form( "%s/centrality/centrality_reweight_AA_cent_%d_r03_nominal.root", rwdir.c_str(), c ) );
            if ( fc.IsZombie() || !fc.Get( "h_centrality_reweight" ) ) { std::cout << "ERROR: centrality reweight of class " << c << " in " << rwdir << std::endl; return 1; }
            h_ce[c] = (TH1D *) fc.Get( "h_centrality_reweight" )->Clone( Form( "rw_ce_%d", c ) ); h_ce[c]->SetDirectory( nullptr );
        }
        TFile fv( Form( "%s/vertex/vertex_reweight_AA_cent_%d_r03_nominal.root", rwdir.c_str(), c ) ), fs( Form( "%s/sumeT/sumeT_reweight_AA_cent_%d_r03_nominal.root", rwdir.c_str(), c ) );
        if ( fv.IsZombie() || fs.IsZombie() || !fv.Get( "h_mbd_reweight" ) || !fs.Get( "h_sumeT_reweight" ) ) { std::cout << "ERROR: reweight files of class " << c << " in " << rwdir << std::endl; return 1; }
        h_vtx[c] = (TH1D *) fv.Get( "h_mbd_reweight" )->Clone( Form( "rw_vtx_%d", c ) ); h_vtx[c]->SetDirectory( nullptr );
        h_se[c] = (TH1D *) fs.Get( "h_sumeT_reweight" )->Clone( Form( "rw_se_%d", c ) ); h_se[c]->SetDirectory( nullptr );
    }

    auto * f = TFile::Open( infile.c_str() );
    if ( !f || f->IsZombie() ) { std::cout << "ERROR: cannot open " << infile << std::endl; return 1; }
    auto * t = (TTree *) f->Get( "T" );
    if ( !t ) { std::cout << "ERROR: no tree T in " << infile << std::endl; return 1; }
    t->SetBranchStatus( "*", 0 );
    float zvrtx = 0, sumeT = 0; int cent = -1;
    std::vector< float > *tpt = nullptr, *jpt = nullptr, *jE = nullptr, *juE = nullptr, *jeta = nullptr, *jphi = nullptr;
    std::vector< int > *jacc = nullptr, *jtm = nullptr;
    std::vector< float > *teta = nullptr, *tphi = nullptr; std::vector< int > *tacc = nullptr, *trm = nullptr;
    auto on = [t]( const char * n, void * a ) { t->SetBranchStatus( n, 1 ); t->SetBranchAddress( n, a ); };
    on( "zvrtx", &zvrtx ); on( "sumeT", &sumeT ); on( "cent", &cent ); on( "truth_jet_pT", &tpt );
    on( "truth_jet_eta", &teta ); on( "truth_jet_phi", &tphi ); on( "truth_jet_accept_eta", &tacc ); on( "truth_jet_reco_match_idx", &trm );
    on( "jet_pT", &jpt ); on( "jet_E", &jE ); on( "jet_unsub_E", &juE ); on( "jet_eta", &jeta ); on( "jet_phi", &jphi );
    on( "jet_accept_eta", &jacc ); on( "jet_truth_match_idx", &jtm );

    // injected trends of the config (data trend), per class
    std::vector< std::array< double, 4 > > trend( ncls );
    {
        TEnv envt( config.c_str() );
        for ( int c = 0; c < ncls; ++c )
        {
            trend[c] = { 0, 0, 0, 0 };
            sscanf( envt.GetValue( Form( "FLOW_A2_TREND_C%d", c ), "0:0" ), "%lf:%lf", &trend[c][0], &trend[c][1] );
            sscanf( envt.GetValue( Form( "FLOW_A3_TREND_C%d", c ), "0:0" ), "%lf:%lf", &trend[c][2], &trend[c][3] );
        }
    }
    auto inj_w = [&]( int c, double s, float pt2, double d )
    {
        if ( s == 0 ) return 1.0;
        const double v2 = std::min( 0.5, std::max( 0.0, s * ( trend[c][0] + trend[c][1] * pt2 ) ) ), v3 = std::min( 0.5, std::max( 0.0, s * ( trend[c][2] + trend[c][3] * pt2 ) ) );
        return std::max( 0.0, 1 + 2 * v2 * std::cos( 2 * d ) + 2 * v3 * std::cos( 3 * d ) );
    };
    TFile * fout = TFile::Open( outfile.c_str(), "RECREATE" );
    if ( !fout || fout->IsZombie() ) { std::cout << "ERROR: cannot create " << outfile << std::endl; return 1; }
    const std::vector< std::string > cats = { "all", "MM", "MU", "UM", "UU", "M12" };
    // hs[k][c][cat][i][j]; only the bins the data fills (i >= reco leading bin, sub_bin0 <= j <= i); k = scale index
    using Set = std::vector< std::vector< std::vector< std::vector< TH1D * > > > >;
    std::vector< Set > hs( nsc, Set( ncls, std::vector< std::vector< std::vector< TH1D * > > >( cats.size() + 1, std::vector< std::vector< TH1D * > >( nbins, std::vector< TH1D * >( nbins, nullptr ) ) ) ) );
    for ( int k0 = 0; k0 < nsc; ++k0 )
        for ( int c = 0; c < ncls; ++c )
            for ( int i = lead_bin0; i < max_reco_bin; ++i )
                for ( int j = 0; j <= i; ++j )
                {
                    for ( size_t k = 0; k < cats.size(); ++k ) { hs[k0][c][k][i][j] = new TH1D( Form( "h_ex_%s_c%d_%d_%d_s%d", cats[k].c_str(), c, i, j, k0 ), ";#Delta#phi [rad];weighted pairs", 32, 0, TMath::Pi() ); hs[k0][c][k][i][j]->Sumw2(); }
                    hs[k0][c][cats.size()][i][j] = new TH1D( Form( "h_etain_c%d_%d_%d_s%d", c, i, j, k0 ), ";#Delta#phi [rad];weighted pairs", 32, 0, TMath::Pi() ); hs[k0][c][cats.size()][i][j]->Sumw2();
                }
    // v8 overlap histograms: [c][i][j] near, [c][s][i][j] per partner status, [c][j] dR x status in signal window and sideband
    const int nst = 5;
    std::vector< std::vector< std::vector< TH1D * > > > hu_near( ncls, std::vector< std::vector< TH1D * > >( nbins, std::vector< TH1D * >( nbins, nullptr ) ) );
    std::vector< std::vector< std::vector< std::vector< TH1D * > > > > hu_st( ncls, std::vector< std::vector< std::vector< TH1D * > > >( nst, std::vector< std::vector< TH1D * > >( nbins, std::vector< TH1D * >( nbins, nullptr ) ) ) );
    std::vector< std::vector< TH2D * > > h_drs( ncls, std::vector< TH2D * >( nbins, nullptr ) ), h_drb( ncls, std::vector< TH2D * >( nbins, nullptr ) );
    for ( int c = 0; c < ncls; ++c )
    {
        for ( int j = 0; j < max_reco_bin; ++j )
        {
            h_drs[c][j] = new TH2D( Form( "h_drst_sig_c%d_%d", c, j ), ";#DeltaR(jet_{2}, truth partner);partner status", 40, 0, 10, nst, 0, nst ); h_drs[c][j]->Sumw2();
            h_drb[c][j] = new TH2D( Form( "h_drst_sb_c%d_%d", c, j ), ";#DeltaR(jet_{2}, truth partner);partner status", 40, 0, 10, nst, 0, nst ); h_drb[c][j]->Sumw2();
        }
        for ( int i = lead_bin0; i < max_reco_bin; ++i )
            for ( int j = 0; j <= i; ++j )
            {
                hu_near[c][i][j] = new TH1D( Form( "h_exU_near_c%d_%d_%d", c, i, j ), ";#Delta#phi [rad];weighted pairs", 32, 0, TMath::Pi() ); hu_near[c][i][j]->Sumw2();
                for ( int s = 0; s < nst; ++s ) { hu_st[c][s][i][j] = new TH1D( Form( "h_exU_st%d_c%d_%d_%d", s, c, i, j ), ";#Delta#phi [rad];weighted pairs", 32, 0, TMath::Pi() ); hu_st[c][s][i][j]->Sumw2(); }
            }
    }
    const double k_near_dr = 0.6, k_sig_lo = 7.0 * TMath::Pi() / 8.0, k_sb_lo = 0.8, k_sb_hi = 2.5;
    TH1D * h_nev = new TH1D( "h_nev", "events read, in window, with a pair;;", 3, 0, 3 );
    const double maxratio = gSystem->Getenv( "CC_MAXRATIO" ) ? atof( gSystem->Getenv( "CC_MAXRATIO" ) ) : 2.5;
    std::cout << "spike cut: pT,1 / truth leading <= " << maxratio << ( maxratio > 0 ? "" : " (off)" ) << std::endl;
    TH1D * h_cut = new TH1D( "h_cut", "events with a leading jet >= reco_lead: before, after the pT,1 / truth-leading cut;;", 2, 0, 2 );
    std::vector< std::array< double, 6 > > top;   // w, tlead, pT1, pT2, cent, class
    TH1D * h_wsum = new TH1D( "h_wsum", "sum of weights of events with an exclusive pair per class;class;", ncls, 0, ncls );
    // v9desk: extended truth axis and the all-jet response
    const int k_ext = 4, NE = nbins + k_ext, NT = NE * NE + 1;
    std::vector< double > ext( NE + 1 );
    for ( int q = 0; q <= NE; ++q ) ext[q] = q < k_ext ? ipt_bins[0] * std::pow( ipt_bins[1] / ipt_bins[0], q - k_ext ) : ipt_bins[q - k_ext];
    auto ebin = [&]( float pt ) { for ( int q = 0; q < NE; ++q ) if ( pt >= ext[q] && pt < ext[q + 1] ) return q; return -1; };
    std::vector< TH2D * > h_rw( ncls ), h_rs( ncls ), h_rm( ncls ); std::vector< TH1D * > h_tr( ncls );
    for ( int c = 0; c < ncls; ++c )
    {
        h_rw[c] = new TH2D( Form( "h_resp_win_c%d", c ), ";reco cell i*nbins+j;truth cell (extended)", nbins * nbins, 0, nbins * nbins, NT, 0, NT );
        h_rs[c] = new TH2D( Form( "h_resp_sb_c%d", c ), ";reco cell i*nbins+j;truth cell (extended)", nbins * nbins, 0, nbins * nbins, NT, 0, NT );
        h_tr[c] = new TH1D( Form( "h_truth_c%d", c ), ";truth cell (extended);weighted events", NT, 0, NT );
        h_rm[c] = new TH2D( Form( "h_respM_c%d", c ), ";reco cell i*nbins+j (matched-only pair);truth cell (extended)", nbins * nbins, 0, nbins * nbins, NT, 0, NT );
    }
    TH1D * h_ext = new TH1D( "h_ext_edges", "extended truth edges;q;GeV", NE + 1, 0, NE + 1 );
    for ( int q = 0; q <= NE; ++q ) h_ext->SetBinContent( q + 1, ext[q] );

    auto ptbin = [&]( float pt ) { for ( int ib = 0; ib < nbins; ++ib ) if ( pt >= ipt_bins[ib] && pt < ipt_bins[ib + 1] ) return ib; return nbins; };
    auto dphi_of = []( float a, float b ) { double d = std::fabs( a - b ); if ( d > TMath::Pi() ) d = 2 * TMath::Pi() - d; return d; };

    const int parity = gSystem->Getenv( "CC_PARITY" ) ? std::atoi( gSystem->Getenv( "CC_PARITY" ) ) : -1;
    std::cout << "CC_PARITY " << parity << " (-1 = all entries)" << std::endl;
    const long nent = ( maxev > 0 && maxev < t->GetEntries() ) ? maxev : t->GetEntries();
    for ( long ie = 0; ie < nent; ++ie )
    {
        if ( parity >= 0 && ( ie % 2 ) != parity ) continue;
        t->GetEntry( ie );
        h_nev->Fill( 0.5 );
        if ( std::fabs( zvrtx ) > vtx_cut ) continue;
        float tlead = -1; int t0 = -1, t1 = -1;
        for ( int k = 0; k < (int) tpt->size(); ++k )
        {
            const float p = tpt->at( k );
            if ( p > tlead ) { tlead = p; }
            if ( t0 < 0 || p > tpt->at( t0 ) ) { t1 = t0; t0 = k; } else if ( t1 < 0 || p > tpt->at( t1 ) ) { t1 = k; }
        }
        if ( !in_window( tlead ) ) continue;
        h_nev->Fill( 1.5 );
        const double ws = sample_weight( tlead );
        // v9desk: extended truth cell of the event and the class weights (as below), truth normalisation for every event
        int tcell = NT - 1;
        if ( t0 >= 0 && t1 >= 0 && tacc->at( t0 ) == 1 && tacc->at( t1 ) == 1 && dphi_of( tphi->at( t0 ), tphi->at( t1 ) ) > 7.0 * TMath::Pi() / 8.0 )
        {
            const int a = ebin( tpt->at( t0 ) ), b = ebin( tpt->at( t1 ) );
            if ( a >= 0 && b >= 0 && tpt->at( t0 ) >= ipt_bins[1] ) tcell = a * NE + b;
        }
        auto wclass = [&]( int c ) -> double
        {
            const int bv = h_vtx[c]->FindBin( zvrtx ), bs = h_se[c]->FindBin( sumeT );
            if ( cent_mode )
            {
                if ( !( cent >= cedge[c] && cent < cedge[c + 1] ) ) return 0.0;
                const int bc = h_ce[c]->FindBin( cent );
                if ( bv < 1 || bv > h_vtx[c]->GetNbinsX() || bc < 1 || bc > h_ce[c]->GetNbinsX() ) return 0.0;
                double w = ws * std::max( 0.0, h_vtx[c]->GetBinContent( bv ) ) * std::max( 0.0, h_ce[c]->GetBinContent( bc ) );
                if ( ppg22_mode ) w *= ppg22_weight( sumeT );
                return w;
            }
            if ( classcut_mode && !( cent >= cedge[c] && cent < cedge[c + 1] ) ) return 0.0;
            if ( bv < 1 || bv > h_vtx[c]->GetNbinsX() || bs < 1 || bs > h_se[c]->GetNbinsX() ) return 0.0;
            return ws * std::max( 0.0, h_vtx[c]->GetBinContent( bv ) ) * std::max( 0.0, h_se[c]->GetBinContent( bs ) );
        };
        for ( int c = 0; c < ncls; ++c ) { const double wc = wclass( c ); if ( wc > 0 ) h_tr[c]->Fill( tcell + 0.5, wc ); }
        // v9desk: matched-only reco pair of the nominal response
        {
            int m1 = -1, m2 = -1;
            for ( int k = 0; k < (int) jpt->size(); ++k )
            {
                if ( jtm->at( k ) < 0 || jpt->at( k ) < reco_min || jE->at( k ) < 0 || jacc->at( k ) != 1 ) continue;
                if ( m1 < 0 || jpt->at( k ) > jpt->at( m1 ) ) { m2 = m1; m1 = k; } else if ( m2 < 0 || jpt->at( k ) > jpt->at( m2 ) ) { m2 = k; }
            }
            if ( m1 >= 0 && m2 >= 0 && jpt->at( m1 ) >= reco_lead && jpt->at( m1 ) < ipt_bins[max_reco_bin] && jpt->at( m2 ) >= reco_sub
                 && dphi_of( jphi->at( m1 ), jphi->at( m2 ) ) >= 7.0 * TMath::Pi() / 8.0 )
            {
                const int rc = ptbin( jpt->at( m1 ) ) * nbins + ptbin( jpt->at( m2 ) );
                for ( int c = 0; c < ncls; ++c ) { const double wc = wclass( c ); if ( wc > 0 ) h_rm[c]->Fill( rc + 0.5, tcell + 0.5, wc ); }
            }
        }
        // accepted jets
        std::vector< int > good; bool bad = false;
        for ( int k = 0; k < (int) jpt->size(); ++k )
        {
            if ( jpt->at( k ) < reco_min || jE->at( k ) < 0 || juE->at( k ) < 0 || jacc->at( k ) != 1 ) continue;
            if ( jpt->at( k ) >= ipt_bins[max_reco_bin] ) { bad = true; continue; }
            good.push_back( k );
        }
        if ( bad || good.size() < 2 ) continue;
        std::sort( good.begin(), good.end(), [&]( int a, int b ) { return jpt->at( a ) > jpt->at( b ); } );
        const int l1 = good[0], l2 = good[1];
        if ( jpt->at( l1 ) < reco_lead ) continue;
        h_cut->Fill( 0.5 );
        if ( maxratio > 0 && jpt->at( l1 ) > maxratio * tlead ) continue;
        h_cut->Fill( 1.5 );
        const int i = ptbin( jpt->at( l1 ) );
        h_nev->Fill( 2.5 );
        const bool m1 = jtm->at( l1 ) >= 0, m2 = jtm->at( l2 ) >= 0;
        const int cat = m1 ? ( m2 ? 1 : 2 ) : ( m2 ? 3 : 4 );
        const bool m12 = m1 && m2 && ( ( jtm->at( l1 ) == t0 && jtm->at( l2 ) == t1 ) || ( jtm->at( l1 ) == t1 && jtm->at( l2 ) == t0 ) );
        // v8: truth partner of the leading leg, its status and its distance to l2
        const int tp = ( m1 && jtm->at( l1 ) == t1 ) ? t0 : t1;
        int pst = 0; double pdr = 9.5;
        if ( tp >= 0 )
        {
            double dp = std::fabs( jphi->at( l2 ) - tphi->at( tp ) ); if ( dp > TMath::Pi() ) dp = 2 * TMath::Pi() - dp;
            pdr = std::min( 9.5, std::sqrt( dp * dp + std::pow( jeta->at( l2 ) - teta->at( tp ), 2 ) ) );
            if ( tpt->at( tp ) < reco_sub || tacc->at( tp ) != 1 ) pst = 1;
            else if ( trm->at( tp ) >= 0 ) pst = trm->at( tp ) == l2 ? 4 : 2;   // 4: l2 is the partner (non-M12 only when l1 is unmatched)
            else pst = 3;
        }
        const bool near = pdr < k_near_dr;
        for ( int c = 0; c < ncls; ++c )
        {
            const int bv = h_vtx[c]->FindBin( zvrtx ), bs = h_se[c]->FindBin( sumeT );
            double w = 0;
            if ( cent_mode )
            {
                if ( !( cent >= cedge[c] && cent < cedge[c + 1] ) ) continue;
                const int bc = h_ce[c]->FindBin( cent );
                if ( bv < 1 || bv > h_vtx[c]->GetNbinsX() || bc < 1 || bc > h_ce[c]->GetNbinsX() ) continue;
                w = ws * std::max( 0.0, h_vtx[c]->GetBinContent( bv ) ) * std::max( 0.0, h_ce[c]->GetBinContent( bc ) );
                if ( ppg22_mode ) w *= ppg22_weight( sumeT );
            }
            else
            {
                if ( classcut_mode && !( cent >= cedge[c] && cent < cedge[c + 1] ) ) continue;
                if ( bv < 1 || bv > h_vtx[c]->GetNbinsX() || bs < 1 || bs > h_se[c]->GetNbinsX() ) continue;
                w = ws * std::max( 0.0, h_vtx[c]->GetBinContent( bv ) ) * std::max( 0.0, h_se[c]->GetBinContent( bs ) );
            }
            if ( !( w > 0 ) ) continue;
            h_wsum->Fill( c + 0.5, w );
            top.push_back( { w, tlead, jpt->at( l1 ), jpt->at( l2 ), (double) cent, (double) c } );
            if ( top.size() > 200 ) { std::sort( top.begin(), top.end(), []( const auto & a, const auto & b ) { return a[0] > b[0]; } ); top.resize( 10 ); }
            if ( jpt->at( l2 ) >= reco_sub )
            {
                const int j = ptbin( jpt->at( l2 ) );
                const double d = dphi_of( jphi->at( l1 ), jphi->at( l2 ) );
                for ( int k0 = 0; k0 < nsc; ++k0 )
                {
                    const double wi = cat == 1 ? w : w * inj_w( c, scl[k0], jpt->at( l2 ), d );   // MM pairs stay unmodulated
                    hs[k0][c][0][i][j]->Fill( d, wi ); hs[k0][c][cat][i][j]->Fill( d, wi );
                    if ( m12 ) hs[k0][c][5][i][j]->Fill( d, wi );
                }
                if ( d > k_sig_lo ) h_rw[c]->Fill( i * nbins + j + 0.5, tcell + 0.5, w );
                else if ( d > k_sb_lo && d < k_sb_hi ) h_rs[c]->Fill( i * nbins + j + 0.5, tcell + 0.5, w );
                if ( !m12 )
                {
                    const double wu = cat == 1 ? w : w * inj_w( c, scl[0], jpt->at( l2 ), d );
                    if ( near ) hu_near[c][i][j]->Fill( d, wu );
                    hu_st[c][pst][i][j]->Fill( d, wu );
                    if ( d > k_sig_lo ) h_drs[c][j]->Fill( pdr, pst + 0.5, wu );
                    else if ( d > k_sb_lo && d < k_sb_hi ) h_drb[c][j]->Fill( pdr, pst + 0.5, wu );
                }
            }
            for ( size_t q = 1; q < good.size(); ++q )
            {
                const int k = good[q];
                if ( jpt->at( k ) < reco_sub ) continue;
                if ( std::fabs( jeta->at( l1 ) - jeta->at( k ) ) <= etacut_bkg ) continue;
                const double dk = dphi_of( jphi->at( l1 ), jphi->at( k ) );
                for ( int k0 = 0; k0 < nsc; ++k0 ) hs[k0][c][cats.size()][i][ptbin( jpt->at( k ) )]->Fill( dk, w * inj_w( c, scl[k0], jpt->at( k ), dk ) );
            }
        }
    }
    (void) sub_bin0;
    std::sort( top.begin(), top.end(), []( const auto & a, const auto & b ) { return a[0] > b[0]; } );
    if ( top.size() > 10 ) top.resize( 10 );
    std::cout << "spike cut: " << h_cut->GetBinContent( 1 ) << " events before, " << h_cut->GetBinContent( 2 ) << " after" << std::endl;
    for ( const auto & e : top ) std::cout << "top weight " << e[0] << " tlead " << e[1] << " pT1 " << e[2] << " pT2 " << e[3] << " cent " << e[4] << " class " << e[5] << std::endl;
    std::cout << "events read " << h_nev->GetBinContent( 1 ) << ", in window " << h_nev->GetBinContent( 2 ) << ", with a leading jet >= " << reco_lead << ": " << h_nev->GetBinContent( 3 ) << std::endl;
    fout->cd(); fout->Write(); fout->Close();
    std::cout << "Wrote " << outfile << std::endl;
    return 0;
}
#endif
