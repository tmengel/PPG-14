// sim_match_calib_v3.C (2026-12-22): sim_match_calib_v2.C plus one new last argument raw_pt, for the September ladder
// (docs/SEPT_LADDER.md, element E6). raw_pt = 0: identical to v2 (same code path, same RNG sequence). raw_pt = 1: the reco jets
// are taken at their RAW (uncalibrated, UE-subtracted) pT, <coll>_jet_pT, instead of the calibrated <coll>_jet_calib_<jes>_pT: the
// calibrated branch is not read, jet_calib_pT := jet_raw_pT, the 5 GeV reco cut, ordering, matching and smearing act on the raw pT,
// and the UE factor kcal = calib / raw is 1. raw_pt = 1 requires aajes_file empty (the residual JES is defined on the calibrated
// scale; exit 2 otherwise). Header of v2 follows.
// sim_match_calib_v2.C (2026-12-17): truth-reco matching of the A2W_AAJES_IS response (12-17).
// Verbatim port of response_weights_20261216/macros/sim_match_calib_v13desk.C (function renamed), the macro that
// made the v16aajes response sets. Per reco jet: calibrated pT (EM-fraction JES, no in-situ: simulation) x Au+Au residual JES
// c(class, pT, f_EM) of output/calibrations/aa_residual_jes/aa_residual_jes_v1.root (same function as data_tree_v2.C), then matching,
// ordering, the pT-dependent JER term (JERSmear_dlis_2026-12-09, at the truth pT) and the UE term looked up at the event's HIJING-only
// sum E_T. Wrapper: condor/sim/match_aajes_v1.sh. Original header below.
// sim_match_calib_v13desk.C (2026-12-17, option (a)): v12desk plus the Au+Au EM-fraction
// residual JES of l30_aa_jes_v1.C applied to the calibrated reco pT before matching, ordering and smearing: pT -> c(class, pT, EM fraction) pT,
// the same function as condor_aajes/macros/data_tree_aajes_v1.C (bilinear in h_jes_corr_c<class>, pT frozen at 25 GeV below 25 GeV; class
// 0-10, 10-30, 30-50, >= 50 %). New last argument aajes_file; empty = v12desk exactly.
// --- v12desk header follows ---
// sim_match_calib_v12desk.C (2026-12-16): v11desk + the pT-dependent JER smearing instead of a fixed one,
// the resolution term of macros/preprocessing/matching/sim_match_calib.C:
//   jer_file, jer_hist (new last arguments, both non-empty): sigma = content of the histogram at the TRUTH pT of the matched truth jet (the
//   shift is sigma x truth pT, as in the flat mode); a reco jet without a match uses its calibrated pT; outside the axis the first / last bin
//   (counted and printed). smear_sigma is then ignored. Empty: v11desk exactly (flat smear_sigma).
// v11desk (2026-12-16: v10 with the SUM-E_T DEPENDENT UE term looked up at the event's EXACT
//   HIJING-only E'_T, the friend value of v10 (hij_branch, sumeT_hij_dat = 0.99 cemc + 1.29 ihcal + 1.34 ohcal on the data scale, clamped at 0).
//   ue_table (new last argument, non-empty): a sum-E_T table (output/ue_smearing/ue_mb_lead24_20261213/ue_mb_mb_unscaled_uesumet_core_applied.txt;
//   columns sumeT s d d_err zeroed, knots every 25 GeV) replaces the four class terms: ue_s = s(x), linear between knots, x clamped to the table
//   range. Everything else is v10 (matching, flat smearing, one truncated Gaussian per jet times kcal, same RNG sequence), so the pairs differ
//   from a v10 filling only through the UE width. Requires hij_list (the table is defined at the HIJING-only E'_T); the class terms are ignored.
//   root -l -b -q 'sim_match_calib_v11desk.C+("files.list","matched.root","rhonf","emf",-1,0.060,1,0,0,0,0,"hij.list","sumeT_hij_dat",1,"table.txt")'
// v10 (2026-12-14) = v3 (four centrality-class UE terms, same matching, smearing and RNG sequence, so the pairs and
//   their reco pT are IDENTICAL to a v3 filling with the same arguments) plus the HIJING-only sum E_T friend of v9, for the A2w filling
//   (12-14: the PPG22 min-bias / sim sum-E_T weight in addition to the z-vertex and centrality weights, looked up at the
//   HIJING sum E_T because the response is filled with embedded events). With hij_list given, the output "sumeT" is the friend value
//   hij_branch (clamped at 0 with hij_clamp = 1, as v9), "sumeT_emb" the embedded total (the v3 "sumeT") and "sumeT_hij_signed" the
//   unclamped friend value. The UE term is NOT looked up at it (class term by centrality, as v3). Friend checks as v9: file count,
//   entry count and per-file offsets must agree (exit 6), a non-finite value stops the job (exit 7). With hij_list empty: v3 plus sumeT_emb.
//   root -l -b -q 'sim_match_calib_v10.C+("files.list","matched.root","rhonf","emf",-1,0.060,1,0.763,1.124,0.615,0.0,"hij.list","sumeT_hij_dat",1)'
// Truth-reco jet matching for the embedding skims of the 2026-12 re-make (AnaTreev3 + R = 0.3 truth jets, embed_v001): sim_match_calib.C
// reading the chunk files directly (a list of files, TChain) instead of one merged skim. Matching, smearing, UE term, event
// selection, seeding and output tree are those of sim_match_calib.C (read its header); what changes is the input:
//   collection (rho, rhonf, sub1) and JES (emf | leg) are arguments: the reco jets are <coll>_jet_* with
//     jet_calib_pT := <coll>_jet_calib_emfrac_pT (emf) or <coll>_jet_calib_legacy_pT (leg). No in-situ factor (simulation).
//   Only reco jets with finite calibrated pT >= 5 GeV on the selected JES are used: AnaTreev3 keeps a jet if EITHER calibrated pT is
//   >= 5 GeV, so below 5 GeV the selected JES would be present only partly (the old skims kept all jets, no cut).
//   Rebuilt from the new tree: mbd_q = mbd_q_S + mbd_q_N; sumeT = sumeT_corr_{cemc,ihcal,ohcal} summed (AnaUtils::calc_sumeT per layer);
//   sumeT_<layer> = sumE_<layer> (raw good-tower energy, the old sumeT_<layer>); jet_R = truth_jet_R = 0.3;
//   jet_cemcfrac = emfrac, jet_ihcalfrac = ihcalfrac, jet_ohcalfrac = 1 - emfrac - ihcalfrac.
//   NOT in the new tree: psi2 and psi3 (the old ones are the HIJING generator event-plane angles of the event header). They are written
//   as -999. Downstream only the jet-v2 cross-check of createResponse_exclusive_v2_AA.cxx (JETV2_SCALE, off by default) uses them;
//   rhoflow_psi2 of the tree is the MEASURED sEPD plane, a different quantity, and is not substituted.
// The random generator is seeded per event from ( sample_id, segment, event_id, smear_seed ) as before (Jet10, Jet10n, Jet10m all have sample_id 10).
//   root -l -b -q 'sim_match_calib_v3.C+("files.list","matched.root","rhonf","emf",-1,0.107,1,0.763,1.124,0.615,0.0)'
#include <TFile.h>
#include <TH1.h>
#include <TH2.h>
#include <TChain.h>
#include <TTree.h>
#include <TSystem.h>
#include <TMath.h>
#include <TRandom3.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <numeric>
#include <string>
#include <vector>

void sim_match_calib_v3( const char * listfile, const char * outfile, const char * collection = "rhonf", const char * jes = "emf", long maxev = -1, const double smear_sigma = 0.0, const unsigned int smear_seed = 1,
                          const double ue0 = 0.0, const double ue1 = 0.0, const double ue2 = 0.0, const double ue3 = 0.0,
                          const char * hij_list = "", const char * hij_branch = "sumeT_hij_dat", const int hij_clamp = 1, const char * ue_table = "",
                          const char * jer_file = "", const char * jer_hist = "", const char * aajes_file = "", const int raw_pt = 0 )
{
    const double ue_sigma[4] = { ue0, ue1, ue2, ue3 };
    // v11desk: sum-E_T dependent UE term s(x), x = HIJING-only E'_T of the friend
    std::vector<double> tab_x, tab_s; const bool ue_tab = ue_table && ue_table[0];
    if ( ue_tab )
    {
        std::ifstream tin( ue_table ); if ( !tin ) { printf( "ERROR: cannot read UE table %s\n", ue_table ); gSystem->Exit( 8 ); }
        std::string l; while ( std::getline( tin, l ) ) { if ( l.empty() || l[0] == '#' ) continue; double x, sv; if ( sscanf( l.c_str(), "%lf %lf", &x, &sv ) == 2 ) { tab_x.push_back( x ); tab_s.push_back( sv ); } }
        if ( tab_x.size() < 2 ) { printf( "ERROR: UE table %s has %zu rows\n", ue_table, tab_x.size() ); gSystem->Exit( 8 ); }
        if ( !( hij_list && hij_list[0] ) ) { printf( "ERROR: the sum-E_T UE table needs the HIJING-only friend (hij_list)\n" ); gSystem->Exit( 8 ); }
        printf( "UE term from %s: %zu knots, s(%.0f) = %.3f ... s(%.0f) = %.3f GeV, at the friend's HIJING-only E'_T; class terms ignored\n", ue_table, tab_x.size(), tab_x.front(), tab_s.front(), tab_x.back(), tab_s.back() );
    }
    auto ue_of_x = [&]( double x ) { if ( x <= tab_x.front() ) return tab_s.front(); if ( x >= tab_x.back() ) return tab_s.back();
                                     for ( size_t q = 1; q < tab_x.size(); ++q ) if ( x < tab_x[q] ) { const double f = ( x - tab_x[q - 1] ) / ( tab_x[q] - tab_x[q - 1] ); return tab_s[q - 1] + f * ( tab_s[q] - tab_s[q - 1] ); } return tab_s.back(); };
    const bool ue_on = ue_tab || ue0 > 0 || ue1 > 0 || ue2 > 0 || ue3 > 0;
    // v12desk: resolution term from a file (as sim_match_calib.C)
    TH1 * h_jer = nullptr; long n_jer = 0, n_jer_below = 0, n_jer_above = 0;
    if ( std::string( jer_file ) != "" )
    {
        TFile * fj = TFile::Open( jer_file, "READ" ); TH1 * hj = ( fj && !fj->IsZombie() ) ? dynamic_cast<TH1 *>( fj->Get( jer_hist ) ) : nullptr;
        if ( !hj ) { printf( "ERROR: no histogram %s in %s\n", jer_hist, jer_file ); gSystem->Exit( 5 ); return; }
        h_jer = (TH1 *) hj->Clone( "h_jer_term" ); h_jer->SetDirectory( nullptr ); fj->Close();
        printf( "  resolution term %s of %s, %g - %g GeV\n", jer_hist, jer_file, h_jer->GetXaxis()->GetXmin(), h_jer->GetXaxis()->GetXmax() );
    }
    const bool jer_on = h_jer || smear_sigma > 0;
    TH2 * h_aj[4] = { nullptr, nullptr, nullptr, nullptr };
    if ( std::string( aajes_file ) != "" )
    {
        TFile * fa = TFile::Open( aajes_file, "READ" );
        for ( int c = 0; c < 4; ++c ) { TH2 * h = fa ? dynamic_cast<TH2 *>( fa->Get( Form( "h_jes_corr_c%d", c ) ) ) : nullptr; if ( !h ) { printf( "ERROR: no h_jes_corr_c%d in %s\n", c, aajes_file ); gSystem->Exit( 5 ); return; }
                                      h_aj[c] = (TH2 *) h->Clone( Form( "h_aj_%d", c ) ); h_aj[c]->SetDirectory( nullptr ); }
        fa->Close(); printf( "  Au+Au residual JES from %s (frozen below 25 GeV)\n", aajes_file );
    }
    auto aajes = [&]( int cent_pct, double pt, double emf ) -> double { if ( !h_aj[0] ) return 1.0; TH2 * h = h_aj[ cent_pct < 10 ? 0 : ( cent_pct < 30 ? 1 : ( cent_pct < 50 ? 2 : 3 ) ) ];
        const TAxis * ax = h->GetXaxis(), * ay = h->GetYaxis(); const double x = std::min( std::max( pt, 25.0 ), ax->GetBinCenter( ax->GetNbins() ) - 1e-6 );
        const double y = std::min( std::max( emf, ay->GetBinCenter( 1 ) + 1e-6 ), ay->GetBinCenter( ay->GetNbins() ) - 1e-6 ); return h->Interpolate( x, y ); };
    auto jer_sigma = [&]( double pt ) -> double { if ( !h_jer ) { return smear_sigma; }
                                                   ++n_jer; if ( pt < h_jer->GetXaxis()->GetXmin() ) { ++n_jer_below; } if ( pt >= h_jer->GetXaxis()->GetXmax() ) { ++n_jer_above; }
                                                   return h_jer->GetBinContent( std::min( h_jer->GetNbinsX(), std::max( 1, h_jer->GetXaxis()->FindFixBin( pt ) ) ) ); };
    const std::string coll = collection, jes_s = jes;
    if ( jes_s != "emf" && jes_s != "leg" ) { printf( "ERROR: JES must be emf or leg, not %s\n", jes ); gSystem->Exit( 2 ); }
    if ( raw_pt && std::string( aajes_file ) != "" ) { printf( "ERROR: raw_pt = 1 needs an empty aajes_file\n" ); gSystem->Exit( 2 ); }
    const std::string calname = raw_pt ? coll + "_jet_pT" : coll + ( jes_s == "emf" ? "_jet_calib_emfrac_pT" : "_jet_calib_legacy_pT" );
    if ( raw_pt ) printf( "RAW_PT: 1, reco jets at %s (no calibration)\n", calname.c_str() );
    auto accept_eta = []( float eta, float z, float R ) { const float az[3] = { 130.23, 170.299, 301.683 }, rr[3] = { 93.5, 127.503, 225.87 }; float lo = -999, hi = 999;
                                                          for ( int i = 0; i < 3; ++i ) { lo = std::max( lo, (float) std::asinh( ( -az[i] - z ) / rr[i] ) ); hi = std::min( hi, (float) std::asinh( ( az[i] - z ) / rr[i] ) ); } return eta >= lo + R && eta <= hi - R; };
    auto calc_dr = []( float e1, float p1, float e2, float p2 ) { float dp = std::fabs( p1 - p2 ); if ( dp > M_PI ) dp = 2 * M_PI - dp; return std::sqrt( ( e1 - e2 ) * ( e1 - e2 ) + dp * dp ); };
    TChain * t = new TChain( "T" ); { std::ifstream li( listfile ); std::string l; int nf = 0; while ( std::getline( li, l ) ) if ( !l.empty() ) { t->Add( l.c_str() ); ++nf; } if ( nf == 0 ) { printf( "ERROR: empty list %s\n", listfile ); gSystem->Exit( 2 ); } }
    if ( t->GetEntries() <= 0 || !t->GetBranch( calname.c_str() ) ) { printf( "ERROR: no tree T with %s in %s\n", calname.c_str(), listfile ); gSystem->Exit( 3 ); }
    float hij_set = -1, sumeT_emb = 0, sumeT_hij_signed = 0; const bool hij_on = hij_list && hij_list[0];
    TChain * th = nullptr;
    if ( hij_on )
    {
        th = new TChain( "hij" ); std::ifstream li( hij_list ); std::string l; while ( std::getline( li, l ) ) if ( !l.empty() ) th->Add( l.c_str() );
        if ( th->GetNtrees() != t->GetNtrees() || th->GetEntries() != t->GetEntries() ) { printf( "ERROR: friend %s: %d files %lld entries, main %d files %lld entries\n", hij_list, th->GetNtrees(), th->GetEntries(), t->GetNtrees(), t->GetEntries() ); gSystem->Exit( 6 ); }
        for ( int k = 0; k < t->GetNtrees(); ++k ) if ( th->GetTreeOffset()[k] != t->GetTreeOffset()[k] ) { printf( "ERROR: friend file %d not aligned (offset %lld vs %lld)\n", k, th->GetTreeOffset()[k], t->GetTreeOffset()[k] ); gSystem->Exit( 6 ); }
        if ( !th->GetBranch( hij_branch ) ) { printf( "ERROR: friend has no branch %s\n", hij_branch ); gSystem->Exit( 6 ); }
        th->SetBranchStatus( "*", 0 ); th->SetBranchStatus( hij_branch, 1 ); th->SetBranchAddress( hij_branch, &hij_set );
        printf( "HIJ-only sum ET from %s, branch %s: %d files\n", hij_list, hij_branch, th->GetNtrees() );
    }
    t->SetBranchStatus( "*", 0 );
    int event_id = -1, is_minbias = 0, cent = -1, sample_id = -1, segment = -1; float zvrtx = 0, qS = 0, qN = 0, se[3] = { 0, 0, 0 }, sr[3] = { 0, 0, 0 }, truth_zvtx = 0, maxpT_r04 = 0;
    const float truth_jet_R = 0.3, jet_R = 0.3, psi_unknown = -999.0;
    std::vector<float> *tE = nullptr, *tphi = nullptr, *teta = nullptr, *tpt = nullptr, *tppt = nullptr, *tpdr = nullptr; std::vector<int> *tfl = nullptr;
    std::vector<float> *jE = nullptr, *jphi = nullptr, *jeta = nullptr, *jraw = nullptr, *jcal = nullptr, *jupt = nullptr, *juE = nullptr, *jem = nullptr, *jih = nullptr;
    auto on = [t]( const std::string & n, void * a ) { if ( !t->GetBranch( n.c_str() ) ) { printf( "ERROR: missing branch %s\n", n.c_str() ); gSystem->Exit( 4 ); } t->SetBranchStatus( n.c_str(), 1 ); t->SetBranchAddress( n.c_str(), a ); };
    on( "event_id", &event_id ); on( "is_minbias", &is_minbias ); on( "cent", &cent ); on( "zvrtx", &zvrtx ); on( "mbd_q_S", &qS ); on( "mbd_q_N", &qN ); on( "sample_id", &sample_id ); on( "segment", &segment );
    on( "sumeT_corr_cemc", &se[0] ); on( "sumeT_corr_ihcal", &se[1] ); on( "sumeT_corr_ohcal", &se[2] ); on( "sumE_cemc", &sr[0] ); on( "sumE_ihcal", &sr[1] ); on( "sumE_ohcal", &sr[2] );
    on( "truth_zvtx", &truth_zvtx ); on( "truth_jet_maxpT_r04", &maxpT_r04 );
    on( "truth_jet_E", &tE ); on( "truth_jet_phi", &tphi ); on( "truth_jet_eta", &teta ); on( "truth_jet_pT", &tpt ); on( "truth_jet_flavor", &tfl ); on( "truth_jet_parton_pT", &tppt ); on( "truth_jet_parton_dr", &tpdr );
    on( coll + "_jet_E", &jE ); on( coll + "_jet_phi", &jphi ); on( coll + "_jet_eta", &jeta ); on( coll + "_jet_pT", &jraw ); if ( raw_pt ) jcal = new std::vector<float>(); else on( calname, &jcal ); on( coll + "_jet_unsub_pT", &jupt ); on( coll + "_jet_unsub_E", &juE );
    on( coll + "_jet_emfrac", &jem ); on( coll + "_jet_ihcalfrac", &jih );
    float psi2 = psi_unknown, psi3 = psi_unknown, mbd_q = 0, sumeT = 0, sumeT_cemc = 0, sumeT_ihcal = 0, sumeT_ohcal = 0, o_truth_jet_R = truth_jet_R, o_jet_R = jet_R;

    TFile * fout = TFile::Open( outfile, "RECREATE" ); if ( !fout || fout->IsZombie() ) { printf( "ERROR: cannot create %s\n", outfile ); gSystem->Exit( 5 ); }
    TTree * to = new TTree( "T", Form( "matched jets, %s, %s JES, jet_pT = calibrated pT smeared by %s (jet_calib_pT = unsmeared)", collection, jes, h_jer ? jer_hist : Form( "%.4f", smear_sigma ) ) );
    // truncated Gaussian, closed form (same as createResponse_exclusive_v2_AA.cxx)
    TRandom3 rng; const double smear_trunc = 0.5;
    auto smear_draw = [&]( double sigma ) -> double { if ( !( sigma > 0 ) ) return 0.0; const double hi = TMath::Freq( smear_trunc / sigma ); double u = ( 1.0 - hi ) + rng.Rndm() * ( 2.0 * hi - 1.0 );
                                        if ( u <= 0.0 ) u = 1e-16; if ( u >= 1.0 ) u = 1.0 - 1e-16; return sigma * TMath::NormQuantile( u ); };
    std::vector<float> oE, ophi, oeta, opt, oppt, opdr, rE, rphi, reta, rpt, rcal, rraw, rupt, ruE, rf[3]; std::vector<int> ofl, oacc, racc, t2r, r2t;
    to->Branch( "event_id", &event_id, "event_id/I" ); to->Branch( "is_minbias", &is_minbias, "is_minbias/I" ); to->Branch( "zvrtx", &zvrtx, "zvrtx/F" ); to->Branch( "cent", &cent, "cent/I" ); to->Branch( "psi2", &psi2, "psi2/F" ); to->Branch( "psi3", &psi3, "psi3/F" );
    to->Branch( "mbd_q", &mbd_q, "mbd_q/F" ); to->Branch( "sample_id", &sample_id, "sample_id/I" ); to->Branch( "segment", &segment, "segment/I" );
    to->Branch( "truth_jet_E", &oE ); to->Branch( "truth_jet_phi", &ophi ); to->Branch( "truth_jet_eta", &oeta ); to->Branch( "truth_jet_pT", &opt ); to->Branch( "truth_jet_accept_eta", &oacc );
    to->Branch( "truth_jet_flavor", &ofl ); to->Branch( "truth_jet_parton_pT", &oppt ); to->Branch( "truth_jet_parton_dr", &opdr ); to->Branch( "truth_zvtx", &truth_zvtx, "truth_zvtx/F" ); to->Branch( "truth_jet_R", &o_truth_jet_R, "truth_jet_R/F" ); to->Branch( "truth_jet_maxpT_r04", &maxpT_r04, "truth_jet_maxpT_r04/F" );
    to->Branch( "sumeT_cemc", &sumeT_cemc, "sumeT_cemc/F" ); to->Branch( "sumeT_ihcal", &sumeT_ihcal, "sumeT_ihcal/F" ); to->Branch( "sumeT_ohcal", &sumeT_ohcal, "sumeT_ohcal/F" ); to->Branch( "sumeT", &sumeT, "sumeT/F" ); to->Branch( "sumeT_emb", &sumeT_emb, "sumeT_emb/F" ); if ( hij_on ) to->Branch( "sumeT_hij_signed", &sumeT_hij_signed, "sumeT_hij_signed/F" );
    to->Branch( "jet_R", &o_jet_R, "jet_R/F" ); to->Branch( "jet_E", &rE ); to->Branch( "jet_phi", &rphi ); to->Branch( "jet_eta", &reta ); to->Branch( "jet_pT", &rpt ); to->Branch( "jet_calib_pT", &rcal ); to->Branch( "jet_raw_pT", &rraw ); to->Branch( "jet_unsub_pT", &rupt ); to->Branch( "jet_unsub_E", &ruE ); to->Branch( "jet_accept_eta", &racc );
    to->Branch( "jet_cemcfrac", &rf[0] ); to->Branch( "jet_ihcalfrac", &rf[1] ); to->Branch( "jet_ohcalfrac", &rf[2] ); to->Branch( "truth_jet_reco_match_idx", &t2r ); to->Branch( "jet_truth_match_idx", &r2t );
    to->SetAutoSave( 0 );

    const long n = maxev > 0 ? std::min( (Long64_t) maxev, t->GetEntries() ) : t->GetEntries(); long npass = 0, nneg = 0; const float max_dr = 0.75f * 0.3f;
    for ( long i = 0; i < n; ++i )
    {
        t->GetEntry( i ); if ( hij_on ) th->GetEntry( i ); if ( raw_pt ) *jcal = *jraw; if ( i % 500000 == 0 ) { printf( "  %ld / %ld\n", i, n ); fflush( stdout ); }
        if ( !is_minbias || std::fabs( zvrtx ) > 60.0 ) continue;
        mbd_q = qS + qN; sumeT_emb = se[0] + se[1] + se[2]; sumeT = sumeT_emb;
        if ( hij_on ) { if ( !std::isfinite( hij_set ) ) { printf( "ERROR: entry %ld (segment %d, event %d): HIJ-only sum ET not finite\n", i, segment, event_id ); gSystem->Exit( 7 ); } if ( hij_set < 0 ) ++nneg; sumeT_hij_signed = hij_set; sumeT = ( hij_clamp && hij_set < 0 ) ? 0.0f : hij_set; }
        sumeT_cemc = sr[0]; sumeT_ihcal = sr[1]; sumeT_ohcal = sr[2];
        const size_t nt = tpt->size();
        std::vector<size_t> it( nt ), ir; std::iota( it.begin(), it.end(), 0 );
        if ( h_aj[0] ) for ( size_t k = 0; k < jcal->size(); ++k ) if ( std::isfinite( jcal->at( k ) ) && jcal->at( k ) > 0 ) ( *jcal )[k] = jcal->at( k ) * aajes( cent, jcal->at( k ), jem->at( k ) );   // v13desk
        for ( size_t k = 0; k < jcal->size(); ++k ) if ( std::isfinite( jcal->at( k ) ) && jcal->at( k ) >= 5.0 ) ir.push_back( k );
        const size_t nr = ir.size();
        std::sort( it.begin(), it.end(), [&]( size_t a, size_t b ) { return tpt->at( a ) > tpt->at( b ); } ); std::sort( ir.begin(), ir.end(), [&]( size_t a, size_t b ) { return jcal->at( a ) > jcal->at( b ); } );
        oE.resize( nt ); ophi.resize( nt ); oeta.resize( nt ); opt.resize( nt ); oppt.resize( nt ); opdr.resize( nt ); ofl.resize( nt ); oacc.resize( nt );
        for ( size_t k = 0; k < nt; ++k ) { const size_t s = it[k]; oE[k] = tE->at( s ); ophi[k] = tphi->at( s ); oeta[k] = teta->at( s ); opt[k] = tpt->at( s ); oppt[k] = tppt->at( s ); opdr[k] = tpdr->at( s ); ofl[k] = tfl->at( s ); oacc[k] = accept_eta( oeta[k], zvrtx, truth_jet_R ) ? 1 : 0; }
        rE.resize( nr ); rphi.resize( nr ); reta.resize( nr ); rpt.resize( nr ); rcal.resize( nr ); rraw.resize( nr ); rupt.resize( nr ); ruE.resize( nr ); racc.resize( nr ); for ( int q = 0; q < 3; ++q ) rf[q].resize( nr );
        for ( size_t k = 0; k < nr; ++k ) { const size_t s = ir[k]; rE[k] = jE->at( s ); rphi[k] = jphi->at( s ); reta[k] = jeta->at( s ); rpt[k] = jcal->at( s ); rraw[k] = jraw->at( s ); rupt[k] = jupt->at( s ); ruE[k] = juE->at( s ); racc[k] = accept_eta( reta[k], zvrtx, jet_R ) ? 1 : 0;
                                            rf[0][k] = jem->at( s ); rf[1][k] = jih->at( s ); rf[2][k] = 1.0f - jem->at( s ) - jih->at( s ); }
        t2r.assign( nt, -1 ); r2t.assign( nr, -1 ); std::vector<bool> used( nr, false );
        for ( size_t a = 0; a < nt; ++a ) for ( size_t b = 0; b < nr; ++b ) { if ( used[b] ) continue; if ( calc_dr( oeta[a], ophi[a], reta[b], rphi[b] ) > max_dr ) continue; t2r[a] = b; r2t[b] = a; used[b] = true; break; }
        // smear the calibrated pT, then put the reco jets in smeared-pT order (all reco vectors and both match maps)
        rng.SetSeed( 1u + ( ( (unsigned int) sample_id * 1000003u ) ^ ( (unsigned int) segment * 7919u ) ^ ( (unsigned int) event_id * 2654435761u ) ^ ( smear_seed * 40503u ) ) );
        rcal = rpt;
        const int ue_class = ( cent < 0 || cent >= 90 ) ? -1 : ( cent < 10 ? 0 : ( cent < 30 ? 1 : ( cent < 50 ? 2 : 3 ) ) ); const double ue_s = ue_tab ? ue_of_x( sumeT ) : ( ue_class >= 0 ? ue_sigma[ue_class] : 0.0 );   // v11desk: sumeT = the friend's HIJING-only E'_T (clamped)
        for ( size_t k = 0; k < nr; ++k )
        {
            const double d = smear_draw( jer_sigma( r2t[k] >= 0 ? opt[r2t[k]] : rcal[k] ) ); rpt[k] = ( r2t[k] >= 0 ) ? rcal[k] + d * opt[r2t[k]] : rcal[k] * ( 1.0 + d );
            if ( ue_on ) { double g = rng.Gaus( 0.0, 1.0 ); while ( std::fabs( g ) > 3.0 ) g = rng.Gaus( 0.0, 1.0 );   // drawn for every jet so the sequence does not depend on the class
                           const double kcal = rraw[k] > 1.0 ? std::min( 2.5, std::max( 0.8, (double) rcal[k] / rraw[k] ) ) : 1.3; rpt[k] += g * ue_s * kcal; }
        }
        if ( jer_on || ue_on )
        {
            std::vector<size_t> ord( nr ); std::iota( ord.begin(), ord.end(), 0 ); std::stable_sort( ord.begin(), ord.end(), [&]( size_t a, size_t b ) { return rpt[a] > rpt[b]; } );
            auto perm_f = [&]( std::vector<float> & v ) { std::vector<float> w( nr ); for ( size_t k = 0; k < nr; ++k ) w[k] = v[ord[k]]; v.swap( w ); };
            auto perm_i = [&]( std::vector<int> & v ) { std::vector<int> w( nr ); for ( size_t k = 0; k < nr; ++k ) w[k] = v[ord[k]]; v.swap( w ); };
            perm_f( rE ); perm_f( rphi ); perm_f( reta ); perm_f( rpt ); perm_f( rcal ); perm_f( rraw ); perm_f( rupt ); perm_f( ruE ); for ( int q = 0; q < 3; ++q ) perm_f( rf[q] ); perm_i( racc ); perm_i( r2t );
            for ( size_t k = 0; k < nr; ++k ) if ( r2t[k] >= 0 ) t2r[r2t[k]] = k;
        }
        ++npass; to->Fill();
    }
    fout->cd(); to->Write(); const long nw = to->GetEntries(); fout->Close(); printf( "events passing selection %ld / %ld; wrote %ld entries to %s\n", npass, n, nw, outfile ); if ( hij_on ) printf( "HIJ-only sum ET < 0: %ld selected events (%s)\n", nneg, hij_clamp ? "sumeT set to 0" : "sumeT kept signed" );
    if ( h_jer ) printf( "resolution term from the file: %ld jets, %ld below and %ld above the axis (first / last bin used)\n", n_jer, n_jer_below, n_jer_above );
}
