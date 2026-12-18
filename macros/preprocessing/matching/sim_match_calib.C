// sim_match_calib.C: truth-reco jet matching for the embedding skims (AnaTreev3 + R = 0.3 truth jets), reading the chunk files
// of a list (TChain). Arguments: file list, output, jet collection (rho, rhonf, sub1; nominal rhonf), events, flat JER term,
// seed, UE term per centrality class. The reco jets are <coll>_jet_* with jet_calib_pT := <coll>_jet_calib_emfrac_pT
// (EM-fraction JES). No in-situ factor: that is applied to data only.
//   Only reco jets with finite calibrated pT >= 5 GeV on the selected JES are used: AnaTreev3 keeps a jet if EITHER calibrated pT is
//   >= 5 GeV, so below 5 GeV the selected JES would be present only partly (the old skims kept all jets, no cut).
//   Rebuilt from the new tree: mbd_q = mbd_q_S + mbd_q_N; sumeT = sumeT_corr_{cemc,ihcal,ohcal} summed (AnaUtils::calc_sumeT per layer);
//   sumeT_<layer> = sumE_<layer> (raw good-tower energy, the old sumeT_<layer>); jet_R = truth_jet_R = 0.3;
//   jet_cemcfrac = emfrac, jet_ihcalfrac = ihcalfrac, jet_ohcalfrac = 1 - emfrac - ihcalfrac.
//   NOT in the new tree: psi2 and psi3 (the old ones are the HIJING generator event-plane angles of the event header). They are written
//   as -999. Downstream only the jet-v2 cross-check of createResponse_exclusive_AA.cxx (JETV2_SCALE, off by default) uses them;
//   rhoflow_psi2 of the tree is the MEASURED sEPD plane, a different quantity, and is not substituted.
// The random generator is seeded per event from ( sample_id, segment, event_id, smear_seed ) as before (Jet10, Jet10n, Jet10m all have sample_id 10).
// Resolution term (JER_SOURCE of configs/analysis.config, passed by the wrapper):
//   flat: the argument smear_sigma for every jet (the stored result of 2026-12-15: 0.060, +- 0.024).
//   file: jer_file and jer_hist given; sigma is the content of the histogram at the TRUTH pT of the matched truth jet
//         (the shift is sigma x truth pT, as in the flat mode); a reco jet without a match uses its calibrated pT.
//         Outside the histogram axis the first / last bin is used; the number of such jets is printed. smear_sigma is ignored.
//   The sequence of random numbers of the flat mode is unchanged.
// UE term (UE_TERM_FILE, UE_TERM_MODE of configs/analysis.config, passed by the wrapper; files in output/calibrations/ue_term):
//   class: ue0 ... ue3 = width [GeV] per centrality class of the simulated event (0-10, 10-30, 30-50, 50-90 %).
//   sumet: ue_sumet_config = the ue_term.config of the scheme; width from its table at x = sum over layers of
//          UE_TERM_SUMET_SCALE x sumeT_corr_<layer> (linear interpolation, x clamped to the table; events outside are counted
//          and printed). ue0 ... ue3 must be 0. Events of every centrality get the term of their sum E_T.
//   root -l -b -q 'sim_match_calib.C+("files.list","matched.root","rhonf",-1,0.060,1,<ue0>,<ue1>,<ue2>,<ue3>)'
//   root -l -b -q 'sim_match_calib.C+("files.list","matched.root","rhonf",-1,0,1,<ue0>,<ue1>,<ue2>,<ue3>,"<JER file>","<histogram>")'
#ifndef _SIM_MATCH_CALIB_C_
#define _SIM_MATCH_CALIB_C_

#include <TEnv.h>
#include <TFile.h>
#include <TH1.h>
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
#include <iostream>

void sim_match_calib( const char * listfile, const char * outfile, const char * collection = "rhonf", long maxev = -1, const double smear_sigma = 0.0, const unsigned int smear_seed = 1,
                         const double ue0 = 0.0, const double ue1 = 0.0, const double ue2 = 0.0, const double ue3 = 0.0,
                         const char * jer_file = "", const char * jer_hist = "", const char * ue_sumet_config = "" )
{
    // UE term against the reco sum E_T of the event: table and layer scales named by a ue_term.config
    std::vector<double> ue_x; std::vector<double> ue_s_tab; double ue_scale[3] = { 1.0, 1.0, 1.0 };
    if ( std::string( ue_sumet_config ) != "" )
    {
        if ( ue0 != 0 || ue1 != 0 || ue2 != 0 || ue3 != 0 ) { std::cout << "ERROR: UE term per class and against sum E_T are both given" << std::endl; gSystem->Exit( 6 ); return; }
        TEnv ue_env; if ( ue_env.ReadFile( ue_sumet_config, kEnvLocal ) < 0 ) { std::cout << "ERROR: cannot read " << ue_sumet_config << std::endl; gSystem->Exit( 6 ); return; }
        const std::string tab = std::string( gSystem->DirName( ue_sumet_config ) ) + "/" + ue_env.GetValue( "UE_TERM_SUMET_TABLE", "" );
        if ( sscanf( ue_env.GetValue( "UE_TERM_SUMET_SCALE", "" ), "%lf,%lf,%lf", &ue_scale[0], &ue_scale[1], &ue_scale[2] ) != 3 ) { std::cout << "ERROR: no UE_TERM_SUMET_SCALE in " << ue_sumet_config << std::endl; gSystem->Exit( 6 ); return; }
        std::ifstream ti( tab ); std::string l;
        while ( std::getline( ti, l ) ) { double x = 0; double v = 0; if ( !l.empty() && l[0] != '#' && sscanf( l.c_str(), "%lf %lf", &x, &v ) == 2 ) { if ( !ue_x.empty() && x <= ue_x.back() ) { ue_x.clear(); break; } ue_x.push_back( x ); ue_s_tab.push_back( v ); } }
        if ( ue_x.size() < 2 ) { std::cout << "ERROR: no table of increasing sum E_T in " << tab << std::endl; gSystem->Exit( 6 ); return; }
        std::cout << "  UE term against sum E_T: " << tab << ", " << ue_x.size() << " points " << ue_x.front() << " - " << ue_x.back() << " GeV, layer scales "
                  << ue_scale[0] << ", " << ue_scale[1] << ", " << ue_scale[2] << std::endl;
    }
    const bool ue_sumet = !ue_x.empty(); long n_ue_ev = 0; long n_ue_below = 0; long n_ue_above = 0;
    auto ue_at = [&]( double x ) -> double { ++n_ue_ev; if ( x <= ue_x.front() ) { if ( x < ue_x.front() ) { ++n_ue_below; } return ue_s_tab.front(); } if ( x >= ue_x.back() ) { if ( x > ue_x.back() ) { ++n_ue_above; } return ue_s_tab.back(); }
                                             const size_t i = std::upper_bound( ue_x.begin(), ue_x.end(), x ) - ue_x.begin(); const double f = ( x - ue_x[i - 1] ) / ( ue_x[i] - ue_x[i - 1] ); return ue_s_tab[i - 1] + f * ( ue_s_tab[i] - ue_s_tab[i - 1] ); };
    // resolution term from a file: histogram of sigma versus pT
    TH1 * h_jer = nullptr; long n_jer = 0; long n_jer_below = 0; long n_jer_above = 0;
    if ( std::string( jer_file ) != "" )
    {
        TFile * fj = TFile::Open( jer_file, "READ" ); TH1 * hj = ( fj && !fj->IsZombie() ) ? dynamic_cast<TH1 *>( fj->Get( jer_hist ) ) : nullptr;
        if ( !hj ) { std::cout << "ERROR: no histogram " << jer_hist << " in " << jer_file << std::endl; gSystem->Exit( 5 ); return; }
        h_jer = (TH1 *) hj->Clone( "h_jer_term" ); h_jer->SetDirectory( nullptr ); fj->Close();
        std::cout << "  resolution term " << jer_hist << " of " << jer_file << ", " << h_jer->GetXaxis()->GetXmin() << " - " << h_jer->GetXaxis()->GetXmax() << " GeV" << std::endl;
    }
    const bool jer_on = h_jer || smear_sigma > 0;
    auto jer_sigma = [&]( double pt ) -> double { if ( !h_jer ) { return smear_sigma; }
                                                   ++n_jer; if ( pt < h_jer->GetXaxis()->GetXmin() ) { ++n_jer_below; } if ( pt >= h_jer->GetXaxis()->GetXmax() ) { ++n_jer_above; }
                                                   return h_jer->GetBinContent( std::min( h_jer->GetNbinsX(), std::max( 1, h_jer->GetXaxis()->FindFixBin( pt ) ) ) ); };
    const double ue_sigma[4] = { ue0, ue1, ue2, ue3 }; const bool ue_on = ue0 > 0 || ue1 > 0 || ue2 > 0 || ue3 > 0 || ( ue_sumet && *std::max_element( ue_s_tab.begin(), ue_s_tab.end() ) > 0 );
    const std::string coll = collection;
    const std::string calname = coll + "_jet_calib_emfrac_pT";
    auto accept_eta = []( float eta, float z, float R ) { const float az[3] = { 130.23, 170.299, 301.683 };
    const float rr[3] = { 93.5, 127.503, 225.87 }; float lo = -999;
    float hi = 999;
                                                          for ( int i = 0; i < 3; ++i ) { lo = std::max( lo, std::asinh( ( -az[i] - z ) / rr[i] ) ); hi = std::min( hi, std::asinh( ( az[i] - z ) / rr[i] ) ); } return eta >= lo + R && eta <= hi - R; };
    auto calc_dr = []( float e1, float p1, float e2, float p2 ) { float dp = std::fabs( p1 - p2 ); if ( dp > M_PI ) { dp = 2 * M_PI - dp; 
}return std::sqrt( ( e1 - e2 ) * ( e1 - e2 ) + dp * dp ); };
    TChain * t = new TChain( "T" ); { std::ifstream li( listfile ); std::string l; int nf = 0; while ( std::getline( li, l ) ) { if ( !l.empty() ) { t->Add( l.c_str() ); ++nf; } 
}if ( nf == 0 ) { std::cout << "ERROR: empty list " << listfile << std::endl; gSystem->Exit( 2 ); } }
    if ( t->GetEntries() <= 0 || !t->GetBranch( calname.c_str() ) ) { std::cout << "ERROR: no tree T with " << calname << " in " << listfile << std::endl; gSystem->Exit( 3 ); }
    t->SetBranchStatus( "*", false );
    int event_id = -1;
    int is_minbias = 0;
    int cent = -1;
    int sample_id = -1;
    int segment = -1; float zvrtx = 0;
    float qS = 0;
    float qN = 0;
    float se[3] = { 0, 0, 0 };
    float sr[3] = { 0, 0, 0 };
    float truth_zvtx = 0;
    float maxpT_r04 = 0;
    const float truth_jet_R = 0.3;
    const float jet_R = 0.3;
    const float psi_unknown = -999.0;
    std::vector<float> *tE = nullptr;
    std::vector<float> *tphi = nullptr;
    std::vector<float> *teta = nullptr;
    std::vector<float> *tpt = nullptr;
    std::vector<float> *tppt = nullptr;
    std::vector<float> *tpdr = nullptr; std::vector<int> *tfl = nullptr;
    std::vector<float> *jE = nullptr;
    std::vector<float> *jphi = nullptr;
    std::vector<float> *jeta = nullptr;
    std::vector<float> *jraw = nullptr;
    std::vector<float> *jcal = nullptr;
    std::vector<float> *jupt = nullptr;
    std::vector<float> *juE = nullptr;
    std::vector<float> *jem = nullptr;
    std::vector<float> *jih = nullptr;
    auto on = [t]( const std::string & n, void * a ) { if ( !t->GetBranch( n.c_str() ) ) { std::cout << "ERROR: missing branch " << n << std::endl; gSystem->Exit( 4 ); } t->SetBranchStatus( n.c_str(), true ); t->SetBranchAddress( n.c_str(), a ); };
    on( "event_id", &event_id ); on( "is_minbias", &is_minbias ); on( "cent", &cent ); on( "zvrtx", &zvrtx ); on( "mbd_q_S", &qS ); on( "mbd_q_N", &qN ); on( "sample_id", &sample_id ); on( "segment", &segment );
    on( "sumeT_corr_cemc", &se[0] ); on( "sumeT_corr_ihcal", &se[1] ); on( "sumeT_corr_ohcal", &se[2] ); on( "sumE_cemc", &sr[0] ); on( "sumE_ihcal", &sr[1] ); on( "sumE_ohcal", &sr[2] );
    on( "truth_zvtx", &truth_zvtx ); on( "truth_jet_maxpT_r04", &maxpT_r04 );
    on( "truth_jet_E", &tE ); on( "truth_jet_phi", &tphi ); on( "truth_jet_eta", &teta ); on( "truth_jet_pT", &tpt ); on( "truth_jet_flavor", &tfl ); on( "truth_jet_parton_pT", &tppt ); on( "truth_jet_parton_dr", &tpdr );
    on( coll + "_jet_E", &jE ); on( coll + "_jet_phi", &jphi ); on( coll + "_jet_eta", &jeta ); on( coll + "_jet_pT", &jraw ); on( calname, &jcal ); on( coll + "_jet_unsub_pT", &jupt ); on( coll + "_jet_unsub_E", &juE );
    on( coll + "_jet_emfrac", &jem ); on( coll + "_jet_ihcalfrac", &jih );
    float psi2 = psi_unknown;
    float psi3 = psi_unknown;
    float mbd_q = 0;
    float sumeT = 0;
    float sumeT_cemc = 0;
    float sumeT_ihcal = 0;
    float sumeT_ohcal = 0;
    float o_truth_jet_R = truth_jet_R;
    float o_jet_R = jet_R;

    TFile * fout = TFile::Open( outfile, "RECREATE" ); if ( !fout || fout->IsZombie() ) { std::cout << "ERROR: cannot create " << outfile << std::endl; gSystem->Exit( 5 ); }
    TTree * to = new TTree( "T", Form( "matched jets, %s, emf JES, jet_pT = calibrated pT smeared by %s (jet_calib_pT = unsmeared)", collection, h_jer ? jer_hist : Form( "%.4f", smear_sigma ) ) );
    // truncated Gaussian, closed form (same as createResponse_exclusive_AA.cxx)
    TRandom3 rng; const double smear_trunc = 0.5;
    auto smear_draw = [&]( double sigma ) -> double { if ( !( sigma > 0 ) ) { return 0.0; 
}const double hi = TMath::Freq( smear_trunc / sigma ); double u = ( 1.0 - hi ) + rng.Rndm() * ( 2.0 * hi - 1.0 );
                                        if ( u <= 0.0 ) { u = 1e-16; 
}if ( u >= 1.0 ) { u = 1.0 - 1e-16; 
}return sigma * TMath::NormQuantile( u ); };
    std::vector<float> oE;
    std::vector<float> ophi;
    std::vector<float> oeta;
    std::vector<float> opt;
    std::vector<float> oppt;
    std::vector<float> opdr;
    std::vector<float> rE;
    std::vector<float> rphi;
    std::vector<float> reta;
    std::vector<float> rpt;
    std::vector<float> rcal;
    std::vector<float> rraw;
    std::vector<float> rupt;
    std::vector<float> ruE;
    std::vector<float> rf[3]; std::vector<int> ofl;
    std::vector<int> oacc;
    std::vector<int> racc;
    std::vector<int> t2r;
    std::vector<int> r2t;
    to->Branch( "event_id", &event_id, "event_id/I" ); to->Branch( "is_minbias", &is_minbias, "is_minbias/I" ); to->Branch( "zvrtx", &zvrtx, "zvrtx/F" ); to->Branch( "cent", &cent, "cent/I" ); to->Branch( "psi2", &psi2, "psi2/F" ); to->Branch( "psi3", &psi3, "psi3/F" );
    to->Branch( "mbd_q", &mbd_q, "mbd_q/F" ); to->Branch( "sample_id", &sample_id, "sample_id/I" ); to->Branch( "segment", &segment, "segment/I" );
    to->Branch( "truth_jet_E", &oE ); to->Branch( "truth_jet_phi", &ophi ); to->Branch( "truth_jet_eta", &oeta ); to->Branch( "truth_jet_pT", &opt ); to->Branch( "truth_jet_accept_eta", &oacc );
    to->Branch( "truth_jet_flavor", &ofl ); to->Branch( "truth_jet_parton_pT", &oppt ); to->Branch( "truth_jet_parton_dr", &opdr ); to->Branch( "truth_zvtx", &truth_zvtx, "truth_zvtx/F" ); to->Branch( "truth_jet_R", &o_truth_jet_R, "truth_jet_R/F" ); to->Branch( "truth_jet_maxpT_r04", &maxpT_r04, "truth_jet_maxpT_r04/F" );
    to->Branch( "sumeT_cemc", &sumeT_cemc, "sumeT_cemc/F" ); to->Branch( "sumeT_ihcal", &sumeT_ihcal, "sumeT_ihcal/F" ); to->Branch( "sumeT_ohcal", &sumeT_ohcal, "sumeT_ohcal/F" ); to->Branch( "sumeT", &sumeT, "sumeT/F" );
    to->Branch( "jet_R", &o_jet_R, "jet_R/F" ); to->Branch( "jet_E", &rE ); to->Branch( "jet_phi", &rphi ); to->Branch( "jet_eta", &reta ); to->Branch( "jet_pT", &rpt ); to->Branch( "jet_calib_pT", &rcal ); to->Branch( "jet_raw_pT", &rraw ); to->Branch( "jet_unsub_pT", &rupt ); to->Branch( "jet_unsub_E", &ruE ); to->Branch( "jet_accept_eta", &racc );
    to->Branch( "jet_cemcfrac", &rf[0] ); to->Branch( "jet_ihcalfrac", &rf[1] ); to->Branch( "jet_ohcalfrac", &rf[2] ); to->Branch( "truth_jet_reco_match_idx", &t2r ); to->Branch( "jet_truth_match_idx", &r2t );
    to->SetAutoSave( 0 );

    const long n = maxev > 0 ? std::min( (Long64_t) maxev, t->GetEntries() ) : t->GetEntries(); long npass = 0; const float max_dr = 0.75F * 0.3F;
    for ( long i = 0; i < n; ++i )
    {
        t->GetEntry( i ); if ( i % 500000 == 0 ) { std::cout << "  " << i << " / " << n << std::endl; }
        if ( !is_minbias || std::fabs( zvrtx ) > 60.0 ) { continue;
}
        mbd_q = qS + qN; sumeT = se[0] + se[1] + se[2]; sumeT_cemc = sr[0]; sumeT_ihcal = sr[1]; sumeT_ohcal = sr[2];
        // cppcheck-suppress nullPointer ; tpt is set by the branch address at GetEntry
        const size_t nt = tpt->size();
        std::vector<size_t> it( nt );
        std::vector<size_t> ir; std::iota( it.begin(), it.end(), 0 );
        // cppcheck-suppress nullPointer ; jcal is set by the branch address at GetEntry
        for ( size_t k = 0; k < jcal->size(); ++k ) { if ( std::isfinite( jcal->at( k ) ) && jcal->at( k ) >= 5.0 ) { ir.push_back( k );
}
}
        const size_t nr = ir.size();
        std::sort( it.begin(), it.end(), [&]( size_t a, size_t b ) { return tpt->at( a ) > tpt->at( b ); } ); std::sort( ir.begin(), ir.end(), [&]( size_t a, size_t b ) { return jcal->at( a ) > jcal->at( b ); } );
        oE.resize( nt ); ophi.resize( nt ); oeta.resize( nt ); opt.resize( nt ); oppt.resize( nt ); opdr.resize( nt ); ofl.resize( nt ); oacc.resize( nt );
        for ( size_t k = 0; k < nt; ++k ) { const size_t s = it[k]; oE[k] = tE->at( s ); ophi[k] = tphi->at( s ); oeta[k] = teta->at( s ); opt[k] = tpt->at( s ); oppt[k] = tppt->at( s ); opdr[k] = tpdr->at( s ); ofl[k] = tfl->at( s ); oacc[k] = accept_eta( oeta[k], zvrtx, truth_jet_R ) ? 1 : 0; }
        rE.resize( nr ); rphi.resize( nr ); reta.resize( nr ); rpt.resize( nr ); rcal.resize( nr ); rraw.resize( nr ); rupt.resize( nr ); ruE.resize( nr ); racc.resize( nr ); for (auto & q : rf) { q.resize( nr );
}
        for ( size_t k = 0; k < nr; ++k ) { const size_t s = ir[k]; rE[k] = jE->at( s ); rphi[k] = jphi->at( s ); reta[k] = jeta->at( s ); rpt[k] = jcal->at( s ); rraw[k] = jraw->at( s ); rupt[k] = jupt->at( s ); ruE[k] = juE->at( s ); racc[k] = accept_eta( reta[k], zvrtx, jet_R ) ? 1 : 0;
                                            rf[0][k] = jem->at( s ); rf[1][k] = jih->at( s ); rf[2][k] = 1.0F - jem->at( s ) - jih->at( s ); }
        t2r.assign( nt, -1 ); r2t.assign( nr, -1 ); std::vector<bool> used( nr, false );
        for ( size_t a = 0; a < nt; ++a ) { for ( size_t b = 0; b < nr; ++b ) { if ( used[b] ) { continue; 
}if ( calc_dr( oeta[a], ophi[a], reta[b], rphi[b] ) > max_dr ) { continue; 
}t2r[a] = b; r2t[b] = a; used[b] = true; break; }
}
        // smear the calibrated pT, then put the reco jets in smeared-pT order (all reco vectors and both match maps)
        rng.SetSeed( 1U + ( ( (unsigned int) sample_id * 1000003U ) ^ ( (unsigned int) segment * 7919U ) ^ ( (unsigned int) event_id * 2654435761U ) ^ ( smear_seed * 40503U ) ) );
        rcal = rpt;
        int ue_class = 3; if ( cent < 0 || cent >= 90 ) { ue_class = -1; } else if ( cent < 10 ) { ue_class = 0; } else if ( cent < 30 ) { ue_class = 1; } else if ( cent < 50 ) { ue_class = 2; } const double ue_s = ue_sumet ? ue_at( ue_scale[0] * se[0] + ue_scale[1] * se[1] + ue_scale[2] * se[2] ) : ( ue_class >= 0 ? ue_sigma[ue_class] : 0.0 );
        for ( size_t k = 0; k < nr; ++k )
        {
            const double d = smear_draw( jer_sigma( r2t[k] >= 0 ? opt[r2t[k]] : rcal[k] ) ); rpt[k] = ( r2t[k] >= 0 ) ? rcal[k] + d * opt[r2t[k]] : rcal[k] * ( 1.0 + d );
            if ( ue_on ) { double g = rng.Gaus( 0.0, 1.0 ); while ( std::fabs( g ) > 3.0 ) { g = rng.Gaus( 0.0, 1.0 );   // drawn for every jet so the sequence does not depend on the class
}
                           const double kcal = rraw[k] > 1.0 ? std::min( 2.5, std::max( 0.8, (double) rcal[k] / rraw[k] ) ) : 1.3; rpt[k] += g * ue_s * kcal; }
        }
        if ( jer_on || ue_on )
        {
            std::vector<size_t> ord( nr ); std::iota( ord.begin(), ord.end(), 0 ); std::stable_sort( ord.begin(), ord.end(), [&]( size_t a, size_t b ) { return rpt[a] > rpt[b]; } );
            auto perm_f = [&]( std::vector<float> & v ) { std::vector<float> w( nr ); for ( size_t k = 0; k < nr; ++k ) { w[k] = v[ord[k]]; 
}v.swap( w ); };
            auto perm_i = [&]( std::vector<int> & v ) { std::vector<int> w( nr ); for ( size_t k = 0; k < nr; ++k ) { w[k] = v[ord[k]]; 
}v.swap( w ); };
            perm_f( rE ); perm_f( rphi ); perm_f( reta ); perm_f( rpt ); perm_f( rcal ); perm_f( rraw ); perm_f( rupt ); perm_f( ruE ); for (auto & q : rf) { perm_f( q ); 
}perm_i( racc ); perm_i( r2t );
            for ( size_t k = 0; k < nr; ++k ) { if ( r2t[k] >= 0 ) { t2r[r2t[k]] = k;
}
}
        }
        ++npass; to->Fill();
    }
    if ( ue_sumet ) { std::cout << "UE term against sum E_T: " << n_ue_ev << " events, " << n_ue_below << " below and " << n_ue_above << " above the table (first / last value used)" << std::endl; }
    if ( h_jer ) { std::cout << "resolution term from the file: " << n_jer << " jets, " << n_jer_below << " below and " << n_jer_above << " above the axis (first / last bin used)" << std::endl; }
    fout->cd(); to->Write(); const long nw = to->GetEntries(); fout->Close(); std::cout << "events passing selection " << npass << " / " << n << "; wrote " << nw << " entries to " << outfile << std::endl;
}

#endif
