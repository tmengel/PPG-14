#ifndef _MBD_EFF_AA_FILL_V2_C_
#define _MBD_EFF_AA_FILL_V2_C_
// mbd_eff_aa_fill_v2.C (PPG-14, 2026-12-29; v2: the truth vertex is the HIJING vtx_z_truth of the friend, because in the Jet5 / Jet10n / Jet10m / Jet15n
// trees truth_zvtx is a copy of the reco zvrtx, |dz| > 0.5 cm for about 24 % of the events; in the _c samples both agree): Au+Au analog of the p+p MBD-efficiency bias of the truth x_J (D. Lis: truth x_J with and
// without the MBD requirement). Does requiring is_minbias (and the MBD-based centrality) change the truth x_J when the class is defined
// from the HIJING impact parameter b instead of the MBD?
// Inputs (one sample per call, a list of files of it):
//   embedlist  embed_v002_unscaled/embed_v3_<Sample>_c<nnn>_<mm>.root (tree T: is_minbias, cent, zvrtx, truth_zvtx, segment, event_id, truth jets)
//   hijlist    the friends embed_v002_hijsumet/hijsumet_<Sample>_c<nnn>_<mm>.root (tree hij, entry order of T: segment, event_id, b, npart,
//              vtx_z_truth; b = -1 if the HIJING truth entry was not found). Made by hijsumet_merge_v2.C (join: HIJING segment = segment / 2,
//              evtseq = event_id). No new friend production is needed: b is already in the friend.
//   sample     config name (jet5 jet10e jet10n jet10m jet15e jet15n jet20e jet30e jet40e jet50e)
//   config / nevents: SAMPLE_LO_, SAMPLE_MAX, SAMPLE_TURNON, XSEC_ of the final_v2 binning config and the event counts of the response
//              set. Sample weight = (N_ref / s_ref) / sum_k eff_k N_k / s_k over the EMBEDDED samples covering the event's highest truth
//              jet pT (the response combination restricted to the embedding; the MDC2 jet10 / 20 / 30 samples are not used here).
// Event selection: |truth z| < 60 cm and the sample window (highest truth jet pT, no acceptance). No MBD / reco requirement for "all".
//   pass = is_minbias; sel = is_minbias && |zvrtx| < 60 (the event selection of the response, sim_match_calib_v2.C).
// Truth dijet (dijet_pair_matching_v3.C, response): truth jets 0 and 1 in pT order, both in the z-dependent acceptance (accept_eta of
//   sim_match_calib_v2.C, R = 0.3, evaluated at the TRUTH vertex because the reco vertex of an MBD-failing event is not defined),
//   |dphi| > 7pi/8, pT1 in [7 x 1.19951^8, 7 x 1.19951^10) = [29.99, 43.15) GeV, pT2 >= 7 x 1.19951^2 = 10.07 GeV, x_J in [0.28, 1.0001].
// Output (all weighted, Sumw2; b axis 400 bins 0-20 fm, cent axis: -2 = fails is_minbias, -1..100 reco cent; x_J 7 bins 0.28 x 1.19951^k):
//   h_b_{all,pass,sel}          b of all events in the window
//   h_tlead_b_{all,pass,sel}    (b, highest truth jet pT)
//   h_xj_b_{all,pass,sel}       (b, truth x_J) of truth dijets
//   h_cent_b_{all,dj}           (b, cent or -2) of all events / of truth dijets
//   h_xj_cent_sel               (reco cent, truth x_J) of truth dijets passing sel
//   h_join                      join check: entries, segment / event_id mismatch, b < 0, |vtx_z_truth - truth_zvtx| > 0.5 cm, |truth z| < 60, in window
// Run: root -l -b -q 'mbd_eff_aa_fill_v2.C+("embed.list","hij.list","jet30e","binning_AA.config","nevents.txt","out.root",-1)'

#include <TEnv.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TMath.h>
#include <TTree.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <string>
#include <vector>

int mbd_eff_aa_fill_v2( const std::string & embedlist   = "embed.list",
                        const std::string & hijlist     = "hij.list",
                        const std::string & sample      = "jet30e",
                        const std::string & config      = "binning_AA.config",
                        const std::string & neventsfile = "nevents.txt",
                        const std::string & outfile     = "mbd_eff_aa_fill.root",
                        const long maxev                = -1 )
{
    // ---- embedded samples, weights ----
    const std::vector< std::string > k_samples = { "jet5", "jet10e", "jet10n", "jet10m", "jet15e", "jet15n", "jet20e", "jet30e", "jet40e", "jet50e" };
    const std::string k_ref = "jet30e";
    TEnv env( config.c_str() );
    auto split = []( const std::string & s, char c ) { std::vector< std::string > o; std::string cur; for ( char ch : s ) { if ( ch == c ) { o.push_back( cur ); cur.clear(); } else cur += ch; } if ( !cur.empty() ) o.push_back( cur ); return o; };
    std::map< std::string, double > nev, xs, lo, smax;
    std::map< std::string, std::vector< std::array< double, 3 > > > turnon;
    {
        std::ifstream in( neventsfile ); std::string nm; double n;
        while ( in >> nm >> n ) nev[ nm ] = n;
    }
    for ( const auto & s : k_samples )
    {
        std::string up = s; for ( auto & ch : up ) ch = toupper( ch );
        xs[ s ] = env.GetValue( Form( "XSEC_%s", up.c_str() ), -1.0 );
        lo[ s ] = env.GetValue( Form( "SAMPLE_LO_%s", up.c_str() ), -1.0 );
        smax[ s ] = -1;
        if ( !( nev[ s ] > 0 ) || !( xs[ s ] > 0 ) || !( lo[ s ] > 0 ) ) { std::cout << "ERROR: sample " << s << " N " << nev[ s ] << " xsec " << xs[ s ] << " lo " << lo[ s ] << std::endl; return 1; }
    }
    for ( const auto & it : split( env.GetValue( "SAMPLE_MAX", "" ), ',' ) ) { auto f = split( it, ':' ); if ( f.size() == 2 && smax.count( f[ 0 ] ) ) smax[ f[ 0 ] ] = atof( f[ 1 ].c_str() ); }
    for ( const auto & it : split( env.GetValue( "SAMPLE_TURNON", "" ), ',' ) ) { auto f = split( it, ':' ); if ( f.size() == 4 && smax.count( f[ 0 ] ) ) turnon[ f[ 0 ] ].push_back( { atof( f[ 1 ].c_str() ), atof( f[ 2 ].c_str() ), atof( f[ 3 ].c_str() ) } ); }
    if ( !xs.count( sample ) ) { std::cout << "ERROR: sample " << sample << " is not an embedded sample" << std::endl; return 1; }
    auto s_eff = [&]( const std::string & k, double pt ) { for ( const auto & t : turnon[ k ] ) if ( pt >= t[ 0 ] && pt < t[ 1 ] ) return t[ 2 ]; return 1.0; };
    auto covers = [&]( const std::string & k, double pt ) { return pt >= lo[ k ] && ( smax[ k ] < 0 || pt < smax[ k ] ); };
    auto sample_weight = [&]( double pt )
    {
        double lumi = 0; for ( const auto & k : k_samples ) if ( covers( k, pt ) ) lumi += s_eff( k, pt ) * nev[ k ] / xs[ k ];
        return lumi > 0 ? ( nev[ k_ref ] / xs[ k_ref ] ) / lumi : 0.0;
    };
    std::cout << "sample " << sample << ": N " << nev[ sample ] << ", xsec " << xs[ sample ] << ", window from " << lo[ sample ] << ( smax[ sample ] > 0 ? Form( " to %.4f", smax[ sample ] ) : "" ) << " GeV" << std::endl;

    // ---- acceptance, binning ----
    auto accept_eta = []( float eta, float z, float R ) { const float az[3] = { 130.23, 170.299, 301.683 }, rr[3] = { 93.5, 127.503, 225.87 }; float l = -999, h = 999;
                                                          for ( int i = 0; i < 3; ++i ) { l = std::max( l, (float) std::asinh( ( -az[i] - z ) / rr[i] ) ); h = std::min( h, (float) std::asinh( ( az[i] - z ) / rr[i] ) ); } return eta >= l + R && eta <= h - R; };
    auto dphi_of = []( float a, float b ) { double d = std::fabs( a - b ); if ( d > TMath::Pi() ) d = 2 * TMath::Pi() - d; return d; };
    const double k_alpha = 1.19951, k_pt1_lo = 7.0 * std::pow( k_alpha, 8 ), k_pt1_hi = 7.0 * std::pow( k_alpha, 10 ), k_pt2_lo = 7.0 * std::pow( k_alpha, 2 );
    const double k_dphi = 7.0 * TMath::Pi() / 8.0, k_vtx = 60.0, k_R = 0.3;
    const int k_nxj = 7; double xj_edges[ k_nxj + 1 ]; for ( int k = 0; k <= k_nxj; ++k ) xj_edges[ k ] = 0.28 * std::pow( k_alpha, k ); xj_edges[ k_nxj ] = 1.0001;
    std::cout << "truth pT1 [" << k_pt1_lo << ", " << k_pt1_hi << "), pT2 >= " << k_pt2_lo << ", x_J " << xj_edges[ 0 ] << " - " << xj_edges[ k_nxj ] << std::endl;

    // ---- inputs ----
    auto read_list = []( const std::string & fn ) { std::vector< std::string > v; std::ifstream in( fn ); std::string l; while ( std::getline( in, l ) ) if ( !l.empty() ) v.push_back( l ); return v; };
    const auto files = read_list( embedlist ), hfiles = read_list( hijlist );
    if ( files.empty() || files.size() != hfiles.size() ) { std::cout << "ERROR: " << files.size() << " embed files, " << hfiles.size() << " friends" << std::endl; return 1; }

    TFile * fout = TFile::Open( outfile.c_str(), "RECREATE" );
    if ( !fout || fout -> IsZombie() ) { std::cout << "ERROR: cannot create " << outfile << std::endl; return 1; }
    const char * sel_name[ 3 ] = { "all", "pass", "sel" };
    TH1D * h_b[ 3 ]; TH2D * h_tlead_b[ 3 ]; TH2D * h_xj_b[ 3 ];
    for ( int s = 0; s < 3; ++s )
    {
        h_b[ s ] = new TH1D( Form( "h_b_%s", sel_name[ s ] ), ";b [fm];weighted events", 400, 0, 20 );
        h_tlead_b[ s ] = new TH2D( Form( "h_tlead_b_%s", sel_name[ s ] ), ";b [fm];highest truth jet p_{T} [GeV]", 400, 0, 20, 80, 0, 80 );
        h_xj_b[ s ] = new TH2D( Form( "h_xj_b_%s", sel_name[ s ] ), ";b [fm];truth x_{J}", 400, 0, 20, k_nxj, xj_edges );
        h_b[ s ] -> Sumw2(); h_tlead_b[ s ] -> Sumw2(); h_xj_b[ s ] -> Sumw2();
    }
    TH2D * h_cent_b_all = new TH2D( "h_cent_b_all", ";b [fm];reco centrality [%] (-2: fails is_minbias)", 400, 0, 20, 103, -2, 101 );
    TH2D * h_cent_b_dj = new TH2D( "h_cent_b_dj", ";b [fm];reco centrality [%] (-2: fails is_minbias)", 400, 0, 20, 103, -2, 101 );
    TH2D * h_xj_cent_sel = new TH2D( "h_xj_cent_sel", ";reco centrality [%];truth x_{J}", 103, -2, 101, k_nxj, xj_edges );
    h_cent_b_all -> Sumw2(); h_cent_b_dj -> Sumw2(); h_xj_cent_sel -> Sumw2();
    TH1D * h_join = new TH1D( "h_join", "entries, segment/event mismatch, b < 0, |dz| > 0.5 cm, |truth z| < 60, in window;;", 6, 0, 6 );

    long nread = 0;
    for ( size_t ifl = 0; ifl < files.size(); ++ifl )
    {
        auto * fe = TFile::Open( files[ ifl ].c_str() ); auto * fh = TFile::Open( hfiles[ ifl ].c_str() );
        if ( !fe || fe -> IsZombie() || !fh || fh -> IsZombie() ) { std::cout << "ERROR: cannot open " << files[ ifl ] << " or " << hfiles[ ifl ] << std::endl; return 1; }
        auto * t = (TTree *) fe -> Get( "T" ); auto * th = (TTree *) fh -> Get( "hij" );
        if ( !t || !th || t -> GetEntries() != th -> GetEntries() ) { std::cout << "ERROR: tree / entry count of " << files[ ifl ] << std::endl; return 1; }
        t -> SetBranchStatus( "*", 0 ); th -> SetBranchStatus( "*", 0 );
        int is_minbias = 0, cent = -1, segment = -1, event_id = -1, h_seg = -1, h_ev = -1;
        float zvrtx = 0, tz = 0, b = -1, hz = 0;
        std::vector< float > *tpt = nullptr, *teta = nullptr, *tphi = nullptr;
        auto on = []( TTree * tr, const char * n, void * a ) { tr -> SetBranchStatus( n, 1 ); tr -> SetBranchAddress( n, a ); };
        on( t, "is_minbias", &is_minbias ); on( t, "cent", &cent ); on( t, "segment", &segment ); on( t, "event_id", &event_id );
        on( t, "zvrtx", &zvrtx ); on( t, "truth_zvtx", &tz ); on( t, "truth_jet_pT", &tpt ); on( t, "truth_jet_eta", &teta ); on( t, "truth_jet_phi", &tphi );
        on( th, "segment", &h_seg ); on( th, "event_id", &h_ev ); on( th, "b", &b ); on( th, "vtx_z_truth", &hz );
        const long n = t -> GetEntries();
        for ( long ie = 0; ie < n; ++ie )
        {
            if ( maxev > 0 && nread >= maxev ) break;
            ++nread;
            t -> GetEntry( ie ); th -> GetEntry( ie );
            h_join -> Fill( 0.5 );
            if ( h_seg != segment || h_ev != event_id ) { h_join -> Fill( 1.5 ); continue; }
            if ( b < 0 ) { h_join -> Fill( 2.5 ); continue; }
            if ( std::fabs( hz - tz ) > 0.5 ) h_join -> Fill( 3.5 );
            if ( std::fabs( hz ) >= k_vtx ) continue;
            h_join -> Fill( 4.5 );
            float tlead = -1; for ( const auto & p : *tpt ) tlead = std::max( tlead, p );
            if ( !covers( sample, tlead ) ) continue;
            h_join -> Fill( 5.5 );
            const double w = sample_weight( tlead );
            const bool pass = is_minbias != 0, sel = pass && std::fabs( zvrtx ) < k_vtx;
            const bool st[ 3 ] = { true, pass, sel };
            const double cval = pass ? ( cent < 0 ? -0.5 : cent + 0.5 ) : -1.5;
            for ( int s = 0; s < 3; ++s ) if ( st[ s ] ) { h_b[ s ] -> Fill( b, w ); h_tlead_b[ s ] -> Fill( b, tlead, w ); }
            h_cent_b_all -> Fill( b, cval, w );
            // truth dijet
            std::vector< int > ord( tpt -> size() ); std::iota( ord.begin(), ord.end(), 0 );
            std::sort( ord.begin(), ord.end(), [&]( int x, int y ) { return tpt -> at( x ) > tpt -> at( y ); } );
            if ( ord.size() < 2 ) continue;
            const int j0 = ord[ 0 ], j1 = ord[ 1 ];
            const double p1 = tpt -> at( j0 ), p2 = tpt -> at( j1 );
            if ( !( p1 >= k_pt1_lo && p1 < k_pt1_hi && p2 >= k_pt2_lo ) ) continue;
            if ( !accept_eta( teta -> at( j0 ), hz, k_R ) || !accept_eta( teta -> at( j1 ), hz, k_R ) ) continue;
            if ( dphi_of( tphi -> at( j0 ), tphi -> at( j1 ) ) <= k_dphi ) continue;
            const double xj = p2 / p1;
            if ( xj < xj_edges[ 0 ] || xj >= xj_edges[ k_nxj ] ) continue;
            for ( int s = 0; s < 3; ++s ) if ( st[ s ] ) h_xj_b[ s ] -> Fill( b, xj, w );
            h_cent_b_dj -> Fill( b, cval, w );
            if ( sel ) h_xj_cent_sel -> Fill( cval, xj, w );
        }
        delete fe; delete fh;
        if ( maxev > 0 && nread >= maxev ) break;
    }
    std::cout << "events read " << nread << ", join: entries " << h_join -> GetBinContent( 1 ) << " mismatch " << h_join -> GetBinContent( 2 ) << " b<0 " << h_join -> GetBinContent( 3 )
              << " |dz|>0.5 " << h_join -> GetBinContent( 4 ) << " |truth z|<60 " << h_join -> GetBinContent( 5 ) << " in window " << h_join -> GetBinContent( 6 ) << std::endl;
    std::cout << "truth dijets (all) " << h_xj_b[ 0 ] -> GetEntries() << ", pass " << h_xj_b[ 1 ] -> GetEntries() << ", sel " << h_xj_b[ 2 ] -> GetEntries() << std::endl;
    fout -> cd(); fout -> Write(); fout -> Close();
    std::cout << "Wrote " << outfile << std::endl;
    return 0;
}

#endif
