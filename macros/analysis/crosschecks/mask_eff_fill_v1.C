#ifndef _MASK_EFF_FILL_V1_C_
#define _MASK_EFF_FILL_V1_C_
// mask_eff_fill_v1.C (2026-12-28): fill step of the closure of the sub-leading (masking) efficiency correction in the
// embedded simulation. One sample per call, on the matched tree of sim_match_calib_v2.C made with the arguments of the
// final_v2 response (all reco jets kept, with their truth match index). Event selection, sample weights and the class
// weighting (class cut x z-vertex x sum-E_T reweight, CC_CENTMODE 3) are those of comb_closure_fill_v11.C; the spike cut
// (leading accepted reco jet > CC_MAXRATIO x truth-leading pT, default 2.5) is applied to every histogram except the
// _nospike ones.
// Definitions (reco cell = (i, j), i = leading bin, j = sub-leading bin of the config):
//   respM pair: the two hardest truth-MATCHED reco jets with pT >= reco_min, E >= 0, in acceptance (dijet_pair_matching.C;
//     no unsub-E cut), leading in [reco_lead, max bin), sub-leading >= reco_sub, |dphi| >= 7pi/8: the reco yield of the
//     response, h_respM_c<c> (cell i*nbins+j), the reference of the closure.
//   data-like exclusive pair (l1, l2): the two hardest accepted jets (pT >= reco_min, E >= 0, unsub E >= 0, acceptance);
//     an event with an accepted jet above the max bin is dropped (makeUnfoldingHists_v3.C).
//   TRUE efficiency: P( (l1, l2) == (m1, m2) | respM pair in the cell ); failure modes in h_effT_mode_c<c> (cell x mode):
//     0 pass, 1 event dropped (accepted jet above the max bin), 2 m1 or m2 fails the unsub-E cut, 3 l1 != m1 (an unmatched
//     jet leads), 4 l1 == m1 and l2 != m2 with l2 truth-matched (third jet), 5 same with l2 unmatched (UE fluctuation).
//   Pair histograms (TH2 delta phi x fine pT,2, per class c and leading bin i):
//     h_ex_{all,MM,eqM,allns}_c<c>_<i>: exclusive pairs (all; both legs matched; (l1,l2)==(m1,m2); all without spike cut);
//     h_in_{all,par,oth,unm}_c<c>_<i>: inclusive pairs (l1 with every other accepted jet >= reco_sub, all delta eta), split
//       into partner (l1 == m1 and k == m2), other truth-matched, unmatched.
//   Masking geometry (modes 4 / 5): h_mask_dphi1_c<c>_m<4|5> = |dphi(l2, m1)| x j(m2), h_mask_dr2_* = dR(l2, m2) x j(m2).
//   Activity: h_respM_cent_c<c>, h_pass_cent_c<c> (centrality percentile x cell).
//   Other jets in events with a respM pair, leading window w (0: 25-30, 1: 30-43.2 GeV): h_oth_{M,U}_c<c>_w<w> =
//     pT x region (0 toward |dphi to m1| < pi/3, 1 transverse, 2 away > 2pi/3) of the accepted jets other than m1, m2,
//     matched (M) or not (U); h_noth_c<c> = weighted events per window.
// Run: root -l -b -q 'mask_eff_fill_v1.C+("matched.root","jet10e","binning_AA.config","nevents.txt","rwdir","out.root",-1)'

#include <read_binning.h>

#include <TEnv.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TMath.h>
#include <TSystem.h>
#include <TTree.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>

int mask_eff_fill_v1( const std::string & infile      = "matched.root",
                      const std::string & sample      = "jet10e",
                      const std::string & config      = "binning_AA.config",
                      const std::string & neventsfile = "nevents.txt",
                      const std::string & rwdir       = ".",
                      const std::string & outfile     = "mask_eff_fill.root",
                      const long maxev                = -1 )
{
    read_binning rb( config.c_str() );
    const int nbins = rb.get_nbins();
    float ipt_bins[ 64 ]; rb.get_pt_bins( ipt_bins );
    const int ncls = rb.get_number_centrality_bins();
    const float reco_lead = rb.get_reco_leading_cut(), reco_sub = rb.get_reco_subleading_cut(), reco_min = rb.get_reco_pt_min_cut();
    const int max_reco_bin = rb.get_maximum_reco_bin(), lead_bin0 = rb.get_reco_leading_bin();
    const double vtx_cut = rb.get_vtx_cut();
    float cedge[ 16 ]; rb.get_centrality_bins( cedge );
    std::cout << "reco cuts " << reco_lead << " / " << reco_sub << ", jet min " << reco_min << ", leading bins " << lead_bin0 << " .. " << max_reco_bin - 1
              << " (max " << ipt_bins[ max_reco_bin ] << "), classes " << ncls << std::endl;
    std::cout << "CC_CENTMODE 3: class cut x z-vertex x sum-E_T reweight" << std::endl;

    // ---- sample weights (comb_closure_fill_v11.C) ----
    const int ns = rb.get_n_samples(), iref = rb.get_sample_ref();
    std::vector< double > nev( ns ), cs( ns ), smax( ns, -1. ); std::vector< float > sb( ns + 1 );
    std::vector< std::vector< std::array< double, 3 > > > turnon( ns );
    int isample = -1;
    {
        std::string dir = neventsfile.substr( 0, neventsfile.find_last_of( '/' ) );
        if ( neventsfile.find( '/' ) == std::string::npos ) dir = ".";
        for ( int k = 0; k < ns; ++k ) { nev[ k ] = rb.get_n_events( k, dir ); cs[ k ] = rb.get_xsec( k ); if ( rb.get_sample_name( k ) == sample ) isample = k; }
        for ( int k = 0; k <= ns; ++k ) sb[ k ] = rb.get_sample_boundary( k );
        auto split = []( const std::string & s, char c ) { std::vector< std::string > o; std::string cur; for ( char ch : s ) { if ( ch == c ) { o.push_back( cur ); cur.clear(); } else cur += ch; } if ( !cur.empty() ) o.push_back( cur ); return o; };
        TEnv env( config.c_str() );
        for ( const auto & it : split( env.GetValue( "SAMPLE_MAX", "" ), ',' ) ) { auto f = split( it, ':' ); if ( f.size() == 2 ) for ( int k = 0; k < ns; ++k ) if ( rb.get_sample_name( k ) == f[ 0 ] ) smax[ k ] = atof( f[ 1 ].c_str() ); }
        for ( const auto & it : split( env.GetValue( "SAMPLE_TURNON", "" ), ',' ) ) { auto f = split( it, ':' ); if ( f.size() == 4 ) for ( int k = 0; k < ns; ++k ) if ( rb.get_sample_name( k ) == f[ 0 ] ) turnon[ k ].push_back( { atof( f[ 1 ].c_str() ), atof( f[ 2 ].c_str() ), atof( f[ 3 ].c_str() ) } ); }
    }
    if ( isample < 0 ) { std::cout << "ERROR: sample " << sample << " not in SAMPLES" << std::endl; return 1; }
    for ( int k = 0; k < ns; ++k ) if ( !( nev[ k ] > 0 ) ) { std::cout << "ERROR: no event count for " << rb.get_sample_name( k ) << std::endl; return 1; }
    auto s_eff = [&]( int k, float pt ) { for ( const auto & t : turnon[ k ] ) if ( pt >= t[ 0 ] && pt < t[ 1 ] ) return t[ 2 ]; return 1.0; };
    auto in_window = [&]( float pt ) { return sb[ isample ] > 0 && pt >= sb[ isample ] && pt < sb[ ns ] && ( smax[ isample ] < 0 || pt < smax[ isample ] ); };
    auto sample_weight = [&]( float pt )
    {
        double lumi = 0; for ( int k = 0; k < ns; ++k ) if ( sb[ k ] > 0 && pt >= sb[ k ] && ( smax[ k ] < 0 || pt < smax[ k ] ) ) lumi += s_eff( k, pt ) * nev[ k ] / cs[ k ];
        return lumi > 0 ? ( nev[ iref ] / cs[ iref ] ) / lumi : 0.0;
    };
    std::cout << "sample " << sample << " (" << isample << "), window from " << sb[ isample ] << ", N = " << nev[ isample ] << std::endl;

    // ---- per-class reweights ----
    std::vector< TH1D * > h_vtx( ncls, nullptr ), h_se( ncls, nullptr );
    for ( int c = 0; c < ncls; ++c )
    {
        TFile fv( Form( "%s/vertex/vertex_reweight_AA_cent_%d_r03_nominal.root", rwdir.c_str(), c ) ), fs( Form( "%s/sumeT/sumeT_reweight_AA_cent_%d_r03_nominal.root", rwdir.c_str(), c ) );
        if ( fv.IsZombie() || fs.IsZombie() || !fv.Get( "h_mbd_reweight" ) || !fs.Get( "h_sumeT_reweight" ) ) { std::cout << "ERROR: reweight files of class " << c << " in " << rwdir << std::endl; return 1; }
        h_vtx[ c ] = (TH1D *) fv.Get( "h_mbd_reweight" ) -> Clone( Form( "rw_vtx_%d", c ) ); h_vtx[ c ] -> SetDirectory( nullptr );
        h_se[ c ] = (TH1D *) fs.Get( "h_sumeT_reweight" ) -> Clone( Form( "rw_se_%d", c ) ); h_se[ c ] -> SetDirectory( nullptr );
    }

    auto * f = TFile::Open( infile.c_str() );
    if ( !f || f -> IsZombie() ) { std::cout << "ERROR: cannot open " << infile << std::endl; return 1; }
    auto * t = (TTree *) f -> Get( "T" );
    if ( !t ) { std::cout << "ERROR: no tree T in " << infile << std::endl; return 1; }
    t -> SetBranchStatus( "*", 0 );
    float zvrtx = 0, sumeT = 0; int cent = -1;
    std::vector< float > *tpt = nullptr, *jpt = nullptr, *jE = nullptr, *juE = nullptr, *jeta = nullptr, *jphi = nullptr;
    std::vector< int > *jacc = nullptr, *jtm = nullptr;
    auto on = [t]( const char * n, void * a ) { t -> SetBranchStatus( n, 1 ); t -> SetBranchAddress( n, a ); };
    on( "zvrtx", &zvrtx ); on( "sumeT", &sumeT ); on( "cent", &cent ); on( "truth_jet_pT", &tpt );
    on( "jet_pT", &jpt ); on( "jet_E", &jE ); on( "jet_unsub_E", &juE ); on( "jet_eta", &jeta ); on( "jet_phi", &jphi );
    on( "jet_accept_eta", &jacc ); on( "jet_truth_match_idx", &jtm );

    TFile * fout = TFile::Open( outfile.c_str(), "RECREATE" );
    if ( !fout || fout -> IsZombie() ) { std::cout << "ERROR: cannot create " << outfile << std::endl; return 1; }
    const int nfine = 352; const double flo = 8.0, fhi = 43.2;   // 0.1 GeV bins of pT,2
    const std::vector< std::string > exn = { "all", "MM", "eqM", "allns" }, inn = { "all", "par", "oth", "unm" };
    using H2v = std::vector< std::vector< std::vector< TH2D * > > >;
    H2v hex( ncls, std::vector< std::vector< TH2D * > >( nbins, std::vector< TH2D * >( exn.size(), nullptr ) ) );
    H2v hin( ncls, std::vector< std::vector< TH2D * > >( nbins, std::vector< TH2D * >( inn.size(), nullptr ) ) );
    const int ncell = nbins * nbins, nmode = 6;
    std::vector< TH1D * > h_rm( ncls ), h_rmns( ncls ), h_noth( ncls );
    std::vector< TH2D * > h_mode( ncls ), h_rmc( ncls ), h_pac( ncls );
    std::vector< std::array< TH2D *, 2 > > h_md1( ncls ), h_mdr2( ncls ), h_othM( ncls ), h_othU( ncls );
    for ( int c = 0; c < ncls; ++c )
    {
        for ( int i = lead_bin0; i < max_reco_bin; ++i )
        {
            for ( size_t k = 0; k < exn.size(); ++k ) { hex[ c ][ i ][ k ] = new TH2D( Form( "h_ex_%s_c%d_%d", exn[ k ].c_str(), c, i ), ";#Delta#phi [rad];p_{T,2} [GeV]", 32, 0, TMath::Pi(), nfine, flo, fhi ); hex[ c ][ i ][ k ] -> Sumw2(); }
            for ( size_t k = 0; k < inn.size(); ++k ) { hin[ c ][ i ][ k ] = new TH2D( Form( "h_in_%s_c%d_%d", inn[ k ].c_str(), c, i ), ";#Delta#phi [rad];p_{T} [GeV]", 32, 0, TMath::Pi(), nfine, flo, fhi ); hin[ c ][ i ][ k ] -> Sumw2(); }
        }
        h_rm[ c ] = new TH1D( Form( "h_respM_c%d", c ), ";reco cell i*nbins+j;weighted respM pairs", ncell, 0, ncell ); h_rm[ c ] -> Sumw2();
        h_rmns[ c ] = new TH1D( Form( "h_respM_nospike_c%d", c ), ";reco cell i*nbins+j;weighted respM pairs", ncell, 0, ncell ); h_rmns[ c ] -> Sumw2();
        h_mode[ c ] = new TH2D( Form( "h_effT_mode_c%d", c ), ";reco cell i*nbins+j;mode", ncell, 0, ncell, nmode, 0, nmode ); h_mode[ c ] -> Sumw2();
        h_rmc[ c ] = new TH2D( Form( "h_respM_cent_c%d", c ), ";centrality [%];reco cell", 100, 0, 100, ncell, 0, ncell ); h_rmc[ c ] -> Sumw2();
        h_pac[ c ] = new TH2D( Form( "h_pass_cent_c%d", c ), ";centrality [%];reco cell", 100, 0, 100, ncell, 0, ncell ); h_pac[ c ] -> Sumw2();
        h_noth[ c ] = new TH1D( Form( "h_noth_c%d", c ), ";leading window;weighted events", 2, 0, 2 ); h_noth[ c ] -> Sumw2();
        for ( int m = 0; m < 2; ++m )
        {
            h_md1[ c ][ m ] = new TH2D( Form( "h_mask_dphi1_c%d_m%d", c, m + 4 ), ";|#Delta#phi(jet_{2}, m_{1})| [rad];sub-leading bin of m_{2}", 32, 0, TMath::Pi(), nbins, 0, nbins ); h_md1[ c ][ m ] -> Sumw2();
            h_mdr2[ c ][ m ] = new TH2D( Form( "h_mask_dr2_c%d_m%d", c, m + 4 ), ";#DeltaR(jet_{2}, m_{2});sub-leading bin of m_{2}", 40, 0, 4, nbins, 0, nbins ); h_mdr2[ c ][ m ] -> Sumw2();
            h_othM[ c ][ m ] = new TH2D( Form( "h_oth_M_c%d_w%d", c, m ), ";p_{T} [GeV];region", 84, 8, 50, 3, 0, 3 ); h_othM[ c ][ m ] -> Sumw2();
            h_othU[ c ][ m ] = new TH2D( Form( "h_oth_U_c%d_w%d", c, m ), ";p_{T} [GeV];region", 84, 8, 50, 3, 0, 3 ); h_othU[ c ][ m ] -> Sumw2();
        }
    }
    TH1D * h_nev = new TH1D( "h_nev", "events read, in window, respM pair, exclusive pair;;", 4, 0, 4 );
    const double maxratio = gSystem -> Getenv( "CC_MAXRATIO" ) ? atof( gSystem -> Getenv( "CC_MAXRATIO" ) ) : 2.5;
    std::cout << "spike cut: pT,1 / truth leading <= " << maxratio << ( maxratio > 0 ? "" : " (off)" ) << std::endl;

    auto ptbin = [&]( float pt ) { for ( int ib = 0; ib < nbins; ++ib ) if ( pt >= ipt_bins[ ib ] && pt < ipt_bins[ ib + 1 ] ) return ib; return nbins; };
    auto dphi_of = []( float a, float b ) { double d = std::fabs( a - b ); if ( d > TMath::Pi() ) d = 2 * TMath::Pi() - d; return d; };
    const double k_dphi = 7.0 * TMath::Pi() / 8.0;

    const long nent = ( maxev > 0 && maxev < t -> GetEntries() ) ? maxev : t -> GetEntries();
    std::vector< double > wc( ncls );
    for ( long ie = 0; ie < nent; ++ie )
    {
        t -> GetEntry( ie );
        h_nev -> Fill( 0.5 );
        if ( std::fabs( zvrtx ) > vtx_cut ) continue;
        float tlead = -1;
        for ( const auto & p : *tpt ) tlead = std::max( tlead, p );
        if ( !in_window( tlead ) ) continue;
        h_nev -> Fill( 1.5 );
        const double ws = sample_weight( tlead );
        bool any = false;
        for ( int c = 0; c < ncls; ++c )
        {
            wc[ c ] = 0;
            if ( !( cent >= cedge[ c ] && cent < cedge[ c + 1 ] ) ) continue;
            const int bv = h_vtx[ c ] -> FindBin( zvrtx ), bs = h_se[ c ] -> FindBin( sumeT );
            if ( bv < 1 || bv > h_vtx[ c ] -> GetNbinsX() || bs < 1 || bs > h_se[ c ] -> GetNbinsX() ) continue;
            wc[ c ] = ws * std::max( 0.0, h_vtx[ c ] -> GetBinContent( bv ) ) * std::max( 0.0, h_se[ c ] -> GetBinContent( bs ) );
            if ( wc[ c ] > 0 ) any = true;
        }
        if ( !any ) continue;
        // respM pair
        int m1 = -1, m2 = -1;
        for ( int k = 0; k < (int) jpt -> size(); ++k )
        {
            if ( jtm -> at( k ) < 0 || jpt -> at( k ) < reco_min || jE -> at( k ) < 0 || jacc -> at( k ) != 1 ) continue;
            if ( m1 < 0 || jpt -> at( k ) > jpt -> at( m1 ) ) { m2 = m1; m1 = k; } else if ( m2 < 0 || jpt -> at( k ) > jpt -> at( m2 ) ) { m2 = k; }
        }
        const bool hasM = m1 >= 0 && m2 >= 0 && jpt -> at( m1 ) >= reco_lead && jpt -> at( m1 ) < ipt_bins[ max_reco_bin ] && jpt -> at( m2 ) >= reco_sub
                          && dphi_of( jphi -> at( m1 ), jphi -> at( m2 ) ) >= k_dphi;
        // data-like accepted jets
        std::vector< int > good; bool bad = false;
        for ( int k = 0; k < (int) jpt -> size(); ++k )
        {
            if ( jpt -> at( k ) < reco_min || jE -> at( k ) < 0 || juE -> at( k ) < 0 || jacc -> at( k ) != 1 ) continue;
            if ( jpt -> at( k ) >= ipt_bins[ max_reco_bin ] ) bad = true;
            good.push_back( k );
        }
        std::sort( good.begin(), good.end(), [&]( int a, int b ) { return jpt -> at( a ) > jpt -> at( b ); } );
        // spike cut on the hardest accepted jet (or m1 when there is none), the same for the reference and the pairs
        const float plead = !good.empty() ? jpt -> at( good[ 0 ] ) : ( m1 >= 0 ? jpt -> at( m1 ) : 0.f );
        const bool spike = maxratio > 0 && plead > maxratio * tlead;
        const int l1 = good.size() > 0 ? good[ 0 ] : -1, l2 = good.size() > 1 ? good[ 1 ] : -1;
        if ( hasM )
        {
            h_nev -> Fill( 2.5 );
            const int cellM = ptbin( jpt -> at( m1 ) ) * nbins + ptbin( jpt -> at( m2 ) );
            int mode = 0;
            const bool m1g = std::find( good.begin(), good.end(), m1 ) != good.end(), m2g = std::find( good.begin(), good.end(), m2 ) != good.end();
            if ( bad ) mode = 1;
            else if ( !m1g || !m2g ) mode = 2;
            else if ( l1 != m1 ) mode = 3;
            else if ( l2 != m2 ) mode = jtm -> at( l2 ) >= 0 ? 4 : 5;
            for ( int c = 0; c < ncls; ++c )
            {
                if ( !( wc[ c ] > 0 ) ) continue;
                h_rmns[ c ] -> Fill( cellM + 0.5, wc[ c ] );
                if ( spike ) continue;
                h_rm[ c ] -> Fill( cellM + 0.5, wc[ c ] );
                h_mode[ c ] -> Fill( cellM + 0.5, mode + 0.5, wc[ c ] );
                h_rmc[ c ] -> Fill( cent + 0.5, cellM + 0.5, wc[ c ] );
                if ( mode == 0 ) h_pac[ c ] -> Fill( cent + 0.5, cellM + 0.5, wc[ c ] );
                if ( mode >= 4 )
                {
                    h_md1[ c ][ mode - 4 ] -> Fill( dphi_of( jphi -> at( l2 ), jphi -> at( m1 ) ), ptbin( jpt -> at( m2 ) ) + 0.5, wc[ c ] );
                    const double dp = dphi_of( jphi -> at( l2 ), jphi -> at( m2 ) ), de = jeta -> at( l2 ) - jeta -> at( m2 );
                    h_mdr2[ c ][ mode - 4 ] -> Fill( std::min( 3.99, std::sqrt( dp * dp + de * de ) ), ptbin( jpt -> at( m2 ) ) + 0.5, wc[ c ] );
                }
                // other jets of the event (accepted, not m1 / m2)
                const int w = jpt -> at( m1 ) < ipt_bins[ lead_bin0 + 1 ] ? 0 : ( jpt -> at( m1 ) < 43.2 ? 1 : -1 );
                if ( w < 0 ) continue;
                h_noth[ c ] -> Fill( w + 0.5, wc[ c ] );
                for ( const auto & k : good )
                {
                    if ( k == m1 || k == m2 ) continue;
                    const double d1 = dphi_of( jphi -> at( k ), jphi -> at( m1 ) );
                    const int reg = d1 < TMath::Pi() / 3 ? 0 : ( d1 < 2 * TMath::Pi() / 3 ? 1 : 2 );
                    ( jtm -> at( k ) >= 0 ? h_othM : h_othU )[ c ][ w ] -> Fill( std::min( 49.9f, jpt -> at( k ) ), reg + 0.5, wc[ c ] );
                }
            }
        }
        // data-like exclusive and inclusive pairs
        if ( bad || good.size() < 2 ) continue;
        if ( jpt -> at( l1 ) < reco_lead || jpt -> at( l2 ) < reco_sub ) continue;
        const int i = ptbin( jpt -> at( l1 ) );
        if ( i < lead_bin0 || i >= max_reco_bin ) continue;
        h_nev -> Fill( 3.5 );
        const double d = dphi_of( jphi -> at( l1 ), jphi -> at( l2 ) );
        const bool mm = jtm -> at( l1 ) >= 0 && jtm -> at( l2 ) >= 0, eqm = hasM && l1 == m1 && l2 == m2;
        for ( int c = 0; c < ncls; ++c )
        {
            if ( !( wc[ c ] > 0 ) ) continue;
            hex[ c ][ i ][ 3 ] -> Fill( d, jpt -> at( l2 ), wc[ c ] );
            if ( spike ) continue;
            hex[ c ][ i ][ 0 ] -> Fill( d, jpt -> at( l2 ), wc[ c ] );
            if ( mm ) hex[ c ][ i ][ 1 ] -> Fill( d, jpt -> at( l2 ), wc[ c ] );
            if ( eqm ) hex[ c ][ i ][ 2 ] -> Fill( d, jpt -> at( l2 ), wc[ c ] );
            for ( size_t q = 1; q < good.size(); ++q )
            {
                const int k = good[ q ];
                if ( jpt -> at( k ) < reco_sub ) continue;
                const double dk = dphi_of( jphi -> at( l1 ), jphi -> at( k ) );
                const int cat = ( l1 == m1 && k == m2 ) ? 1 : ( jtm -> at( k ) >= 0 ? 2 : 3 );
                hin[ c ][ i ][ 0 ] -> Fill( dk, jpt -> at( k ), wc[ c ] );
                hin[ c ][ i ][ cat ] -> Fill( dk, jpt -> at( k ), wc[ c ] );
            }
        }
    }
    std::cout << "events read " << h_nev -> GetBinContent( 1 ) << ", in window " << h_nev -> GetBinContent( 2 ) << ", respM " << h_nev -> GetBinContent( 3 )
              << ", exclusive " << h_nev -> GetBinContent( 4 ) << std::endl;
    fout -> cd(); fout -> Write(); fout -> Close();
    std::cout << "Wrote " << outfile << std::endl;
    return 0;
}
#endif
