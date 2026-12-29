// feedup_rows_v1.C
//
// Purpose: feed-up study (2026-12-28), items 3 and 4. Steepness of the reco leading spectrum of the dijet signal over 20.85-43.2 GeV,
//   data against the simulation, per class, per sub-leading bin and summed:
//   (a) data: subtracted signal of the LEAD20 data stage (h_pt1_pt2_signal_exclusive of the preload files, reco leading region from
//       20.85 GeV, otherwise identical to final_v2; rows >= 25 GeV bit-identical to the nominal). The histogram is symmetrized: pair
//       yield = H(i, j) off the diagonal, H(i, i) / 2 on it. Signal weighted per pair by 1 / eff(pT2): cancels in ratios at fixed j.
//   (b) simulation reco yield of the response sample (pair trees, weighting as createResponse_exclusive_AA.cxx and
//       fake_vs_bkg_trees_v1.C, no prior weight = PRIMER2-like): Fill (category 0) + fakes (2, 5) with reco (maxi, mini) in the cell,
//       maxi from 20.85 GeV (so Fill pairs with reco leading 20.85-25 count here although the nominal response demotes them to Miss).
//       Fake and Fill split by truth leading pT (< 8.4, 8.4-16, 16-21, 21-30, > 30 GeV).
//   (c) the published (pT1, pT2) result (stored h_flat_unfold_pt1pt2_1 of the nominal run, 2 iterations) folded with the response:
//       r(cell) = sum_t M(cell, t) / T(t) u(t) + u_fake F(cell) / sum F, in the ordered (lead, sub) space.
//       - rows >= 25 GeV, "stored": M, T, F from the stored nominal response (symmetric flat space), converted to ordered cells;
//       - all rows, "trees": M / T and F from the pair trees (M / T is prior independent because the prior is one weight per truth
//         cell; F is the unweighted fake shape extended to the 20.85-25 row).
//       u_fake from the sum rule of the Bayes iteration with the fake cause: sum_j refold_j = sum_j data_j over the reco skim bins,
//       so u_fake = sum(data skim) - sum_t eff_t u_t (eff_t = sum_reco M / T of the stored response). Checked against the refold
//       of response_diag_v2 on rows >= 25 (printed).
// Inputs: pair trees <pairdir>/<sample>_scaled.root (tree T) and <pairdir>/../nevents.txt; config (final_v2 binning); reweights and
//   stored response / result of the nominal run directory; LEAD20 preload directory.
// Output (outdir): feedup_rows_v1.txt, feedup_rows_v1.root, row_yield_cent<lo>-<hi>.pdf (summed row yield vs reco pT1, ratios),
//   row_shapes_cent<lo>-<hi>.pdf (sub-leading distribution per row, unit area), feed_frac_cent<lo>-<hi>.pdf (simulated reco yield per
//   row split by truth leading pT).
//   root -l -b -q 'feedup_rows_v1.C+'

#ifndef _FEEDUP_ROWS_V1_C_
#define _FEEDUP_ROWS_V1_C_

#include <read_binning.h>
#include <sPhenixStyle.C>

#include <TCanvas.h>
#include <TEnv.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TH2.h>
#include <THStack.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TSystem.h>
#include <TTree.h>

#include <array>
#include <cmath>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

int feedup_rows_v1( const std::string & pairdir  = "/sphenix/tg/tg01/jets/tmengel/ppg14/remake_20261211_calo004/a2w_aajes_is_20261217/response_sets/nom_emf_rhonf/exclusive",
                    const std::string & config   = "/sphenix/user/tmengel/PPG-14/configs/unfolding_final_v2/binning_AA.config",
                    const std::string & rundir   = "/sphenix/tg/tg01/jets/tmengel/ppg14/final_v2_20261221/runs/nominal",
                    const std::string & lead20   = "/sphenix/tg/tg01/jets/tmengel/ppg14/final_v2_feedup_20261228/lead20/unfolding_hists",
                    const std::string & outdir   = "/sphenix/user/tmengel/ppg14/slides/nagle_review_ceo_20261221/plots/final_v2/feedup_v1",
                    const long maxev = -1 )
{
    SetsPhenixStyle();
    gSystem -> Exec( Form( "mkdir -p %s", outdir.c_str() ) );
    TH1::AddDirectory( kFALSE );

    read_binning rb( config.c_str() );
    const int nbins = rb.get_nbins();
    const int nb2 = nbins * nbins;
    float ipt[ 64 ]; rb.get_pt_bins( ipt );
    const int ncls = rb.get_number_centrality_bins();
    float cedge[ 16 ]; rb.get_centrality_bins( cedge );
    const float reco_sub = rb.get_reco_subleading_cut();
    const int max_reco_bin = rb.get_maximum_reco_bin();
    auto bin_of = [ & ]( float x ) { for ( int k = 0; k < nbins; ++k ) if ( x >= ipt[ k ] && x < ipt[ k + 1 ] ) return k; return -1; };
    const int r_lo = bin_of( 21.0f ), r_25 = bin_of( 25.5f ), r_hi = bin_of( 40.0f ), j_lo = bin_of( 8.5f );
    const float lead_cut = ipt[ r_lo ];
    std::cout << "rows " << r_lo << " .. " << r_hi << " (" << ipt[ r_lo ] << " - " << ipt[ r_hi + 1 ] << "), 25 GeV row " << r_25
              << ", sub-leading from bin " << j_lo << " (" << ipt[ j_lo ] << "), reco sub cut " << reco_sub << ", max reco bin " << max_reco_bin << std::endl;
    if ( r_lo < 0 || r_25 != r_lo + 1 || r_hi != r_lo + 3 || j_lo < 0 ) { std::cout << "ERROR: row edges" << std::endl; return 1; }
    const int nrow = r_hi - r_lo + 1;
    const int j_sum_hi = r_lo - 1; // summed sub-leading range j_lo .. r_lo - 1 (8.4-20.85 GeV), off-diagonal in every row

    // ---- sample weights (as fake_vs_bkg_trees_v1.C) ----
    const int ns = rb.get_n_samples(), iref = rb.get_sample_ref();
    std::vector< double > nev( ns ), cs( ns ), smax( ns, -1. ); std::vector< float > sb( ns + 1 );
    std::vector< std::vector< std::array< double, 3 > > > turnon( ns );
    {
        const std::string dir = pairdir + "/..";
        for ( int k = 0; k < ns; ++k ) { nev[ k ] = rb.get_n_events( k, dir ); cs[ k ] = rb.get_xsec( k ); }
        for ( int k = 0; k <= ns; ++k ) sb[ k ] = rb.get_sample_boundary( k );
        auto split = []( const std::string & s, char ch ) { std::vector< std::string > o; std::string cur; for ( char x : s ) { if ( x == ch ) { o.push_back( cur ); cur.clear(); } else cur += x; } if ( !cur.empty() ) o.push_back( cur ); return o; };
        TEnv env( config.c_str() );
        for ( const auto & it : split( env.GetValue( "SAMPLE_MAX", "" ), ',' ) ) { auto f = split( it, ':' ); if ( f.size() == 2 ) for ( int k = 0; k < ns; ++k ) if ( rb.get_sample_name( k ) == f[ 0 ] ) smax[ k ] = atof( f[ 1 ].c_str() ); }
        for ( const auto & it : split( env.GetValue( "SAMPLE_TURNON", "" ), ',' ) ) { auto f = split( it, ':' ); if ( f.size() == 4 ) for ( int k = 0; k < ns; ++k ) if ( rb.get_sample_name( k ) == f[ 0 ] ) turnon[ k ].push_back( { atof( f[ 1 ].c_str() ), atof( f[ 2 ].c_str() ), atof( f[ 3 ].c_str() ) } ); }
    }
    for ( int k = 0; k < ns; ++k ) if ( !( nev[ k ] > 0 ) ) { std::cout << "ERROR: no event count for " << rb.get_sample_name( k ) << std::endl; return 1; }
    auto s_eff = [ & ]( int k, float pt ) { for ( const auto & t : turnon[ k ] ) if ( pt >= t[ 0 ] && pt < t[ 1 ] ) return t[ 2 ]; return 1.0; };
    auto in_window = [ & ]( int is, float pt ) { return sb[ is ] > 0 && pt >= sb[ is ] && pt < sb[ ns ] && ( smax[ is ] < 0 || pt < smax[ is ] ); };
    auto sample_weight = [ & ]( float pt )
    {
        double lumi = 0; for ( int k = 0; k < ns; ++k ) if ( sb[ k ] > 0 && pt >= sb[ k ] && ( smax[ k ] < 0 || pt < smax[ k ] ) ) lumi += s_eff( k, pt ) * nev[ k ] / cs[ k ];
        return lumi > 0 ? ( nev[ iref ] / cs[ iref ] ) / lumi : 0.0;
    };

    std::vector< TH1 * > h_vtx( ncls, nullptr ), h_se( ncls, nullptr );
    for ( int c = 0; c < ncls; ++c )
    {
        TFile fv( Form( "%s/vertex/vertex_reweight_AA_cent_%d_r03_nominal.root", rundir.c_str(), c ) ), fs( Form( "%s/sumeT/sumeT_reweight_AA_cent_%d_r03_nominal.root", rundir.c_str(), c ) );
        if ( fv.IsZombie() || fs.IsZombie() || !fv.Get( "h_mbd_reweight" ) || !fs.Get( "h_sumeT_reweight" ) ) { std::cout << "ERROR: reweights of class " << c << std::endl; return 1; }
        h_vtx[ c ] = (TH1 *) fv.Get( "h_mbd_reweight" ) -> Clone( Form( "rw_vtx_%d", c ) ); h_vtx[ c ] -> SetDirectory( nullptr );
        h_se[ c ] = (TH1 *) fs.Get( "h_sumeT_reweight" ) -> Clone( Form( "rw_se_%d", c ) ); h_se[ c ] -> SetDirectory( nullptr );
    }

    // ---- tree accumulators, ordered cells: reco cell index rc = i * nbins + j (i >= j), truth cell tc = a * nbins + b (a >= b) ----
    const int k_tl = 5;
    const std::vector< std::string > n_tl = { "< 8.4", "8.4-16", "16-21", "21-30", "> 30" };
    auto tl_of = [ & ]( float x ) { return x < 8.4 ? 0 : x < 16 ? 1 : x < 21 ? 2 : x < 30 ? 3 : 4; };
    using V = std::vector< double >;
    std::vector< std::vector< V > > Mt( ncls, std::vector< V >( nb2, V( nb2, 0.0 ) ) ); // [c][rc][tc]
    std::vector< V > Tt( ncls, V( nb2, 0.0 ) ), Ft( ncls, V( nb2, 0.0 ) ), Ft2( ncls, V( nb2, 0.0 ) ), Mr( ncls, V( nb2, 0.0 ) ), Mr2( ncls, V( nb2, 0.0 ) );
    std::vector< std::vector< V > > Ftl( ncls, std::vector< V >( nb2, V( k_tl, 0.0 ) ) ), Mtl( ncls, std::vector< V >( nb2, V( k_tl, 0.0 ) ) );

    for ( int is = 0; is < ns; ++is )
    {
        const std::string sname = rb.get_sample_name( is );
        auto * f = TFile::Open( Form( "%s/%s_scaled.root", pairdir.c_str(), sname.c_str() ) );
        if ( !f || f -> IsZombie() ) { std::cout << "ERROR: cannot open pair tree of " << sname << std::endl; return 1; }
        auto * t = (TTree *) f -> Get( "T" );
        if ( !t ) { std::cout << "ERROR: no tree T for " << sname << std::endl; return 1; }
        t -> SetBranchStatus( "*", 0 );
        int cent = -1, category = -1;
        float zvrtx = 0, sumeT = 0, tlead = 0, tpt1 = 0, tpt2 = 0, rpt1 = 0, rpt2 = 0;
        auto on = [ t ]( const char * n, void * a ) { t -> SetBranchStatus( n, 1 ); t -> SetBranchAddress( n, a ); };
        on( "cent", &cent ); on( "category", &category ); on( "zvrtx", &zvrtx ); on( "sumeT", &sumeT ); on( "truth_lead_pt", &tlead );
        on( "truth_pt1", &tpt1 ); on( "truth_pt2", &tpt2 ); on( "reco_pt1", &rpt1 ); on( "reco_pt2", &rpt2 );
        const long nent = ( maxev > 0 && maxev < t -> GetEntries() ) ? maxev : t -> GetEntries();
        std::cout << sname << ": " << nent << " entries" << std::endl;
        for ( long ie = 0; ie < nent; ++ie )
        {
            t -> GetEntry( ie );
            if ( !in_window( is, tlead ) ) continue;
            if ( category != 0 && category != 1 && category != 2 && category != 5 ) continue;
            const double w0 = sample_weight( tlead );
            if ( !( w0 > 0 ) ) continue;
            // truth cell (categories with a truth dijet: Fill, Miss, FakeMiss)
            int tc = -1;
            if ( category != 2 )
            {
                const int a = bin_of( std::max( tpt1, tpt2 ) ), b = bin_of( std::min( tpt1, tpt2 ) );
                if ( a >= 0 && b >= 0 ) tc = a * nbins + b;
            }
            // reco cell (Fill, Fake, FakeMiss) inside rows 20.85-43.2 and sub-leading from the reco cut
            int rc = -1;
            if ( category != 1 )
            {
                const float maxi = std::max( rpt1, rpt2 ), mini = std::min( rpt1, rpt2 );
                if ( maxi < ipt[ max_reco_bin ] && maxi >= lead_cut && mini >= reco_sub )
                {
                    const int i = bin_of( maxi ), j = bin_of( mini );
                    if ( i >= r_lo && i <= r_hi && j >= j_lo ) rc = i * nbins + j;
                }
            }
            if ( tc < 0 && rc < 0 ) continue;
            const int itl = tl_of( tlead );
            for ( int c = 0; c < ncls; ++c )
            {
                if ( !( cent >= cedge[ c ] && cent < cedge[ c + 1 ] ) ) continue;
                const int bv = h_vtx[ c ] -> FindBin( zvrtx ), bs = h_se[ c ] -> FindBin( sumeT );
                if ( bv < 1 || bv > h_vtx[ c ] -> GetNbinsX() ) continue;
                if ( bs < 1 || bs > h_se[ c ] -> GetNbinsX() ) continue;
                const double w = w0 * h_vtx[ c ] -> GetBinContent( bv ) * std::max( 0.0, h_se[ c ] -> GetBinContent( bs ) );
                if ( !( w > 0 ) ) continue;
                if ( tc >= 0 ) Tt[ c ][ tc ] += w;
                if ( rc < 0 ) continue;
                if ( category == 0 && tc >= 0 )
                {
                    Mt[ c ][ rc ][ tc ] += w; Mr[ c ][ rc ] += w; Mr2[ c ][ rc ] += w * w; Mtl[ c ][ rc ][ itl ] += w;
                }
                else if ( category == 2 || category == 5 )
                {
                    Ft[ c ][ rc ] += w; Ft2[ c ][ rc ] += w * w; Ftl[ c ][ rc ][ itl ] += w;
                }
            }
        }
        f -> Close();
    }

    std::ofstream out( Form( "%s/feedup_rows_v1.txt", outdir.c_str() ) );
    auto both = [ & ]( const std::string & s ) { std::cout << s << std::endl; out << s << "\n"; };
    both( "# feedup_rows_v1.C: row-to-row yield ratios of the dijet signal, reco leading 20.85-25 / 25-30 / 30-36 / 36-43.2 GeV" );
    both( "# pair trees " + pairdir + "; run " + rundir + "; data " + lead20 );
    both( "# D = data pair yield (1/eff(pT2) weighted, stat error of the chain), S = simulated reco yield (Fill + fakes, no prior; arbitrary units),"
          " Fs = folded result (stored response, rows >= 25), Ft = folded result (tree response, all rows); ratios of row k to row k+1" );

    auto * fout = TFile::Open( Form( "%s/feedup_rows_v1.root", outdir.c_str() ), "RECREATE" );
    const int pal[ 6 ] = { kBlack, kAzure + 2, kRed + 1, kGreen + 3, kViolet - 1, kOrange + 7 };

    for ( int c = 0; c < ncls; ++c )
    {
        // ---- data ----
        auto * fd = TFile::Open( Form( "%s/unfolding_hists_preload_AA_cent_%d_r03_nominal.root", lead20.c_str(), c ) );
        auto * H = ( fd && !fd -> IsZombie() ) ? (TH2 *) fd -> Get( "h_pt1_pt2_signal_exclusive" ) : nullptr;
        if ( !H ) { std::cout << "ERROR: no LEAD20 signal for class " << c << std::endl; return 1; }
        V D( nb2, 0.0 ), D2( nb2, 0.0 );
        for ( int i = r_lo; i <= r_hi; ++i )
            for ( int j = j_lo; j <= i; ++j )
            {
                const double s = ( i == j ) ? 0.5 : 1.0;
                D[ i * nbins + j ] = s * H -> GetBinContent( i + 1, j + 1 );
                D2[ i * nbins + j ] = std::pow( s * H -> GetBinError( i + 1, j + 1 ), 2 );
            }
        fd -> Close();

        // ---- stored nominal response, result, data skim ----
        auto * fr = TFile::Open( Form( "%s/response_matrices/response_matrix_AA_cent_%d_r03_nominal.root", rundir.c_str(), c ) );
        auto * Hm = fr ? (TH1D *) fr -> Get( "h_flat_reco_skim" ) : nullptr;
        auto * Ht = fr ? (TH1D *) fr -> Get( "h_flat_truth_skim" ) : nullptr;
        auto * Hr = fr ? (TH2D *) fr -> Get( "h_flat_response_skim" ) : nullptr;
        auto * tmap = fr ? (TH1D *) fr -> Get( "h_flat_truth_mapping" ) : nullptr;
        auto * rmap = fr ? (TH1D *) fr -> Get( "h_flat_reco_mapping" ) : nullptr;
        if ( !Hm || !Ht || !Hr || !tmap || !rmap ) { std::cout << "ERROR: stored response of class " << c << std::endl; return 1; }
        auto * fu = TFile::Open( Form( "%s/unfolding_hists/unfolding_hists_AA_cent_%d_r03_nominal.root", rundir.c_str(), c ) );
        auto * hu = fu ? (TH1D *) fu -> Get( "h_flat_unfold_pt1pt2_1" ) : nullptr;
        auto * hdat = fu ? (TH1D *) fu -> Get( "h_data_flat_pt1pt2" ) : nullptr;
        if ( !hu || !hdat ) { std::cout << "ERROR: stored result of class " << c << std::endl; return 1; }
        const int nreco = Hm -> GetNbinsX(), ntruth = Ht -> GetNbinsX();
        std::vector< int > flat_t( ntruth, -1 ), flat_r( nreco, -1 );
        for ( int k = 0; k < nb2; ++k )
        {
            const int bt = (int) tmap -> GetBinContent( k + 1 ), br = (int) rmap -> GetBinContent( k + 1 );
            if ( bt > 0 && bt <= ntruth ) flat_t[ bt - 1 ] = k;
            if ( br > 0 && br <= nreco ) flat_r[ br - 1 ] = k;
        }
        // symmetric flat k = x + nbins * y; ordered cell of k: ( max, min )
        auto ord = [ & ]( int k ) { const int x = k % nbins, y = k / nbins; return std::max( x, y ) * nbins + std::min( x, y ); };
        auto diag = [ & ]( int k ) { return ( k % nbins ) == ( k / nbins ); };
        // the symmetric flat histograms of the unfolding hold half a pair in each off-diagonal half and a full pair on the diagonal
        // (h_data_flat_pt1pt2 = H / 2): ordered pair yield = 2 x content off the diagonal, content on it
        V u( nb2, 0.0 );
        for ( int k = 0; k < nb2; ++k )
        {
            const int x = k % nbins, y = k / nbins;
            if ( x < y ) continue;
            u[ ord( k ) ] = hu -> GetBinContent( k + 1 ) * ( diag( k ) ? 1.0 : 2.0 );
        }
        // sum rule: u_fake (symmetric space) = sum data skim - sum_t eff_t u_t
        double sdata = 0, seu = 0, sF = 0;
        std::vector< double > effS( ntruth, 0.0 ), Fs( nreco, 0.0 );
        for ( int jr = 0; jr < nreco; ++jr )
        {
            sdata += hdat -> GetBinContent( flat_r[ jr ] + 1 );
            double s = 0; for ( int it = 0; it < ntruth; ++it ) s += Hr -> GetBinContent( jr + 1, it + 1 );
            Fs[ jr ] = Hm -> GetBinContent( jr + 1 ) - s; sF += Fs[ jr ];
        }
        for ( int it = 0; it < ntruth; ++it )
        {
            const double T = Ht -> GetBinContent( it + 1 );
            double s = 0; for ( int jr = 0; jr < nreco; ++jr ) s += Hr -> GetBinContent( jr + 1, it + 1 );
            effS[ it ] = T > 0 ? s / T : 0.0;
            seu += effS[ it ] * hu -> GetBinContent( flat_t[ it ] + 1 );
        }
        const double ufake_sym = sdata - seu;
        // stored fold, symmetric reco bins -> ordered cells (off-diagonal: x 2; diagonal: x 1)
        V Fst( nb2, 0.0 );
        for ( int jr = 0; jr < nreco; ++jr )
        {
            const int k = flat_r[ jr ], x = k % nbins, y = k / nbins;
            if ( x < y ) continue;
            double s = 0;
            for ( int it = 0; it < ntruth; ++it ) { const double T = Ht -> GetBinContent( it + 1 ); if ( T > 0 ) s += Hr -> GetBinContent( jr + 1, it + 1 ) / T * hu -> GetBinContent( flat_t[ it ] + 1 ); }
            s += sF > 0 ? ufake_sym * Fs[ jr ] / sF : 0.0;
            Fst[ ord( k ) ] = s * ( diag( k ) ? 1.0 : 2.0 );
        }
        // stored response efficiency and fake shape in ordered cells for the tree check
        V Mst_reco( nb2, 0.0 ), Fst_shape( nb2, 0.0 );
        for ( int jr = 0; jr < nreco; ++jr )
        {
            const int k = flat_r[ jr ], x = k % nbins, y = k / nbins;
            if ( x < y ) continue;
            double s = 0; for ( int it = 0; it < ntruth; ++it ) s += Hr -> GetBinContent( jr + 1, it + 1 );
            Mst_reco[ ord( k ) ] = s * ( diag( k ) ? 1.0 : 2.0 );
            Fst_shape[ ord( k ) ] = Fs[ jr ] * ( diag( k ) ? 1.0 : 2.0 );
        }
        fr -> Close(); fu -> Close();

        // ---- tree fold ----
        double sFt25 = 0;
        for ( int i = r_25; i <= r_hi; ++i ) for ( int j = j_lo; j <= i; ++j ) sFt25 += Ft[ c ][ i * nbins + j ];
        const double ufake_ord = ufake_sym; // the symmetric sum counts each pair once
        V Ftr( nb2, 0.0 ), Ftr_fake( nb2, 0.0 );
        for ( int i = r_lo; i <= r_hi; ++i )
            for ( int j = j_lo; j <= i; ++j )
            {
                const int rc = i * nbins + j;
                double s = 0;
                for ( int tc = 0; tc < nb2; ++tc ) if ( Tt[ c ][ tc ] > 0 && Mt[ c ][ rc ][ tc ] != 0 ) s += Mt[ c ][ rc ][ tc ] / Tt[ c ][ tc ] * u[ tc ];
                Ftr_fake[ rc ] = sFt25 > 0 ? ufake_ord * Ft[ c ][ rc ] / sFt25 : 0.0;
                Ftr[ rc ] = s + Ftr_fake[ rc ];
            }

        // ---- check: tree vs stored on rows >= 25 ----
        both( "" );
        both( Form( "## class %d (%.0f-%.0f %%)", c, cedge[ c ], cedge[ c + 1 ] ) );
        both( Form( "sum rule: sum data skim %.5g, sum eff u %.5g, u_fake (symmetric) %.5g = %.1f %% of the data", sdata, seu, ufake_sym, sdata != 0 ? 100. * ufake_sym / sdata : 0. ) );
        {
            double sst = 0, str = 0, sdd = 0, mx = 0;
            for ( int i = r_25; i <= r_hi; ++i ) for ( int j = j_lo; j <= i; ++j )
            {
                const int rc = i * nbins + j; sst += Fst[ rc ]; str += Ftr[ rc ]; sdd += D[ rc ];
                if ( Fst[ rc ] > 0 ) mx = std::max( mx, std::fabs( Ftr[ rc ] / Fst[ rc ] - 1 ) );
            }
            both( Form( "rows >= 25: data %.5g, fold stored %.5g, fold trees %.5g (trees / stored %.4f, max cell |dev| %.3f)", sdd, sst, str, sst > 0 ? str / sst : 0., mx ) );
        }
        both( "cell (pT1 / pT2 lower edges): data +- err | fold stored | fold trees (fake part) | sim Fill  sim fake  fake/(F+M)  [stored fake shape/tree fake shape, rows>=25 normalized]" );
        double nF_st = 0, nF_tr = 0;
        for ( int i = r_25; i <= r_hi; ++i ) for ( int j = j_lo; j <= i; ++j ) { nF_st += Fst_shape[ i * nbins + j ]; nF_tr += Ft[ c ][ i * nbins + j ]; }
        for ( int i = r_lo; i <= r_hi; ++i )
            for ( int j = j_lo; j <= i; ++j )
            {
                const int rc = i * nbins + j;
                const double S = Mr[ c ][ rc ] + Ft[ c ][ rc ];
                const double shp = ( i >= r_25 && nF_st > 0 && nF_tr > 0 && Ft[ c ][ rc ] > 0 ) ? ( Fst_shape[ rc ] / nF_st ) / ( Ft[ c ][ rc ] / nF_tr ) : 0.;
                both( Form( "%5.2f/%5.2f %10.4g +- %8.3g | %10.4g | %10.4g (%9.3g) | %10.4g %10.4g %6.3f [%5.3f]", ipt[ i ], ipt[ j ], D[ rc ], std::sqrt( D2[ rc ] ), Fst[ rc ], Ftr[ rc ], Ftr_fake[ rc ],
                            Mr[ c ][ rc ], Ft[ c ][ rc ], S > 0 ? Ft[ c ][ rc ] / S : 0., shp ) );
            }

        // ---- row ratios ----
        auto rowsum = [ & ]( const V & y, const V * y2, int i, int jl, int jh, double & e )
        {
            double s = 0, v = 0;
            for ( int j = jl; j <= jh; ++j ) { s += y[ i * nbins + j ]; if ( y2 ) v += ( *y2 )[ i * nbins + j ]; }
            e = std::sqrt( v ); return s;
        };
        V S( nb2, 0.0 ), S2( nb2, 0.0 );
        for ( int k = 0; k < nb2; ++k ) { S[ k ] = Mr[ c ][ k ] + Ft[ c ][ k ]; S2[ k ] = Mr2[ c ][ k ] + Ft2[ c ][ k ]; }
        auto ratio = [ & ]( double a, double ea, double b, double eb, double & er ) { const double r = b != 0 ? a / b : 0.; er = ( a != 0 && b != 0 ) ? std::fabs( r ) * std::sqrt( std::pow( ea / a, 2 ) + std::pow( eb / b, 2 ) ) : 0.; return r; };
        both( "row ratios R(k) = Y(row k) / Y(row k+1); rows 20.85-25 / 25-30 / 30-36 / 36-43.2; per sub-leading bin j and summed over 8.4-20.85 GeV" );
        both( "   j        | ratio      | data              | sim reco          | fold trees | fold stored | data / sim  data / fold" );
        for ( int k = r_lo; k < r_hi; ++k )
        {
            for ( int j = j_lo; j <= j_sum_hi + 1; ++j )
            {
                if ( j > k ) continue;
                const bool sum = ( j == j_sum_hi + 1 );
                const int jl = sum ? j_lo : j, jh = sum ? j_sum_hi : j;
                double ea, eb, ed, es;
                const double da = rowsum( D, &D2, k, jl, jh, ea ), db = rowsum( D, &D2, k + 1, jl, jh, eb );
                const double rd = ratio( da, ea, db, eb, ed );
                const double sa = rowsum( S, &S2, k, jl, jh, ea ), sbb = rowsum( S, &S2, k + 1, jl, jh, eb );
                const double rs = ratio( sa, ea, sbb, eb, es );
                double tmp;
                const double ft = rowsum( Ftr, nullptr, k, jl, jh, tmp ) / std::max( 1e-30, rowsum( Ftr, nullptr, k + 1, jl, jh, tmp ) );
                const double fs = k >= r_25 ? rowsum( Fst, nullptr, k, jl, jh, tmp ) / std::max( 1e-30, rowsum( Fst, nullptr, k + 1, jl, jh, tmp ) ) : 0.;
                double edd, edf; const double q = ratio( rd, ed, rs, es, edd ); const double qf = ratio( rd, ed, ft, 0., edf );
                both( Form( "%s | %5.2f/%5.2f | %7.3f +- %6.3f | %7.3f +- %6.3f | %10.3f | %11.3f | %5.3f +- %5.3f  %5.3f +- %5.3f",
                            sum ? Form( "%4.1f-%4.1f", ipt[ jl ], ipt[ jh + 1 ] ) : Form( "%4.1f-%4.1f", ipt[ j ], ipt[ j + 1 ] ), ipt[ k ], ipt[ k + 1 ], rd, ed, rs, es, ft, fs, q, edd, qf, edf ) );
            }
        }
        // ---- simulated reco yield per row (summed sub-leading 8.4-20.85) split by truth leading pT ----
        both( "simulated reco yield per row (sub-leading 8.4-20.85), % by truth leading pT [Fill | fakes], fake fraction" );
        for ( int i = r_lo; i <= r_hi; ++i )
        {
            V fl( k_tl, 0.0 ), fk( k_tl, 0.0 ); double tot = 0, tf = 0;
            for ( int j = j_lo; j <= j_sum_hi; ++j ) for ( int q = 0; q < k_tl; ++q ) { fl[ q ] += Mtl[ c ][ i * nbins + j ][ q ]; fk[ q ] += Ftl[ c ][ i * nbins + j ][ q ]; tot += Mtl[ c ][ i * nbins + j ][ q ] + Ftl[ c ][ i * nbins + j ][ q ]; tf += Ftl[ c ][ i * nbins + j ][ q ]; }
            std::string s = Form( "%5.2f-%5.2f:", ipt[ i ], ipt[ i + 1 ] );
            for ( int q = 0; q < k_tl; ++q ) s += Form( " %5.1f", tot > 0 ? 100. * fl[ q ] / tot : 0. );
            s += " |"; for ( int q = 0; q < k_tl; ++q ) s += Form( " %5.1f", tot > 0 ? 100. * fk[ q ] / tot : 0. );
            s += Form( " | fake %.3f, truth leading < 21 GeV (Fill + fakes) %.3f", tot > 0 ? tf / tot : 0., tot > 0 ? ( fl[ 0 ] + fl[ 1 ] + fl[ 2 ] + fk[ 0 ] + fk[ 1 ] + fk[ 2 ] ) / tot : 0. );
            both( s );
        }

        // ---- histograms: summed row yield vs reco pT1 (data, sim normalized to the data in rows >= 25, folds) ----
        std::vector< double > xe; for ( int i = r_lo; i <= r_hi + 1; ++i ) xe.push_back( ipt[ i ] );
        auto mkh = [ & ]( const char * n ) { auto * h = new TH1D( Form( "%s_c%d", n, c ), ";reco p_{T,1} [GeV];pairs / GeV", nrow, xe.data() ); h -> SetDirectory( nullptr ); return h; };
        auto * hD = mkh( "h_row_data" ), * hS = mkh( "h_row_sim" ), * hT = mkh( "h_row_fold_trees" ), * hTf = mkh( "h_row_fold_trees_fake" ), * hSt = mkh( "h_row_fold_stored" );
        double nd25 = 0, ns25 = 0;
        for ( int i = r_lo; i <= r_hi; ++i )
        {
            double e1, e2, tmp;
            const double d = rowsum( D, &D2, i, j_lo, j_sum_hi, e1 ), s = rowsum( S, &S2, i, j_lo, j_sum_hi, e2 );
            if ( i >= r_25 ) { nd25 += d; ns25 += s; }
            const double w = ipt[ i + 1 ] - ipt[ i ];
            hD -> SetBinContent( i - r_lo + 1, d / w ); hD -> SetBinError( i - r_lo + 1, e1 / w );
            hS -> SetBinContent( i - r_lo + 1, s / w ); hS -> SetBinError( i - r_lo + 1, e2 / w );
            hT -> SetBinContent( i - r_lo + 1, rowsum( Ftr, nullptr, i, j_lo, j_sum_hi, tmp ) / w );
            hTf -> SetBinContent( i - r_lo + 1, rowsum( Ftr_fake, nullptr, i, j_lo, j_sum_hi, tmp ) / w );
            if ( i >= r_25 ) hSt -> SetBinContent( i - r_lo + 1, rowsum( Fst, nullptr, i, j_lo, j_sum_hi, tmp ) / w );
        }
        if ( ns25 > 0 ) hS -> Scale( nd25 / ns25 );
        both( Form( "sim reco normalized to the data over rows >= 25 (factor %.4g); 20.85-25 row: data %.4g +- %.2g, sim %.4g +- %.2g, fold trees %.4g (fake part %.3g) [pairs / GeV]",
                    ns25 > 0 ? nd25 / ns25 : 0., hD -> GetBinContent( 1 ), hD -> GetBinError( 1 ), hS -> GetBinContent( 1 ), hS -> GetBinError( 1 ), hT -> GetBinContent( 1 ), hTf -> GetBinContent( 1 ) ) );
        fout -> cd();
        for ( TH1 * h : std::vector< TH1 * >{ hD, hS, hT, hTf, hSt } ) h -> Write();

        // ---- figure 1: summed row yield and ratios ----
        {
            auto * cv = new TCanvas( Form( "c_row_yield_%d", c ), "", 500, 700 );
            auto * p1 = new TPad( "p1", "", 0, 0.30, 1, 1 ); p1 -> SetBottomMargin( 0.02 ); p1 -> SetLogy(); p1 -> Draw();
            auto * p2 = new TPad( "p2", "", 0, 0, 1, 0.30 ); p2 -> SetTopMargin( 0.02 ); p2 -> SetBottomMargin( 0.35 ); p2 -> Draw();
            p1 -> cd();
            double ymax = 0, ymin = 1e30;
            for ( TH1 * h : std::vector< TH1 * >{ hD, hS, hT } ) for ( int b = 1; b <= nrow; ++b ) if ( h -> GetBinContent( b ) > 0 ) { ymax = std::max( ymax, h -> GetBinContent( b ) ); ymin = std::min( ymin, h -> GetBinContent( b ) ); }
            auto * fr1 = p1 -> DrawFrame( xe.front(), ymin * 0.3, xe.back(), ymax * 60 );
            fr1 -> GetYaxis() -> SetTitle( "pairs / GeV (p_{T,2} 8.4-20.9 GeV)" ); fr1 -> GetXaxis() -> SetLabelSize( 0 );
            hS -> SetLineColor( kAzure + 2 ); hS -> SetFillColorAlpha( kAzure + 2, 0.35 ); hS -> SetMarkerSize( 0 ); hS -> Draw( "E2 SAME" );
            hT -> SetLineColor( kRed + 1 ); hT -> SetLineStyle( 1 ); hT -> SetLineWidth( 2 ); hT -> Draw( "HIST SAME" );
            hTf -> SetLineColor( kRed + 1 ); hTf -> SetLineStyle( 2 ); hTf -> SetLineWidth( 2 ); hTf -> Draw( "HIST SAME" );
            hD -> SetMarkerStyle( 20 ); hD -> SetMarkerColor( kBlack ); hD -> SetLineColor( kBlack ); hD -> Draw( "PE SAME" );
            TLatex tx; tx.SetNDC(); tx.SetTextSize( 0.045 ); tx.DrawLatex( 0.19, 0.88, "#it{#bf{sPHENIX}} Internal" );
            tx.SetTextSize( 0.038 );
            tx.DrawLatex( 0.19, 0.83, "Au+Au #sqrt{s_{NN}} = 200 GeV, anti-k_{t} R = 0.3" );
            tx.DrawLatex( 0.19, 0.78, Form( "%.0f-%.0f %%, dijet signal, p_{T,2} 8.4-20.9 GeV", cedge[ c ], cedge[ c + 1 ] ) );
            auto * lg = new TLegend( 0.50, 0.53, 0.93, 0.74 ); lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextSize( 0.035 );
            lg -> AddEntry( hD, "data (subtracted)", "pe" );
            lg -> AddEntry( hS, "sim. reco, norm. #geq 25 GeV", "f" );
            lg -> AddEntry( hT, "result folded", "l" );
            lg -> AddEntry( hTf, "  its fake part", "l" );
            lg -> Draw();
            p1 -> RedrawAxis();
            p2 -> cd();
            auto * fr2 = p2 -> DrawFrame( xe.front(), 0.0, xe.back(), 2.4 );
            fr2 -> GetXaxis() -> SetTitle( "reco p_{T,1} [GeV]" ); fr2 -> GetYaxis() -> SetTitle( "model / data" );
            fr2 -> GetXaxis() -> SetLabelSize( 0.09 ); fr2 -> GetXaxis() -> SetTitleSize( 0.11 ); fr2 -> GetYaxis() -> SetLabelSize( 0.09 ); fr2 -> GetYaxis() -> SetTitleSize( 0.10 );
            fr2 -> GetYaxis() -> SetTitleOffset( 0.65 ); fr2 -> GetYaxis() -> SetNdivisions( 505 );
            auto * rS = (TH1D *) hS -> Clone( Form( "rS%d", c ) ); auto * rT = (TH1D *) hT -> Clone( Form( "rT%d", c ) );
            for ( int b = 1; b <= nrow; ++b )
            {
                const double d = hD -> GetBinContent( b ), ed = hD -> GetBinError( b );
                const double s = hS -> GetBinContent( b ), es = hS -> GetBinError( b );
                rS -> SetBinContent( b, d > 0 ? s / d : 0 ); rS -> SetBinError( b, ( d > 0 && s > 0 ) ? s / d * std::sqrt( std::pow( es / s, 2 ) + std::pow( ed / d, 2 ) ) : 0 );
                rT -> SetBinContent( b, d > 0 ? hT -> GetBinContent( b ) / d : 0 ); rT -> SetBinError( b, d > 0 ? hT -> GetBinContent( b ) / d * ed / d : 0 );
            }
            rS -> SetMarkerSize( 0 ); rS -> Draw( "E2 SAME" ); rT -> SetMarkerStyle( 24 ); rT -> SetMarkerColor( kRed + 1 ); rT -> Draw( "PE SAME" );
            TLine ln; ln.SetLineStyle( 2 ); ln.SetLineColor( kGray + 2 ); ln.DrawLine( xe.front(), 1, xe.back(), 1 );
            p2 -> RedrawAxis();
            const std::string fn = Form( "%s/row_yield_cent%.0f-%.0f.pdf", outdir.c_str(), cedge[ c ], cedge[ c + 1 ] );
            cv -> SaveAs( fn.c_str() ); std::cout << "Wrote " << fn << std::endl;
        }

        // ---- figure 2: sub-leading distribution per row, unit area over 8.4-20.85 GeV ----
        {
            auto * cv = new TCanvas( Form( "c_row_shapes_%d", c ), "", 1000, 800 );
            cv -> Divide( 2, 2 );
            for ( int i = r_lo; i <= r_hi; ++i )
            {
                cv -> cd( i - r_lo + 1 ); gPad -> SetLogx(); gPad -> SetRightMargin( 0.05 );
                std::vector< double > je; for ( int j = j_lo; j <= i + 1; ++j ) je.push_back( ipt[ j ] );
                auto * hd = new TH1D( Form( "hsd_%d_%d", c, i ), "", je.size() - 1, je.data() ), * hs = (TH1D *) hd -> Clone( Form( "hss_%d_%d", c, i ) ), * hf = (TH1D *) hd -> Clone( Form( "hsf_%d_%d", c, i ) );
                double nd = 0, nsim = 0, nf = 0;
                for ( int j = j_lo; j <= j_sum_hi; ++j ) { nd += D[ i * nbins + j ]; nsim += S[ i * nbins + j ]; nf += Ftr[ i * nbins + j ]; }
                for ( int j = j_lo; j <= i; ++j )
                {
                    const int rc = i * nbins + j, b = j - j_lo + 1; const double w = ipt[ j + 1 ] - ipt[ j ];
                    if ( nd > 0 ) { hd -> SetBinContent( b, D[ rc ] / nd / w ); hd -> SetBinError( b, std::sqrt( D2[ rc ] ) / nd / w ); }
                    if ( nsim > 0 ) { hs -> SetBinContent( b, S[ rc ] / nsim / w ); hs -> SetBinError( b, std::sqrt( S2[ rc ] ) / nsim / w ); }
                    if ( nf > 0 ) hf -> SetBinContent( b, Ftr[ rc ] / nf / w );
                }
                double ymx = 0; for ( TH1 * h : std::vector< TH1 * >{ hd, hs, hf } ) ymx = std::max( ymx, h -> GetMaximum() );
                auto * frm = gPad -> DrawFrame( je.front(), 0, je.back(), 1.6 * ymx );
                frm -> GetXaxis() -> SetTitle( "reco p_{T,2} [GeV]" ); frm -> GetYaxis() -> SetTitle( "1/N dN/dp_{T,2} [GeV^{-1}]" );
                frm -> GetXaxis() -> SetMoreLogLabels(); frm -> GetXaxis() -> SetNoExponent();
                hs -> SetLineColor( kAzure + 2 ); hs -> SetFillColorAlpha( kAzure + 2, 0.35 ); hs -> SetMarkerSize( 0 ); hs -> Draw( "E2 SAME" );
                hf -> SetLineColor( kRed + 1 ); hf -> SetLineWidth( 2 ); hf -> Draw( "HIST SAME" );
                hd -> SetMarkerStyle( 20 ); hd -> Draw( "PE SAME" );
                TLatex tx; tx.SetNDC(); tx.SetTextSize( 0.045 );
                if ( i == r_lo ) { tx.DrawLatex( 0.20, 0.88, "#it{#bf{sPHENIX}} Internal" ); tx.SetTextSize( 0.04 ); tx.DrawLatex( 0.20, 0.83, Form( "Au+Au 200 GeV, %.0f-%.0f %%", cedge[ c ], cedge[ c + 1 ] ) ); }
                tx.SetTextSize( 0.04 );
                tx.DrawLatex( 0.20, 0.77, Form( "reco p_{T,1} %.1f-%.1f GeV", ipt[ i ], ipt[ i + 1 ] ) );
                tx.DrawLatex( 0.20, 0.72, "unit area over p_{T,2} 8.4-20.9 GeV" );
                if ( i == r_lo + 1 )
                {
                    auto * lg = new TLegend( 0.55, 0.62, 0.93, 0.90 ); lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextSize( 0.04 );
                    lg -> AddEntry( hd, "data", "pe" ); lg -> AddEntry( hs, "sim. reco", "f" ); lg -> AddEntry( hf, "result folded", "l" ); lg -> Draw();
                }
                gPad -> RedrawAxis();
            }
            const std::string fn = Form( "%s/row_shapes_cent%.0f-%.0f.pdf", outdir.c_str(), cedge[ c ], cedge[ c + 1 ] );
            cv -> SaveAs( fn.c_str() ); std::cout << "Wrote " << fn << std::endl;
        }

        // ---- figure 3: simulated reco yield per row by truth leading pT ----
        {
            auto * st = new THStack( Form( "st_fd_%d", c ), "" );
            auto * lg = new TLegend( 0.19, 0.56, 0.93, 0.73 ); lg -> SetNColumns( 2 ); lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextSize( 0.032 );
            std::vector< TH1D * > hs;
            for ( int part = 0; part < 2; ++part )
                for ( int q = 0; q < k_tl; ++q )
                {
                    auto * h = new TH1D( Form( "h_fd_%d_%d_%d", c, part, q ), "", nrow, xe.data() );
                    for ( int i = r_lo; i <= r_hi; ++i )
                    {
                        double num = 0, den = 0;
                        for ( int j = j_lo; j <= j_sum_hi; ++j ) { const int rc = i * nbins + j; num += part == 0 ? Mtl[ c ][ rc ][ q ] : Ftl[ c ][ rc ][ q ]; den += Mr[ c ][ rc ] + Ft[ c ][ rc ]; }
                        h -> SetBinContent( i - r_lo + 1, den > 0 ? num / den : 0 );
                    }
                    h -> SetFillColorAlpha( pal[ q % 6 ], part == 0 ? 0.75 : 0.30 ); h -> SetLineColor( pal[ q % 6 ] ); h -> SetLineWidth( 1 );
                    if ( part == 1 ) h -> SetFillStyle( 3354 );
                    st -> Add( h ); hs.push_back( h );
                }
            for ( int q = 0; q < k_tl; ++q ) { lg -> AddEntry( hs[ q ], Form( "Fill, %s", n_tl[ q ].c_str() ), "f" ); lg -> AddEntry( hs[ k_tl + q ], Form( "fake, %s", n_tl[ q ].c_str() ), "f" ); }
            auto * cv = new TCanvas( Form( "c_feed_frac_%d", c ), "", 500, 500 );
            auto * frm = cv -> DrawFrame( xe.front(), 0, xe.back(), 1.75 );
            frm -> GetXaxis() -> SetTitle( "reco p_{T,1} [GeV]" ); frm -> GetYaxis() -> SetTitle( "fraction of simulated reco yield" );
            st -> Draw( "HIST SAME" ); lg -> Draw();
            TLatex tx; tx.SetNDC(); tx.SetTextSize( 0.04 ); tx.DrawLatex( 0.19, 0.88, "#it{#bf{sPHENIX}} Simulation" );
            tx.SetTextSize( 0.033 ); tx.DrawLatex( 0.19, 0.83, Form( "PYTHIA 8 + HIJING, %.0f-%.0f %%, reco p_{T,2} 8.4-20.9 GeV", cedge[ c ], cedge[ c + 1 ] ) );
            tx.DrawLatex( 0.19, 0.785, "split by truth leading p_{T} [GeV]" );
            cv -> RedrawAxis();
            const std::string fn = Form( "%s/feed_frac_cent%.0f-%.0f.pdf", outdir.c_str(), cedge[ c ], cedge[ c + 1 ] );
            cv -> SaveAs( fn.c_str() ); std::cout << "Wrote " << fn << std::endl;
        }
    }
    fout -> Close();
    out.close();
    std::cout << "Wrote " << outdir << "/feedup_rows_v1.txt" << std::endl;
    return 0;
}

#endif
