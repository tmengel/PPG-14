// fake_vs_bkg_trees_v1.C
//
// Purpose: origin of the fake pairs of the final_v2 nominal response, per class and reco (pT1, pT2) cell with leading 25-30,
//   30-36, 36-43.2 GeV and sub-leading from 8.4 GeV. Reads the exclusive pair trees the response is built from and repeats the
//   weighting and selection of createResponse_exclusive_AA.cxx (combined sample weight with turn-ons, sample window on
//   truth_lead_pt, class cut on cent, z-vertex x sum-E_T reweights of the run directory with the out-of-range skips, reco
//   maxi < maximum reco bin, demotion of reco pairs below the reco cuts: Fake -> dropped, FakeMiss -> Miss). No prior weight
//   (compare with the PRIMER2 response). Fake = category Fake (2) or FakeMiss (5) after the demotion.
// Splits of the fake weight per cell:
//   (a) truth leading pT (truth_lead_pt, no acceptance): < 8.4, 8.4-16, 16-21, 21-30, > 30 GeV;
//   (b) category Fake / FakeMiss;
//   (c) provenance of the reco legs L (leading) and S (sub-leading) (reco_truth_idx, the truth index of the reco jet's match):
//       both are truth jets 0 and 1; L is truth 0 / 1 and S a lower truth jet (index >= 2); the reverse; both lower truth jets.
//       Every reco leg of the pair trees is truth-matched (dijet_pair_matching_v3.C), so "unmatched leg" means "not truth 0 / 1";
//   (d) for Fake: why the truth candidate (truth jets 0, 1) fails: a leg unknown (unmatched and outside the eta acceptance,
//       truth_known = 0), eta, pT (truth 0 <= 14 GeV or truth 1 <= 7 GeV, sample dependent thresholds of the pair tree), dphi;
//       first failing condition in that order;
//   (e) truth pT of the sub-leading reco leg's truth partner: exact for index 0 / 1 (truth_pt1 / truth_pt2), for index >= 2
//       only an upper bound (truth_pt2), classes < 3, 3-7, 7-8.4, >= 8.4 GeV ("upper bound" classes kept separately).
// Inputs: pair trees <pairdir>/<sample>_scaled.root (tree T), <pairdir>/../nevents.txt, config, reweights of the run directory,
//   rundir/response_matrices/response_matrix_AA_cent_<c>_r03_PRIMER2_nominal.root (h_flat_fake_by_truth_pt1pt2) for the check.
// Output: fake_vs_bkg_trees_v1.txt and two PDFs per class in outdir. No large files.
//   root -l -b -q 'fake_vs_bkg_trees_v1.C+'

#ifndef _FAKE_VS_BKG_TREES_V1_C_
#define _FAKE_VS_BKG_TREES_V1_C_

#include <read_binning.h>
#include <sPhenixStyle.C>

#include <TCanvas.h>
#include <TEnv.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH2.h>
#include <THStack.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TSystem.h>
#include <TTree.h>

#include <array>
#include <cmath>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

int fake_vs_bkg_trees_v1( const std::string & pairdir = "/sphenix/tg/tg01/jets/tmengel/ppg14/remake_20261211_calo004/a2w_aajes_is_20261217/response_sets/nom_emf_rhonf/exclusive",
                          const std::string & config  = "/sphenix/user/tmengel/PPG-14/configs/unfolding_final_v2/binning_AA.config",
                          const std::string & rundir  = "/sphenix/tg/tg01/jets/tmengel/ppg14/final_v2_20261221/runs/nominal",
                          const std::string & outdir  = "/sphenix/user/tmengel/ppg14/slides/nagle_review_ceo_20261221/plots/final_v2/fake_vs_bkg_v1",
                          const std::string & only    = "",
                          const long maxev = -1 )
{
    SetsPhenixStyle();
    gSystem -> Exec( Form( "mkdir -p %s", outdir.c_str() ) );

    read_binning rb( config.c_str() );
    const int nbins = rb.get_nbins();
    float ipt[ 64 ]; rb.get_pt_bins( ipt );
    const int ncls = rb.get_number_centrality_bins();
    float cedge[ 16 ]; rb.get_centrality_bins( cedge );
    const float reco_lead = rb.get_reco_leading_cut(), reco_sub = rb.get_reco_subleading_cut();
    const int max_reco_bin = rb.get_maximum_reco_bin();
    std::cout << "nbins " << nbins << ", max reco bin " << max_reco_bin << " (" << ipt[ max_reco_bin ] << "), reco cuts " << reco_lead << " / " << reco_sub << std::endl;
    std::cout << "edges:"; for ( int k = 0; k <= nbins; ++k ) std::cout << " " << ipt[ k ]; std::cout << std::endl;
    std::cout << "classes:"; for ( int c = 0; c <= ncls; ++c ) std::cout << " " << cedge[ c ]; std::cout << std::endl;
    auto bin_of = [ & ]( float x ) { for ( int k = 0; k < nbins; ++k ) if ( x >= ipt[ k ] && x < ipt[ k + 1 ] ) return k; return -1; };
    const int i_lo = bin_of( 25.02f ), i_hi = bin_of( 40.0f ), j_lo = bin_of( 8.41f );
    std::cout << "leading cells " << i_lo << " .. " << i_hi << ", sub-leading from " << j_lo << std::endl;
    if ( i_lo < 0 || i_hi < 0 || j_lo < 0 ) { std::cout << "ERROR: cell edges" << std::endl; return 1; }

    // ---- sample weights (as comb_closure_fill_v11.C / createResponse, combined mode) ----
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

    // ---- reweights of the run directory ----
    std::vector< TH1 * > h_vtx( ncls, nullptr ), h_se( ncls, nullptr );
    for ( int c = 0; c < ncls; ++c )
    {
        TFile fv( Form( "%s/vertex/vertex_reweight_AA_cent_%d_r03_nominal.root", rundir.c_str(), c ) ), fs( Form( "%s/sumeT/sumeT_reweight_AA_cent_%d_r03_nominal.root", rundir.c_str(), c ) );
        if ( fv.IsZombie() || fs.IsZombie() || !fv.Get( "h_mbd_reweight" ) || !fs.Get( "h_sumeT_reweight" ) ) { std::cout << "ERROR: reweights of class " << c << std::endl; return 1; }
        h_vtx[ c ] = (TH1 *) fv.Get( "h_mbd_reweight" ) -> Clone( Form( "rw_vtx_%d", c ) ); h_vtx[ c ] -> SetDirectory( nullptr );
        h_se[ c ] = (TH1 *) fs.Get( "h_sumeT_reweight" ) -> Clone( Form( "rw_se_%d", c ) ); h_se[ c ] -> SetDirectory( nullptr );
    }

    // ---- accumulators: [class][i][j][category index] ----
    // split indices
    const std::vector< std::string > n_tl  = { "tl<8.4", "tl8.4-16", "tl16-21", "tl21-30", "tl>30" };
    const std::vector< std::string > n_cat = { "Fake", "FakeMiss" };
    const std::vector< std::string > n_prv = { "L,S=t0,t1", "L=t0/1,S=t>=2", "L=t>=2,S=t0/1", "L,S=t>=2" };
    const std::vector< std::string > n_why = { "unknown leg", "eta", "pT", "dphi", "none?" };
    const std::vector< std::string > n_sub = { "sub<3", "sub3-7", "sub7-8.4", "sub>=8.4", "ub<3", "ub3-7", "ub7-8.4", "ub>=8.4" };
    const int k_tl = n_tl.size(), k_cat = n_cat.size(), k_prv = n_prv.size(), k_why = n_why.size(), k_sub = n_sub.size();
    using Acc = std::vector< std::vector< std::vector< std::vector< double > > > >;
    auto mk = [ & ]( int n ) { return Acc( ncls, std::vector< std::vector< std::vector< double > > >( nbins, std::vector< std::vector< double > >( nbins, std::vector< double >( n, 0.0 ) ) ) ); };
    Acc a_tl = mk( k_tl ), a_cat = mk( k_cat ), a_prv = mk( k_prv ), a_why = mk( k_why ), a_sub = mk( k_sub ), a_all = mk( 2 ), a_fill = mk( 1 );
    // a_all[..][0] = fake weight, [1] = fake weight^2; a_fill = Fill weight (matched pairs after the demotion)
    std::vector< std::vector< double > > n_raw( ncls, std::vector< double >( 3, 0.0 ) );

    for ( int is = 0; is < ns; ++is )
    {
        const std::string sname = rb.get_sample_name( is );
        if ( !only.empty() && sname != only ) continue;
        auto * f = TFile::Open( Form( "%s/%s_scaled.root", pairdir.c_str(), sname.c_str() ) );
        if ( !f || f -> IsZombie() ) { std::cout << "ERROR: cannot open pair tree of " << sname << std::endl; return 1; }
        auto * t = (TTree *) f -> Get( "T" );
        if ( !t ) { std::cout << "ERROR: no tree T for " << sname << std::endl; return 1; }
        t -> SetBranchStatus( "*", 0 );
        int cent = -1, category = -1, reco_pair = 0, tf1 = 0, tf2 = 0, rti1 = -1, rti2 = -1, tk1 = 1, tk2 = 1;
        float zvrtx = 0, sumeT = 0, tlead = 0, tpt1 = 0, tpt2 = 0, rpt1 = 0, rpt2 = 0, tdphi = 0;
        auto on = [ t ]( const char * n, void * a ) { t -> SetBranchStatus( n, 1 ); t -> SetBranchAddress( n, a ); };
        on( "cent", &cent ); on( "category", &category ); on( "reco_pair", &reco_pair ); on( "truth_fail1", &tf1 ); on( "truth_fail2", &tf2 );
        on( "reco_truth_idx1", &rti1 ); on( "reco_truth_idx2", &rti2 ); on( "truth_known1", &tk1 ); on( "truth_known2", &tk2 );
        on( "zvrtx", &zvrtx ); on( "sumeT", &sumeT ); on( "truth_lead_pt", &tlead ); on( "truth_pt1", &tpt1 ); on( "truth_pt2", &tpt2 );
        on( "reco_pt1", &rpt1 ); on( "reco_pt2", &rpt2 ); on( "truth_dphi", &tdphi );
        const long nent = ( maxev > 0 && maxev < t -> GetEntries() ) ? maxev : t -> GetEntries();
        std::cout << sname << ": " << nent << " entries, window " << sb[ is ] << ( smax[ is ] > 0 ? Form( " - %g", smax[ is ] ) : "" ) << std::endl;
        for ( long ie = 0; ie < nent; ++ie )
        {
            t -> GetEntry( ie );
            if ( !in_window( is, tlead ) ) continue;
            if ( category != 0 && category != 2 && category != 5 ) continue; // Miss has no reco cell
            const double w0 = sample_weight( tlead );
            if ( !( w0 > 0 ) ) continue;
            const float maxi = std::max( rpt1, rpt2 ), mini = std::min( rpt1, rpt2 );
            if ( maxi >= ipt[ max_reco_bin ] ) continue;
            if ( !( maxi >= reco_lead && mini >= reco_sub ) ) continue; // demoted: Fill / FakeMiss -> Miss, Fake -> dropped
            const int bi = bin_of( maxi ), bj = bin_of( mini );
            if ( bi < i_lo || bi > i_hi || bj < j_lo ) continue;
            // leg truth indices ordered by reco pT
            const int ti_l = rpt1 >= rpt2 ? rti1 : rti2, ti_s = rpt1 >= rpt2 ? rti2 : rti1;
            for ( int c = 0; c < ncls; ++c )
            {
                if ( !( cent >= cedge[ c ] && cent < cedge[ c + 1 ] ) ) continue;
                const int bv = h_vtx[ c ] -> FindBin( zvrtx ), bs = h_se[ c ] -> FindBin( sumeT );
                if ( bv < 1 || bv > h_vtx[ c ] -> GetNbinsX() ) continue;
                if ( bs < 1 || bs > h_se[ c ] -> GetNbinsX() ) continue;
                const double w = w0 * h_vtx[ c ] -> GetBinContent( bv ) * std::max( 0.0, h_se[ c ] -> GetBinContent( bs ) );
                if ( !( w > 0 ) ) continue;
                if ( category == 0 ) { a_fill[ c ][ bi ][ bj ][ 0 ] += w; n_raw[ c ][ 0 ] += 1; continue; }
                n_raw[ c ][ category == 2 ? 1 : 2 ] += 1;
                a_all[ c ][ bi ][ bj ][ 0 ] += w; a_all[ c ][ bi ][ bj ][ 1 ] += w * w;
                const int itl = tlead < 8.4 ? 0 : tlead < 16 ? 1 : tlead < 21 ? 2 : tlead < 30 ? 3 : 4;
                a_tl[ c ][ bi ][ bj ][ itl ] += w;
                a_cat[ c ][ bi ][ bj ][ category == 2 ? 0 : 1 ] += w;
                const bool l01 = ( ti_l == 0 || ti_l == 1 ), s01 = ( ti_s == 0 || ti_s == 1 );
                a_prv[ c ][ bi ][ bj ][ l01 && s01 ? 0 : l01 ? 1 : s01 ? 2 : 3 ] += w;
                if ( category == 2 )
                {
                    const int fo = tf1 | tf2;
                    const int iw = ( !tk1 || !tk2 ) ? 0 : ( fo & 2 ) ? 1 : ( fo & 1 ) ? 2 : ( fo & 4 ) ? 3 : 4;
                    a_why[ c ][ bi ][ bj ][ iw ] += w;
                }
                // truth partner of the sub-leading reco leg
                const bool exact = ( ti_s == 0 || ti_s == 1 );
                const float ptp = ti_s == 0 ? tpt1 : tpt2;
                const int ic = ptp < 3 ? 0 : ptp < 7 ? 1 : ptp < 8.4 ? 2 : 3;
                a_sub[ c ][ bi ][ bj ][ ( exact ? 0 : 4 ) + ic ] += w;
            }
        }
        f -> Close();
    }

    // ---- check against the PRIMER2 response and write the table ----
    std::ofstream out( Form( "%s/fake_vs_bkg_trees_v1.txt", outdir.c_str() ) );
    out << "# fake_vs_bkg_trees_v1.C: origin of the fake pairs (Fake + FakeMiss after the demotion) of the final_v2 response, per reco cell.\n"
        << "# pair trees " << pairdir << ( only.empty() ? "" : " (only " + only + ")" ) << "\n"
        << "# F = fake weight (this macro, per pair = cell yield), Fr2 = PRIMER2 response h_flat_fake_by_truth_pt1pt2 cell (both halves), M = Fill weight.\n"
        << "# fractions of F in %; tl = truth leading pT; prov = truth indices of the reco legs; why (Fake only, % of Fake) = first failing condition of the\n"
        << "# truth candidate (unknown leg, eta, pT, dphi); sub = truth pT of the sub-leading leg's partner, exact (index 0/1) or upper bound ub (index >= 2).\n";
    for ( int c = 0; c < ncls; ++c )
    {
        TFile * fr2 = TFile::Open( Form( "%s/response_matrices/response_matrix_AA_cent_%d_r03_PRIMER2_nominal.root", rundir.c_str(), c ) );
        TH2 * hF = ( fr2 && !fr2 -> IsZombie() ) ? (TH2 *) fr2 -> Get( "h_flat_fake_by_truth_pt1pt2" ) : nullptr;
        auto cellF = [ & ]( int i, int j ) -> double
        {
            if ( !hF ) return -1;
            const double v = hF -> Integral( i + nbins * j + 1, i + nbins * j + 1, 0, -1 );
            return i == j ? v : v + hF -> Integral( j + nbins * i + 1, j + nbins * i + 1, 0, -1 );
        };
        out << "\n## class " << c << " (" << cedge[ c ] << "-" << cedge[ c + 1 ] << " %), raw pairs Fill / Fake / FakeMiss in the cells: "
            << n_raw[ c ][ 0 ] << " / " << n_raw[ c ][ 1 ] << " / " << n_raw[ c ][ 2 ] << "\n";
        out << Form( "%-13s %10s %10s %6s %9s %6s |", "cell", "F", "Fr2", "F/Fr2", "M", "F/(F+M)" );
        for ( const auto & s : n_tl ) out << Form( " %8s", s.c_str() );
        out << " |"; for ( const auto & s : n_cat ) out << Form( " %8s", s.c_str() );
        out << " |"; for ( const auto & s : n_prv ) out << Form( " %14s", s.c_str() );
        out << " |"; for ( const auto & s : n_why ) out << Form( " %11s", s.c_str() );
        out << " |"; for ( const auto & s : n_sub ) out << Form( " %8s", s.c_str() );
        out << "\n";
        for ( int i = i_lo; i <= i_hi; ++i )
            for ( int j = j_lo; j <= i; ++j )
            {
                const double F = a_all[ c ][ i ][ j ][ 0 ], M = a_fill[ c ][ i ][ j ][ 0 ], Fr = cellF( i, j );
                const double Fk = a_cat[ c ][ i ][ j ][ 0 ];
                out << Form( "%5.1f-%-4.1f/%4.1f %10.4g %10.4g %6.3f %9.4g %6.3f |", ipt[ i ], ipt[ i + 1 ], ipt[ j ], F, Fr, Fr > 0 ? F / Fr : 0., M, F + M > 0 ? F / ( F + M ) : 0. );
                auto pc = [ & ]( double x, double d ) { return d > 0 ? 100. * x / d : 0.; };
                for ( int k = 0; k < k_tl; ++k ) out << Form( " %8.1f", pc( a_tl[ c ][ i ][ j ][ k ], F ) );
                out << " |"; for ( int k = 0; k < k_cat; ++k ) out << Form( " %8.1f", pc( a_cat[ c ][ i ][ j ][ k ], F ) );
                out << " |"; for ( int k = 0; k < k_prv; ++k ) out << Form( " %14.1f", pc( a_prv[ c ][ i ][ j ][ k ], F ) );
                out << " |"; for ( int k = 0; k < k_why; ++k ) out << Form( " %11.1f", pc( a_why[ c ][ i ][ j ][ k ], Fk ) );
                out << " |"; for ( int k = 0; k < k_sub; ++k ) out << Form( " %8.1f", pc( a_sub[ c ][ i ][ j ][ k ], F ) );
                out << Form( " | Neff %.0f", a_all[ c ][ i ][ j ][ 1 ] > 0 ? F * F / a_all[ c ][ i ][ j ][ 1 ] : 0. );
                out << "\n";
            }
        if ( fr2 ) fr2 -> Close();
    }
    out.close();
    std::cout << "Wrote " << outdir << "/fake_vs_bkg_trees_v1.txt" << std::endl;

    // ---- PDFs: stacked fractions against pT2, leading 25-30 and 30-36 GeV ----
    const int pal[ 8 ] = { kBlack, kAzure + 2, kRed + 1, kGreen + 3, kViolet - 1, kOrange + 7, kGray + 1, kCyan + 2 };
    auto draw_stack = [ & ]( int c, int i, const Acc & a, const std::vector< std::string > & names, const std::string & tag, const std::string & what, bool fake_only )
    {
        std::vector< double > xe; for ( int j = j_lo; j <= i + 1; ++j ) xe.push_back( ipt[ j ] );
        auto * st = new THStack( Form( "st_%s_%d_%d", tag.c_str(), c, i ), "" );
        auto * lg = new TLegend( 0.19, 0.545, 0.93, 0.715 ); lg -> SetNColumns( 2 ); lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextSize( 0.032 );
        std::vector< TH1D * > hs;
        for ( size_t k = 0; k < names.size(); ++k )
        {
            auto * h = new TH1D( Form( "h_%s_%d_%d_%zu", tag.c_str(), c, i, k ), "", xe.size() - 1, xe.data() );
            for ( int j = j_lo; j <= i; ++j )
            {
                const double d = fake_only ? a_cat[ c ][ i ][ j ][ 0 ] : a_all[ c ][ i ][ j ][ 0 ];
                h -> SetBinContent( j - j_lo + 1, d > 0 ? a[ c ][ i ][ j ][ k ] / d : 0. );
            }
            h -> SetFillColorAlpha( pal[ k % 8 ], 0.6 ); h -> SetLineColor( pal[ k % 8 ] ); h -> SetLineWidth( 1 );
            st -> Add( h ); hs.push_back( h );
        }
        for ( int k = names.size() - 1; k >= 0; --k ) lg -> AddEntry( hs[ k ], names[ k ].c_str(), "f" );
        auto * cv = new TCanvas( Form( "c_%s_%d_%d", tag.c_str(), c, i ), "", 500, 500 );
        cv -> SetLogx();
        auto * fr = cv -> DrawFrame( ipt[ j_lo ], 0, ipt[ i + 1 ], 2.3 );
        fr -> GetXaxis() -> SetTitle( "reco p_{T,2} [GeV]" ); fr -> GetYaxis() -> SetTitle( Form( "fraction of %s weight", fake_only ? "Fake" : "fake" ) );
        fr -> GetXaxis() -> SetMoreLogLabels(); fr -> GetXaxis() -> SetNoExponent();
        st -> Draw( "HIST SAME" );
        lg -> Draw();
        TLatex tx; tx.SetNDC(); tx.SetTextSize( 0.04 );
        tx.DrawLatex( 0.19, 0.88, "#it{#bf{sPHENIX}} Simulation" );
        tx.SetTextSize( 0.033 );
        tx.DrawLatex( 0.19, 0.83, "PYTHIA 8 + HIJING, response fakes" );
        tx.DrawLatex( 0.19, 0.785, Form( "%.0f-%.0f %%, reco p_{T,1} %.1f-%.1f GeV", cedge[ c ], cedge[ c + 1 ], ipt[ i ], ipt[ i + 1 ] ) );
        tx.DrawLatex( 0.19, 0.74, what.c_str() );
        cv -> RedrawAxis();
        const std::string fn = Form( "%s/fake_origin_%s_lead%.0f-%.0f_cent%d.pdf", outdir.c_str(), tag.c_str(), ipt[ i ], ipt[ i + 1 ], c );
        cv -> SaveAs( fn.c_str() );
        std::cout << "Wrote " << fn << std::endl;
    };
    if ( only.empty() )
        for ( int c = 0; c < ncls; ++c )
            for ( int i = i_lo; i <= i_lo + 1; ++i )
            {
                draw_stack( c, i, a_tl, n_tl, "truthlead", "split: truth leading p_{T} [GeV]", false );
                draw_stack( c, i, a_prv, n_prv, "legs", "split: truth index of the reco legs", false );
                draw_stack( c, i, a_why, n_why, "why", "Fake only: failing truth condition", true );
                draw_stack( c, i, a_sub, n_sub, "subpartner", "truth p_{T} of the sub-leading leg [GeV]", false );
            }
    return 0;
}

#endif
