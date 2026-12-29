#ifndef _OVERLAY_RESP_ANA_V1_C_
#define _OVERLAY_RESP_ANA_V1_C_
// overlay_resp_ana_v1.C (2026-12-29): what a response built from the PYTHIA-embedded-in-MB-DATA sample (ppg04 overlay_v001, Jet10 /
// Jet20 / Jet30) would look like, without unfolding. Compares with the nominal HIJING-embedded response of final_v2.
// Inputs:
//   <filldir>/{Jet10,Jet20,Jet30}/part_*.root of overlay_eff_fill_v1.C (h_tr_c, h_fake_c, h_miss_c, h_res_c, h_resF_c, h_tlead, h_nevt)
//   <rundir>/response_matrices/response_matrix_AA_cent_<c>_r03_PRIMER2_nominal.root (h_flat_response_pt1pt2: x = reco, y = truth,
//     flat = bin(leg 1) + 15 bin(leg 2), both leg orders filled, then scaled by 0.5; h_flat_fake_by_truth_pt1pt2)
//   <pairdir>/<sample>_scaled.root (tree T, pair trees the nominal response is built from; per-jet JER and residual JES are already in
//     reco_pt / truth_match_pt) with the combined sample weight x z-vertex x sum-E_T reweights of <rundir> (as fake_vs_bkg_trees_v1.C)
// Definitions:
//   N_eff = (sum w)^2 / sum w^2 of the Fill (matched-pair) entries. Nominal: reco cell (i >= j) is read at x = i + 15 j (one entry per
//     pair); on the diagonal i = j both leg orders land in the same cell, so N_eff is divided by 2 there (same for truth cells).
//     Overlay: h_tr_c x = truth cell ti*15+tj, y = reco cell (lead bin * 15 + sub bin), one entry per pair.
//   Measured reco region: lead 25.0-43.2 GeV (bins 7-9), sub-leading >= 8.4 GeV (bins >= 1). Truth region: lead 30-43.2 (bins 8-9),
//     sub >= 8.4 GeV.
//   Fake fraction: fake / (fill + fake) in the measured reco region. Overlay: reco legs must be truth matched (respM pair), as in the
//     pair trees (every reco leg of dijet_pair_matching_v3.C is truth matched).
//   Single-jet relative response: reco / truth of the two Fill legs per truth pT bin (overlay h_resF_c; HIJING truth_match_ptk /
//     truth_ptk of category 0 with the reco pair inside 25.0-74.5 / >= 8.4 GeV, as the overlay respM pair); width = half of the
//     16-84 % interval over the median (robust), and RMS / mean.
// Outputs (<outdir>): overlay_resp_ana_v1.txt; overlay_resp_neff_cent<c>.pdf (N_eff vs reco pT2 per leading row, overlay vs nominal);
//   overlay_resp_res_cent<c>.pdf (median and relative width vs truth pT); overlay_resp_tlead.pdf (truth leading per sample);
//   overlay_resp_truthcomp_cent<c>.pdf (truth pT1 of the Fill weight in the measured reco region).
//   root -l -b -q 'overlay_resp_ana_v1.C+("<filldir>","<rundir>","<pairdir>","<config>","<outdir>")'
#include <read_binning.h>
#include <sPhenixStyle.C>

#include <TCanvas.h>
#include <TEnv.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TSystem.h>
#include <TTree.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iostream>
#include <map>
#include <string>
#include <vector>

int overlay_resp_ana_v1( const std::string & filldir = "/sphenix/tg/tg01/jets/tmengel/ppg14/final_v2_overlayeff_20261229/fill",
                         const std::string & rundir  = "/sphenix/tg/tg01/jets/tmengel/ppg14/final_v2_20261221/runs/nominal",
                         const std::string & pairdir = "/sphenix/tg/tg01/jets/tmengel/ppg14/remake_20261211_calo004/a2w_aajes_is_20261217/response_sets/nom_emf_rhonf/exclusive",
                         const std::string & config  = "/sphenix/user/tmengel/PPG-14/configs/unfolding_final_v2/binning_AA.config",
                         const std::string & outdir  = "/sphenix/user/tmengel/ppg14/slides/nagle_review_ceo_20261221/plots/final_v2/overlay_eff_v1/resp",
                         const long maxev = -1 )
{
    SetsPhenixStyle();
    gSystem -> Exec( Form( "mkdir -p %s", outdir.c_str() ) );
    const int k_nb = 15, k_nc = 4;
    std::vector< double > ptb( k_nb + 1 );
    for ( int i = 0; i <= k_nb; ++i ) ptb[ i ] = 7.0 * std::pow( 1.19951, i );
    const std::vector< std::string > clname = { "0-10 %", "10-30 %", "30-50 %", "50-90 %" };
    const int k_cl_lo[ 4 ] = { 0, 10, 30, 50 }, k_cl_hi[ 4 ] = { 10, 30, 50, 90 };
    const int k_rl_lo = 7, k_rl_hi = 9, k_tl_lo = 8, k_tl_hi = 9, k_sub_lo = 1;
    const std::vector< std::string > samples = { "Jet10", "Jet20", "Jet30" };

    // ------------------------------------------------------------------ overlay fill outputs, per sample and summed
    std::map< std::string, TH1 * > ovl;
    std::map< std::string, std::map< std::string, TH1 * > > per;
    for ( const auto & s : samples )
    {
        const std::string dir = filldir + "/" + s;
        void * d = gSystem -> OpenDirectory( dir.c_str() );
        if ( !d ) continue;
        while ( const char * e = gSystem -> GetDirEntry( d ) )
        {
            const std::string fn = e;
            if ( fn.find( "part_" ) != 0 || fn.size() < 5 || fn.substr( fn.size() - 5 ) != ".root" ) continue;
            auto * f = TFile::Open( ( dir + "/" + fn ).c_str() );
            if ( !f || f -> IsZombie() ) continue;
            for ( auto * k : *f -> GetListOfKeys() )
            {
                const std::string n = k -> GetName();
                if ( n.find( "h_tr_" ) != 0 && n.find( "h_fake_" ) != 0 && n.find( "h_miss_" ) != 0 && n.find( "h_res" ) != 0 && n != "h_tlead" && n != "h_nevt" ) continue;
                auto * h = dynamic_cast< TH1 * >( f -> Get( n.c_str() ) );
                if ( !h ) continue;
                for ( auto * m : { &ovl, &per[ s ] } )
                {
                    if ( m -> count( n ) ) ( *m )[ n ] -> Add( h );
                    else
                    {
                        auto * c = static_cast< TH1 * >( h -> Clone( Form( "%s_%s_%d", n.c_str(), s.c_str(), m == &ovl ? 0 : 1 ) ) );
                        c -> SetDirectory( nullptr );
                        ( *m )[ n ] = c;
                    }
                }
            }
            f -> Close();
        }
        gSystem -> FreeDirectory( d );
    }
    if ( !ovl.count( "h_tr_c0" ) )
    {
        std::cout << "ERROR: overlay_resp_ana_v1 no fill outputs in " << filldir << std::endl;
        return 1;
    }

    // ------------------------------------------------------------------ N_eff tables
    // a[c][i][j] = { sum w, sum w2 } for reco and truth cells, overlay and nominal
    using Cell = std::vector< std::vector< std::vector< std::array< double, 2 > > > >;
    auto mk = [ & ]() { return Cell( k_nc, std::vector< std::vector< std::array< double, 2 > > >( k_nb, std::vector< std::array< double, 2 > >( k_nb, { 0.0, 0.0 } ) ) ); };
    Cell o_reco = mk(), o_truth = mk(), n_reco = mk(), n_truth = mk(), o_fake = mk(), n_fake = mk();
    // truth pT1 composition of the Fill weight in the measured reco region: [c][truth lead bin]
    std::vector< std::vector< double > > o_comp( k_nc, std::vector< double >( k_nb, 0 ) ), n_comp( k_nc, std::vector< double >( k_nb, 0 ) );
    std::vector< double > o_comp_w2( k_nc, 0 );
    auto in_reco = [ & ]( int i, int j ) { return i >= k_rl_lo && i <= k_rl_hi && j >= k_sub_lo && j <= i; };
    auto in_truth = [ & ]( int i, int j ) { return i >= k_tl_lo && i <= k_tl_hi && j >= k_sub_lo && j <= i; };
    for ( int c = 0; c < k_nc; ++c )
    {
        auto * htr = static_cast< TH2D * >( ovl[ Form( "h_tr_c%d", c ) ] );
        for ( int x = 0; x < k_nb * k_nb; ++x )
            for ( int y = 0; y < k_nb * k_nb; ++y )
            {
                const double w = htr -> GetBinContent( x + 1, y + 1 ), e = htr -> GetBinError( x + 1, y + 1 );
                if ( !( w > 0 ) ) continue;
                const int ti = x / k_nb, tj = x % k_nb, ri = y / k_nb, rj = y % k_nb;
                o_truth[ c ][ ti ][ tj ][ 0 ] += w;
                o_truth[ c ][ ti ][ tj ][ 1 ] += e * e;
                o_reco[ c ][ ri ][ rj ][ 0 ] += w;
                o_reco[ c ][ ri ][ rj ][ 1 ] += e * e;
                if ( in_reco( ri, rj ) ) o_comp[ c ][ ti ] += w;
            }
        auto * hf = ovl[ Form( "h_fake_c%d", c ) ];
        for ( int y = 0; y < k_nb * k_nb; ++y )
        {
            const int ri = y / k_nb, rj = y % k_nb;
            o_fake[ c ][ ri ][ rj ][ 0 ] += hf -> GetBinContent( y + 1 );
            o_fake[ c ][ ri ][ rj ][ 1 ] += std::pow( hf -> GetBinError( y + 1 ), 2 );
        }
        auto * fr = TFile::Open( Form( "%s/response_matrices/response_matrix_AA_cent_%d_r03_PRIMER2_nominal.root", rundir.c_str(), c ) );
        if ( !fr || fr -> IsZombie() )
        {
            std::cout << "ERROR: overlay_resp_ana_v1 no nominal response for class " << c << std::endl;
            return 1;
        }
        auto * hr = static_cast< TH2D * >( fr -> Get( "h_flat_response_pt1pt2" ) ), * hfk = static_cast< TH2D * >( fr -> Get( "h_flat_fake_by_truth_pt1pt2" ) );
        for ( int x = 0; x < k_nb * k_nb; ++x )
            for ( int y = 0; y < k_nb * k_nb; ++y )
            {
                const double w = hr -> GetBinContent( x + 1, y + 1 ), e = hr -> GetBinError( x + 1, y + 1 );
                if ( !( w > 0 ) ) continue;
                const int r1 = x % k_nb, r2 = x / k_nb, t1 = y % k_nb, t2 = y / k_nb;
                if ( r1 >= r2 )
                {
                    n_reco[ c ][ r1 ][ r2 ][ 0 ] += w;
                    n_reco[ c ][ r1 ][ r2 ][ 1 ] += e * e;
                }
                if ( t1 >= t2 )
                {
                    n_truth[ c ][ t1 ][ t2 ][ 0 ] += w;
                    n_truth[ c ][ t1 ][ t2 ][ 1 ] += e * e;
                }
                if ( r1 >= r2 && in_reco( r1, r2 ) ) n_comp[ c ][ std::max( t1, t2 ) ] += w;
            }
        // fakes of the nominal: both halves summed over the truth axis, mirrored entries folded onto i >= j (weight, no N_eff)
        if ( hfk )
            for ( int x = 0; x < k_nb * k_nb; ++x )
            {
                double w = 0;
                for ( int y = 1; y <= hfk -> GetNbinsY(); ++y ) w += hfk -> GetBinContent( x + 1, y );
                const int r1 = x % k_nb, r2 = x / k_nb;
                n_fake[ c ][ std::max( r1, r2 ) ][ std::min( r1, r2 ) ][ 0 ] += w;
            }
        fr -> Close();
    }
    auto neff = []( const std::array< double, 2 > & a, bool diag ) { return a[ 1 ] > 0 ? a[ 0 ] * a[ 0 ] / a[ 1 ] / ( diag ? 2.0 : 1.0 ) : 0.0; };
    // region sum: N_eff of the summed weight; nominal diagonal cells hold every pair twice in w and w2 -> use w / 2, w2 / 4 x 2 = w2 / 2
    auto region = [ & ]( const Cell & a, int c, bool truth, bool nominal )
    {
        double s = 0, s2 = 0;
        for ( int i = 0; i < k_nb; ++i )
            for ( int j = 0; j <= i; ++j )
            {
                if ( truth ? !in_truth( i, j ) : !in_reco( i, j ) ) continue;
                const bool dg = nominal && i == j;
                s += a[ c ][ i ][ j ][ 0 ] / ( dg ? 2.0 : 1.0 );
                s2 += a[ c ][ i ][ j ][ 1 ] / ( dg ? 2.0 : 1.0 );
            }
        return std::array< double, 3 > { s > 0 && s2 > 0 ? s * s / s2 : 0.0, s, s2 };
    };

    // ------------------------------------------------------------------ HIJING pair trees: single-jet response of the Fill legs
    read_binning rb( config.c_str() );
    float ipt_rb[ 64 ];
    rb.get_pt_bins( ipt_rb ); // fills the sample boundaries
    const int ns = rb.get_n_samples(), iref = rb.get_sample_ref();
    std::vector< double > nev( ns ), cs( ns ), smax( ns, -1. );
    std::vector< float > sb( ns + 1 );
    std::vector< std::vector< std::array< double, 3 > > > turnon( ns );
    {
        auto split = []( const std::string & s, char ch )
        {
            std::vector< std::string > o;
            std::string cur;
            for ( char x : s )
            {
                if ( x == ch ) { o.push_back( cur ); cur.clear(); }
                else cur += x;
            }
            if ( !cur.empty() ) o.push_back( cur );
            return o;
        };
        for ( int k = 0; k < ns; ++k ) { nev[ k ] = rb.get_n_events( k, pairdir + "/.." ); cs[ k ] = rb.get_xsec( k ); }
        for ( int k = 0; k <= ns; ++k ) sb[ k ] = rb.get_sample_boundary( k );
        TEnv env( config.c_str() );
        for ( const auto & it : split( env.GetValue( "SAMPLE_MAX", "" ), ',' ) )
        {
            auto f = split( it, ':' );
            if ( f.size() == 2 ) for ( int k = 0; k < ns; ++k ) if ( rb.get_sample_name( k ) == f[ 0 ] ) smax[ k ] = atof( f[ 1 ].c_str() );
        }
        for ( const auto & it : split( env.GetValue( "SAMPLE_TURNON", "" ), ',' ) )
        {
            auto f = split( it, ':' );
            if ( f.size() == 4 ) for ( int k = 0; k < ns; ++k ) if ( rb.get_sample_name( k ) == f[ 0 ] ) turnon[ k ].push_back( { atof( f[ 1 ].c_str() ), atof( f[ 2 ].c_str() ), atof( f[ 3 ].c_str() ) } );
        }
    }
    for ( int k = 0; k < ns; ++k )
    {
        std::cout << "sample " << rb.get_sample_name( k ) << " N " << nev[ k ] << " xs " << cs[ k ] << " lo " << sb[ k ] << " max " << smax[ k ] << std::endl;
        if ( !( nev[ k ] > 0 ) ) { std::cout << "ERROR: overlay_resp_ana_v1 no event count for " << rb.get_sample_name( k ) << std::endl; return 1; }
    }
    auto s_on = [ & ]( int k, float pt ) { for ( const auto & t : turnon[ k ] ) if ( pt >= t[ 0 ] && pt < t[ 1 ] ) return t[ 2 ]; return 1.0; };
    auto in_window = [ & ]( int is, float pt ) { return sb[ is ] > 0 && pt >= sb[ is ] && pt < sb[ ns ] && ( smax[ is ] < 0 || pt < smax[ is ] ); };
    auto sample_weight = [ & ]( float pt )
    {
        double lumi = 0;
        for ( int k = 0; k < ns; ++k ) if ( sb[ k ] > 0 && pt >= sb[ k ] && ( smax[ k ] < 0 || pt < smax[ k ] ) ) lumi += s_on( k, pt ) * nev[ k ] / cs[ k ];
        return lumi > 0 ? ( nev[ iref ] / cs[ iref ] ) / lumi : 0.0;
    };
    std::vector< TH1 * > h_vtx( k_nc, nullptr ), h_se( k_nc, nullptr );
    for ( int c = 0; c < k_nc; ++c )
    {
        TFile fv( Form( "%s/vertex/vertex_reweight_AA_cent_%d_r03_nominal.root", rundir.c_str(), c ) ), fs( Form( "%s/sumeT/sumeT_reweight_AA_cent_%d_r03_nominal.root", rundir.c_str(), c ) );
        if ( fv.IsZombie() || fs.IsZombie() || !fv.Get( "h_mbd_reweight" ) || !fs.Get( "h_sumeT_reweight" ) )
        {
            std::cout << "ERROR: overlay_resp_ana_v1 reweights of class " << c << std::endl;
            return 1;
        }
        h_vtx[ c ] = static_cast< TH1 * >( fv.Get( "h_mbd_reweight" ) -> Clone( Form( "rw_vtx_%d", c ) ) );
        h_vtx[ c ] -> SetDirectory( nullptr );
        h_se[ c ] = static_cast< TH1 * >( fs.Get( "h_sumeT_reweight" ) -> Clone( Form( "rw_se_%d", c ) ) );
        h_se[ c ] -> SetDirectory( nullptr );
    }
    std::vector< TH2D * > h_hres( k_nc );
    for ( int c = 0; c < k_nc; ++c )
    {
        h_hres[ c ] = new TH2D( Form( "h_hres_c%d", c ), ";p_{T}^{truth} [GeV];p_{T}^{reco} / p_{T}^{truth}", 60, 5, 65, 200, 0, 2 );
        h_hres[ c ] -> Sumw2();
        h_hres[ c ] -> SetDirectory( nullptr );
    }
    for ( int is = 0; is < ns; ++is )
    {
        auto * f = TFile::Open( Form( "%s/%s_scaled.root", pairdir.c_str(), rb.get_sample_name( is ).c_str() ) );
        if ( !f || f -> IsZombie() ) { std::cout << "ERROR: overlay_resp_ana_v1 pair tree " << rb.get_sample_name( is ) << std::endl; return 1; }
        auto * t = static_cast< TTree * >( f -> Get( "T" ) );
        t -> SetBranchStatus( "*", 0 );
        int cent = -1, category = -1;
        float zvrtx = 0, sumeT = 0, tlead = 0, tpt1 = 0, tpt2 = 0, mpt1 = 0, mpt2 = 0, rpt1 = 0, rpt2 = 0;
        auto on = [ t ]( const char * n, void * a ) { t -> SetBranchStatus( n, 1 ); t -> SetBranchAddress( n, a ); };
        on( "cent", &cent ); on( "category", &category ); on( "zvrtx", &zvrtx ); on( "sumeT", &sumeT ); on( "truth_lead_pt", &tlead );
        on( "truth_pt1", &tpt1 ); on( "truth_pt2", &tpt2 ); on( "truth_match_pt1", &mpt1 ); on( "truth_match_pt2", &mpt2 );
        on( "reco_pt1", &rpt1 ); on( "reco_pt2", &rpt2 );
        const long n = ( maxev > 0 && maxev < t -> GetEntries() ) ? maxev : t -> GetEntries();
        for ( long ie = 0; ie < n; ++ie )
        {
            t -> GetEntry( ie );
            if ( category != 0 || !in_window( is, tlead ) ) continue;
            const double w0 = sample_weight( tlead );
            const float maxi = std::max( rpt1, rpt2 ), mini = std::min( rpt1, rpt2 );
            if ( !( w0 > 0 ) || maxi < ptb[ 7 ] || maxi >= ptb[ 13 ] || mini < ptb[ 1 ] ) continue;
            for ( int c = 0; c < k_nc; ++c )
            {
                if ( cent < k_cl_lo[ c ] || cent >= k_cl_hi[ c ] ) continue;
                const int bv = h_vtx[ c ] -> FindBin( zvrtx ), bs = h_se[ c ] -> FindBin( sumeT );
                if ( bv < 1 || bv > h_vtx[ c ] -> GetNbinsX() || bs < 1 || bs > h_se[ c ] -> GetNbinsX() ) continue;
                const double w = w0 * h_vtx[ c ] -> GetBinContent( bv ) * std::max( 0.0, h_se[ c ] -> GetBinContent( bs ) );
                if ( !( w > 0 ) ) continue;
                if ( tpt1 > 0 ) h_hres[ c ] -> Fill( tpt1, mpt1 / tpt1, w );
                if ( tpt2 > 0 ) h_hres[ c ] -> Fill( tpt2, mpt2 / tpt2, w );
            }
        }
        f -> Close();
    }

    // ------------------------------------------------------------------ response summaries per analysis truth bin
    struct RS { double med { 0 }, wid { 0 }, mean { 0 }, rms { 0 }, neff { 0 }, ewid { 0 }; bool ok { false }; };
    auto rstat = [ & ]( TH2D * h, double lo, double hi )
    {
        RS r;
        const int b0 = h -> GetXaxis() -> FindBin( lo + 1e-3 ), b1 = h -> GetXaxis() -> FindBin( hi - 1e-3 );
        auto * p = h -> ProjectionY( Form( "%s_py_%d", h -> GetName(), b0 ), b0, b1, "e" );
        double s = 0, s2 = 0;
        for ( int i = 1; i <= p -> GetNbinsX(); ++i ) { s += p -> GetBinContent( i ); s2 += std::pow( p -> GetBinError( i ), 2 ); }
        if ( !( s > 0 ) || !( s2 > 0 ) ) { delete p; return r; }
        r.neff = s * s / s2;
        double q[ 3 ], pr[ 3 ] = { 0.16, 0.5, 0.84 };
        p -> GetQuantiles( 3, q, pr );
        r.med = q[ 1 ];
        r.wid = 0.5 * ( q[ 2 ] - q[ 0 ] ) / q[ 1 ];
        r.mean = p -> GetMean();
        r.rms = p -> GetRMS() / r.mean;
        r.ewid = r.wid / std::sqrt( 2.0 * std::max( r.neff - 1, 1.0 ) );
        r.ok = r.neff > 10;
        delete p;
        return r;
    };

    // ------------------------------------------------------------------ text output
    std::ofstream txt( outdir + "/overlay_resp_ana_v1.txt" );
    auto out = [ & ]( const std::string & s ) { txt << s << "\n"; std::cout << s << std::endl; };
    out( "# overlay_resp_ana_v1: overlay (PYTHIA in MB Au+Au data, Jet10/20/30) vs nominal HIJING response (PRIMER2_nominal), Fill entries" );
    out( "# filldir " + filldir );
    for ( const auto & s : samples )
    {
        if ( !per[ s ].count( "h_tlead" ) ) continue;
        auto * h = per[ s ][ "h_tlead" ];
        auto * hn = per[ s ][ "h_nevt" ];
        out( Form( "# %s: events read %.0f selected %.0f; truth leading (selected, unweighted) <10 / 10-21 / 21-30 / 30-43.2 / >43.2 GeV: %.0f / %.0f / %.0f / %.0f / %.0f", s.c_str(),
                   hn -> GetBinContent( 1 ), hn -> GetBinContent( 2 ), h -> Integral( 1, 10 ), h -> Integral( 11, 21 ), h -> Integral( 22, 30 ), h -> Integral( 31, 43 ), h -> Integral( 44, 101 ) ) );
    }
    out( "# region N_eff: reco lead 25-43.2, sub >= 8.4 GeV; truth lead 30-43.2, sub >= 8.4 GeV. Overlay per sample in brackets (Jet10 / Jet20 / Jet30)." );
    out( "# fake fraction = fake / (fill + fake) in the reco region (weights)." );
    for ( int c = 0; c < k_nc; ++c )
    {
        const auto orr = region( o_reco, c, false, false ), nr = region( n_reco, c, false, true );
        const auto ot = region( o_truth, c, true, false ), nt = region( n_truth, c, true, true );
        const auto of = region( o_fake, c, false, false ), nf = region( n_fake, c, false, false );
        std::string pers;
        for ( const auto & s : samples )
        {
            if ( !per[ s ].count( Form( "h_tr_c%d", c ) ) ) continue;
            auto * h = static_cast< TH2D * >( per[ s ][ Form( "h_tr_c%d", c ) ] );
            double a = 0, a2 = 0;
            for ( int x = 0; x < k_nb * k_nb; ++x )
                for ( int y = 0; y < k_nb * k_nb; ++y )
                    if ( in_reco( y / k_nb, y % k_nb ) ) { a += h -> GetBinContent( x + 1, y + 1 ); a2 += std::pow( h -> GetBinError( x + 1, y + 1 ), 2 ); }
            pers += Form( " %.0f", a2 > 0 ? a * a / a2 : 0.0 );
        }
        out( Form( "class %-8s reco N_eff overlay %8.0f [%s ] nominal %8.0f ratio %.3f | truth N_eff overlay %8.0f nominal %8.0f ratio %.3f | fake frac overlay %.3f nominal %.3f",
                   clname[ c ].c_str(), orr[ 0 ], pers.c_str(), nr[ 0 ], nr[ 0 ] > 0 ? orr[ 0 ] / nr[ 0 ] : 0, ot[ 0 ], nt[ 0 ], nt[ 0 ] > 0 ? ot[ 0 ] / nt[ 0 ] : 0,
                   of[ 1 ] / std::max( of[ 1 ] + orr[ 1 ], 1e-30 ), nf[ 1 ] / std::max( nf[ 1 ] + nr[ 1 ], 1e-30 ) ) );
    }
    for ( int c = 0; c < k_nc; ++c )
    {
        out( Form( "# class %s: N_eff per reco cell (lead row / sub-leading bin), overlay / nominal / ratio", clname[ c ].c_str() ) );
        for ( int i = k_rl_lo; i <= k_rl_hi; ++i )
        {
            std::string l = Form( "lead %4.1f-%4.1f:", ptb[ i ], ptb[ i + 1 ] );
            for ( int j = k_sub_lo; j <= i; ++j )
            {
                const double a = neff( o_reco[ c ][ i ][ j ], false ), b = neff( n_reco[ c ][ i ][ j ], i == j );
                l += Form( "  [%4.1f] %6.0f/%6.0f/%5.3f", ptb[ j ], a, b, b > 0 ? a / b : 0 );
            }
            out( l );
        }
        out( Form( "# class %s: N_eff per truth cell (lead row 25-30 / 30-36 / 36-43.2), overlay / nominal / ratio", clname[ c ].c_str() ) );
        for ( int i = 7; i <= 9; ++i )
        {
            std::string l = Form( "lead %4.1f-%4.1f:", ptb[ i ], ptb[ i + 1 ] );
            for ( int j = k_sub_lo; j <= i; ++j )
            {
                const double a = neff( o_truth[ c ][ i ][ j ], false ), b = neff( n_truth[ c ][ i ][ j ], i == j );
                l += Form( "  [%4.1f] %6.0f/%6.0f/%5.3f", ptb[ j ], a, b, b > 0 ? a / b : 0 );
            }
            out( l );
        }
        double ot = 0, nt = 0;
        for ( int i = 0; i < k_nb; ++i ) { ot += o_comp[ c ][ i ]; nt += n_comp[ c ][ i ]; }
        std::string l = Form( "# class %s: truth leading of the Fill weight in the reco region (fraction overlay / nominal):", clname[ c ].c_str() );
        for ( int i = 0; i < k_nb; ++i ) if ( o_comp[ c ][ i ] > 0 || n_comp[ c ][ i ] > 0 ) l += Form( " [%4.1f] %.3f/%.3f", ptb[ i ], o_comp[ c ][ i ] / std::max( ot, 1e-30 ), n_comp[ c ][ i ] / std::max( nt, 1e-30 ) );
        out( l );
    }
    out( "# single-jet relative response of the Fill legs per truth pT bin: median, width = half 16-84 % / median, RMS / mean; overlay | HIJING (pair trees)" );
    std::vector< std::vector< RS > > rs_o( k_nc ), rs_h( k_nc );
    for ( int c = 0; c < k_nc; ++c )
    {
        out( Form( "# class %s", clname[ c ].c_str() ) );
        for ( int b = 1; b <= 11; ++b )
        {
            const RS a = rstat( static_cast< TH2D * >( ovl[ Form( "h_resF_c%d", c ) ] ), ptb[ b ], ptb[ b + 1 ] ), h = rstat( h_hres[ c ], ptb[ b ], ptb[ b + 1 ] );
            rs_o[ c ].push_back( a );
            rs_h[ c ].push_back( h );
            out( Form( "truth %4.1f-%4.1f  overlay Neff %7.0f med %.3f wid %.3f+-%.3f rms %.3f | HIJING Neff %7.0f med %.3f wid %.3f+-%.3f rms %.3f",
                       ptb[ b ], ptb[ b + 1 ], a.neff, a.med, a.wid, a.ewid, a.rms, h.neff, h.med, h.wid, h.ewid, h.rms ) );
        }
    }

    // ------------------------------------------------------------------ figures
    auto label = [ & ]( double x, double y, const std::string & l2, const std::string & l3, double f = 1.0 )
    {
        TLatex l;
        l.SetNDC();
        l.SetTextSize( 0.045 * f );
        l.DrawLatex( x, y, "#it{#bf{sPHENIX}} Internal" );
        l.SetTextSize( 0.036 * f );
        l.DrawLatex( x, y - 0.05 * f, l2.c_str() );
        if ( !l3.empty() ) l.DrawLatex( x, y - 0.095 * f, l3.c_str() );
    };
    auto style = []( TGraphErrors * g, int col, int mk )
    {
        g -> SetMarkerColor( col );
        g -> SetLineColor( col );
        g -> SetMarkerStyle( mk );
        g -> SetMarkerSize( 1.1 );
    };
    const int cols[ 3 ] = { kBlack, kAzure + 2, kRed + 1 }, mko[ 3 ] = { 20, 21, 33 }, mkn[ 3 ] = { 24, 25, 27 };
    for ( int c = 0; c < k_nc; ++c )
    {
        // N_eff vs reco pT2 per leading row
        auto * cv = new TCanvas( Form( "c_neff_%d", c ), "", 500, 500 );
        cv -> SetLogy();
        auto * fr = cv -> DrawFrame( 7.0, 1.0, 46.0, 1e8 );
        fr -> GetXaxis() -> SetTitle( "reco p_{T,2} [GeV]" );
        fr -> GetYaxis() -> SetTitle( "N_{eff} per reco (p_{T,1}, p_{T,2}) cell" );
        auto * lg = new TLegend( 0.40, 0.54, 0.93, 0.75 );
        lg -> SetBorderSize( 0 );
        lg -> SetFillStyle( 0 );
        lg -> SetTextSize( 0.028 );
        lg -> SetNColumns( 2 );
        for ( int r = 0; r < 3; ++r )
        {
            const int i = k_rl_lo + r;
            auto * go = new TGraphErrors(), * gn = new TGraphErrors();
            for ( int j = k_sub_lo; j <= i; ++j )
            {
                const double x = 0.5 * ( ptb[ j ] + ptb[ j + 1 ] );
                const double a = neff( o_reco[ c ][ i ][ j ], false ), b = neff( n_reco[ c ][ i ][ j ], i == j );
                if ( a > 0 ) go -> SetPoint( go -> GetN(), x * ( 1 - 0.01 * ( r - 1 ) ), a );
                if ( b > 0 ) gn -> SetPoint( gn -> GetN(), x * ( 1 + 0.01 * ( r - 1 ) ), b );
            }
            style( go, cols[ r ], mko[ r ] );
            style( gn, cols[ r ], mkn[ r ] );
            go -> Draw( "P" );
            gn -> Draw( "P" );
            lg -> AddEntry( go, Form( "overlay %.0f-%.0f", ptb[ i ], ptb[ i + 1 ] ), "P" );
            lg -> AddEntry( gn, Form( "HIJING %.0f-%.0f", ptb[ i ], ptb[ i + 1 ] ), "P" );
        }
        lg -> SetHeader( "p_{T,1}^{reco} [GeV]" );
        lg -> Draw();
        label( 0.19, 0.89, "Au+Au #sqrt{s_{NN}} = 200 GeV, matched pairs", Form( "anti-k_{t} R = 0.3, %s", clname[ c ].c_str() ) );
        cv -> RedrawAxis();
        const std::string fn = outdir + Form( "/overlay_resp_neff_cent%d-%d.pdf", k_cl_lo[ c ], k_cl_hi[ c ] );
        cv -> SaveAs( fn.c_str() );
        std::cout << "Wrote " << fn << std::endl;

        // single-jet response: median and width vs truth pT
        auto * cr = new TCanvas( Form( "c_res_%d", c ), "", 500, 700 );
        auto * p1 = new TPad( "p1", "", 0, 0.45, 1, 1 ), * p2 = new TPad( "p2", "", 0, 0, 1, 0.45 );
        p1 -> SetBottomMargin( 0.02 );
        p2 -> SetTopMargin( 0.02 );
        p2 -> SetBottomMargin( 0.25 );
        p1 -> Draw();
        p2 -> Draw();
        p1 -> cd();
        auto * f1 = p1 -> DrawFrame( 7.0, 0.6, 52.0, 1.85 );
        f1 -> GetYaxis() -> SetTitle( "median p_{T}^{reco} / p_{T}^{truth}" );
        f1 -> GetXaxis() -> SetLabelSize( 0 );
        f1 -> GetYaxis() -> SetTitleSize( 0.065 );
        f1 -> GetYaxis() -> SetLabelSize( 0.06 );
        f1 -> GetYaxis() -> SetTitleOffset( 1.1 );
        f1 -> GetYaxis() -> SetNdivisions( 505 );
        TLine l1( 7.0, 1.0, 52.0, 1.0 );
        l1.SetLineStyle( 2 );
        l1.SetLineColor( kGray + 2 );
        l1.Draw();
        auto * gmo = new TGraphErrors(), * gmh = new TGraphErrors(), * gwo = new TGraphErrors(), * gwh = new TGraphErrors();
        for ( int b = 0; b < 11; ++b )
        {
            const double x = 0.5 * ( ptb[ b + 1 ] + ptb[ b + 2 ] );
            const RS & a = rs_o[ c ][ b ], & h = rs_h[ c ][ b ];
            if ( a.ok ) { gmo -> SetPoint( gmo -> GetN(), x - 0.2, a.med ); gwo -> SetPoint( gwo -> GetN(), x - 0.2, a.wid ); gwo -> SetPointError( gwo -> GetN() - 1, 0, a.ewid ); }
            if ( h.ok ) { gmh -> SetPoint( gmh -> GetN(), x + 0.2, h.med ); gwh -> SetPoint( gwh -> GetN(), x + 0.2, h.wid ); gwh -> SetPointError( gwh -> GetN() - 1, 0, h.ewid ); }
        }
        style( gmo, kBlack, 20 );
        style( gwo, kBlack, 20 );
        style( gmh, kAzure + 2, 24 );
        style( gwh, kAzure + 2, 24 );
        gmo -> Draw( "P" );
        gmh -> Draw( "P" );
        label( 0.19, 0.88, "Au+Au #sqrt{s_{NN}} = 200 GeV, matched pair legs", Form( "anti-k_{t} R = 0.3, %s", clname[ c ].c_str() ), 1.3 );
        auto * lr = new TLegend( 0.30, 0.06, 0.93, 0.24 );
        lr -> SetBorderSize( 0 );
        lr -> SetFillStyle( 0 );
        lr -> SetTextSize( 0.045 );
        lr -> AddEntry( gmo, "PYTHIA in MB data, raw #times 1.37", "P" );
        lr -> AddEntry( gmh, "PYTHIA in HIJING (nominal)", "P" );
        lr -> Draw();
        p1 -> RedrawAxis();
        p2 -> cd();
        auto * f2 = p2 -> DrawFrame( 7.0, 0.0, 52.0, 0.6 );
        f2 -> GetXaxis() -> SetTitle( "p_{T}^{truth} [GeV]" );
        f2 -> GetYaxis() -> SetTitle( "relative width (16-84 %)" );
        f2 -> GetXaxis() -> SetTitleSize( 0.07 );
        f2 -> GetXaxis() -> SetLabelSize( 0.06 );
        f2 -> GetYaxis() -> SetTitleSize( 0.065 );
        f2 -> GetYaxis() -> SetLabelSize( 0.06 );
        f2 -> GetYaxis() -> SetTitleOffset( 1.1 );
        f2 -> GetXaxis() -> SetTitleOffset( 1.3 );
        f2 -> GetYaxis() -> SetNdivisions( 505 );
        gwo -> Draw( "P" );
        gwh -> Draw( "P" );
        p2 -> RedrawAxis();
        const std::string fr2 = outdir + Form( "/overlay_resp_res_cent%d-%d.pdf", k_cl_lo[ c ], k_cl_hi[ c ] );
        cr -> SaveAs( fr2.c_str() );
        std::cout << "Wrote " << fr2 << std::endl;

        // truth leading composition of the Fill weight in the measured reco region
        auto * cc = new TCanvas( Form( "c_comp_%d", c ), "", 500, 500 );
        auto * ho = new TH1D( Form( "h_comp_o_%d", c ), "", k_nb, ptb.data() ), * hn = new TH1D( Form( "h_comp_n_%d", c ), "", k_nb, ptb.data() );
        double ot = 0, nt = 0;
        for ( int i = 0; i < k_nb; ++i ) { ot += o_comp[ c ][ i ]; nt += n_comp[ c ][ i ]; }
        for ( int i = 0; i < k_nb; ++i )
        {
            ho -> SetBinContent( i + 1, o_comp[ c ][ i ] / std::max( ot, 1e-30 ) );
            hn -> SetBinContent( i + 1, n_comp[ c ][ i ] / std::max( nt, 1e-30 ) );
        }
        auto * f3 = cc -> DrawFrame( 7.0, 0.0, 75.0, 0.75 );
        f3 -> GetXaxis() -> SetTitle( "truth p_{T,1} [GeV]" );
        f3 -> GetYaxis() -> SetTitle( "fraction of the matched weight" );
        hn -> SetLineColor( kAzure + 2 );
        hn -> SetFillColorAlpha( kAzure + 2, 0.35 );
        ho -> SetLineColor( kBlack );
        ho -> SetMarkerStyle( 20 );
        hn -> Draw( "hist same" );
        ho -> Draw( "P same" );
        label( 0.19, 0.89, "reco p_{T,1} 25-43.2, p_{T,2} #geq 8.4 GeV", Form( "anti-k_{t} R = 0.3, %s", clname[ c ].c_str() ) );
        auto * lc = new TLegend( 0.50, 0.62, 0.93, 0.74 );
        lc -> SetBorderSize( 0 );
        lc -> SetFillStyle( 0 );
        lc -> SetTextSize( 0.035 );
        lc -> AddEntry( ho, "PYTHIA in MB data", "P" );
        lc -> AddEntry( hn, "PYTHIA in HIJING", "F" );
        lc -> Draw();
        cc -> RedrawAxis();
        const std::string fc = outdir + Form( "/overlay_resp_truthcomp_cent%d-%d.pdf", k_cl_lo[ c ], k_cl_hi[ c ] );
        cc -> SaveAs( fc.c_str() );
        std::cout << "Wrote " << fc << std::endl;
    }
    // truth leading per overlay sample
    auto * ct = new TCanvas( "c_tlead", "", 500, 500 );
    ct -> SetLogy();
    auto * ft = ct -> DrawFrame( 0.0, 1.0, 80.0, 1e9 );
    ft -> GetXaxis() -> SetTitle( "truth leading p_{T} [GeV]" );
    ft -> GetYaxis() -> SetTitle( "selected events / 1 GeV" );
    auto * lt = new TLegend( 0.60, 0.62, 0.93, 0.78 );
    lt -> SetBorderSize( 0 );
    lt -> SetFillStyle( 0 );
    lt -> SetTextSize( 0.035 );
    for ( int s = 0; s < 3; ++s )
    {
        if ( !per[ samples[ s ] ].count( "h_tlead" ) ) continue;
        auto * h = per[ samples[ s ] ][ "h_tlead" ];
        h -> SetLineColor( cols[ s ] );
        h -> SetLineWidth( 2 );
        h -> Draw( "hist same" );
        lt -> AddEntry( h, samples[ s ].c_str(), "L" );
    }
    lt -> Draw();
    label( 0.19, 0.89, "PYTHIA 8 in Au+Au MB data (overlay)", "truth anti-k_{t} R = 0.3, unweighted" );
    ct -> RedrawAxis();
    const std::string ftn = outdir + "/overlay_resp_tlead.pdf";
    ct -> SaveAs( ftn.c_str() );
    std::cout << "Wrote " << ftn << std::endl;
    std::cout << "OK overlay_resp_ana_v1 -> " << outdir << std::endl;
    return 0;
}

#endif
