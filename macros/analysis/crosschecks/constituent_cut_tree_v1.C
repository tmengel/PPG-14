#ifndef _CONSTITUENT_CUT_TREE_V1_C_
#define _CONSTITUENT_CUT_TREE_V1_C_
// constituent_cut_tree_v1.C (2026-12-29): data side (and minimum-bias HIJING side) of the constituent-cut feasibility look, read
// directly from analysis trees (AnaTreev3 format: data anatree_v5_*.root, or the MB HIJING mbtree_v1_*.root), because the unfolding-input
// chunks carry no layer fractions. Variables as in constituent_cut_sim_v1.C (rhonf collection):
//   v0 f_EM = rhonf_jet_emfrac, v1 f_IH = rhonf_jet_ihcalfrac, v2 f_OH = 1 - f_EM - f_IH, v3 max of the three,
//   v4 m / pT = sign(m^2) sqrt(|m^2|) / pT_raw, m^2 = E^2 - (pT_raw cosh eta)^2 of the subtracted jet.
// Jet pT: pT0 = rhonf_jet_calib_emfrac_pT, divided by the in-situ factor (DijetUtils::InsituCorrection, 0.9311) for DATA only; then
// pT = c(class, pT0, f_EM) x pT0 with the Au+Au residual JES c frozen at its 25 GeV value below 25 GeV (data_tree_v3.C "frozen",
// mask_eff_mb_sim_v1.C). No smearing for the MB simulation (its "nosmear" variant).
// Events: is_minbias, |z| <= vtx cut, class cut (cent in [lo, hi)), data also the untimed veto (mbd_pmt_untimed_S + _N > 0 rejected).
// Accepted jets: pT >= reco_min, E >= 0, unsub E >= 0, DijetUtils::accept_jet_eta (R = 0.3).
// Output per class c:
//   h_nmb_c<c>           minimum-bias events
//   h_mb_c<c>_v<v>       TH2 (variable, reco bin): every accepted jet of every MB event
//   h_rate_c<c>          TH2 (cut configuration, threshold 8.4 / 10.1 / 12.1 / 14.5 GeV): accepted jets above threshold that pass the cut
//                        (configurations as in constituent_cut_sim_v1.C; all thresholds are below reco_lead, so modes 0 and 1 agree)
//   h_sub_c<c>_v<v>      TH3 (variable, reco bin of l2, region 0 window |dphi| >= 7pi/8, 1 sideband 0.8-2.5): sub-leading jet of the
//                        exclusive analysis pair (two hardest accepted jets, leading in [reco_lead, max bin), sub-leading >= reco_sub,
//                        event dropped if an accepted jet is at or above the max bin)
//   h_pair_c<c>          TH3 (cut configuration, mode, region 0 window / 1 sideband): exclusive pairs after removing the jets failing the cut
// Run: root -l -b -q 'constituent_cut_tree_v1.C+("trees.list","out.root",1,"aa_residual_jes_v1.root","binning_AA.config",-1)'

#include <dijetana/DijetUtils.h>
#include <read_binning.h>

#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TH3D.h>
#include <TMath.h>
#include <TSystem.h>
#include <TTree.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <string>
#include <vector>

int constituent_cut_tree_v1( const std::string & list_file  = "trees.list",
                             const std::string & outfile    = "constituent_cut_tree.root",
                             const int is_data              = 1,
                             const std::string & aajes_file = "aa_residual_jes_v1.root",
                             const std::string & config     = "binning_AA.config",
                             const long maxev               = -1 )
{
    read_binning rb( config.c_str() );
    const int nbins = rb.get_nbins();
    float ipt_bins[ 64 ]; rb.get_pt_bins( ipt_bins );
    const int ncls = rb.get_number_centrality_bins();
    const float reco_lead = rb.get_reco_leading_cut(), reco_sub = rb.get_reco_subleading_cut(), reco_min = rb.get_reco_pt_min_cut();
    const int max_reco_bin = rb.get_maximum_reco_bin();
    const double vtx_cut = rb.get_vtx_cut();
    float cedge[ 16 ]; rb.get_centrality_bins( cedge );
    std::cout << ( is_data ? "DATA" : "MB SIMULATION" ) << ": reco cuts " << reco_lead << " / " << reco_sub << ", jet min " << reco_min << ", max " << ipt_bins[ max_reco_bin ]
              << ", |z| <= " << vtx_cut << ", classes " << ncls << std::endl;

    TH2 * h_aj[ 4 ] = { nullptr, nullptr, nullptr, nullptr };
    {
        TFile * fa = TFile::Open( aajes_file.c_str() );
        for ( int c = 0; c < 4; ++c )
        {
            auto * h = fa ? dynamic_cast< TH2 * >( fa -> Get( Form( "h_jes_corr_c%d", c ) ) ) : nullptr;
            if ( !h ) { std::cout << "ERROR: no h_jes_corr_c" << c << " in " << aajes_file << std::endl; return 1; }
            h_aj[ c ] = static_cast< TH2 * >( h -> Clone( Form( "h_aj_%d", c ) ) ); h_aj[ c ] -> SetDirectory( nullptr );
        }
        fa -> Close();
    }
    auto aajes = [ & ]( int cent_pct, double pt, double emf ) -> double
    {
        TH2 * h = h_aj[ cent_pct < 10 ? 0 : ( cent_pct < 30 ? 1 : ( cent_pct < 50 ? 2 : 3 ) ) ];
        const TAxis * ax = h -> GetXaxis(), * ay = h -> GetYaxis();
        const double x = std::min( std::max( pt, 25.0 ), ax -> GetBinCenter( ax -> GetNbins() ) - 1e-6 );
        const double y = std::min( std::max( emf, ay -> GetBinCenter( 1 ) + 1e-6 ), ay -> GetBinCenter( ay -> GetNbins() ) - 1e-6 );
        return h -> Interpolate( x, y );
    };
    const DijetUtils::AnalysisConfig acfg;
    const DijetUtils::InsituCorrection insitu( acfg );
    std::cout << "in-situ divisor at 30 GeV " << insitu.divisor( 30.0 ) << ( is_data ? " (applied)" : " (not applied: simulation)" ) << std::endl;

    const std::vector< std::string > files = DijetUtils::read_list( list_file );
    if ( files.empty() ) { std::cout << "ERROR: empty list " << list_file << std::endl; return 1; }

    TFile * fout = TFile::Open( outfile.c_str(), "RECREATE" );
    if ( !fout || fout -> IsZombie() ) { std::cout << "ERROR: cannot create " << outfile << std::endl; return 1; }
    const int nvar = 5, nthr = 21, ncfg = nvar * 2 * nthr + 1, nocut = ncfg - 1, nrt = 4;
    const double rthr[ nrt ] = { 8.4, 10.1, 12.1, 14.5 };
    const double vlo[ nvar ] = { -0.5, -0.5, -0.5, -0.5, -1.5 }, vhi[ nvar ] = { 1.5, 1.5, 1.5, 1.5, 1.5 };
    const int vnb[ nvar ] = { 80, 80, 80, 80, 60 };
    const char * vtit[ nvar ] = { "f_{EM}", "f_{IH}", "f_{OH}", "max layer fraction", "m / p_{T}" };
    auto thr = [&]( int v, int k ) { return v < 4 ? 0.05 * k : -0.5 + 0.075 * k; };
    std::vector< TH1D * > h_nmb( ncls );
    std::vector< TH2D * > h_rate( ncls );
    std::vector< TH3D * > h_pair( ncls );
    std::vector< std::array< TH2D *, nvar > > h_mb( ncls );
    std::vector< std::array< TH3D *, nvar > > h_sub( ncls );
    for ( int c = 0; c < ncls; ++c )
    {
        h_nmb[ c ] = new TH1D( Form( "h_nmb_c%d", c ), ";;minimum-bias events", 1, 0, 1 );
        h_rate[ c ] = new TH2D( Form( "h_rate_c%d", c ), ";cut configuration;threshold index", ncfg, 0, ncfg, nrt, 0, nrt );
        h_pair[ c ] = new TH3D( Form( "h_pair_c%d", c ), ";cut configuration;mode;region", ncfg, 0, ncfg, 2, 0, 2, 2, 0, 2 );
        for ( int v = 0; v < nvar; ++v )
        {
            h_mb[ c ][ v ] = new TH2D( Form( "h_mb_c%d_v%d", c, v ), Form( ";%s;reco bin", vtit[ v ] ), vnb[ v ], vlo[ v ], vhi[ v ], nbins, 0, nbins );
            h_sub[ c ][ v ] = new TH3D( Form( "h_sub_c%d_v%d", c, v ), Form( ";%s;reco bin of l_{2};region", vtit[ v ] ), vnb[ v ], vlo[ v ], vhi[ v ], nbins, 0, nbins, 2, 0, 2 );
        }
    }
    auto ptbin = [&]( float pt ) { for ( int ib = 0; ib < nbins; ++ib ) if ( pt >= ipt_bins[ ib ] && pt < ipt_bins[ ib + 1 ] ) return ib; return nbins; };
    auto dphi_of = []( float a, float b ) { double d = std::fabs( a - b ); if ( d > TMath::Pi() ) d = 2 * TMath::Pi() - d; return d; };
    const double k_dphi = 7.0 * TMath::Pi() / 8.0, k_sb_lo = 0.8, k_sb_hi = 2.5;

    long nread = 0, nsel = 0, npair = 0;
    std::vector< float > pt;
    std::vector< std::array< double, nvar > > var;
    for ( const auto & name : files )
    {
        if ( maxev > 0 && nread >= maxev ) break;
        TFile * f = TFile::Open( name.c_str() );
        if ( !f || f -> IsZombie() ) { std::cout << "ERROR: cannot open " << name << std::endl; return 1; }
        auto * t = dynamic_cast< TTree * >( f -> Get( "T" ) );
        if ( !t ) { std::cout << "ERROR: no tree in " << name << std::endl; return 1; }
        t -> SetBranchStatus( "*", 0 );
        int cent = -1, is_mb = 0, unt[ 2 ] = { 0, 0 };
        float zv = 0;
        std::vector< float > *jraw = nullptr, *jeta = nullptr, *jphi = nullptr, *jE = nullptr, *juE = nullptr, *jem = nullptr, *jih = nullptr, *jcal = nullptr;
        auto on = [t]( const char * n, void * a ) { if ( !t -> GetBranch( n ) ) { std::cout << "ERROR: missing branch " << n << std::endl; gSystem -> Exit( 6 ); } t -> SetBranchStatus( n, 1 ); t -> SetBranchAddress( n, a ); };
        on( "is_minbias", &is_mb ); on( "cent", &cent ); on( "zvrtx", &zv );
        if ( is_data ) { on( "mbd_pmt_untimed_S", &unt[ 0 ] ); on( "mbd_pmt_untimed_N", &unt[ 1 ] ); }
        on( "rhonf_jet_pT", &jraw ); on( "rhonf_jet_eta", &jeta ); on( "rhonf_jet_phi", &jphi ); on( "rhonf_jet_E", &jE ); on( "rhonf_jet_unsub_E", &juE );
        on( "rhonf_jet_emfrac", &jem ); on( "rhonf_jet_ihcalfrac", &jih ); on( "rhonf_jet_calib_emfrac_pT", &jcal );
        const long n = t -> GetEntries();
        for ( long i = 0; i < n; ++i )
        {
            if ( maxev > 0 && nread >= maxev ) break;
            t -> GetEntry( i );
            ++nread;
            if ( !is_mb || std::fabs( zv ) > vtx_cut || ( is_data && unt[ 0 ] + unt[ 1 ] > 0 ) ) continue;
            int c = -1;
            for ( int k = 0; k < ncls; ++k ) if ( cent >= cedge[ k ] && cent < cedge[ k + 1 ] ) c = k;
            if ( c < 0 ) continue;
            ++nsel;
            h_nmb[ c ] -> Fill( 0.5 );
            // accepted jets
            std::vector< int > good; bool bad = false;
            const int nj = jcal -> size();
            pt.assign( nj, 0.f ); var.assign( nj, {} );
            for ( int k = 0; k < nj; ++k )
            {
                const double c0 = jcal -> at( k );
                if ( !std::isfinite( c0 ) || c0 <= 0 ) continue;
                const double p0 = is_data ? insitu.apply( c0 ) : c0;
                pt[ k ] = p0 * aajes( cent, p0, jem -> at( k ) );
                if ( pt[ k ] < reco_min || jE -> at( k ) < 0 || juE -> at( k ) < 0 || !DijetUtils::accept_jet_eta( jeta -> at( k ), zv ) ) continue;
                const double em = jem -> at( k ), ih = jih -> at( k ), oh = 1.0 - em - ih;
                const double pr = jraw -> at( k ), pz = pr * std::sinh( jeta -> at( k ) ), e = jE -> at( k );
                const double m2 = e * e - pr * pr - pz * pz;
                var[ k ] = { em, ih, oh, std::max( em, std::max( ih, oh ) ), pr > 0 ? ( m2 >= 0 ? 1. : -1. ) * std::sqrt( std::fabs( m2 ) ) / pr : 0. };
                if ( pt[ k ] >= ipt_bins[ max_reco_bin ] ) bad = true;
                good.push_back( k );
            }
            std::sort( good.begin(), good.end(), [&]( int a, int b ) { return pt[ a ] > pt[ b ]; } );
            auto passes = [&]( int k, int q, int mode )
            {
                if ( q == nocut ) return true;
                if ( mode == 0 && pt[ k ] >= reco_lead ) return true;
                const int v = q / ( 2 * nthr ), d = ( q / nthr ) % 2, kk = q % nthr;
                return d == 0 ? var[ k ][ v ] >= thr( v, kk ) : var[ k ][ v ] <= thr( v, kk );
            };
            // (a) every accepted jet of the MB event
            for ( const auto & k : good )
            {
                const int ib = ptbin( pt[ k ] );
                if ( ib < nbins ) for ( int v = 0; v < nvar; ++v ) h_mb[ c ][ v ] -> Fill( var[ k ][ v ], ib + 0.5 );
                for ( int r = 0; r < nrt; ++r )
                {
                    if ( pt[ k ] < rthr[ r ] ) continue;
                    for ( int q = 0; q < ncfg; ++q ) if ( passes( k, q, 1 ) ) h_rate[ c ] -> Fill( q + 0.5, r + 0.5 );
                }
            }
            // (b) exclusive analysis pairs
            if ( bad || good.size() < 2 ) continue;
            if ( pt[ good[ 0 ] ] >= reco_lead && ptbin( pt[ good[ 0 ] ] ) < max_reco_bin )
            {
                const int l1 = good[ 0 ], l2 = good[ 1 ];
                if ( pt[ l2 ] >= reco_sub )
                {
                    const double d = dphi_of( jphi -> at( l1 ), jphi -> at( l2 ) );
                    const int reg = d >= k_dphi ? 0 : ( d >= k_sb_lo && d <= k_sb_hi ? 1 : -1 );
                    if ( reg >= 0 ) { ++npair; for ( int v = 0; v < nvar; ++v ) h_sub[ c ][ v ] -> Fill( var[ l2 ][ v ], ptbin( pt[ l2 ] ) + 0.5, reg + 0.5 ); }
                }
            }
            for ( int q = 0; q < ncfg; ++q )
            {
                for ( int mode = 0; mode < 2; ++mode )
                {
                    if ( q == nocut && mode == 1 ) continue;
                    int l1 = -1, l2 = -1;
                    for ( const auto & k : good ) { if ( !passes( k, q, mode ) ) continue; if ( l1 < 0 ) l1 = k; else { l2 = k; break; } }
                    if ( l2 < 0 || pt[ l1 ] < reco_lead || ptbin( pt[ l1 ] ) >= max_reco_bin || pt[ l2 ] < reco_sub ) continue;
                    const double d = dphi_of( jphi -> at( l1 ), jphi -> at( l2 ) );
                    if ( d >= k_dphi ) h_pair[ c ] -> Fill( q + 0.5, mode + 0.5, 0.5 );
                    else if ( d >= k_sb_lo && d <= k_sb_hi ) h_pair[ c ] -> Fill( q + 0.5, mode + 0.5, 1.5 );
                }
            }
        }
        f -> Close();
        delete f;
    }
    std::cout << "events read " << nread << ", selected MB " << nsel << ", pairs (window + sideband) " << npair << std::endl;
    fout -> cd(); fout -> Write(); fout -> Close();
    std::cout << "Wrote " << outfile << std::endl;
    return 0;
}
#endif
