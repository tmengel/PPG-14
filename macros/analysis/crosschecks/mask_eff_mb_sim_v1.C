#ifndef _MASK_EFF_MB_SIM_V1_C_
#define _MASK_EFF_MB_SIM_V1_C_
// mask_eff_mb_sim_v1.C (2026-12-28): minimum-bias HIJING jet spectra in the format of dijet_ntuple_v3.C, so that
// macros/preprocessing/efficiency/subleading_eff.C derives the Poisson sub-leading ("masking") efficiency of the SIMULATION exactly as
// it does for the data. Study of the sub-leading jet efficiency (slides/.../final_v2/mask_eff_v1).
// Input:  list of MB HIJING trees (N/mdc2_mb_tree_v1_unscaled/mbtree_v1_*.root, tree T, A2w unscaled towers).
// Output: <outpre>_<variant>.root for variant nosmear, jer, ue, smear:
//           h_caljets_rhonf_b<b>_f0 (centrality x pT, 100 x 200 over 0-100; b1 and b2 empty), h_calevt_b<b>_f0 (MB events per 1 %),
//           h_nsum / h_nsum2 / h_nzero (centrality x threshold index): sum of n, sum of n^2 and events with n = 0, n = accepted jets with
//           pT >= threshold (thresholds = reco edges 8.4 ... 30 GeV), for the Poisson test P(0) against exp(-<n>).
// Jets as in the response (sim_match_calib_v2.C): calibrated EM-fraction pT (no in-situ: simulation) x Au+Au residual JES c(class, pT, f_EM)
// (frozen below 25 GeV), kept if >= 5 GeV; then E >= 0, unsubtracted E >= 0, z-dependent acceptance (R = 0.3), as dijet_ntuple_v3.C.
// Smearing of the variants = the rule of the response for a reco jet WITHOUT a truth match (all HIJING jets are unmatched there):
//   jer:   pT -> pT (1 + d), d truncated Gaussian (|d| < 0.5) with sigma = JER(pT) of JERSmear_dlis_2026-12-09.root
//   ue:    pT -> pT + g s(E'_T) kcal, g ~ N(0, 1) truncated at 3, s from the sum-E_T UE table at the event's E'_T = 0.99 cemc + 1.29 ihcal
//          + 1.34 ohcal (sumeT_corr_*, clamped at 0; the same combination as the embedding friend sumeT_hij_dat), kcal = clamp(cal / raw, 0.8, 2.5)
//   smear: both, in the order of the response (d first, then g).
// The random sequence is seeded per event from (file index, evtsequence, variant); it is not the sequence of the response (different events).
//   root -l -b -q 'mask_eff_mb_sim_v1.C+("mb.list","out/mbsim","aajes.root","ue_table.txt","jer.root","h_jer_smear_r03_EMfracJES_nominal")'

#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TMath.h>
#include <TRandom3.h>
#include <TSystem.h>
#include <TTree.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

int mask_eff_mb_sim_v1( const std::string & listfile = "mb.list",
                        const std::string & outpre   = "mbsim",
                        const std::string & aajes_file = "",
                        const std::string & ue_table = "",
                        const std::string & jer_file = "",
                        const std::string & jer_hist = "h_jer_smear_r03_EMfracJES_nominal",
                        const long          maxev    = -1 )
{
    const int k_nvar = 4;
    const char * k_var[k_nvar] = { "nosmear", "jer", "ue", "smear" };
    const int k_nthr = 8;
    const double k_thr[k_nthr] = { 8.4, 10.1, 12.1, 14.5, 17.4, 20.9, 25.0, 30.0 };

    // Au+Au residual JES
    TH2 * h_aj[4] = { nullptr, nullptr, nullptr, nullptr };
    {
        TFile * fa = TFile::Open( aajes_file.c_str(), "READ" );
        for ( int c = 0; c < 4; ++c )
        {
            auto * h = fa ? dynamic_cast< TH2 * >( fa -> Get( Form( "h_jes_corr_c%d", c ) ) ) : nullptr;
            if ( !h )
            {
                std::cout << "ERROR: no h_jes_corr_c" << c << " in " << aajes_file << std::endl;
                return 1;
            }
            h_aj[c] = static_cast< TH2 * >( h -> Clone( Form( "h_aj_%d", c ) ) );
            h_aj[c] -> SetDirectory( nullptr );
        }
        fa -> Close();
    }
    auto aajes = [ & ]( int cent_pct, double pt, double emf ) -> double
    {
        TH2 * h = h_aj[ cent_pct < 10 ? 0 : ( cent_pct < 30 ? 1 : ( cent_pct < 50 ? 2 : 3 ) ) ];
        const TAxis * ax = h -> GetXaxis();
        const TAxis * ay = h -> GetYaxis();
        const double x = std::min( std::max( pt, 25.0 ), ax -> GetBinCenter( ax -> GetNbins() ) - 1e-6 );
        const double y = std::min( std::max( emf, ay -> GetBinCenter( 1 ) + 1e-6 ), ay -> GetBinCenter( ay -> GetNbins() ) - 1e-6 );
        return h -> Interpolate( x, y );
    };
    // UE table
    std::vector< double > tab_x, tab_s;
    {
        std::ifstream tin( ue_table );
        std::string l;
        while ( std::getline( tin, l ) )
        {
            if ( l.empty() || l[0] == '#' ) continue;
            double x, s;
            if ( sscanf( l.c_str(), "%lf %lf", &x, &s ) == 2 ) { tab_x.push_back( x ); tab_s.push_back( s ); }
        }
        if ( tab_x.size() < 2 )
        {
            std::cout << "ERROR: UE table " << ue_table << " unreadable" << std::endl;
            return 1;
        }
    }
    auto ue_of_x = [ & ]( double x )
    {
        if ( x <= tab_x.front() ) return tab_s.front();
        if ( x >= tab_x.back() ) return tab_s.back();
        for ( size_t q = 1; q < tab_x.size(); ++q )
        {
            if ( x < tab_x[q] )
            {
                const double f = ( x - tab_x[q - 1] ) / ( tab_x[q] - tab_x[q - 1] );
                return tab_s[q - 1] + f * ( tab_s[q] - tab_s[q - 1] );
            }
        }
        return tab_s.back();
    };
    // JER term
    TH1 * h_jer = nullptr;
    {
        TFile * fj = TFile::Open( jer_file.c_str(), "READ" );
        auto * hj = fj ? dynamic_cast< TH1 * >( fj -> Get( jer_hist.c_str() ) ) : nullptr;
        if ( !hj )
        {
            std::cout << "ERROR: no " << jer_hist << " in " << jer_file << std::endl;
            return 1;
        }
        h_jer = static_cast< TH1 * >( hj -> Clone( "h_jer_term" ) );
        h_jer -> SetDirectory( nullptr );
        fj -> Close();
    }
    auto jer_sigma = [ & ]( double pt ) { return h_jer -> GetBinContent( std::min( h_jer -> GetNbinsX(), std::max( 1, h_jer -> GetXaxis() -> FindFixBin( pt ) ) ) ); };
    TRandom3 rng;
    const double k_trunc = 0.5;
    auto smear_draw = [ & ]( double sigma ) -> double
    {
        if ( !( sigma > 0 ) ) return 0.0;
        const double hi = TMath::Freq( k_trunc / sigma );
        double u = ( 1.0 - hi ) + rng.Rndm() * ( 2.0 * hi - 1.0 );
        if ( u <= 0.0 ) u = 1e-16;
        if ( u >= 1.0 ) u = 1.0 - 1e-16;
        return sigma * TMath::NormQuantile( u );
    };
    auto accept_eta = []( float eta, float z, float R )
    {
        const float az[3] = { 130.23, 170.299, 301.683 }, rr[3] = { 93.5, 127.503, 225.87 };
        float lo = -999, hi = 999;
        for ( int i = 0; i < 3; ++i )
        {
            lo = std::max( lo, (float) std::asinh( ( -az[i] - z ) / rr[i] ) );
            hi = std::min( hi, (float) std::asinh( ( az[i] - z ) / rr[i] ) );
        }
        return eta >= lo + R && eta <= hi - R;
    };

    // output histograms
    std::vector< TFile * > fout( k_nvar );
    std::vector< TH2D * > h_jets( k_nvar ), h_nsum( k_nvar ), h_nsum2( k_nvar ), h_nzero( k_nvar );
    std::vector< TH1D * > h_evt( k_nvar );
    for ( int v = 0; v < k_nvar; ++v )
    {
        fout[v] = TFile::Open( Form( "%s_%s.root", outpre.c_str(), k_var[v] ), "RECREATE" );
        if ( !fout[v] || fout[v] -> IsZombie() )
        {
            std::cout << "ERROR: cannot create " << outpre << "_" << k_var[v] << ".root" << std::endl;
            return 1;
        }
        for ( int b = 0; b < 3; ++b )
        {
            auto * hj = new TH2D( Form( "h_caljets_rhonf_b%d_f0", b ), ";centrality;calibrated jet p_{T} [GeV]", 100, 0, 100, 200, 0, 100 );
            auto * he = new TH1D( Form( "h_calevt_b%d_f0", b ), ";centrality;MB events", 100, 0, 100 );
            if ( b == 0 ) { h_jets[v] = hj; h_evt[v] = he; }
        }
        h_nsum[v]  = new TH2D( "h_nsum", ";centrality;threshold index;#Sigma n", 100, 0, 100, k_nthr, 0, k_nthr );
        h_nsum2[v] = new TH2D( "h_nsum2", ";centrality;threshold index;#Sigma n^{2}", 100, 0, 100, k_nthr, 0, k_nthr );
        h_nzero[v] = new TH2D( "h_nzero", ";centrality;threshold index;events with n = 0", 100, 0, 100, k_nthr, 0, k_nthr );
    }

    std::vector< std::string > files;
    {
        std::ifstream li( listfile );
        std::string l;
        while ( std::getline( li, l ) ) if ( !l.empty() ) files.push_back( l );
    }
    if ( files.empty() )
    {
        std::cout << "ERROR: empty list " << listfile << std::endl;
        return 1;
    }
    long nsel = 0, nread = 0;
    for ( size_t fi = 0; fi < files.size(); ++fi )
    {
        auto * f = TFile::Open( files[fi].c_str(), "READ" );
        if ( !f || f -> IsZombie() )
        {
            std::cout << "ERROR: cannot open " << files[fi] << std::endl;
            return 1;
        }
        auto * t = dynamic_cast< TTree * >( f -> Get( "T" ) );
        if ( !t )
        {
            std::cout << "ERROR: no tree T in " << files[fi] << std::endl;
            return 1;
        }
        int is_mb = 0, cent = -1, evtseq = 0;
        float zv = 0, se[3] = { 0, 0, 0 };
        std::vector< float > * jpt = nullptr, * jeta = nullptr, * jE = nullptr, * juE = nullptr, * jem = nullptr, * jcal = nullptr;
        t -> SetBranchStatus( "*", 0 );
        auto on = [ t ]( const char * n, void * a ) { t -> SetBranchStatus( n, 1 ); t -> SetBranchAddress( n, a ); };
        on( "is_minbias", &is_mb ); on( "cent", &cent ); on( "evtsequence", &evtseq ); on( "zvrtx", &zv );
        on( "sumeT_corr_cemc", &se[0] ); on( "sumeT_corr_ihcal", &se[1] ); on( "sumeT_corr_ohcal", &se[2] );
        on( "rhonf_jet_pT", &jpt ); on( "rhonf_jet_eta", &jeta ); on( "rhonf_jet_E", &jE ); on( "rhonf_jet_unsub_E", &juE );
        on( "rhonf_jet_emfrac", &jem ); on( "rhonf_jet_calib_emfrac_pT", &jcal );
        const long n = t -> GetEntries();
        for ( long i = 0; i < n; ++i )
        {
            if ( maxev > 0 && nread >= maxev ) break;
            t -> GetEntry( i );
            ++nread;
            if ( !is_mb || std::fabs( zv ) > 60.0 || cent < 0 || cent > 99 ) continue;
            ++nsel;
            const double et = std::max( 0.0, 0.99 * se[0] + 1.29 * se[1] + 1.34 * se[2] );
            const double ue_s = ue_of_x( et );
            // jets of the response selection, before smearing
            std::vector< double > cal, raw;
            for ( size_t k = 0; k < jcal -> size(); ++k )
            {
                const double c0 = jcal -> at( k );
                if ( !std::isfinite( c0 ) || c0 <= 0 ) continue;
                const double c1 = c0 * aajes( cent, c0, jem -> at( k ) );
                if ( c1 < 5.0 ) continue;
                if ( jE -> at( k ) < 0 || juE -> at( k ) < 0 || !accept_eta( jeta -> at( k ), zv, 0.3f ) ) continue;
                cal.push_back( c1 );
                raw.push_back( jpt -> at( k ) );
            }
            for ( int v = 0; v < k_nvar; ++v )
            {
                rng.SetSeed( 1u + ( ( (unsigned int) fi * 1000003u ) ^ ( (unsigned int) evtseq * 2654435761u ) ^ ( (unsigned int) ( v + 1 ) * 40503u ) ) );
                const bool do_jer = ( v == 1 || v == 3 );
                const bool do_ue  = ( v == 2 || v == 3 );
                std::vector< double > pt( cal.size() );
                for ( size_t k = 0; k < cal.size(); ++k )
                {
                    double p = cal[k];
                    if ( do_jer ) p = cal[k] * ( 1.0 + smear_draw( jer_sigma( cal[k] ) ) );
                    if ( do_ue )
                    {
                        double g = rng.Gaus( 0.0, 1.0 );
                        while ( std::fabs( g ) > 3.0 ) g = rng.Gaus( 0.0, 1.0 );
                        const double kcal = raw[k] > 1.0 ? std::min( 2.5, std::max( 0.8, cal[k] / raw[k] ) ) : 1.3;
                        p += g * ue_s * kcal;
                    }
                    pt[k] = p;
                    h_jets[v] -> Fill( cent, p );
                }
                h_evt[v] -> Fill( cent );
                for ( int q = 0; q < k_nthr; ++q )
                {
                    int nq = 0;
                    for ( const auto & p : pt ) if ( p >= k_thr[q] ) ++nq;
                    h_nsum[v] -> Fill( cent, q, nq );
                    h_nsum2[v] -> Fill( cent, q, (double) nq * nq );
                    if ( nq == 0 ) h_nzero[v] -> Fill( cent, q );
                }
            }
        }
        f -> Close();
    }
    for ( int v = 0; v < k_nvar; ++v )
    {
        fout[v] -> cd();
        fout[v] -> Write();
        fout[v] -> Close();
        std::cout << "Wrote " << outpre << "_" << k_var[v] << ".root" << std::endl;
    }
    std::cout << "MB events read " << nread << ", selected " << nsel << " (" << files.size() << " files)" << std::endl;
    return 0;
}
#endif
