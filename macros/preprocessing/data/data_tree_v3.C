// data_tree_v3.C (2026-12-21): data_tree_v2.C with one more argument, aajes_low, the treatment of the residual Au+Au JES c(class, pT0, f_EM)
// below 25 GeV (review item B11, cross check; data only): "frozen" = c at its 25 GeV value (the nominal, identical to data_tree_v2.C),
// "unity" = c = 1 below 25 GeV, "map" = the stored map down to 10 GeV (lower end of its fits), frozen at 10 GeV below.
// --- header of data_tree_v2.C follows ---
// data_tree_v2.C (2026-12-17): port of condor_aajes/macros/data_tree_aajes_v2.C, the macro that made the
// A2W_AAJES_IS data (desk03_aaJES_20261217/data_v2; 2026-12-17). Only the function name and the include guard are renamed. Jet pT =
// c(class, pT0, f_EM) x pT0 with pT0 = calibrated pT / in-situ (jes_insitu_v3.root fJES_pa_R03 = 0.9311, via configs/analysis.config);
// c = h_jes_corr_c<class> of output/calibrations/aa_residual_jes/aa_residual_jes_v1.root. Empty aajes_file: identical to data_tree.C.
// data_tree_aajes_v2.C (2026-12-17: copy of
// macros/preprocessing/data/data_tree.C (in-situ from configs/analysis.config, INSITU_SOURCE file: jes_insitu_v3.root fJES_pa_R03) with the Au+Au
// EM-fraction residual JES of l30_aa_jes_v1.C applied after the in-situ divisor: pT = c(class, pT0, f_EM) x pT0, pT0 = in-situ(calib);
// c bilinear in h_jes_corr_c<class>, frozen at its 25 GeV value below 25 GeV. Empty aajes_file: identical to that macro.
// --- header of that macro follows ---
// Data input tree of the unfolding, made from the analysis-tree segments of one run.
//
// Input:  list file with one analysis tree (AnaTreev3, tree T) per line.
// Output: one file per jet collection, <outprefix>_<collection>_emf_div.root, with
//           T         events with at least one accepted jet of pT >= 20 GeV; all jets of pT >= 5 GeV
//           h_mb_cent centrality of all minimum-bias events read (|z| <= 60 cm, class 0-99)
//
// Jet pT ("jet_pT") = c(class, pT0, f_EM) x pT0, pT0 = EM-fraction-calibrated pT / in-situ factor. The EM-fraction JES is applied
// when the analysis trees are made (<collection>_jet_calib_emfrac_pT); the in-situ factor (0.9311 for R = 0.3, read from
// jes_insitu_v3.root through configs/analysis.config) is a divisor, for data only. There is no other variant; "emf_div" stays in the file name because the stored
// files and everything downstream use it. "jet_raw_pT" is the subtracted, uncalibrated pT.
//
// Events: minimum bias, |z| <= 60 cm, centrality 0-99, at least one jet inside the z-dependent
// acceptance with E > 0, unsubtracted E > 0 and pT >= 20 GeV. Jets of pT >= 5 GeV are stored for
// any eta and E; jet_accept_eta flags the acceptance.
//
// sumeT = sumeT_corr_{cemc,ihcal,ohcal} of the tree (AnaUtils::calc_sumeT on the good towers),
// sumE_raw = sumE_{cemc,ihcal,ohcal} (plain sums of the good-tower energies).
//
// Centrality table (optional, centcalib_table.C): the runs listed in the table get their class
// from the calibration of the nearest neighbour run before the class selection, and the tree gets
// one more branch, cent_off, with the class stored in the analysis tree. Without a table there is
// no cent_off branch. The nominal data use the table for the nine late runs only.
//
// The analysis tree keeps a jet if one of its calibrated pT is >= 5 GeV, so the range
// 5.0-5.35 GeV of jet_pT is incomplete (EM-fraction pT of 4.675-5 GeV). The analysis starts at 7 GeV.
//
//   root -l -b -q 'data_tree.C+("segments.list","outprefix")'
#ifndef _DATA_TREE_V3_C_
#define _DATA_TREE_V3_C_

#include <dijetana/DijetUtils.h>

#include <TFile.h>
#include <TH2.h>
#include <TH1D.h>
#include <TSystem.h>
#include <TTree.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>
#include <vector>

void data_tree_v3( const std::string & list_file,
                const std::string & outprefix,
                const std::string & collections = "rhonf",
                const std::string & cent_table  = "",
                const std::string & aajes_file  = "",
                const std::string & aajes_low   = "frozen" )
{
    TH2 * h_aj[ 4 ] = { nullptr, nullptr, nullptr, nullptr };
    if ( !aajes_file.empty() )
    {
        TFile * fa = TFile::Open( aajes_file.c_str() );
        for ( int c = 0; c < 4; ++c )
        {
            auto * h = fa ? dynamic_cast< TH2 * >( fa -> Get( Form( "h_jes_corr_c%d", c ) ) ) : nullptr;
            if ( !h )
            {
                std::cout << "ERROR: no h_jes_corr_c" << c << " in " << aajes_file << std::endl;
                gSystem -> Exit( 3 );
            }
            h_aj[ c ] = static_cast< TH2 * >( h -> Clone( Form( "h_aj_%d", c ) ) );
            h_aj[ c ] -> SetDirectory( nullptr );
        }
        fa -> Close();
        std::cout << "Au+Au residual JES from " << aajes_file << " (below 25 GeV: " << aajes_low << ")" << std::endl;
    }
    if ( aajes_low != "frozen" && aajes_low != "unity" && aajes_low != "map" )
    {
        std::cout << "ERROR: aajes_low = " << aajes_low << " (frozen, unity or map)" << std::endl;
        gSystem -> Exit( 3 );
    }
    const double k_aajes_floor = ( aajes_low == "map" ? 10.0 : 25.0 );   // GeV; below it c is frozen
    const bool   k_aajes_unity = ( aajes_low == "unity" );               // c = 1 below 25 GeV
    auto aajes = [ & ]( int cent_pct, double pt, double emf ) -> double
    {
        if ( !h_aj[ 0 ] ) return 1.0;
        if ( k_aajes_unity && pt < 25.0 ) return 1.0;
        TH2 * h = h_aj[ cent_pct < 10 ? 0 : ( cent_pct < 30 ? 1 : ( cent_pct < 50 ? 2 : 3 ) ) ];
        const TAxis * ax = h -> GetXaxis(), * ay = h -> GetYaxis();
        const double x = std::min( std::max( pt, k_aajes_floor ), ax -> GetBinCenter( ax -> GetNbins() ) - 1e-6 );
        const double y = std::min( std::max( emf, ay -> GetBinCenter( 1 ) + 1e-6 ), ay -> GetBinCenter( ay -> GetNbins() ) - 1e-6 );
        return h -> Interpolate( x, y );
    };
    const DijetUtils::AnalysisConfig config;                                 // configs/analysis.config
    const DijetUtils::InsituCorrection insitu( config );                     // divides the calibrated pT, data only (INSITU_SOURCE)
    const float k_max_abs_z    = config.get( "MAX_ABS_ZVTX" );           // cm
    const float k_min_jet_pt   = config.get( "DATA_TREE_MIN_JET_PT" );   // GeV, jets stored
    const float k_min_event_pt = config.get( "DATA_TREE_MIN_EVENT_PT" ); // GeV, at least one accepted jet above it

    const std::vector< std::string > coll = DijetUtils::split( collections );
    const int n_coll = coll.size();

    DijetUtils::CentNeighbourTable cent_nn;
    const bool use_table = !cent_table.empty();
    if ( use_table && !cent_nn.load( cent_table ) )
    {
        gSystem -> Exit( 7 );
    }

    const std::vector< std::string > files = DijetUtils::read_list( list_file );
    if ( files.empty() )
    {
        std::cout << "ERROR: empty list " << list_file << std::endl;
        gSystem -> Exit( 2 );
    }

    // one output file, tree and counter per collection; the branch variables are shared
    std::vector< TFile * > fout( n_coll, nullptr );
    std::vector< TTree * > tout( n_coll, nullptr );
    std::vector< TH1D * > h_mb_cent( n_coll, nullptr );
    int o_cent { 0 };
    int o_cent_off { 0 };
    int o_bunch { 0 };
    int o_run { 0 };
    int o_evt { 0 };
    int o_untimed { 0 };
    int o_early { 0 };
    float o_z { 0 };
    float o_sumet { 0 };
    float o_sume_raw { 0 };
    float o_t0_corr { 0 };
    float o_q { 0 };
    std::vector< float > o_pt;
    std::vector< float > o_raw;
    std::vector< float > o_unsub;
    std::vector< float > o_e;
    std::vector< float > o_unsub_e;
    std::vector< float > o_eta;
    std::vector< float > o_phi;
    std::vector< int > o_accept;
    for ( int m = 0; m < n_coll; ++m )
    {
        fout[ m ] = TFile::Open( ( outprefix + "_" + coll[ m ] + "_emf_div.root" ).c_str(), "RECREATE" );
        if ( !fout[ m ] || fout[ m ] -> IsZombie() )
        {
            std::cout << "ERROR: cannot create output" << std::endl;
            gSystem -> Exit( 4 );
        }
        TTree * t = new TTree( "T", ( "unfolding input, " + coll[ m ] + " jets, jet_pT = emf_div" ).c_str() );
        t -> Branch( "cent", &o_cent, "cent/I" );
        if ( use_table )
        {
            t -> Branch( "cent_off", &o_cent_off, "cent_off/I" );
        }
        t -> Branch( "zvrtx", &o_z, "zvrtx/F" );
        t -> Branch( "sumeT", &o_sumet, "sumeT/F" );
        t -> Branch( "sumE_raw", &o_sume_raw, "sumE_raw/F" );
        t -> Branch( "bunch_class", &o_bunch, "bunch_class/I" );
        t -> Branch( "mbd_t0_corr", &o_t0_corr, "mbd_t0_corr/F" );
        t -> Branch( "runnumber", &o_run, "runnumber/I" );
        t -> Branch( "evtsequence", &o_evt, "evtsequence/I" );
        t -> Branch( "mbd_untimed", &o_untimed, "mbd_untimed/I" );
        t -> Branch( "mbd_early", &o_early, "mbd_early/I" );
        t -> Branch( "mbd_q", &o_q, "mbd_q/F" );
        t -> Branch( "jet_pT", &o_pt );
        t -> Branch( "jet_raw_pT", &o_raw );
        t -> Branch( "jet_unsub_pT", &o_unsub );
        t -> Branch( "jet_E", &o_e );
        t -> Branch( "jet_unsub_E", &o_unsub_e );
        t -> Branch( "jet_eta", &o_eta );
        t -> Branch( "jet_phi", &o_phi );
        t -> Branch( "jet_accept_eta", &o_accept );
        tout[ m ] = t;
        h_mb_cent[ m ] = new TH1D( "h_mb_cent", ";centrality;minimum-bias events read (|z| < 60 cm)", 100, 0, 100 );
    }

    long n_read = 0;
    long n_reassigned = 0;
    std::vector< long > n_kept( n_coll, 0 );
    int n_file = 0;
    for ( const auto & name : files )
    {
        TFile * f = TFile::Open( name.c_str() );
        if ( !f || f -> IsZombie() )
        {
            std::cout << "ERROR: cannot open " << name << std::endl;
            gSystem -> Exit( 5 );
        }
        auto * t = dynamic_cast< TTree * >( f -> Get( "T" ) );
        if ( !t )
        {
            std::cout << "ERROR: no tree in " << name << std::endl;
            gSystem -> Exit( 5 );
        }

        t -> SetBranchStatus( "*", false );
        auto enable = [ t ]( const std::string & branch, void * address )
        {
            if ( !t -> GetBranch( branch.c_str() ) )
            {
                std::cout << "ERROR: missing branch " << branch << std::endl;
                gSystem -> Exit( 6 );
            }
            t -> SetBranchStatus( branch.c_str(), true );
            t -> SetBranchAddress( branch.c_str(), address );
        };

        int cent { 0 };
        int bunch { 0 };
        int run { 0 };
        int evt { 0 };
        int is_minbias { 0 };
        int untimed[ 2 ] { 0, 0 };
        int early[ 2 ] { 0, 0 };
        float z { 0 };
        float q_north { 0 };
        float q_south { 0 };
        float t0_corr { 0 };
        float sumet[ 3 ] { 0, 0, 0 };
        float sume[ 3 ] { 0, 0, 0 };
        enable( "cent", &cent );
        enable( "bunch_class", &bunch );
        enable( "runnumber", &run );
        enable( "evtsequence", &evt );
        enable( "is_minbias", &is_minbias );
        enable( "zvrtx", &z );
        enable( "mbd_q_N", &q_north );
        enable( "mbd_q_S", &q_south );
        enable( "mbd_t0_corr", &t0_corr );
        enable( "mbd_pmt_untimed_S", &untimed[ 0 ] );
        enable( "mbd_pmt_untimed_N", &untimed[ 1 ] );
        enable( "mbd_pmt_early_S", &early[ 0 ] );
        enable( "mbd_pmt_early_N", &early[ 1 ] );
        enable( "sumeT_corr_cemc", &sumet[ 0 ] );
        enable( "sumeT_corr_ihcal", &sumet[ 1 ] );
        enable( "sumeT_corr_ohcal", &sumet[ 2 ] );
        enable( "sumE_cemc", &sume[ 0 ] );
        enable( "sumE_ihcal", &sume[ 1 ] );
        enable( "sumE_ohcal", &sume[ 2 ] );

        std::vector< std::vector< float > * > j_raw( n_coll, nullptr );
        std::vector< std::vector< float > * > j_eta( n_coll, nullptr );
        std::vector< std::vector< float > * > j_phi( n_coll, nullptr );
        std::vector< std::vector< float > * > j_e( n_coll, nullptr );
        std::vector< std::vector< float > * > j_unsub( n_coll, nullptr );
        std::vector< std::vector< float > * > j_unsub_e( n_coll, nullptr );
        std::vector< std::vector< float > * > j_calib( n_coll, nullptr );
        std::vector< std::vector< float > * > j_emf( n_coll, nullptr );
        for ( int m = 0; m < n_coll; ++m )
        {
            enable( coll[ m ] + "_jet_pT", &j_raw[ m ] );
            enable( coll[ m ] + "_jet_eta", &j_eta[ m ] );
            enable( coll[ m ] + "_jet_phi", &j_phi[ m ] );
            enable( coll[ m ] + "_jet_E", &j_e[ m ] );
            enable( coll[ m ] + "_jet_unsub_pT", &j_unsub[ m ] );
            enable( coll[ m ] + "_jet_unsub_E", &j_unsub_e[ m ] );
            enable( coll[ m ] + "_jet_calib_emfrac_pT", &j_calib[ m ] );
            if ( h_aj[ 0 ] ) enable( coll[ m ] + "_jet_emfrac", &j_emf[ m ] );
        }

        const long n_entries = t -> GetEntries();
        for ( long i = 0; i < n_entries; ++i )
        {
            t -> GetEntry( i );
            if ( !is_minbias || std::fabs( z ) > k_max_abs_z )
            {
                continue;
            }
            o_cent_off = cent;
            if ( use_table && cent_nn.has_run( run ) )
            {
                cent = cent_nn.cent_class( run, bunch, z, q_north + q_south );
                ++n_reassigned;
            }
            if ( cent < 0 || cent > 99 )
            {
                continue;
            }
            ++n_read;

            o_cent     = cent;
            o_z        = z;
            o_sumet    = sumet[ 0 ] + sumet[ 1 ] + sumet[ 2 ];
            o_sume_raw = sume[ 0 ] + sume[ 1 ] + sume[ 2 ];
            o_bunch    = bunch;
            o_t0_corr  = t0_corr;
            o_run      = run;
            o_evt      = evt;
            o_untimed  = untimed[ 0 ] + untimed[ 1 ];
            o_early    = early[ 0 ] + early[ 1 ];
            o_q        = q_north + q_south;

            for ( int m = 0; m < n_coll; ++m )
            {
                h_mb_cent[ m ] -> Fill( cent );
                o_pt.clear();
                o_raw.clear();
                o_unsub.clear();
                o_e.clear();
                o_unsub_e.clear();
                o_eta.clear();
                o_phi.clear();
                o_accept.clear();
                bool keep = false;
                for ( size_t j = 0; j < j_raw[ m ] -> size(); ++j )
                {
                    const float calib = j_calib[ m ] -> at( j );
                    if ( !std::isfinite( calib ) || calib <= 0 )
                    {
                        continue;
                    }
                    const float pt0 = insitu.apply( calib );
                    const float pt  = h_aj[ 0 ] ? pt0 * aajes( cent, pt0, j_emf[ m ] -> at( j ) ) : pt0;
                    if ( pt < k_min_jet_pt )
                    {
                        continue;
                    }
                    const int accept = DijetUtils::accept_jet_eta( j_eta[ m ] -> at( j ), z ) ? 1 : 0;
                    if ( accept && j_e[ m ] -> at( j ) > 0 && j_unsub_e[ m ] -> at( j ) > 0 && pt >= k_min_event_pt )
                    {
                        keep = true;
                    }
                    o_pt.push_back( pt );
                    o_raw.push_back( j_raw[ m ] -> at( j ) );
                    o_unsub.push_back( j_unsub[ m ] -> at( j ) );
                    o_e.push_back( j_e[ m ] -> at( j ) );
                    o_unsub_e.push_back( j_unsub_e[ m ] -> at( j ) );
                    o_eta.push_back( j_eta[ m ] -> at( j ) );
                    o_phi.push_back( j_phi[ m ] -> at( j ) );
                    o_accept.push_back( accept );
                }
                if ( keep )
                {
                    tout[ m ] -> Fill();
                    ++n_kept[ m ];
                }
            }
        }
        f -> Close();
        delete f;
        ++n_file;
        if ( n_file % 20 == 0 )
        {
            std::cout << "  " << n_file << " / " << files.size() << " files, " << n_read << " MB events" << std::endl;
        }
    }

    for ( int m = 0; m < n_coll; ++m )
    {
        fout[ m ] -> cd();
        tout[ m ] -> Write();
        h_mb_cent[ m ] -> Write();
        fout[ m ] -> Close();
        delete fout[ m ];
    }

    insitu.print_summary();
    std::cout << "done: " << n_file << " files, " << n_read << " MB events; kept";
    for ( int m = 0; m < n_coll; ++m )
    {
        std::cout << " " << n_kept[ m ] << " (" << coll[ m ] << " emf_div)";
    }
    std::cout << std::endl;
    if ( use_table )
    {
        std::cout << "centrality re-assigned for " << n_reassigned << " MB events (|z| < 60 cm, before the class selection)" << std::endl;
    }
}

#endif
