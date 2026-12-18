// Dijet candidates and calibrated inclusive-jet histograms from the analysis-tree segments of one run.
// Input of the sub-leading jet efficiency (subleading_eff.C) and of the combinatoric studies.
//
// Input:  list file with one analysis tree (AnaTreev3, tree T) per line, or one .root file.
// Output: <outprefix>_emf_div.root with
//           tn_dijet_<collection>   pt1:pt2:dphi:deta:eta1:eta2:pt1raw:pt2raw:ue1:ue2:njets:cent:z:bunch:
//                                   t0corr:run:evtseq:nunt:nearly:qunt:mbdq
//           h_badcal_<collection>   raw pT of accepted jets without a valid calibrated pT
//           h_caljets_<collection>_b<bunch>_f<flag>   (centrality, pT) of the accepted jets
//           h_calevt_b<bunch>_f<flag>                 centrality of the minimum-bias events
//         flag = 1 if at least one hit MBD tube has charge and no TDC (south or north).
//
// Jet pT = EM-fraction-calibrated pT / 0.935 (in-situ factor, a divisor, data only), as in
// data_tree.C. "emf_div" stays in the file name because the stored files use it.
//
// Events: minimum bias, |z| <= 60 cm, centrality 0-99, bunch class 0-2.
// Jets:   E >= 0, unsubtracted E >= 0, inside the z-dependent acceptance, pT >= 7 GeV.
// An event is written if the leading jet has pT >= 20 GeV and a second jet exists (any delta-phi).
//
// Centrality table (optional, centcalib_table.C): the runs listed in the table get their class
// from the calibration of the nearest neighbour run, before the class and bunch selection.
//
//   root -l -b -q 'dijet_ntuple.C+("segments.list","outprefix")'
#ifndef _DIJET_NTUPLE_C_
#define _DIJET_NTUPLE_C_

#include <dijetana/DijetUtils.h>

#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TNtuple.h>
#include <TSystem.h>
#include <TTree.h>

#include <cmath>
#include <iostream>
#include <string>
#include <vector>

void dijet_ntuple( const std::string & infiles,
                   const std::string & outprefix,
                   const std::string & collection = "rhonf",
                   const std::string & cent_table = "" )
{
    const DijetUtils::AnalysisConfig config;                               // configs/analysis.config
    const DijetUtils::InsituCorrection insitu( config );                   // divides the calibrated pT, data only (INSITU_SOURCE)
    const float k_max_abs_z   = config.get( "MAX_ABS_ZVTX" );          // cm
    const float k_min_jet_pt  = config.get( "NTUPLE_MIN_JET_PT" );     // GeV, jets entering the pair search
    const float k_min_lead_pt = config.get( "NTUPLE_MIN_LEAD_PT" );    // GeV
    const int k_n_bunch       = 3;      // bunch classes: main, +5 ns, -5 ns
    const int k_n_flag        = 2;      // without / with an untimed MBD tube

    DijetUtils::CentNeighbourTable cent_nn;
    const bool use_table = !cent_table.empty();
    if ( use_table && !cent_nn.load( cent_table ) )
    {
        gSystem -> Exit( 7 );
    }

    const std::vector< std::string > files = DijetUtils::read_list( infiles );
    if ( files.empty() )
    {
        std::cout << "ERROR: no input in " << infiles << std::endl;
        gSystem -> Exit( 2 );
    }

    TFile * fout = TFile::Open( ( outprefix + "_emf_div.root" ).c_str(), "RECREATE" );
    if ( !fout || fout -> IsZombie() )
    {
        std::cout << "ERROR: cannot create output" << std::endl;
        gSystem -> Exit( 4 );
    }
    const char * c = collection.c_str();
    auto * tn_dijet = new TNtuple( Form( "tn_dijet_%s", c ), "calibrated dijet candidates, emf_div",
                                   "pt1:pt2:dphi:deta:eta1:eta2:pt1raw:pt2raw:ue1:ue2:njets:cent:z:bunch:t0corr:run:evtseq:nunt:nearly:qunt:mbdq" );
    auto * h_badcal = new TH1D( Form( "h_badcal_%s", c ), ";raw jet p_{T} [GeV];accepted jets with non-finite or non-positive calibrated p_{T}", 100, 0, 100 );
    std::vector< TH2D * > h_caljets;  // index bunch * k_n_flag + flag
    std::vector< TH1D * > h_calevt;
    for ( int b = 0; b < k_n_bunch; ++b )
    {
        for ( int fl = 0; fl < k_n_flag; ++fl )
        {
            h_caljets.push_back( new TH2D( Form( "h_caljets_%s_b%d_f%d", c, b, fl ), ";centrality;calibrated jet p_{T} [GeV]", 100, 0, 100, 200, 0, 100 ) );
            h_calevt.push_back( new TH1D( Form( "h_calevt_b%d_f%d", b, fl ), ";centrality;MB events", 100, 0, 100 ) );
        }
    }

    long n_file = 0;
    long n_events = 0;
    long n_reassigned = 0;
    for ( const auto & name : files )
    {
        TFile * f = TFile::Open( name.c_str() );
        if ( !f || f -> IsZombie() )
        {
            std::cout << "ERROR: cannot open " << name << std::endl;
            gSystem -> Exit( 2 );
        }
        auto * t = dynamic_cast< TTree * >( f -> Get( "T" ) );
        if ( !t )
        {
            std::cout << "ERROR: no tree T in " << name << std::endl;
            gSystem -> Exit( 2 );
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
        int evtseq { 0 };
        int is_minbias { 0 };
        int untimed[ 2 ] { 0, 0 };
        int early[ 2 ] { 0, 0 };
        float zvrtx { 0 };
        float q_north { 0 };
        float q_south { 0 };
        float t0_corr { 0 };
        float q_untimed[ 2 ] { 0, 0 };
        std::vector< float > * j_raw { nullptr };
        std::vector< float > * j_eta { nullptr };
        std::vector< float > * j_phi { nullptr };
        std::vector< float > * j_e { nullptr };
        std::vector< float > * j_unsub { nullptr };
        std::vector< float > * j_unsub_e { nullptr };
        std::vector< float > * j_calib { nullptr };
        enable( "cent", &cent );
        enable( "bunch_class", &bunch );
        enable( "runnumber", &run );
        enable( "evtsequence", &evtseq );
        enable( "is_minbias", &is_minbias );
        enable( "zvrtx", &zvrtx );
        enable( "mbd_q_N", &q_north );
        enable( "mbd_q_S", &q_south );
        enable( "mbd_t0_corr", &t0_corr );
        enable( "mbd_pmt_untimed_S", &untimed[ 0 ] );
        enable( "mbd_pmt_untimed_N", &untimed[ 1 ] );
        enable( "mbd_pmt_early_S", &early[ 0 ] );
        enable( "mbd_pmt_early_N", &early[ 1 ] );
        enable( "mbd_pmt_q_untimed_S", &q_untimed[ 0 ] );
        enable( "mbd_pmt_q_untimed_N", &q_untimed[ 1 ] );
        enable( collection + "_jet_pT", &j_raw );
        enable( collection + "_jet_eta", &j_eta );
        enable( collection + "_jet_phi", &j_phi );
        enable( collection + "_jet_E", &j_e );
        enable( collection + "_jet_unsub_pT", &j_unsub );
        enable( collection + "_jet_unsub_E", &j_unsub_e );
        enable( collection + "_jet_calib_emfrac_pT", &j_calib );

        const long n_entries = t -> GetEntries();
        for ( long i = 0; i < n_entries; ++i )
        {
            t -> GetEntry( i );
            if ( !is_minbias || std::fabs( zvrtx ) > k_max_abs_z )
            {
                continue;
            }
            if ( use_table && cent_nn.has_run( run ) )
            {
                cent = cent_nn.cent_class( run, bunch, zvrtx, q_north + q_south );
                ++n_reassigned;
            }
            if ( cent < 0 || cent > 99 || bunch < 0 || bunch >= k_n_bunch )
            {
                continue;
            }
            ++n_events;
            const int n_untimed = untimed[ 0 ] + untimed[ 1 ];
            const int index = bunch * k_n_flag + ( n_untimed > 0 ? 1 : 0 );
            h_calevt[ index ] -> Fill( cent );

            // leading and sub-leading accepted jet by calibrated pT
            int i1 = -1;
            int i2 = -1;
            int n_jets = 0;
            float p1 = 0;
            float p2 = 0;
            for ( size_t j = 0; j < j_raw -> size(); ++j )
            {
                if ( j_e -> at( j ) < 0 || j_unsub_e -> at( j ) < 0 || !DijetUtils::accept_jet_eta( j_eta -> at( j ), zvrtx ) )
                {
                    continue;
                }
                const float calib = j_calib -> at( j );
                if ( !std::isfinite( calib ) || calib <= 0 )
                {
                    h_badcal -> Fill( j_raw -> at( j ) );
                    continue;
                }
                const float pt = insitu.apply( calib );
                h_caljets[ index ] -> Fill( cent, pt );
                if ( pt < k_min_jet_pt )
                {
                    continue;
                }
                ++n_jets;
                if ( pt > p1 )
                {
                    p2 = p1;
                    i2 = i1;
                    p1 = pt;
                    i1 = j;
                }
                else if ( pt > p2 )
                {
                    p2 = pt;
                    i2 = j;
                }
            }
            if ( i1 < 0 || i2 < 0 || p1 < k_min_lead_pt )
            {
                continue;
            }

            float dphi = std::fabs( j_phi -> at( i1 ) - j_phi -> at( i2 ) );
            if ( dphi > M_PI )
            {
                dphi = 2 * M_PI - dphi;
            }
            const float row[ 21 ] = {
                p1, p2, dphi,
                std::fabs( j_eta -> at( i1 ) - j_eta -> at( i2 ) ),
                j_eta -> at( i1 ), j_eta -> at( i2 ),
                j_raw -> at( i1 ), j_raw -> at( i2 ),
                j_unsub -> at( i1 ) - j_raw -> at( i1 ), j_unsub -> at( i2 ) - j_raw -> at( i2 ),
                static_cast< float >( n_jets ), static_cast< float >( cent ), zvrtx, static_cast< float >( bunch ), t0_corr,
                static_cast< float >( run ), static_cast< float >( evtseq ),
                static_cast< float >( n_untimed ), static_cast< float >( early[ 0 ] + early[ 1 ] ),
                q_untimed[ 0 ] + q_untimed[ 1 ], q_north + q_south
            };
            tn_dijet -> Fill( row );
        }
        f -> Close();
        delete f;
        ++n_file;
    }

    fout -> cd();
    fout -> Write();
    fout -> Close();
    delete fout;

    insitu.print_summary();
    std::cout << infiles << ": " << n_file << " files, " << n_events << " minimum-bias events" << std::endl;
    if ( use_table )
    {
        std::cout << "centrality re-assigned for " << n_reassigned << " MB events (|z| < 60 cm, before the class and bunch selection)" << std::endl;
    }
}

#endif
