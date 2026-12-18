#ifndef _CENTCALIB_SKIM_C_
#define _CENTCALIB_SKIM_C_

// centcalib_skim.C (ppg14 lead 24, 2026-12-13). Skim for our own centrality calibration of the nine recovered runs
// (54677 ... 54798): one flat tree "C" per input list with what is needed to re-assign the class offline and to compare
// sum E_T and jet yields per class. Reading the analysis trees is I/O bound (~15 s per file on tg01), so they are read once.
// Values (in-situ divisor, |z| cut, jet pT range): configs/analysis.config.
// Selection: is_minbias, |z| < 60 cm, no untimed MBD tube (the analysis MB selection without the class cut).
// Branches:
//   run, z, q (MBD charge sum mbd_q_S + mbd_q_N of MbdOut: no per-tube cut, no vertex or run scale), cent (official class
//   1-100, -1 = none), bunch (bunch class), sumet (sumeT_corr cemc + ihcal + ohcal, tower sums of the tree),
//   pt1, pt2, dphi of the two leading good jets: rhonf collection (the nominal), EM-fraction JES / 0.935 (data in-situ
//   factor as divisor), pT >= 8 GeV, E > 0, unsub E > 0, eta acceptance of data_tree.C; bad = 1 if a good jet is
//   above the last reco bin edge (107.187 GeV); ngood = number of good jets (definitions of the run validation).
// Run: root -l -b -q 'centcalib_skim.C+("files.list","skim.root")'

#include <dijetana/DijetUtils.h>

#include <TFile.h>
#include <TTree.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

int centcalib_skim( const std::string & list = "files.list",
                       const std::string & outfile = "centcalib_skim.root" )
{
    std::ifstream in( list );
    if( !in )
    {
        std::cout << "centcalib_skim - cannot open " << list << std::endl;
        return 1;
    }
    auto accept_eta = []( float eta, float z )
    {
        const float R = 0.3;
        const float az[ 3 ] = { 130.23, 170.299, 301.683 };
        const float rr[ 3 ] = { 93.5, 127.503, 225.87 };
        float lo = -999;
        float hi = 999;
        for( int i = 0; i < 3; ++i )
        {
            lo = std::max( lo, std::asinh( ( -az[ i ] - z ) / rr[ i ] ) );
            hi = std::min( hi, std::asinh( ( az[ i ] - z ) / rr[ i ] ) );
        }
        return eta >= lo + R && eta <= hi - R;
    };
    const DijetUtils::AnalysisConfig config;   // configs/analysis.config
    const float k_max_abs_z = config.get( "MAX_ABS_ZVTX" );
    const DijetUtils::InsituCorrection insitu( config );   // divides the calibrated pT, data only (INSITU_SOURCE)
    const float k_jet_min = config.get( "CENTCALIB_MIN_JET_PT" );
    const float k_jet_max = config.get( "CENTCALIB_MAX_JET_PT" );

    TFile * fout = TFile::Open( outfile.c_str(), "RECREATE" );
    auto * tout = new TTree( "C", "C" );
    int o_run = 0;
    int o_cent = 0;
    int o_bunch = 0;
    int o_bad = 0;
    int o_ngood = 0;
    float o_z = 0;
    float o_q = 0;
    float o_sumet = 0;
    float o_pt1 = 0;
    float o_pt2 = 0;
    float o_dphi = 0;
    tout -> Branch( "run", &o_run, "run/I" );
    tout -> Branch( "z", &o_z, "z/F" );
    tout -> Branch( "q", &o_q, "q/F" );
    tout -> Branch( "cent", &o_cent, "cent/I" );
    tout -> Branch( "bunch", &o_bunch, "bunch/I" );
    tout -> Branch( "sumet", &o_sumet, "sumet/F" );
    tout -> Branch( "pt1", &o_pt1, "pt1/F" );
    tout -> Branch( "pt2", &o_pt2, "pt2/F" );
    tout -> Branch( "dphi", &o_dphi, "dphi/F" );
    tout -> Branch( "bad", &o_bad, "bad/I" );
    tout -> Branch( "ngood", &o_ngood, "ngood/I" );

    std::string fn;
    long nsel = 0;
    int nfile = 0;
    while( std::getline( in, fn ) )
    {
        if( fn.empty() ) { continue;
}
        TFile * f = TFile::Open( fn.c_str() );
        if( !f || f -> IsZombie() )
        {
            std::cout << "centcalib_skim - cannot open " << fn << std::endl;
            continue;
        }
        auto * t = dynamic_cast< TTree * >( f -> Get( "T" ) );
        if( !t ) { f -> Close(); continue; }
        int run = 0;
        int cent = 0;
        int is_mb = 0;
        int unt_s = 0;
        int unt_n = 0;
        int bunch = 0;
        float z = 0;
        float q_s = 0;
        float q_n = 0;
        float et_c = 0;
        float et_i = 0;
        float et_o = 0;
        std::vector< float > * pt = nullptr;
        std::vector< float > * eta = nullptr;
        std::vector< float > * phi = nullptr;
        std::vector< float > * e = nullptr;
        std::vector< float > * eu = nullptr;
        t -> SetBranchStatus( "*", false );
        auto on = [ & ]( const char * b, void * a ) { t -> SetBranchStatus( b, true ); t -> SetBranchAddress( b, a ); };
        on( "runnumber", &run ); on( "cent", &cent ); on( "is_minbias", &is_mb ); on( "zvrtx", &z ); on( "bunch_class", &bunch );
        on( "mbd_q_S", &q_s ); on( "mbd_q_N", &q_n ); on( "mbd_pmt_untimed_S", &unt_s ); on( "mbd_pmt_untimed_N", &unt_n );
        on( "sumeT_corr_cemc", &et_c ); on( "sumeT_corr_ihcal", &et_i ); on( "sumeT_corr_ohcal", &et_o );
        on( "rhonf_jet_calib_emfrac_pT", &pt ); on( "rhonf_jet_eta", &eta ); on( "rhonf_jet_phi", &phi );
        on( "rhonf_jet_E", &e ); on( "rhonf_jet_unsub_E", &eu );
        const long n = t -> GetEntries();
        for( long i = 0; i < n; i++ )
        {
            t -> GetEntry( i );
            if( !is_mb || std::fabs( z ) >= k_max_abs_z || unt_s + unt_n != 0 ) { continue;
}
            o_run = run; o_z = z; o_q = q_s + q_n; o_cent = cent; o_bunch = bunch; o_sumet = et_c + et_i + et_o;
            o_bad = 0; o_ngood = 0; o_pt1 = 0; o_pt2 = 0; o_dphi = 0;
            int i1 = -1;
            int i2 = -1;
            // cppcheck-suppress nullPointer ; pt is set by the branch address at GetEntry
            std::vector< float > pc( pt -> size() );   // pT after the in-situ correction
            for( size_t j = 0; j < pt -> size(); j++ ) { pc[ j ] = insitu.apply( pt -> at( j ) ); }
            for( size_t j = 0; j < pt -> size(); j++ )
            {
                const float p = pc[ j ];
                if( p < k_jet_min || e -> at( j ) <= 0 || eu -> at( j ) <= 0 || !accept_eta( eta -> at( j ), z ) ) { continue;
}
                if( p >= k_jet_max ) { o_bad = 1; continue; }
                o_ngood++;
                if( i1 < 0 || p > pc[ i1 ] ) { i2 = i1; i1 = j; }
                else if( i2 < 0 || p > pc[ i2 ] ) { i2 = j; }
            }
            if( i1 >= 0 ) { o_pt1 = pc[ i1 ];
}
            if( i2 >= 0 )
            {
                o_pt2 = pc[ i2 ];
                o_dphi = std::fabs( std::remainder( phi -> at( i1 ) - phi -> at( i2 ), 2 * M_PI ) );
            }
            tout -> Fill();
            nsel++;
        }
        f -> Close();
        nfile++;
    }
    fout -> cd();
    tout -> Write();
    fout -> Close();
    insitu.print_summary();
    std::cout << "centcalib_skim - " << nfile << " files, " << nsel << " events -> " << outfile << std::endl;
    return 0;
}

#endif
