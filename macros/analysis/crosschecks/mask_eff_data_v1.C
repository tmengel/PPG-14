#ifndef _MASK_EFF_DATA_V1_C_
#define _MASK_EFF_DATA_V1_C_
// mask_eff_data_v1.C (2026-12-28): data side of the sub-leading ("masking") efficiency study (slides/.../final_v2/mask_eff_v1).
// Repeats the event and jet selection of the data stage of makeUnfoldingHists_v3.C (|z| <= vtx cut, untimed veto, all bunch
// classes, class cut cent < lo || >= hi -> skip, jets pT >= reco min, E >= 0, unsubtracted E >= 0, jet_accept_eta == 1, an accepted
// jet at or above the maximum reco bin marks the event bad, leading >= reco leading cut, at least two accepted jets) and fills:
//   h_dnev_c<c>                       events per leading row (reco bin of the leading jet)
//   h_doth_c<c>_w<w>                  other accepted jets (not the leading) per event: pT (8-50 GeV, 0.5 GeV) x region of |dphi| to the
//                                     leading jet (0: < pi/3, 1: pi/3 - 2pi/3, 2: > 2pi/3); w0 = leading 25-30 GeV, w1 = 30-43.2 GeV
//   h_dcent_c<c>_w<w>                 centrality [%] of those events
//   h_dpair_cent_c<c>                 centrality x reco cell (i * nbins + j) of the exclusive window pairs (dphi >= window cut,
//                                     pT2 >= reco sub-leading cut), for the activity (Jensen) average of the per-percentile efficiency
// Inputs : list of unfold_input chunk files (tree T), analysis config (binning_AA.config of the chain). Output: one ROOT file.
//   root -l -b -q 'mask_eff_data_v1.C+("chunks.list","binning_AA.config","mask_eff_data.root")'

#include <dijetana/read_binning.h>

#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TMath.h>
#include <TTree.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

int mask_eff_data_v1( const std::string & listfile = "chunks.list",
                      const std::string & config   = "binning_AA.config",
                      const std::string & outfile  = "mask_eff_data.root",
                      const long          maxev    = -1 )
{
    read_binning rb( config.c_str() );
    const int nbins = rb.get_nbins();
    float ipt_bins[ 64 ];
    rb.get_pt_bins( ipt_bins );
    const int ncls = rb.get_number_centrality_bins();
    float cedge[ 16 ];
    rb.get_centrality_bins( cedge );
    const float reco_lead = rb.get_reco_leading_cut(), reco_sub = rb.get_reco_subleading_cut(), reco_min = rb.get_reco_pt_min_cut();
    const int max_reco_bin = rb.get_maximum_reco_bin(), lead_bin0 = rb.get_reco_leading_bin();
    const double vtx_cut = rb.get_vtx_cut(), dphicut = rb.get_dphicut();
    std::cout << "data cuts: |z| <= " << vtx_cut << ", untimed veto, jets >= " << reco_min << ", leading >= " << reco_lead << ", sub-leading >= " << reco_sub
              << ", bad above " << ipt_bins[ max_reco_bin ] << ", window " << dphicut << ", classes " << ncls << std::endl;

    std::vector< std::string > files;
    {
        std::ifstream in( listfile );
        std::string l;
        while ( std::getline( in, l ) ) if ( !l.empty() ) files.push_back( l );
    }
    if ( files.empty() )
    {
        std::cout << "ERROR: no files in " << listfile << std::endl;
        return 1;
    }

    TFile * fout = TFile::Open( outfile.c_str(), "RECREATE" );
    if ( !fout || fout -> IsZombie() )
    {
        std::cout << "ERROR: cannot create " << outfile << std::endl;
        return 1;
    }
    const int ncell = nbins * nbins;
    std::vector< TH1D * > h_nev( ncls );
    std::vector< TH2D * > h_pc( ncls );
    std::vector< std::vector< TH2D * > > h_oth( ncls, std::vector< TH2D * >( 2 ) );
    std::vector< std::vector< TH1D * > > h_cent( ncls, std::vector< TH1D * >( 2 ) );
    for ( int c = 0; c < ncls; ++c )
    {
        h_nev[ c ] = new TH1D( Form( "h_dnev_c%d", c ), ";leading reco bin;events", nbins, 0, nbins );
        h_pc[ c ] = new TH2D( Form( "h_dpair_cent_c%d", c ), ";centrality [%];reco cell", 100, 0, 100, ncell, 0, ncell );
        for ( int w = 0; w < 2; ++w )
        {
            h_oth[ c ][ w ] = new TH2D( Form( "h_doth_c%d_w%d", c, w ), ";p_{T} [GeV];region", 84, 8, 50, 3, 0, 3 );
            h_cent[ c ][ w ] = new TH1D( Form( "h_dcent_c%d_w%d", c, w ), ";centrality [%];events", 100, 0, 100 );
        }
    }

    auto ptbin = [ & ]( float pt ) { for ( int ib = 0; ib < nbins; ++ib ) if ( pt >= ipt_bins[ ib ] && pt < ipt_bins[ ib + 1 ] ) return ib; return nbins; };
    auto dphi_of = []( float a, float b ) { double d = std::fabs( a - b ); if ( d > TMath::Pi() ) d = 2 * TMath::Pi() - d; return d; };

    long nread = 0, nsel = 0;
    for ( const auto & fn : files )
    {
        auto * f = TFile::Open( fn.c_str() );
        if ( !f || f -> IsZombie() )
        {
            std::cout << "ERROR: cannot open " << fn << std::endl;
            return 1;
        }
        auto * t = (TTree *) f -> Get( "T" );
        if ( !t )
        {
            std::cout << "ERROR: no tree T in " << fn << std::endl;
            return 1;
        }
        t -> SetBranchStatus( "*", 0 );
        int cent = -1, untimed = 0;
        float zvrtx = 0;
        std::vector< float > *jpt = nullptr, *jE = nullptr, *juE = nullptr, *jphi = nullptr;
        std::vector< int > * jacc = nullptr;
        auto on = [ t ]( const char * n, void * a ) { t -> SetBranchStatus( n, 1 ); t -> SetBranchAddress( n, a ); };
        on( "cent", &cent ); on( "zvrtx", &zvrtx ); on( "mbd_untimed", &untimed );
        on( "jet_pT", &jpt ); on( "jet_E", &jE ); on( "jet_unsub_E", &juE ); on( "jet_phi", &jphi ); on( "jet_accept_eta", &jacc );
        const long n = t -> GetEntries();
        for ( long ie = 0; ie < n; ++ie )
        {
            if ( maxev > 0 && nread >= maxev ) break;
            t -> GetEntry( ie );
            ++nread;
            if ( std::fabs( zvrtx ) > vtx_cut || untimed > 0 ) continue;
            int c = -1;
            for ( int k = 0; k < ncls; ++k ) if ( cent >= cedge[ k ] && cent < cedge[ k + 1 ] ) c = k;
            if ( c < 0 ) continue;
            std::vector< int > good;
            bool bad = false;
            for ( int k = 0; k < (int) jpt -> size(); ++k )
            {
                if ( jpt -> at( k ) < reco_min || jE -> at( k ) < 0 || juE -> at( k ) < 0 || jacc -> at( k ) != 1 ) continue;
                if ( jpt -> at( k ) >= ipt_bins[ max_reco_bin ] ) { bad = true; continue; }
                good.push_back( k );
            }
            if ( bad || good.size() < 2 ) continue;
            std::sort( good.begin(), good.end(), [ & ]( int a, int b ) { return jpt -> at( a ) > jpt -> at( b ); } );
            const int l1 = good[ 0 ], l2 = good[ 1 ];
            if ( jpt -> at( l1 ) < reco_lead ) continue;
            const int i = ptbin( jpt -> at( l1 ) );
            if ( i < lead_bin0 || i >= max_reco_bin ) continue;
            ++nsel;
            h_nev[ c ] -> Fill( i + 0.5 );
            const int w = jpt -> at( l1 ) < ipt_bins[ lead_bin0 + 1 ] ? 0 : ( jpt -> at( l1 ) < 43.2 ? 1 : -1 );
            if ( w >= 0 )
            {
                h_cent[ c ][ w ] -> Fill( cent + 0.5 );
                for ( size_t q = 1; q < good.size(); ++q )
                {
                    const int k = good[ q ];
                    const double d1 = dphi_of( jphi -> at( k ), jphi -> at( l1 ) );
                    const int reg = d1 < TMath::Pi() / 3 ? 0 : ( d1 < 2 * TMath::Pi() / 3 ? 1 : 2 );
                    h_oth[ c ][ w ] -> Fill( std::min( 49.9f, jpt -> at( k ) ), reg + 0.5 );
                }
            }
            if ( jpt -> at( l2 ) >= reco_sub && dphi_of( jphi -> at( l1 ), jphi -> at( l2 ) ) >= dphicut )
                h_pc[ c ] -> Fill( cent + 0.5, i * nbins + ptbin( jpt -> at( l2 ) ) + 0.5 );
        }
        f -> Close();
        if ( maxev > 0 && nread >= maxev ) break;
    }
    std::cout << "events read " << nread << ", selected " << nsel << " (" << files.size() << " files)" << std::endl;
    fout -> cd();
    fout -> Write();
    fout -> Close();
    std::cout << "Wrote " << outfile << std::endl;
    return 0;
}
#endif
