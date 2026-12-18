// emf_response_maps_v1.C (full-analysis, 2026-12-17, ppg14 worker w1): verbatim port of desks/work-sphnxuser03/local_tests/l28_emf_maps_v1.C
// (only the function name and the include guard renamed). Response maps of the A2w simulation per class, truth-pT bin and reco EM fraction;
// input of aa_residual_jes_v1.C. Batch: not ported; desk03 ran it with condor_prior/emfmap.job (emfmap_job.sh, one sample part per job) and
// merged the parts; the merged maps are stored as output/calibrations/aa_residual_jes/emf_response_maps_merged_v1.root. Original header follows.
// l28_emf_maps_v1.C (desk work-sphnxuser03, 2026-12-17; Tanner: "Do (a) and (b). We also have jet30 samples too"): l27 with a prefix argument
// (embed_v3 or mdc2_v4 skims) and, for (b), the reco EM fraction of the matched jets per RECO calibrated-pT bin (h_emf_reco_c<c>_p<p>, same pT
// bins), plus R vs truth pT per EM-fraction bin for the numerical inversion of (a) (h_R_c<c>_p<p>_all, as l27). Matched truth jets only (no fakes).
// Base: l27_qg_response_v1.C (desk work-sphnxuser03, 2026-12-17; Tanner: "Please also look at the jet response for q and g tagged jets in the
// simulation. Do we have the MC stats to derive an Au+Au emfrac dependent JES calibration and JER directly?"): jet response of the embedding
// (A2w: embed_v002_unscaled skims) per centrality class, truth pT bin, flavour (truth_jet_flavor: 1-6 quark, 21 gluon) and reco EM fraction.
// Truth jets |eta| < 0.7 with truth pT in [ptlo, pthi) (the range this pT-hat sample covers), matched to the closest reco jet (rhonf, E > 0,
// unsub E > 0) within dR < 0.225; response R = calibrated pT (rhonf_jet_calib_emfrac_pT, unsmeared) / truth pT. Output: h_R_c<c>_p<p>_<flav>
// (TH2D: reco EM fraction 12 bins -0.1-1.1 x R 150 bins 0-3; flav q, g, all), h_ntruth_c<c>_<flav> (truth pT, all truth jets: efficiency),
// raw (unweighted) counts: the MC statistics.
#ifndef _EMF_RESPONSE_MAPS_V1_C_
#define _EMF_RESPONSE_MAPS_V1_C_
#include <TChain.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TMath.h>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <string>
#include <vector>
int emf_response_maps_v1( const char * listfile, const char * outfile, double ptlo, double pthi )
{
    const int ce[ 5 ] = { 0, 10, 30, 50, 90 };
    const int NP = 9; const double pe[ NP + 1 ] = { 10, 12.5, 15, 20, 25, 30, 36, 43.2, 52, 70 };
    const char * fl[ 3 ] = { "q", "g", "all" };
    TChain t( "T" ); { std::ifstream in( listfile ); std::string l; while( std::getline( in, l ) ) if( !l.empty() ) t.Add( l.c_str() ); }
    int cent; float z; std::vector< float > * tpt = nullptr, * teta = nullptr, * tphi = nullptr, * rpt = nullptr, * reta = nullptr, * rphi = nullptr, * re = nullptr, * rue = nullptr, * ref = nullptr;
    std::vector< int > * tfl = nullptr;
    t.SetBranchStatus( "*", 0 );
    for( auto n : { "cent", "zvrtx", "truth_jet_pT", "truth_jet_eta", "truth_jet_phi", "truth_jet_flavor", "rhonf_jet_calib_emfrac_pT", "rhonf_jet_eta", "rhonf_jet_phi", "rhonf_jet_E", "rhonf_jet_unsub_E", "rhonf_jet_emfrac" } ) t.SetBranchStatus( n, 1 );
    t.SetBranchAddress( "cent", &cent ); t.SetBranchAddress( "zvrtx", &z ); t.SetBranchAddress( "truth_jet_pT", &tpt ); t.SetBranchAddress( "truth_jet_eta", &teta ); t.SetBranchAddress( "truth_jet_phi", &tphi );
    t.SetBranchAddress( "truth_jet_flavor", &tfl ); t.SetBranchAddress( "rhonf_jet_calib_emfrac_pT", &rpt ); t.SetBranchAddress( "rhonf_jet_eta", &reta ); t.SetBranchAddress( "rhonf_jet_phi", &rphi );
    t.SetBranchAddress( "rhonf_jet_E", &re ); t.SetBranchAddress( "rhonf_jet_unsub_E", &rue ); t.SetBranchAddress( "rhonf_jet_emfrac", &ref );
    TFile fo( outfile, "RECREATE" );
    std::vector< TH2D * > H( 4 * NP * 3 ); std::vector< TH1D * > NT( 4 * 3 ), HE( 4 * NP );
    for( int c = 0; c < 4; ++c ) for( int p = 0; p < NP; ++p ) HE[ c * NP + p ] = new TH1D( Form( "h_emf_reco_c%d_p%d", c, p ), Form( "reco %g-%g GeV;reco EM fraction;matched jets", pe[ p ], pe[ p + 1 ] ), 24, -0.1, 1.1 );
    for( int c = 0; c < 4; ++c ) for( int f = 0; f < 3; ++f )
    {
        NT[ c * 3 + f ] = new TH1D( Form( "h_ntruth_c%d_%s", c, fl[ f ] ), ";truth p_{T} [GeV];truth jets", NP, pe );
        for( int p = 0; p < NP; ++p ) H[ ( c * NP + p ) * 3 + f ] = new TH2D( Form( "h_R_c%d_p%d_%s", c, p, fl[ f ] ), Form( "%g-%g GeV;reco EM fraction;p_{T}^{calib} / p_{T}^{truth}", pe[ p ], pe[ p + 1 ] ), 12, -0.1, 1.1, 150, 0, 3 );
    }
    const long n = t.GetEntries();
    for( long i = 0; i < n; ++i )
    {
        t.GetEntry( i ); if( std::fabs( z ) > 60 ) continue; int c = -1; for( int q = 0; q < 4; ++q ) if( cent >= ce[ q ] && cent < ce[ q + 1 ] ) c = q; if( c < 0 ) continue;
        for( size_t k = 0; k < tpt -> size(); ++k )
        {
            const double pt = tpt -> at( k ); if( pt < ptlo || pt >= pthi || std::fabs( teta -> at( k ) ) > 0.7 ) continue;
            int p = -1; for( int q = 0; q < NP; ++q ) if( pt >= pe[ q ] && pt < pe[ q + 1 ] ) p = q; if( p < 0 ) continue;
            const int af = std::abs( tfl -> at( k ) ); const int f = ( af >= 1 && af <= 6 ) ? 0 : ( af == 21 ? 1 : -1 );
            NT[ c * 3 + 2 ] -> Fill( pt ); if( f >= 0 ) NT[ c * 3 + f ] -> Fill( pt );
            int best = -1; double bdr = 0.225;
            for( size_t j = 0; j < rpt -> size(); ++j )
            {
                if( re -> at( j ) < 0 || rue -> at( j ) < 0 ) continue;
                double dphi = std::fabs( rphi -> at( j ) - tphi -> at( k ) ); if( dphi > TMath::Pi() ) dphi = 2 * TMath::Pi() - dphi;
                const double dr = std::hypot( reta -> at( j ) - teta -> at( k ), dphi ); if( dr < bdr ) { bdr = dr; best = j; }
            }
            if( best < 0 ) continue;
            const double R = rpt -> at( best ) / pt, e = ref -> at( best );
            H[ ( c * NP + p ) * 3 + 2 ] -> Fill( e, R ); if( f >= 0 ) H[ ( c * NP + p ) * 3 + f ] -> Fill( e, R );
            int pr = -1; for( int q = 0; q < NP; ++q ) if( rpt -> at( best ) >= pe[ q ] && rpt -> at( best ) < pe[ q + 1 ] ) pr = q; if( pr >= 0 ) HE[ c * NP + pr ] -> Fill( e );
        }
    }
    fo.Write(); fo.Close();
    printf( "l28_emf_maps_v1: %ld events, truth pT %g-%g GeV; wrote %s\n", n, ptlo, pthi, outfile );
    return 0;
}
#endif
