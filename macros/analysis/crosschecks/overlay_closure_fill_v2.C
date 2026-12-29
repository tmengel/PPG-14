#ifndef _OVERLAY_CLOSURE_FILL_V2_C_
#define _OVERLAY_CLOSURE_FILL_V2_C_
// overlay_closure_fill_v2.C (2026-12-29): v1 with TWO scale constants: <scale> for reco jets matched to a PYTHIA truth jet (1.37 puts them at the
// truth scale, raw / truth = 0.73) and <scale_bkg> (new last argument; < 0 = the same as <scale>, v1 exactly) for the unmatched jets of the
// minimum-bias data event, which in the analysis carry the data calibration including the in-situ factor (raw x about 1.55). The truth
// matching is therefore done before the jets are ranked; ranking, thresholds and pT bins use the scaled pT of each jet.
// Header of v1 (2026-12-23): fill step of the closure test of the combinatoric subtraction on PYTHIA jets embedded into
// minimum-bias Au+Au DATA events (the overlay trees of the PPG-04 production, /sphenix/tg/tg01/jets/tmengel/ppg04/auau/overlay_v001/trees,
// read only). The background of these events is real: flow modulation, fluctuations and uncorrelated jets of data.
// Jets: anti-kT R = 0.3, rho subtraction without flow (jet_rhonf_r03_*), at the UNCALIBRATED scale; the trees carry no EM-fraction
// calibration. The reco pT is multiplied by one constant <scale> (argument, from the matched response of the overlay itself) so that
// the pT bins of the analysis (7 x 1.19951^i GeV) can be used; this is an approximation of the calibration, stated with the results.
// Selection as the data chain: is_minbias, |z| < 60 cm, jets with E > 0 inside the vertex-dependent acceptance (AnaUtils::accept_jet_eta
// copied below), scaled pT >= 7 GeV; an event with an accepted jet above the last bin is dropped. Exclusive pair = the two hardest
// accepted jets; eta-gap inclusive pairs = the leading jet with every other accepted jet at |Delta eta| > 0.8.
// Truth: the PYTHIA truth jets (jet_truth_r03_*); reco jets are matched one to one, greedy in truth pT, Delta R < 0.225.
// Categories of the exclusive pairs (delta phi, 32 bins over 0-pi, per class c and bin (i, j)):
//   h_ex_all   every pair                       h_gap_all  eta-gap inclusive pairs of every leading jet
//   h_ex_L     leading jet truth matched        h_gap_L    eta-gap inclusive pairs of a matched leading jet
//   h_ex_LMM   both jets truth matched (the reference "MM" of the closure)
// The test is made for a matched leading jet (L): the leading jets of the data events themselves, with the weight of a low pT-hat
// sample, are an artifact of the overlay and not a part of the signal sample.
// Events are filled with weight 1; the sample weight (cross section / events, truth-leading window) is applied by the analysis macro:
// h_nevt counts the processed entries, and an event enters only if its truth leading pT is inside [<tlo>, <thi>).
// Inputs : <filelist> text file of overlay trees of ONE sample; <tlo>, <thi> truth-leading window of the sample [GeV]
// Output : <outfile> with the histograms above, h_nevt, h_resp_c<c> (truth pT against raw reco pT of matched jets)
//   root -l -b -q 'overlay_closure_fill_v2.C+("files.list","out.root",1.0,30,1e9)'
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

int overlay_closure_fill_v2( const std::string & filelist, const std::string & outfile, const double scale = 1.0, const double tlo = 0, const double thi = 1e9,
                             const Long64_t maxevents = -1, const double scale_bkg = -1 )
{
    const int k_nb = 15, k_nc = 4, k_i0 = 7;
    const double k_alpha = 1.19951, k_r = 0.3, k_match = 0.225, k_pi = TMath::Pi();
    std::vector< double > ptb( k_nb + 1 );
    for ( int i = 0; i <= k_nb; ++i ) ptb[ i ] = 7.0 * std::pow( k_alpha, i );
    auto accept = [ k_r ]( const float eta, const float z )
    {
        const float az[ 3 ] = { 130.23, 170.299, 301.683 }, rr[ 3 ] = { 93.5, 127.503, 225.87 };
        float lo = -999, hi = 999;
        for ( int i = 0; i < 3; ++i )
        {
            lo = std::max( lo, static_cast< float >( std::asinh( ( -az[ i ] - z ) / rr[ i ] ) ) );
            hi = std::min( hi, static_cast< float >( std::asinh( ( az[ i ] - z ) / rr[ i ] ) ) );
        }
        return eta >= lo + k_r && eta <= hi - k_r;
    };
    auto dphi = [ k_pi ]( double a, double b )
    {
        double d = std::fabs( a - b );
        while ( d > 2 * k_pi ) d -= 2 * k_pi;
        return d > k_pi ? 2 * k_pi - d : d;
    };
    auto ptbin = [ & ]( double pt )
    {
        if ( pt < ptb[ 0 ] ) return -1;
        for ( int i = 0; i < k_nb; ++i ) if ( pt < ptb[ i + 1 ] ) return i;
        return k_nb;
    };

    auto * fout = TFile::Open( outfile.c_str(), "RECREATE" );
    if ( !fout || fout -> IsZombie() )
    {
        std::cout << "ERROR: overlay_closure_fill_v2 cannot write " << outfile << std::endl;
        return 1;
    }
    const char * cat[ 5 ] = { "ex_all", "ex_L", "ex_LMM", "gap_all", "gap_L" };
    TH1D * h[ 5 ][ k_nc ][ k_nb ][ k_nb ] {};
    for ( int k = 0; k < 5; ++k )
    {
        for ( int c = 0; c < k_nc; ++c )
        {
            for ( int i = k_i0; i < k_nb; ++i )
            {
                for ( int j = 0; j <= i; ++j )
                {
                    h[ k ][ c ][ i ][ j ] = new TH1D( Form( "h_%s_c%d_%d_%d", cat[ k ], c, i, j ), ";#Delta#phi [rad];pairs", 32, 0, k_pi );
                    h[ k ][ c ][ i ][ j ] -> Sumw2();
                }
            }
        }
    }
    auto * h_nevt = new TH1D( "h_nevt", ";;entries", 4, 0, 4 );   // 0 read, 1 selected (min bias, vertex), 2 in the truth window, 3 with a leading jet >= 25 GeV
    TH2D * h_resp[ k_nc ];
    for ( int c = 0; c < k_nc; ++c ) h_resp[ c ] = new TH2D( Form( "h_resp_c%d", c ), ";p_{T}^{truth} [GeV];p_{T}^{reco, raw} [GeV]", 60, 0, 60, 120, 0, 60 );

    std::ifstream in( filelist );
    std::string fn;
    Long64_t nread = 0;
    while ( std::getline( in, fn ) )
    {
        if ( fn.empty() ) continue;
        auto * f = TFile::Open( fn.c_str() );
        auto * t = f && !f -> IsZombie() ? static_cast< TTree * >( f -> Get( "T" ) ) : nullptr;
        if ( !t )
        {
            std::cout << "ERROR: overlay_closure_fill_v2 no tree in " << fn << std::endl;
            return 1;
        }
        float zvtx = 0;
        int is_mb = 0, cent_bin = 0;
        std::vector< float > * jpt = nullptr, * jeta = nullptr, * jphi = nullptr, * je = nullptr, * tpt = nullptr, * teta = nullptr, * tphi = nullptr;
        t -> SetBranchStatus( "*", 0 );
        auto on = [ & ]( const char * n, void * p )
        {
            t -> SetBranchStatus( n, 1 );
            t -> SetBranchAddress( n, p );
        };
        on( "zvtx", &zvtx );
        on( "is_minbias", &is_mb );
        on( "cent_bin", &cent_bin );
        on( "jet_rhonf_r03_pt", &jpt );
        on( "jet_rhonf_r03_eta", &jeta );
        on( "jet_rhonf_r03_phi", &jphi );
        on( "jet_rhonf_r03_e", &je );
        on( "jet_truth_r03_pt", &tpt );
        on( "jet_truth_r03_eta", &teta );
        on( "jet_truth_r03_phi", &tphi );
        const Long64_t n = t -> GetEntries();
        for ( Long64_t e = 0; e < n; ++e )
        {
            if ( maxevents >= 0 && nread >= maxevents ) break;
            t -> GetEntry( e );
            ++nread;
            h_nevt -> Fill( 0.5 );
            if ( !is_mb || std::fabs( zvtx ) >= 60 || cent_bin < 0 || cent_bin >= 90 ) continue;
            h_nevt -> Fill( 1.5 );
            const int c = cent_bin < 10 ? 0 : ( cent_bin < 30 ? 1 : ( cent_bin < 50 ? 2 : 3 ) );
            double tlead = 0;
            for ( const auto & p : *tpt ) tlead = std::max( tlead, static_cast< double >( p ) );
            if ( tlead < tlo || tlead >= thi ) continue;
            h_nevt -> Fill( 2.5 );
            // truth matching on all reco jets with E > 0 (raw scale), greedy in truth pT
            std::vector< int > tord( tpt -> size() ), jmatch( jpt -> size(), -1 );
            for ( size_t k = 0; k < tord.size(); ++k ) tord[ k ] = k;
            std::sort( tord.begin(), tord.end(), [ & ]( int a, int b ) { return ( *tpt )[ a ] > ( *tpt )[ b ]; } );
            for ( const int ti : tord )
            {
                int best = -1;
                double bd = k_match;
                for ( size_t k = 0; k < jpt -> size(); ++k )
                {
                    if ( jmatch[ k ] >= 0 || ( *je )[ k ] <= 0 ) continue;
                    const double d = std::hypot( ( *jeta )[ k ] - ( *teta )[ ti ], dphi( ( *jphi )[ k ], ( *tphi )[ ti ] ) );
                    if ( d < bd )
                    {
                        bd = d;
                        best = k;
                    }
                }
                if ( best >= 0 )
                {
                    jmatch[ best ] = ti;
                    if ( accept( ( *jeta )[ best ], zvtx ) ) h_resp[ c ] -> Fill( ( *tpt )[ ti ], ( *jpt )[ best ] );
                }
            }
            auto sc = [ & ]( const int k ) { return ( jmatch[ k ] >= 0 || scale_bkg < 0 ) ? scale : scale_bkg; };
            // accepted reco jets, sorted in pT
            std::vector< int > idx;
            bool over = false;
            for ( size_t k = 0; k < jpt -> size(); ++k )
            {
                if ( ( *je )[ k ] <= 0 || !accept( ( *jeta )[ k ], zvtx ) ) continue;
                const double p = sc( k ) * ( *jpt )[ k ];
                if ( p >= ptb[ k_nb ] ) over = true;
                if ( p >= ptb[ 0 ] ) idx.push_back( k );
            }
            if ( over || idx.size() < 2 ) continue;
            std::sort( idx.begin(), idx.end(), [ & ]( int a, int b ) { return sc( a ) * ( *jpt )[ a ] > sc( b ) * ( *jpt )[ b ]; } );
            const int l1 = idx[ 0 ], l2 = idx[ 1 ];
            const int i = ptbin( sc( l1 ) * ( *jpt )[ l1 ] );
            if ( i < k_i0 || i >= k_nb ) continue;
            h_nevt -> Fill( 3.5 );
            const bool lm = jmatch[ l1 ] >= 0;
            const int j = ptbin( sc( l2 ) * ( *jpt )[ l2 ] );
            const double d12 = dphi( ( *jphi )[ l1 ], ( *jphi )[ l2 ] );
            h[ 0 ][ c ][ i ][ j ] -> Fill( d12 );
            if ( lm ) h[ 1 ][ c ][ i ][ j ] -> Fill( d12 );
            if ( lm && jmatch[ l2 ] >= 0 ) h[ 2 ][ c ][ i ][ j ] -> Fill( d12 );
            for ( size_t k = 1; k < idx.size(); ++k )
            {
                const int o = idx[ k ];
                if ( std::fabs( ( *jeta )[ o ] - ( *jeta )[ l1 ] ) <= 0.8 ) continue;
                const int jo = ptbin( sc( o ) * ( *jpt )[ o ] );
                const double d = dphi( ( *jphi )[ l1 ], ( *jphi )[ o ] );
                h[ 3 ][ c ][ i ][ jo ] -> Fill( d );
                if ( lm ) h[ 4 ][ c ][ i ][ jo ] -> Fill( d );
            }
        }
        f -> Close();
        if ( maxevents >= 0 && nread >= maxevents ) break;
    }
    fout -> cd();
    fout -> Write();
    std::cout << "OK overlay_closure_fill_v2: read " << nread << ", selected " << h_nevt -> GetBinContent( 2 ) << ", in the truth window " << h_nevt -> GetBinContent( 3 )
              << ", with a leading jet " << h_nevt -> GetBinContent( 4 ) << " -> " << outfile << std::endl;
    fout -> Close();
    return 0;
}

#endif
