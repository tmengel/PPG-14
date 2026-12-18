#ifndef _COMB_CLOSURE_FILL_C_
#define _COMB_CLOSURE_FILL_C_
// Reco-level closure of the combinatoric subtraction, fill step (lead 23, 2026-12-12). One simulation sample per call.
// Input: the matched tree of sim_match_calib.C made with the arguments of the nominal response (condor/sim/match.sh, set nom,
//   JES emf, rhonf, flat JER + UE term), which keeps ALL reco jets (calibrated pT >= 5 GeV) with their truth match index. The response
//   pair trees cannot be used: they are built from the slimmed trees (matched reco jets only), so they have no combinatoric pairs.
// Selection = data (makeUnfoldingHists.C): |z| < 60, jets with pT >= RECO_PT_MIN (8 GeV), E >= 0, unsub E >= 0, jet_accept_eta;
//   an event with an accepted jet above the maximum reco bin is dropped; exclusive pair = two highest-pT accepted jets,
//   leading pT >= reco leading cut (25.01 GeV), sub-leading >= reco sub-leading cut (8.40 GeV). Eta-gap pairs = leading with every
//   other accepted jet, |delta eta| > 0.8 (the shape source of the data fit).
// Weights = the sample weights of createResponse_exclusive_AA.cxx: combined sample weight of the truth leading pT (no acceptance), sample window veto,
//   per-class vertex and sumeT reweights of the run directory <rwdir> (an event outside the reweight ranges is skipped for that class).
//   The class is selected only through the sumeT reweight, as in the response (DO_CENT_CUT false).
// Pair categories (reco legs matched / unmatched to a truth jet): MM, MU (leading matched), UM, UU; M12 = legs matched to the two
//   highest-pT truth jets (subset of MM). Truth-matched dijets (the closure reference) = MM.
// Output: per class c and reco bin (i, j): h_ex_<cat>_c<c>_<i>_<j> (32 bins over 0..pi) and h_etain_c<c>_<i>_<j>.
//   root -l -b -q 'comb_closure_fill.C+("matched.root","jet10e","binning_AA.config","nevents.txt","rwdir","out.root")'

#include <dijetana/read_binning.h>

#include <TFile.h>
#include <TH1D.h>
#include <TMath.h>
#include <TTree.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <string>
#include <vector>

int comb_closure_fill( const std::string & infile = "matched.root",
                          const std::string & sample = "jet10e",
                          const std::string & config = "binning_AA.config",
                          const std::string & neventsfile = "nevents.txt",
                          const std::string & rwdir = ".",
                          const std::string & outfile = "comb_closure_fill.root",
                          const long maxev = -1 )
{
    read_binning rb( config.c_str() );
    const int nbins = rb.get_nbins();
    float ipt_bins[64]; rb.get_pt_bins( ipt_bins );
    const int ncls = rb.get_number_centrality_bins();
    const float reco_lead = rb.get_reco_leading_cut(), reco_sub = rb.get_reco_subleading_cut(), reco_min = rb.get_reco_pt_min_cut();
    const float etacut_bkg = rb.get_eta_cut_bkg();
    const int max_reco_bin = rb.get_maximum_reco_bin(), lead_bin0 = rb.get_reco_leading_bin(), sub_bin0 = rb.get_reco_subleading_bin();
    const double vtx_cut = rb.get_vtx_cut();
    std::cout << "reco cuts " << reco_lead << " / " << reco_sub << ", jet min " << reco_min << ", max reco bin " << max_reco_bin << " (" << ipt_bins[max_reco_bin] << ")" << std::endl;

    // ---- sample weights (the sample weights of createResponse_exclusive_AA.cxx, combined mode) ----
    const int ns = rb.get_n_samples(), iref = rb.get_sample_ref();
    std::vector< double > nev( ns ), cs( ns ), smax( ns, -1. ); std::vector< float > sb( ns + 1 );
    std::vector< std::vector< std::array< double, 3 > > > turnon( ns );
    int isample = -1;
    {
        std::string dir = neventsfile.substr( 0, neventsfile.find_last_of( '/' ) );
        if ( neventsfile.find( '/' ) == std::string::npos ) dir = ".";
        for ( int k = 0; k < ns; ++k ) { nev[k] = rb.get_n_events( k, dir ); cs[k] = rb.get_xsec( k ); if ( rb.get_sample_name( k ) == sample ) isample = k; }
        for ( int k = 0; k <= ns; ++k ) sb[k] = rb.get_sample_boundary( k );
        auto split = []( const std::string & s, char c ) { std::vector< std::string > o; std::string cur; for ( char ch : s ) { if ( ch == c ) { o.push_back( cur ); cur.clear(); } else cur += ch; } if ( !cur.empty() ) o.push_back( cur ); return o; };
        TEnv env( config.c_str() );
        for ( const auto & it : split( env.GetValue( "SAMPLE_MAX", "" ), ',' ) ) { auto f = split( it, ':' ); if ( f.size() == 2 ) for ( int k = 0; k < ns; ++k ) if ( rb.get_sample_name( k ) == f[0] ) smax[k] = atof( f[1].c_str() ); }
        for ( const auto & it : split( env.GetValue( "SAMPLE_TURNON", "" ), ',' ) ) { auto f = split( it, ':' ); if ( f.size() == 4 ) for ( int k = 0; k < ns; ++k ) if ( rb.get_sample_name( k ) == f[0] ) turnon[k].push_back( { atof( f[1].c_str() ), atof( f[2].c_str() ), atof( f[3].c_str() ) } ); }
    }
    if ( isample < 0 ) { std::cout << "ERROR: sample " << sample << " not in SAMPLES" << std::endl; return 1; }
    for ( int k = 0; k < ns; ++k ) if ( !( nev[k] > 0 ) ) { std::cout << "ERROR: no event count for " << rb.get_sample_name( k ) << std::endl; return 1; }
    auto s_eff = [&]( int k, float pt ) { for ( const auto & t : turnon[k] ) if ( pt >= t[0] && pt < t[1] ) return t[2]; return 1.0; };
    auto in_window = [&]( float pt ) { return sb[isample] > 0 && pt >= sb[isample] && pt < sb[ns] && ( smax[isample] < 0 || pt < smax[isample] ); };
    auto sample_weight = [&]( float pt )
    {
        double lumi = 0; for ( int k = 0; k < ns; ++k ) if ( sb[k] > 0 && pt >= sb[k] && ( smax[k] < 0 || pt < smax[k] ) ) lumi += s_eff( k, pt ) * nev[k] / cs[k];
        return lumi > 0 ? ( nev[iref] / cs[iref] ) / lumi : 0.0;
    };
    std::cout << "sample " << sample << " (" << isample << "), window from " << sb[isample] << ( smax[isample] > 0 ? Form( " to %g", smax[isample] ) : "" ) << ", N = " << nev[isample] << std::endl;

    // ---- per-class reweights ----
    std::vector< TH1D * > h_vtx( ncls, nullptr ), h_se( ncls, nullptr );
    for ( int c = 0; c < ncls; ++c )
    {
        TFile fv( Form( "%s/vertex/vertex_reweight_AA_cent_%d_r03_nominal.root", rwdir.c_str(), c ) ), fs( Form( "%s/sumeT/sumeT_reweight_AA_cent_%d_r03_nominal.root", rwdir.c_str(), c ) );
        if ( fv.IsZombie() || fs.IsZombie() || !fv.Get( "h_mbd_reweight" ) || !fs.Get( "h_sumeT_reweight" ) ) { std::cout << "ERROR: reweight files of class " << c << " in " << rwdir << std::endl; return 1; }
        h_vtx[c] = (TH1D *) fv.Get( "h_mbd_reweight" )->Clone( Form( "rw_vtx_%d", c ) ); h_vtx[c]->SetDirectory( nullptr );
        h_se[c] = (TH1D *) fs.Get( "h_sumeT_reweight" )->Clone( Form( "rw_se_%d", c ) ); h_se[c]->SetDirectory( nullptr );
    }

    auto * f = TFile::Open( infile.c_str() );
    if ( !f || f->IsZombie() ) { std::cout << "ERROR: cannot open " << infile << std::endl; return 1; }
    auto * t = (TTree *) f->Get( "T" );
    if ( !t ) { std::cout << "ERROR: no tree T in " << infile << std::endl; return 1; }
    t->SetBranchStatus( "*", 0 );
    float zvrtx = 0, sumeT = 0;
    std::vector< float > *tpt = nullptr, *jpt = nullptr, *jE = nullptr, *juE = nullptr, *jeta = nullptr, *jphi = nullptr;
    std::vector< int > *jacc = nullptr, *jtm = nullptr;
    auto on = [t]( const char * n, void * a ) { t->SetBranchStatus( n, 1 ); t->SetBranchAddress( n, a ); };
    on( "zvrtx", &zvrtx ); on( "sumeT", &sumeT ); on( "truth_jet_pT", &tpt );
    on( "jet_pT", &jpt ); on( "jet_E", &jE ); on( "jet_unsub_E", &juE ); on( "jet_eta", &jeta ); on( "jet_phi", &jphi );
    on( "jet_accept_eta", &jacc ); on( "jet_truth_match_idx", &jtm );

    TFile * fout = TFile::Open( outfile.c_str(), "RECREATE" );
    if ( !fout || fout->IsZombie() ) { std::cout << "ERROR: cannot create " << outfile << std::endl; return 1; }
    const std::vector< std::string > cats = { "all", "MM", "MU", "UM", "UU", "M12" };
    // h[c][cat][i][j]; only the bins the data fills (i >= reco leading bin, sub_bin0 <= j <= i)
    std::vector< std::vector< std::vector< std::vector< TH1D * > > > > h( ncls, std::vector< std::vector< std::vector< TH1D * > > >( cats.size() + 1, std::vector< std::vector< TH1D * > >( nbins, std::vector< TH1D * >( nbins, nullptr ) ) ) );
    for ( int c = 0; c < ncls; ++c )
        for ( int i = lead_bin0; i < max_reco_bin; ++i )
            for ( int j = 0; j <= i; ++j )
            {
                for ( size_t k = 0; k < cats.size(); ++k ) { h[c][k][i][j] = new TH1D( Form( "h_ex_%s_c%d_%d_%d", cats[k].c_str(), c, i, j ), ";#Delta#phi [rad];weighted pairs", 32, 0, TMath::Pi() ); h[c][k][i][j]->Sumw2(); }
                h[c][cats.size()][i][j] = new TH1D( Form( "h_etain_c%d_%d_%d", c, i, j ), ";#Delta#phi [rad];weighted pairs", 32, 0, TMath::Pi() ); h[c][cats.size()][i][j]->Sumw2();
            }
    TH1D * h_nev = new TH1D( "h_nev", "events read, in window, with a pair;;", 3, 0, 3 );
    TH1D * h_wsum = new TH1D( "h_wsum", "sum of weights of events with an exclusive pair per class;class;", ncls, 0, ncls );

    auto ptbin = [&]( float pt ) { for ( int ib = 0; ib < nbins; ++ib ) if ( pt >= ipt_bins[ib] && pt < ipt_bins[ib + 1] ) return ib; return nbins; };
    auto dphi_of = []( float a, float b ) { double d = std::fabs( a - b ); if ( d > TMath::Pi() ) d = 2 * TMath::Pi() - d; return d; };

    const long nent = ( maxev > 0 && maxev < t->GetEntries() ) ? maxev : t->GetEntries();
    for ( long ie = 0; ie < nent; ++ie )
    {
        t->GetEntry( ie );
        h_nev->Fill( 0.5 );
        if ( std::fabs( zvrtx ) > vtx_cut ) continue;
        float tlead = -1; int t0 = -1, t1 = -1;
        for ( int k = 0; k < (int) tpt->size(); ++k )
        {
            const float p = tpt->at( k );
            if ( p > tlead ) { tlead = p; }
            if ( t0 < 0 || p > tpt->at( t0 ) ) { t1 = t0; t0 = k; } else if ( t1 < 0 || p > tpt->at( t1 ) ) { t1 = k; }
        }
        if ( !in_window( tlead ) ) continue;
        h_nev->Fill( 1.5 );
        const double ws = sample_weight( tlead );
        // accepted jets
        std::vector< int > good; bool bad = false;
        for ( int k = 0; k < (int) jpt->size(); ++k )
        {
            if ( jpt->at( k ) < reco_min || jE->at( k ) < 0 || juE->at( k ) < 0 || jacc->at( k ) != 1 ) continue;
            if ( jpt->at( k ) >= ipt_bins[max_reco_bin] ) { bad = true; continue; }
            good.push_back( k );
        }
        if ( bad || good.size() < 2 ) continue;
        std::sort( good.begin(), good.end(), [&]( int a, int b ) { return jpt->at( a ) > jpt->at( b ); } );
        const int l1 = good[0], l2 = good[1];
        if ( jpt->at( l1 ) < reco_lead ) continue;
        const int i = ptbin( jpt->at( l1 ) );
        h_nev->Fill( 2.5 );
        const bool m1 = jtm->at( l1 ) >= 0, m2 = jtm->at( l2 ) >= 0;
        const int cat = m1 ? ( m2 ? 1 : 2 ) : ( m2 ? 3 : 4 );
        const bool m12 = m1 && m2 && ( ( jtm->at( l1 ) == t0 && jtm->at( l2 ) == t1 ) || ( jtm->at( l1 ) == t1 && jtm->at( l2 ) == t0 ) );
        for ( int c = 0; c < ncls; ++c )
        {
            const int bv = h_vtx[c]->FindBin( zvrtx ), bs = h_se[c]->FindBin( sumeT );
            if ( bv < 1 || bv > h_vtx[c]->GetNbinsX() || bs < 1 || bs > h_se[c]->GetNbinsX() ) continue;
            const double w = ws * std::max( 0.0, h_vtx[c]->GetBinContent( bv ) ) * std::max( 0.0, h_se[c]->GetBinContent( bs ) );
            if ( !( w > 0 ) ) continue;
            h_wsum->Fill( c + 0.5, w );
            if ( jpt->at( l2 ) >= reco_sub )
            {
                const int j = ptbin( jpt->at( l2 ) );
                const double d = dphi_of( jphi->at( l1 ), jphi->at( l2 ) );
                h[c][0][i][j]->Fill( d, w ); h[c][cat][i][j]->Fill( d, w );
                if ( m12 ) h[c][5][i][j]->Fill( d, w );
            }
            for ( size_t q = 1; q < good.size(); ++q )
            {
                const int k = good[q];
                if ( jpt->at( k ) < reco_sub ) continue;
                if ( std::fabs( jeta->at( l1 ) - jeta->at( k ) ) <= etacut_bkg ) continue;
                h[c][cats.size()][i][ptbin( jpt->at( k ) )]->Fill( dphi_of( jphi->at( l1 ), jphi->at( k ) ), w );
            }
        }
    }
    (void) sub_bin0;
    std::cout << "events read " << h_nev->GetBinContent( 1 ) << ", in window " << h_nev->GetBinContent( 2 ) << ", with a leading jet >= " << reco_lead << ": " << h_nev->GetBinContent( 3 ) << std::endl;
    fout->cd(); fout->Write(); fout->Close();
    std::cout << "Wrote " << outfile << std::endl;
    return 0;
}
#endif
