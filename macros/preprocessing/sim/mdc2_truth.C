// Repaired truth jets of one MDC2 pass-2 DST in the format of the embedding truth files (tree "truth"), for embed_skim.C.
// Jet input, clustering and parton list are the functions of retruth_skim.C (sPHENIX primaries of the PYTHIA stream plus the
// generator eta and K0 that the 2025-08 production dropped). half = 0; vz = collision vertex of the PYTHIA event.
// All partons of status 21 to 23 are stored in their last copy, so embed_skim.C assigns the flavor as retruth_skim.C does.
//   root -l -b -q 'mdc2_truth.C("DST_UNSCALED_jet30_hijing31_pass2-00100.root", 100, "truth.root")'
#ifndef _MDC2_TRUTH_C_
#define _MDC2_TRUTH_C_

#include "retruth_skim.C"

int mdc2_truth( const std::string & dst = "", const int seg = 0, const std::string & outfile = "truth.root" )
{
    TFile * fd = TFile::Open( dst.c_str() );
    TTree * td = ( fd && !fd -> IsZombie() ) ? fd -> Get< TTree >( "T" ) : nullptr;
    if ( !td )
    {
        return 1;
    }
    EventHeader * eh = nullptr;
    PHHepMCGenEventMap * gm = nullptr;
    PHG4TruthInfoContainer * ti = nullptr;
    td -> SetBranchStatus( "*", false );
    for ( const char * b : { "DST#EventHeader", "DST#PHHepMCGenEventMap", "DST#G4TruthInfo" } )
    {
        td -> SetBranchStatus( b, true );
    }
    td -> SetBranchAddress( "DST#EventHeader", &eh );
    td -> SetBranchAddress( "DST#PHHepMCGenEventMap", &gm );
    td -> SetBranchAddress( "DST#G4TruthInfo", &ti );

    TFile * fo = TFile::Open( outfile.c_str(), "RECREATE" );
    auto * t = new TTree( "truth", "repaired MDC2 truth jets" );
    int segment = seg;
    int half = 0;
    int evtsequence = 0;
    float vz = 0;
    std::vector< float > pt3;
    std::vector< float > eta3;
    std::vector< float > phi3;
    std::vector< float > E3;
    std::vector< float > pt4;
    std::vector< float > ppt;
    std::vector< float > peta;
    std::vector< float > pphi;
    std::vector< int > ppid;
    t -> Branch( "segment", &segment, "segment/I" );
    t -> Branch( "half", &half, "half/I" );
    t -> Branch( "evtsequence", &evtsequence, "evtsequence/I" );
    t -> Branch( "vz", &vz, "vz/F" );
    t -> Branch( "truth_jet_pT_r03", &pt3 );
    t -> Branch( "truth_jet_eta_r03", &eta3 );
    t -> Branch( "truth_jet_phi_r03", &phi3 );
    t -> Branch( "truth_jet_E_r03", &E3 );
    t -> Branch( "truth_jet_pT_r04", &pt4 );
    t -> Branch( "parton_pid", &ppid );
    t -> Branch( "parton_pT", &ppt );
    t -> Branch( "parton_eta", &peta );
    t -> Branch( "parton_phi", &pphi );
    for ( Long64_t i = 0; i < td -> GetEntries(); ++i )
    {
        td -> GetEntry( i );
        auto * ev = retruth::pythia_event( gm );
        if ( !ev )
        {
            std::cout << "ERROR: mdc2_truth: no PYTHIA event in entry " << i << std::endl;
            return 1;
        }
        std::vector< retruth::TJet > jets;
        float maxpt4 = -1;
        retruth::build( retruth::make_input( ti, ev, 0 ), ev, jets, maxpt4 );
        evtsequence = eh -> get_EvtSequence();
        vz = gm -> get( 2 ) -> get_collision_vertex().z();
        for ( auto * v : { &pt3, &eta3, &phi3, &E3, &ppt, &peta, &pphi } )
        {
            v -> clear();
        }
        ppid.clear();
        pt4 = { maxpt4 };
        for ( const auto & j : jets )
        {
            pt3.push_back( j.pt );
            eta3.push_back( j.eta );
            phi3.push_back( j.phi );
            E3.push_back( j.E );
        }
        for ( auto it = ev -> particles_begin(); it != ev -> particles_end(); ++it )
        {
            const int pid = std::abs( ( *it ) -> pdg_id() );
            const int st = ( *it ) -> status();
            if ( st < 21 || st > 23 || !( ( pid >= 1 && pid <= 6 ) || pid == 21 ) )
            {
                continue;
            }
            const auto * p = retruth::final_parton( *it );
            ppid.push_back( p -> pdg_id() );
            ppt.push_back( p -> momentum().perp() );
            peta.push_back( p -> momentum().eta() );
            pphi.push_back( p -> momentum().phi() );
        }
        t -> Fill();
    }
    fo -> cd();
    t -> Write();
    std::cout << "TRUTH " << t -> GetEntries() << " events" << std::endl;
    fo -> Close();
    return 0;
}

#endif
