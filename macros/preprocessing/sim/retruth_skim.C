// Replace the truth jets of one per-segment sim skim with jets built from the
// generator record.
//
// Why: the 2025-08-24 MDC2 production of the Au+Au-embedded run-31 jet20 and
// jet30 samples drops eta (221) and K0 (311), which PYTHIA leaves status 1,
// and their Geant4 decay products from the sPHENIX-primary list that
// TruthJetInput reads, so ~8% of the PYTHIA pT is missing from the official
// AntiKt_Truth_r0x jets.
//
// Truth jets here: the official input -- the PYTHIA-stream (embedding id 2)
// sPHENIX primaries from G4TruthInfo -- plus every status-1 generator particle
// (PHHepMCGenEventMap) that has no sPHENIX-primary descendant, i.e. exactly the
// dropped eta and K0. Selection and clustering as TruthJetInput(Jet::PARTICLE)
// + FastJetAlgoSub in HIJetReco.C: |pid| 12-16 dropped, |eta| < 4, anti-kt,
// no jet pT threshold. Where nothing is dropped this is the official input.
//
// Rewritten branches (same names, so downstream macros need no change):
//   truth_jet_E/phi/eta/pT, truth_jet_accept_eta   (R = 0.3)
//   truth_jet_flavor/parton_pT/parton_dr           (AnaTreev1 parton matching)
//   truth_jet_maxpT_r04                            (leading R = 0.4 jet)
// plus the truth normalisation histograms. The DST jets are kept as
// truth_jet_{E,phi,eta,pT,maxpT_r04}_dst. Everything else is copied as is.
// Events are matched to the DST by evtsequence.
//
//   root -b -q 'retruth_skim.C+("<skim in>", "<pass-2 DST>", "<skim out>")'
//   root -b -q 'retruth_skim.C+("", "<pass-2 DST>", "<out.txt>", 1)'   closure:
//        DST truth jets vs HepMC jets, jet by jet (for a clean sample)
#ifndef _RETRUTH_SKIM_C_
#define _RETRUTH_SKIM_C_

#include <ffaobjects/EventHeader.h>
#include <g4main/PHG4Particle.h>
#include <g4main/PHG4TruthInfoContainer.h>
#include <jetbase/Jet.h>
#include <jetbase/JetContainer.h>
#include <phhepmc/PHHepMCGenEvent.h>
#include <phhepmc/PHHepMCGenEventMap.h>
#include <HepMC/GenEvent.h>
#include <cmath>
#include <fastjet/ClusterSequence.hh>

#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TKey.h>
#include <TMath.h>
#include <TTree.h>
#include <TVector2.h>

#include <cstdio>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <string>
#include <vector>

R__LOAD_LIBRARY(libg4testbench.so)
R__LOAD_LIBRARY(libphhepmc.so)
R__LOAD_LIBRARY(libjetbase.so)
R__LOAD_LIBRARY(libffaobjects.so)
R__LOAD_LIBRARY(libfastjet.so)

namespace retruth
{
    struct TJet { float E, pt, eta, phi; int flavor; float parton_pt, parton_dr; };

    // AnaUtils::accept_jet_eta, copied so the macro needs no myana library
    bool accept_jet_eta( const float eta, const float zvrtx, const float jet_R )
    {
        const float CALO_ABS_Z[3] = { 130.23, 170.299, 301.683 };
        const float CALO_RADIUS[3] = { 93.5, 127.503, 225.87 };
        float min_eta = -999;
        float max_eta = 999;
        for ( int i = 0; i < 3; ++i )
        {
            min_eta = std::max( min_eta, std::asinh( ( -CALO_ABS_Z[i] - zvrtx ) / CALO_RADIUS[i] ) );
            max_eta = std::min( max_eta, std::asinh( ( CALO_ABS_Z[i] - zvrtx ) / CALO_RADIUS[i] ) );
        }
        return eta >= min_eta + jet_R && eta <= max_eta - jet_R;
    }

    // AnaTreev1: follow a parton to its last same-flavour copy
    HepMC::GenParticle * final_parton( HepMC::GenParticle * p )
    {
        const int pid = std::abs( p -> pdg_id() );
        while ( p && p -> end_vertex() )
        {
            HepMC::GenParticle * next = nullptr; float next_pt = -1;
            for ( auto d = p -> end_vertex() -> particles_out_const_begin(); d != p -> end_vertex() -> particles_out_const_end(); ++d )
            {
                if ( !( *d ) || std::abs( ( *d ) -> pdg_id() ) != pid ) { continue;
}
                const float dpt = ( *d ) -> momentum().perp();
                if ( dpt > next_pt ) { next_pt = dpt; next = *d; }
            }
            if ( !next ) { break;
}
            p = next;
        }
        return p;
    }

    HepMC::GenEvent * pythia_event( PHHepMCGenEventMap * gm )
    {
        if ( !gm ) { return nullptr;
}
        PHHepMCGenEvent * ge = gm -> get( 2 );
        return ge ? ge -> getEvent() : nullptr;
    }

    // TruthJetInput(Jet::PARTICLE) particle selection
    void add_input( std::vector< fastjet::PseudoJet > & in, const int pid, const double px, const double py, const double pz, const double e )
    {
        if ( std::abs( pid ) >= 12 && std::abs( pid ) <= 16 ) { return;
}
        if ( px == 0 && py == 0 ) { return;
}
        const double eta = asinh( pz / std::hypot( px, py ) );
        if ( eta < -4 || eta > 4 ) { return;
}
        in.emplace_back( px, py, pz, e );
    }

    // jet input, mode
    //   0 (hybrid, default): the PYTHIA-stream sPHENIX primaries -- what the
    //     official truth jets use -- plus every status-1 generator particle with
    //     no sPHENIX-primary descendant (the eta and K0 this production drops).
    //     Identical to the official input wherever nothing is dropped.
    //   1: sPHENIX primaries only (= the official truth jets)
    //   2: status-1 generator particles only
    std::vector< fastjet::PseudoJet > make_input( PHG4TruthInfoContainer * ti, HepMC::GenEvent * ev, const int mode, int * n_added = nullptr )
    {
        std::vector< fastjet::PseudoJet > in;
        std::set< int > barcodes;   // generator ancestors of the primaries
        if ( mode != 2 && ti )
        {
            auto r = ti -> GetSPHENIXPrimaryParticleRange();
            for ( auto it = r.first; it != r.second; ++it )
            {
                PHG4Particle * p = it -> second;
                if ( ti -> isEmbeded( p -> get_track_id() ) != 2 ) { continue;
}
                add_input( in, p -> get_pid(), p -> get_px(), p -> get_py(), p -> get_pz(), p -> get_e() );
                PHG4Particle * prim = ti -> GetParticle( p -> get_primary_id() );
                if ( prim ) { barcodes.insert( prim -> get_barcode() );
}
            }
        }
        if ( mode == 1 || !ev ) { return in;
}
        int n = 0;
        for ( auto it = ev -> particles_begin(); it != ev -> particles_end(); ++it )
        {
            HepMC::GenParticle * p = *it;
            if ( p -> status() != 1 ) { continue;
}
            if ( mode == 0 && barcodes.contains( p -> barcode() ) ) { continue;
}
            const auto & m = p -> momentum();
            const size_t before = in.size();
            add_input( in, p -> pdg_id(), m.px(), m.py(), m.pz(), m.e() );
            n += in.size() - before;
        }
        if ( n_added ) { *n_added = n;
}
        return in;
    }

    // R = 0.3 jets (sorted by pT) with AnaTreev1 flavour; leading R = 0.4 pT
    void build( const std::vector< fastjet::PseudoJet > & in, HepMC::GenEvent * ev, std::vector< TJet > & jets, float & maxpt_r04 )
    {
        jets.clear(); maxpt_r04 = -1;
        std::vector< HepMC::GenParticle * > partons;
        if ( ev ) { for ( auto it = ev -> particles_begin(); it != ev -> particles_end(); ++it )
        {
            HepMC::GenParticle * p = *it;
            const int pid = std::abs( p -> pdg_id() );
            const int st = p -> status();
            if ( ( st == 21 || st == 22 || st == 23 ) && ( ( pid >= 1 && pid <= 6 ) || pid == 21 ) ) { partons.push_back( final_parton( p ) );
}
        }
}
        if ( in.empty() ) { return;
}
        fastjet::ClusterSequence cs3( in, fastjet::JetDefinition( fastjet::antikt_algorithm, 0.3 ) );
        fastjet::ClusterSequence cs4( in, fastjet::JetDefinition( fastjet::antikt_algorithm, 0.4 ) );
        for ( auto & j : cs4.inclusive_jets( 0 ) ) { maxpt_r04 = std::max( maxpt_r04, (float) j.pt() );
}
        for ( auto & j : fastjet::sorted_by_pt( cs3.inclusive_jets( 0 ) ) )
        {
            TJet t { (float) j.e(), (float) j.pt(), (float) j.eta(), (float) j.phi_std(), -1, 0, 999 };
            for ( auto * fp : partons )
            {
                const auto m = fp -> momentum();
                const float ppt = m.perp();
                if ( ppt < 1.0 ) { continue;
}
                const float dr = std::hypot( t.eta - (float) m.eta(), (float) TVector2::Phi_mpi_pi( t.phi - m.phi() ) );
                if ( dr < 2 * 0.3F && ppt > t.parton_pt ) { t.parton_pt = ppt; t.flavor = std::abs( fp -> pdg_id() ); t.parton_dr = dr; }
            }
            jets.push_back( t );
        }
    }
}

int retruth_skim( const char * skim_in, const char * dst, const char * out, const int closure = 0 )
{
    using retruth::accept_jet_eta;
    using retruth::build;
    using retruth::make_input;
    using retruth::pythia_event;
    using retruth::TJet;
    TH1::AddDirectory( false );

    // DST: evtsequence -> entry
    TFile fd( dst );
    TTree * td = fd.IsZombie() ? nullptr : (TTree *) fd.Get( "T" );
    if ( !td ) { std::cerr << "cannot read " << dst << std::endl; return 1; }
    EventHeader * eh = nullptr; PHHepMCGenEventMap * gm = nullptr; JetContainer * j3 = nullptr; PHG4TruthInfoContainer * ti = nullptr;
    td -> SetBranchStatus( "*", false );
    for ( const char * b : { "DST#EventHeader", "DST#PHHepMCGenEventMap", "DST#G4TruthInfo" } ) { td -> SetBranchStatus( b, true );
}
    td -> SetBranchAddress( "DST#EventHeader", &eh ); td -> SetBranchAddress( "DST#PHHepMCGenEventMap", &gm );
    td -> SetBranchAddress( "DST#G4TruthInfo", &ti );
    if ( closure )
    {
        td -> SetBranchStatus( "DST#ANTIKT#TRUTH#AntiKt_Truth_r03", true );
        td -> SetBranchAddress( "DST#ANTIKT#TRUTH#AntiKt_Truth_r03", &j3 );
    }
    std::map< int, Long64_t > seq2entry;
    for ( Long64_t i = 0; i < td -> GetEntries(); ++i ) { td -> GetBranch( "DST#EventHeader" ) -> GetEntry( i ); seq2entry[eh -> get_EvtSequence()] = i; }

    std::vector< TJet > jets; float maxpt_r04 = -1;

    // closure: every DST truth jet > 5 GeV, |eta| < 1.1 -> nearest jet of each input mode
    if ( closure )
    {
        std::ofstream o( out );
        o << "# entry n_added dst_pT dst_eta  then per mode (0 hybrid, 1 primaries, 2 generator): dR pT\n";
        long n = 0;
        long n_same[3] = { 0, 0, 0 };
        long n_added_tot = 0;
        for ( Long64_t i = 0; i < td -> GetEntries(); ++i )
        {
            td -> GetEntry( i );
            std::vector< TJet > mj[3];
            int n_added = 0;
            for ( int m = 0; m < 3; ++m ) { build( make_input( ti, pythia_event( gm ), m, m == 0 ? &n_added : nullptr ), pythia_event( gm ), mj[m], maxpt_r04 );
}
            n_added_tot += n_added;
            for ( auto * j : *j3 )
            {
                if ( j -> get_pt() < 5 || std::fabs( j -> get_eta() ) > 1.1 ) { continue;
}
                o << i << " " << n_added << " " << j -> get_pt() << " " << j -> get_eta();
                ++n;
                for ( int m = 0; m < 3; ++m )
                {
                    double dmin = 999;
                    double pt = -1;
                    for ( auto & t : mj[m] ) { const double d = std::hypot( j -> get_eta() - t.eta, TVector2::Phi_mpi_pi( j -> get_phi() - t.phi ) ); if ( d < dmin ) { dmin = d; pt = t.pt; } }
                    o << " " << dmin << " " << pt;
                    if ( dmin < 0.01 && std::fabs( pt / j -> get_pt() - 1 ) < 0.001 ) { ++n_same[m];
}
                }
                o << "\n";
            }
        }
        o << "## jets " << n << " identical (dR<0.01, 0.1%) hybrid " << n_same[0] << " primaries " << n_same[1] << " generator " << n_same[2]
          << "  generator particles added by the hybrid: " << n_added_tot << "\n";
        std::cout << "closure: of " << n << " DST truth jets, identical: hybrid " << n_same[0] << ", primaries " << n_same[1] << ", generator " << n_same[2]
                  << "; generator particles added by the hybrid " << n_added_tot << std::endl;
        return 0;
    }

    TFile fs( skim_in );
    TTree * ts = fs.IsZombie() ? nullptr : (TTree *) fs.Get( "T" );
    if ( !ts ) { std::cerr << "cannot read " << skim_in << std::endl; return 1; }

    // old truth branches: kept out of the clone, read back as *_dst
    const std::vector< std::string > replaced = { "truth_jet_E", "truth_jet_phi", "truth_jet_eta", "truth_jet_pT", "truth_jet_accept_eta",
                                                  "truth_jet_flavor", "truth_jet_parton_pT", "truth_jet_parton_dr", "truth_jet_maxpT_r04" };
    for ( const auto & b : replaced ) { ts -> SetBranchStatus( b.c_str(), false );
}

    TFile fo( out, "RECREATE" );
    // every non-tree object except the truth histograms, which are refilled
    const std::set< std::string > refilled = { "h_truth_jet_spectra_all", "h_truth_jet_spectra_acc", "h_truth_pt_vs_cent", "h_truth_lead_pt" };
    std::set< std::string > done;
    for ( auto * obj : *fs.GetListOfKeys() )
    {
        auto * key = (TKey *) obj;
        const std::string name = key -> GetName();
        if ( name == "T" || refilled.contains( name ) || !done.insert( name ).second ) { continue;
}
        TObject * o = key -> ReadObj();
        fo.cd(); o -> Write( name.c_str() );
    }
    auto * h_all = (TH1D *) fs.Get( "h_truth_jet_spectra_all" ) -> Clone(); h_all -> Reset();
    auto * h_acc = (TH1D *) fs.Get( "h_truth_jet_spectra_acc" ) -> Clone(); h_acc -> Reset();
    auto * h_cent = (TH2D *) fs.Get( "h_truth_pt_vs_cent" ) -> Clone(); h_cent -> Reset();
    auto * h_lead = (TH1D *) fs.Get( "h_truth_lead_pt" ) -> Clone(); h_lead -> Reset();

    fo.cd();
    TTree * tout = ts -> CloneTree( 0 );
    tout -> GetUserInfo() -> Clear();
    for ( auto * o : *ts -> GetUserInfo() ) { tout -> GetUserInfo() -> Add( o -> Clone() );
}

    std::vector< float > * o_E = nullptr;
    std::vector< float > * o_phi = nullptr;
    std::vector< float > * o_eta = nullptr;
    std::vector< float > * o_pt = nullptr; float o_max = -999;
    int seq = 0;
    int cent = -1; float zvrtx = 0;
    for ( const char * b : { "truth_jet_E", "truth_jet_phi", "truth_jet_eta", "truth_jet_pT", "truth_jet_maxpT_r04" } ) { ts -> SetBranchStatus( b, true );
}
    ts -> SetBranchAddress( "truth_jet_E", &o_E ); ts -> SetBranchAddress( "truth_jet_phi", &o_phi );
    ts -> SetBranchAddress( "truth_jet_eta", &o_eta ); ts -> SetBranchAddress( "truth_jet_pT", &o_pt );
    ts -> SetBranchAddress( "truth_jet_maxpT_r04", &o_max );
    ts -> SetBranchAddress( "evtsequence", &seq ); ts -> SetBranchAddress( "cent", &cent ); ts -> SetBranchAddress( "zvrtx", &zvrtx );

    std::vector< float > n_E;
    std::vector< float > n_phi;
    std::vector< float > n_eta;
    std::vector< float > n_pt;
    std::vector< float > n_ppt;
    std::vector< float > n_pdr; std::vector< int > n_acc;
    std::vector< int > n_flav; float n_max = -1;
    std::vector< float > d_E;
    std::vector< float > d_phi;
    std::vector< float > d_eta;
    std::vector< float > d_pt; float d_max = -999;
    tout -> Branch( "truth_jet_E", &n_E ); tout -> Branch( "truth_jet_phi", &n_phi ); tout -> Branch( "truth_jet_eta", &n_eta );
    tout -> Branch( "truth_jet_pT", &n_pt ); tout -> Branch( "truth_jet_accept_eta", &n_acc ); tout -> Branch( "truth_jet_flavor", &n_flav );
    tout -> Branch( "truth_jet_parton_pT", &n_ppt ); tout -> Branch( "truth_jet_parton_dr", &n_pdr );
    tout -> Branch( "truth_jet_maxpT_r04", &n_max, "truth_jet_maxpT_r04/F" );
    tout -> Branch( "truth_jet_E_dst", &d_E ); tout -> Branch( "truth_jet_phi_dst", &d_phi ); tout -> Branch( "truth_jet_eta_dst", &d_eta );
    tout -> Branch( "truth_jet_pT_dst", &d_pt ); tout -> Branch( "truth_jet_maxpT_r04_dst", &d_max, "truth_jet_maxpT_r04_dst/F" );

    long n_missing = 0;
    long n_added_tot = 0;
    for ( Long64_t i = 0; i < ts -> GetEntries(); ++i )
    {
        ts -> GetEntry( i );
        auto it = seq2entry.find( seq );
        if ( it == seq2entry.end() ) { ++n_missing; continue; }   // never expected
        td -> GetEntry( it -> second );
        int n_added = 0;
        build( make_input( ti, pythia_event( gm ), 0, &n_added ), pythia_event( gm ), jets, n_max );
        n_added_tot += n_added;

        d_E = *o_E; d_phi = *o_phi; d_eta = *o_eta; d_pt = *o_pt; d_max = o_max;
        n_E.clear(); n_phi.clear(); n_eta.clear(); n_pt.clear(); n_acc.clear(); n_flav.clear(); n_ppt.clear(); n_pdr.clear();
        float lead = -999;
        for ( auto & t : jets )
        {
            n_E.push_back( t.E ); n_phi.push_back( t.phi ); n_eta.push_back( t.eta ); n_pt.push_back( t.pt );
            const bool acc = accept_jet_eta( t.eta, zvrtx, 0.3 );
            n_acc.push_back( acc ); n_flav.push_back( t.flavor ); n_ppt.push_back( t.parton_pt ); n_pdr.push_back( t.parton_dr );
            h_all -> Fill( t.pt );
            if ( cent >= 0 && cent < 100 ) { h_cent -> Fill( cent, t.pt );
}
            if ( acc ) { h_acc -> Fill( t.pt ); lead = std::max( lead, t.pt ); }
        }
        if ( lead > -900 ) { h_lead -> Fill( lead );
}
        tout -> Fill();
    }
    fo.cd();
    tout -> Write();
    h_all -> Write( "h_truth_jet_spectra_all" ); h_acc -> Write( "h_truth_jet_spectra_acc" );
    h_cent -> Write( "h_truth_pt_vs_cent" ); h_lead -> Write( "h_truth_lead_pt" );
    fo.Close();
    std::cout << "events in " << ts -> GetEntries() << " out " << ( ts -> GetEntries() - n_missing ) << " without DST match " << n_missing
              << "; generator particles added to the sPHENIX primaries " << n_added_tot << std::endl;
    return n_missing ? 2 : 0;
}

#endif
