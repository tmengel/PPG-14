#ifndef _HIJSUMET_H_
#define _HIJSUMET_H_

// HIJING-only sum E_T of one embedded event, for Tanner's order of 12-13 (step 4). Never the embedded reco sum E_T.
// Two SubsysReco, header-only, used by Fun4All_HijSumET_v1.C:
//   HijStatusCopy: copies the tower status of TOWERINFO_CALIB_<layer> (after EmcalMask) onto TOWERINFO_CALIB_HIJ_<layer>,
//     so RetowerCEMC on the HIJ EMCal towers sees the same dead / masked towers as the tree maker (AnaTreev3) did.
//   HijSumETTree: after RetowerCEMC with prefix TOWERINFO_CALIB_HIJ, sums E / cosh(eta) of the good towers of
//     TOWERINFO_CALIB_HIJ_CEMC_RETOWER, _HCALIN, _HCALOUT per layer exactly as AnaUtils::calc_sumeT (MBD z vertex as AnaTreev3,
//     events without one are skipped as there), unscaled. The per-layer scales act linearly on the HIJ towers
//     (HijingTowerScale: tower += (s - 1) x HIJ tower), so the scaled value is s_L x unscaled, computed later.
//   Also stores the embedded (combined) sum E_T recomputed the same way, sumeT_emb, as a check against the tree
//   (scaled trees: sumeT_emb_tree = sumeT_emb + (s - 1) sumeT_hij per layer).
// Tree "hij": segment (= 2 x DST segment + half, as embed_skim_v3.C), event_id (= evtsequence), zvrtx, sumeT_hij[3], sumeT_emb[3].

#include <calobase/TowerInfo.h>
#include <calobase/TowerInfoContainer.h>

#include <fun4all/Fun4AllReturnCodes.h>
#include <fun4all/SubsysReco.h>

#include <ffaobjects/EventHeader.h>

#include <globalvertex/GlobalVertex.h>
#include <globalvertex/GlobalVertexMap.h>

#include <myana/AnaUtils.h>

#include <phool/getClass.h>

#include <TFile.h>
#include <TTree.h>

#include <cmath>
#include <iostream>
#include <string>

class HijStatusCopy : public SubsysReco
{
 public:
    HijStatusCopy()
        : SubsysReco( "HijStatusCopy" )
    {
    }
    ~HijStatusCopy() override = default;
    int process_event( PHCompositeNode * topNode ) override
    {
        for ( const std::string & layer : { "CEMC", "HCALIN", "HCALOUT" } )
        {
            auto * comb = findNode::getClass< TowerInfoContainer >( topNode, "TOWERINFO_CALIB_" + layer );
            auto * hij = findNode::getClass< TowerInfoContainer >( topNode, "TOWERINFO_CALIB_HIJ_" + layer );
            if ( !comb || !hij || comb -> size() != hij -> size() )
            {
                std::cout << "HijStatusCopy::process_event - missing or different TOWERINFO_CALIB(_HIJ)_" << layer << std::endl;
                return Fun4AllReturnCodes::ABORTRUN;
            }
            for ( unsigned int ch = 0; ch < comb -> size(); ++ch )
            {
                hij -> get_tower_at_channel( ch ) -> set_status( comb -> get_tower_at_channel( ch ) -> get_status() );
            }
        }
        return Fun4AllReturnCodes::EVENT_OK;
    }
};

class HijSumETTree : public SubsysReco
{
 public:
    HijSumETTree( const std::string & outfile, const int segment )
        : SubsysReco( "HijSumETTree" )
        , m_outfile( outfile )
        , m_segment( segment )
    {
    }
    ~HijSumETTree() override = default;
    int Init( PHCompositeNode * /*topNode*/ ) override
    {
        m_file = TFile::Open( m_outfile.c_str(), "RECREATE" );
        m_tree = new TTree( "hij", "HIJING-only sum E_T per embedded event" );
        m_tree -> Branch( "segment", &m_segment, "segment/I" );
        m_tree -> Branch( "event_id", &m_event_id, "event_id/I" );
        m_tree -> Branch( "zvrtx", &m_zvrtx, "zvrtx/F" );
        m_tree -> Branch( "sumeT_hij", m_sumet_hij, "sumeT_hij[3]/F" );
        m_tree -> Branch( "sumeT_emb", m_sumet_emb, "sumeT_emb[3]/F" );
        return Fun4AllReturnCodes::EVENT_OK;
    }
    int process_event( PHCompositeNode * topNode ) override
    {
        ++m_nevents;
        auto * header = findNode::getClass< EventHeader >( topNode, "EventHeader" );
        auto * vertices = findNode::getClass< GlobalVertexMap >( topNode, "GlobalVertexMap" );
        if ( !header || !vertices )
        {
            std::cout << "HijSumETTree::process_event - no EventHeader or GlobalVertexMap" << std::endl;
            return Fun4AllReturnCodes::ABORTRUN;
        }
        bool has_vertex = false;
        for ( const auto & [ id, vertex ] : *vertices )
        {
            const auto mbd_vertex = vertex -> find_vertexes( GlobalVertex::MBD );
            if ( mbd_vertex != vertex -> end_vertexes() && !mbd_vertex -> second.empty() )
            {
                m_zvrtx = mbd_vertex -> second.front() -> get_z();
                has_vertex = std::isfinite( m_zvrtx );
                break;
            }
        }
        if ( !has_vertex )
        {
            return Fun4AllReturnCodes::EVENT_OK;
        }
        m_event_id = header -> get_EvtSequence();
        static const char * const k_layer[3] = { "CEMC_RETOWER", "HCALIN", "HCALOUT" };
        static const AnaUtils::CaloType k_calo[3] = { AnaUtils::CaloType::CEMC, AnaUtils::CaloType::HCALIN, AnaUtils::CaloType::HCALOUT };
        for ( int L = 0; L < 3; ++L )
        {
            for ( int which = 0; which < 2; ++which )
            {
                const std::string node = std::string( which == 0 ? "TOWERINFO_CALIB_HIJ_" : "TOWERINFO_CALIB_" ) + k_layer[L];
                auto * towers = findNode::getClass< TowerInfoContainer >( topNode, node );
                if ( !towers )
                {
                    std::cout << "HijSumETTree::process_event - no " << node << std::endl;
                    return Fun4AllReturnCodes::ABORTRUN;
                }
                for ( unsigned int ch = 0; ch < towers -> size(); ++ch )
                {
                    auto * tower = towers -> get_tower_at_channel( ch );
                    const auto key = towers -> encode_key( ch );
                    const int ieta = towers -> getTowerEtaBin( key );
                    const int iphi = towers -> getTowerPhiBin( key );
                    m_e[ieta][iphi] = tower -> get_energy();
                    m_good[ieta][iphi] = tower -> get_isGood() ? 1 : 0;
                }
                ( which == 0 ? m_sumet_hij : m_sumet_emb )[L] = AnaUtils::calc_sumeT( k_calo[L], m_zvrtx, m_e, m_good );
            }
        }
        m_tree -> Fill();
        ++m_nfilled;
        return Fun4AllReturnCodes::EVENT_OK;
    }
    int End( PHCompositeNode * /*topNode*/ ) override
    {
        m_file -> cd();
        m_tree -> Write();
        m_file -> Close();
        std::cout << "HijSumETTree::End - " << m_nevents << " events, " << m_nfilled << " written" << std::endl;
        return Fun4AllReturnCodes::EVENT_OK;
    }

 private:
    std::string m_outfile;
    int m_segment { 0 };
    int m_event_id { 0 };
    float m_zvrtx { 0.0 };
    float m_sumet_hij[3] { 0.0, 0.0, 0.0 };
    float m_sumet_emb[3] { 0.0, 0.0, 0.0 };
    float m_e[24][64] {};
    int m_good[24][64] {};
    long m_nevents { 0 };
    long m_nfilled { 0 };
    TFile * m_file { nullptr };
    TTree * m_tree { nullptr };
};

#endif
