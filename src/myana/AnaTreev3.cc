#include "AnaTreev3.h"
#include "AnaUtils.h"

#include <calobase/TowerInfo.h>
#include <calobase/TowerInfoContainer.h>

#include <calotrigger/MinimumBiasInfo.h>

#include <centrality/CentralityInfo.h>

#include <ffaobjects/EventHeader.h>

#include <ffarawobjects/Gl1Packet.h>

#include <fun4all/Fun4AllReturnCodes.h>
#include <fun4all/PHTFileServer.h>

#include <globalvertex/GlobalVertex.h>
#include <globalvertex/GlobalVertexMap.h>

#include <jetbackground/TowerBackground.h>
#include <jetbackground/TowerRho.h>

#include <jetbase/Jet.h>
#include <jetbase/JetContainer.h>

#include <mbd/MbdOut.h>
#include <mbd/MbdPmtContainer.h>
#include <mbd/MbdPmtHit.h>

#include <phool/PHCompositeNode.h>
#include <phool/getClass.h>
#include <phool/phool.h>

#include <zdcinfo/Zdcinfo.h>

#include <TRandom3.h>
#include <TTree.h>

#include <cmath>
#include <iostream>

AnaTreev3::AnaTreev3( const std::string & outputfile )
  : SubsysReco( "AnaTreev3" )
  , m_output_filename( outputfile )
{
}

void AnaTreev3::add_jets( const std::string & label, const std::string & jet_node, const std::string & tower_prefix )
{
    Collection c;
    c.label = label;
    c.jet_node = jet_node;
    c.tower_prefix = tower_prefix;
    m_coll.push_back( c );
}

void AnaTreev3::add_jet_calib( const std::string & label, const std::string & calib, const std::string & node )
{
    for ( auto & c : m_coll )
    {
        if ( c.label == label )
        {
            c.calib.emplace_back( calib, node );
            return;
        }
    }
    std::cout << "AnaTreev3::add_jet_calib - no jet collection " << label << ", calibration " << calib << " ignored" << std::endl;
}

void AnaTreev3::add_background( const std::string & label, const std::string & node )
{
    Background b;
    b.label = label;
    b.node = node;
    m_backgrounds.push_back( b );
}

void AnaTreev3::add_provenance( const std::string & key, const std::string & value )
{
    m_provenance.emplace_back( key, value );
}

int AnaTreev3::Init( PHCompositeNode * /*topNode*/ )
{
    static const char * const k_layer[3] = { "cemc", "ihcal", "ohcal" };
    static const char * const k_arm[2] = { "S", "N" };

    PHTFileServer::open( m_output_filename, "RECREATE" );
    m_tree = new TTree( "T", "T" );
    auto scalar = [this]( const std::string & name, void * address, const char * type )
    { m_tree -> Branch( name.c_str(), address, ( name + "/" + type ).c_str() ); };

    scalar( "runnumber", &m_runnumber, "I" );
    scalar( "evtsequence", &m_evtsequence, "I" );
    scalar( "is_minbias", &m_is_minbias, "I" );
    scalar( "zvrtx", &m_zvrtx, "F" );
    scalar( "cent", &m_cent, "I" );
    scalar( "cent_f", &m_cent_f, "F" );
    scalar( "mbd_t0", &m_mbd_t0, "F" );
    for ( int a = 0; a < 2; ++a )
    {
        scalar( std::string( "mbd_q_" ) + k_arm[a], &m_mbd_q[a], "F" );
        scalar( std::string( "mbd_t_" ) + k_arm[a], &m_mbd_t[a], "F" );
        scalar( std::string( "mbd_npmt_" ) + k_arm[a], &m_mbd_npmt[a], "I" );
    }
    if ( m_is_data )
    {
        scalar( "bunch_class", &m_bunch_class, "I" );
        scalar( "mbd_t0_corr", &m_mbd_t0_corr, "F" );
        scalar( "scaled_vec", &m_scaled_vec, "l" );
        scalar( "live_vec", &m_live_vec, "l" );
        for ( int a = 0; a < 2; ++a )
        {
            scalar( std::string( "zdc_e_" ) + k_arm[a], &m_zdc_e[a], "F" );
            scalar( std::string( "mbd_pmt_hit_" ) + k_arm[a], &m_pmt_hit[a], "I" );
            scalar( std::string( "mbd_pmt_untimed_" ) + k_arm[a], &m_pmt_untimed[a], "I" );
            scalar( std::string( "mbd_pmt_early_" ) + k_arm[a], &m_pmt_early[a], "I" );
            scalar( std::string( "mbd_pmt_q_untimed_" ) + k_arm[a], &m_pmt_q_untimed[a], "F" );
        }
    }
    for ( int L = 0; L < 3; ++L )
    {
        const std::string layer = k_layer[L];
        scalar( "sumeT_corr_" + layer, &m_sumeT[L], "F" );
        scalar( "sumE_" + layer, &m_sumE[L], "F" );
        scalar( "ngood_" + layer, &m_ngood[L], "I" );
        if ( m_save_towers )
        {
            m_tree -> Branch( ( layer + "_tower_E" ).c_str(), m_tower_E[L], ( layer + "_tower_E[24][64]/F" ).c_str() );
            m_tree -> Branch( ( layer + "_tower_isgood" ).c_str(), m_tower_isgood[L], ( layer + "_tower_isgood[24][64]/I" ).c_str() );
        }
    }
    m_rho_val.assign( m_rho_nodes.size(), 0.0 );
    m_rho_sigma.assign( m_rho_nodes.size(), 0.0 );
    for ( size_t i = 0; i < m_rho_nodes.size(); ++i )
    {
        scalar( "rho_val_" + m_rho_nodes[i], &m_rho_val[i], "F" );
        scalar( "rho_sigma_" + m_rho_nodes[i], &m_rho_sigma[i], "F" );
    }
    for ( auto & b : m_backgrounds )
    {
        scalar( b.label + "_v2", &b.v2, "F" );
        scalar( b.label + "_psi2", &b.psi2, "F" );
        scalar( b.label + "_flowfail", &b.flowfail, "I" );
    }
    if ( m_n_cones > 0 )
    {
        m_tree -> Branch( "rc_eta", &m_rc_eta );
        m_tree -> Branch( "rc_phi", &m_rc_phi );
    }
    for ( auto & c : m_coll )
    {
        scalar( c.label + "_njet", &c.njet, "I" );
        const std::string jet = c.label + "_jet_";
        m_tree -> Branch( ( jet + "pT" ).c_str(), &c.pT );
        m_tree -> Branch( ( jet + "eta" ).c_str(), &c.eta );
        m_tree -> Branch( ( jet + "phi" ).c_str(), &c.phi );
        m_tree -> Branch( ( jet + "E" ).c_str(), &c.E );
        m_tree -> Branch( ( jet + "unsub_pT" ).c_str(), &c.unsub_pT );
        m_tree -> Branch( ( jet + "unsub_E" ).c_str(), &c.unsub_E );
        m_tree -> Branch( ( jet + "emfrac" ).c_str(), &c.emfrac );
        m_tree -> Branch( ( jet + "ihcalfrac" ).c_str(), &c.ihcalfrac );
        c.calib_pT.resize( c.calib.size() );
        for ( size_t i = 0; i < c.calib.size(); ++i )
        {
            m_tree -> Branch( ( jet + "calib_" + c.calib[i].first + "_pT" ).c_str(), &c.calib_pT[i] );
        }
        if ( m_n_cones > 0 )
        {
            m_tree -> Branch( ( c.label + "_rc_pT" ).c_str(), &c.rc_pT );
            m_tree -> Branch( ( c.label + "_rc_pT_raw" ).c_str(), &c.rc_pT_raw );
            for ( int L = 0; L < 3; ++L )
            {
                m_tree -> Branch( ( c.label + "_rc_pT_" + k_layer[L] ).c_str(), &c.rc_pT_layer[L] );
                m_tree -> Branch( ( c.label + "_rc_sumpT_" + k_layer[L] ).c_str(), &c.rc_sumpT_layer[L] );
            }
        }
    }
    if ( !m_truth_jet_node.empty() )
    {
        m_tree -> Branch( "truth_jet_pT", &m_truth_pT );
        m_tree -> Branch( "truth_jet_eta", &m_truth_eta );
        m_tree -> Branch( "truth_jet_phi", &m_truth_phi );
        m_tree -> Branch( "truth_jet_E", &m_truth_E );
    }
    return Fun4AllReturnCodes::EVENT_OK;
}

int AnaTreev3::process_event( PHCompositeNode * topNode )
{
    int ret = fill_event( topNode );
    if ( ret != Fun4AllReturnCodes::EVENT_OK )
    {
        return ret;
    }
    ret = fill_towers( topNode );
    if ( ret != Fun4AllReturnCodes::EVENT_OK )
    {
        return ret;
    }
    throw_cones();
    for ( auto & c : m_coll )
    {
        ret = fill_collection( topNode, c );
        if ( ret != Fun4AllReturnCodes::EVENT_OK )
        {
            return ret;
        }
    }
    for ( size_t i = 0; i < m_rho_nodes.size(); ++i )
    {
        auto * rho = findNode::getClass< TowerRho >( topNode, m_rho_nodes[i] );
        if ( !rho )
        {
            std::cout << PHWHERE << " node " << m_rho_nodes[i] << " missing, Abort!" << std::endl;
            return Fun4AllReturnCodes::ABORTRUN;
        }
        m_rho_val[i] = rho -> get_rho();
        m_rho_sigma[i] = rho -> get_sigma();
    }
    for ( auto & b : m_backgrounds )
    {
        auto * bkg = findNode::getClass< TowerBackground >( topNode, b.node );
        if ( !bkg )
        {
            std::cout << PHWHERE << " node " << b.node << " missing, Abort!" << std::endl;
            return Fun4AllReturnCodes::ABORTRUN;
        }
        b.v2 = bkg -> get_v2();
        b.psi2 = bkg -> get_Psi2();
        b.flowfail = bkg -> get_flow_failure_flag();
    }
    if ( !m_truth_jet_node.empty() )
    {
        m_truth_pT.clear();
        m_truth_eta.clear();
        m_truth_phi.clear();
        m_truth_E.clear();
        auto * truth = findNode::getClass< JetContainer >( topNode, m_truth_jet_node );
        if ( !truth )
        {
            std::cout << PHWHERE << " node " << m_truth_jet_node << " missing, Abort!" << std::endl;
            return Fun4AllReturnCodes::ABORTRUN;
        }
        for ( const auto & jet : *truth )
        {
            m_truth_pT.push_back( jet -> get_pt() );
            m_truth_eta.push_back( jet -> get_eta() );
            m_truth_phi.push_back( jet -> get_phi() );
            m_truth_E.push_back( jet -> get_e() );
        }
    }
    m_tree -> Fill();
    return Fun4AllReturnCodes::EVENT_OK;
}

int AnaTreev3::fill_event( PHCompositeNode * topNode )
{
    auto * header = findNode::getClass< EventHeader >( topNode, "EventHeader" );
    auto * minbias = findNode::getClass< MinimumBiasInfo >( topNode, "MinimumBiasInfo" );
    auto * cent = findNode::getClass< CentralityInfo >( topNode, "CentralityInfo" );
    auto * mbd = findNode::getClass< MbdOut >( topNode, "MbdOut" );
    auto * vertices = findNode::getClass< GlobalVertexMap >( topNode, "GlobalVertexMap" );
    if ( !header || !minbias || !cent || !mbd || !vertices )
    {
        std::cout << PHWHERE << " EventHeader, MinimumBiasInfo, CentralityInfo, MbdOut or GlobalVertexMap missing, Abort!" << std::endl;
        return Fun4AllReturnCodes::ABORTRUN;
    }
    m_runnumber = header -> get_RunNumber();
    m_evtsequence = header -> get_EvtSequence();
    m_is_minbias = minbias -> isAuAuMinimumBias() ? 1 : 0;

    // the MBD vertex, the one the jets are reconstructed with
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
        return Fun4AllReturnCodes::ABORTEVENT;
    }

    const bool has_cent = cent -> has_centrality_bin( CentralityInfo::PROP::mbd_NS );
    m_cent = has_cent ? cent -> get_centrality_bin( CentralityInfo::PROP::mbd_NS ) : -1;
    m_cent_f = cent -> has_centile( CentralityInfo::PROP::mbd_NS ) ? cent -> get_centile( CentralityInfo::PROP::mbd_NS ) : -1.0;

    for ( int a = 0; a < 2; ++a )
    {
        m_mbd_q[a] = mbd -> get_q( a );
        m_mbd_t[a] = mbd -> get_time( a );
        m_mbd_npmt[a] = mbd -> get_npmt( a );
    }
    m_mbd_t0 = mbd -> get_t0();
    if ( !m_is_data )
    {
        return Fun4AllReturnCodes::EVENT_OK;
    }

    m_bunch_class = minbias -> getBunchClass();
    m_mbd_t0_corr = minbias -> getT0Corrected();
    auto * gl1 = findNode::getClass< Gl1Packet >( topNode, "14001" );
    auto * zdc = findNode::getClass< Zdcinfo >( topNode, "Zdcinfo" );
    auto * pmts = findNode::getClass< MbdPmtContainer >( topNode, "MbdPmtContainer" );
    if ( !gl1 || !zdc || !pmts )
    {
        std::cout << PHWHERE << " GL1 packet, Zdcinfo or MbdPmtContainer missing, Abort!" << std::endl;
        return Fun4AllReturnCodes::ABORTRUN;
    }
    m_scaled_vec = gl1 -> getScaledVector();
    m_live_vec = gl1 -> getLiveVector();
    for ( int a = 0; a < 2; ++a )
    {
        m_zdc_e[a] = zdc -> get_zdc_energy( a );
        m_pmt_hit[a] = 0;
        m_pmt_untimed[a] = 0;
        m_pmt_early[a] = 0;
        m_pmt_q_untimed[a] = 0.0;
    }
    // definitions of AnaTreev2: hit = q > 0.5, untimed = hit without a TDC, early = charge time < -8 ns
    for ( int i = 0; i < pmts -> get_npmt(); ++i )
    {
        auto * hit = pmts -> get_pmt( i );
        if ( !hit || !( hit -> get_q() > 0.5 ) )
        {
            continue;
        }
        const int a = ( i < 64 ) ? 0 : 1;
        ++m_pmt_hit[a];
        if ( std::isfinite( hit -> get_tq() ) && hit -> get_tq() < -8.0 )
        {
            ++m_pmt_early[a];
        }
        if ( hit -> get_badtdc() != 0 )
        {
            ++m_pmt_untimed[a];
            m_pmt_q_untimed[a] += hit -> get_q();
        }
    }
    return Fun4AllReturnCodes::EVENT_OK;
}

int AnaTreev3::fill_towers( PHCompositeNode * topNode )
{
    static const char * const k_node[3] = { "TOWERINFO_CALIB_CEMC_RETOWER", "TOWERINFO_CALIB_HCALIN", "TOWERINFO_CALIB_HCALOUT" };
    static const AnaUtils::CaloType k_calo[3] = { AnaUtils::CaloType::CEMC, AnaUtils::CaloType::HCALIN, AnaUtils::CaloType::HCALOUT };
    for ( int L = 0; L < 3; ++L )
    {
        auto * towers = findNode::getClass< TowerInfoContainer >( topNode, k_node[L] );
        if ( !towers )
        {
            std::cout << PHWHERE << " node " << k_node[L] << " missing, Abort!" << std::endl;
            return Fun4AllReturnCodes::ABORTRUN;
        }
        m_sumE[L] = 0.0;
        m_ngood[L] = 0;
        for ( unsigned int ch = 0; ch < towers -> size(); ++ch )
        {
            auto * tower = towers -> get_tower_at_channel( ch );
            const auto key = towers -> encode_key( ch );
            const int ieta = towers -> getTowerEtaBin( key );
            const int iphi = towers -> getTowerPhiBin( key );
            const bool good = tower -> get_isGood();
            m_tower_E[L][ieta][iphi] = tower -> get_energy();
            m_tower_isgood[L][ieta][iphi] = good ? 1 : 0;
            if ( good )
            {
                m_sumE[L] += tower -> get_energy();
                ++m_ngood[L];
            }
        }
        m_sumeT[L] = AnaUtils::calc_sumeT( k_calo[L], m_zvrtx, m_tower_E[L], m_tower_isgood[L] );
    }
    return Fun4AllReturnCodes::EVENT_OK;
}

void AnaTreev3::throw_cones()
{
    // same generator state and positions as AnaTreev2::ThrowRandomConePositions
    m_rc_eta.clear();
    m_rc_phi.clear();
    TRandom3 rng( ( static_cast< unsigned int >( m_runnumber ) * 1000003U + static_cast< unsigned int >( m_evtsequence ) ) ^ 0x9e3779b9U );
    for ( int ic = 0; ic < m_n_cones; ++ic )
    {
        for ( int tries = 0; tries < 200; ++tries )
        {
            const float eta = rng.Uniform( -1.1, 1.1 );
            if ( AnaUtils::accept_jet_eta( eta, m_zvrtx, m_jet_radius ) )
            {
                m_rc_eta.push_back( eta );
                m_rc_phi.push_back( rng.Uniform( -M_PI, M_PI ) );
                break;
            }
        }
    }
}

int AnaTreev3::fill_collection( PHCompositeNode * topNode, Collection & c )
{
    static const char * const k_layer[3] = { "_CEMC_RETOWER_SUB1", "_HCALIN_SUB1", "_HCALOUT_SUB1" };
    static const AnaUtils::CaloType k_calo[3] = { AnaUtils::CaloType::CEMC, AnaUtils::CaloType::HCALIN, AnaUtils::CaloType::HCALOUT };

    for ( auto * v : { &c.pT, &c.eta, &c.phi, &c.E, &c.unsub_pT, &c.unsub_E, &c.emfrac, &c.ihcalfrac, &c.rc_pT, &c.rc_pT_raw, &c.rc_pT_layer[0], &c.rc_pT_layer[1], &c.rc_pT_layer[2], &c.rc_sumpT_layer[0], &c.rc_sumpT_layer[1], &c.rc_sumpT_layer[2] } )
    {
        v -> clear();
    }
    for ( auto & v : c.calib_pT )
    {
        v.clear();
    }

    auto * jets = findNode::getClass< JetContainer >( topNode, c.jet_node );
    TowerInfoContainer * towers[3] {};
    for ( int L = 0; L < 3; ++L )
    {
        towers[L] = findNode::getClass< TowerInfoContainer >( topNode, c.tower_prefix + k_layer[L] );
    }
    if ( !jets || !towers[0] || !towers[1] || !towers[2] )
    {
        std::cout << PHWHERE << " jets " << c.jet_node << " or towers " << c.tower_prefix << "_* missing, Abort!" << std::endl;
        return Fun4AllReturnCodes::ABORTRUN;
    }
    std::vector< JetContainer * > calib {};
    for ( const auto & [ name, node ] : c.calib )
    {
        calib.push_back( findNode::getClass< JetContainer >( topNode, node ) );
        // JetCalib writes one calibrated jet per input jet, in input order
        if ( !calib.back() || calib.back() -> size() != jets -> size() )
        {
            std::cout << PHWHERE << " " << node << " missing or not parallel to " << c.jet_node << ", Abort!" << std::endl;
            return Fun4AllReturnCodes::ABORTRUN;
        }
    }

    // random cones on the subtracted towers; "raw" = the same towers before the subtraction. pT = size of the vector sum,
    // sumpT = signed scalar sum of the tower pT (its mean tests the subtraction)
    for ( size_t ic = 0; ic < m_rc_eta.size(); ++ic )
    {
        double px[3] {};
        double py[3] {};
        double px_raw = 0;
        double py_raw = 0;
        for ( int L = 0; L < 3; ++L )
        {
            double sumpt = 0;
            for ( unsigned int ch = 0; ch < towers[L] -> size(); ++ch )
            {
                const auto key = towers[L] -> encode_key( ch );
                const int ieta = towers[L] -> getTowerEtaBin( key );
                const float eta = AnaUtils::get_corrected_calo_eta( k_calo[L], ieta, m_zvrtx );
                if ( std::abs( eta - m_rc_eta[ic] ) > m_jet_radius )
                {
                    continue;
                }
                const int iphi = towers[L] -> getTowerPhiBin( key );
                const float phi = AnaUtils::get_calo_phi( k_calo[L], iphi );
                auto * tower = towers[L] -> get_tower_at_channel( ch );
                if ( !tower -> get_isGood() || AnaUtils::calc_dr( m_rc_eta[ic], m_rc_phi[ic], eta, phi ) > m_jet_radius )
                {
                    continue;
                }
                const double pt = tower -> get_energy() / std::cosh( eta );
                const double pt_raw = m_tower_E[L][ieta][iphi] / std::cosh( eta );
                sumpt += pt;
                px[L] += pt * std::cos( phi );
                py[L] += pt * std::sin( phi );
                px_raw += pt_raw * std::cos( phi );
                py_raw += pt_raw * std::sin( phi );
            }
            c.rc_pT_layer[L].push_back( std::hypot( px[L], py[L] ) );
            c.rc_sumpT_layer[L].push_back( sumpt );
        }
        c.rc_pT.push_back( std::hypot( px[0] + px[1] + px[2], py[0] + py[1] + py[2] ) );
        c.rc_pT_raw.push_back( std::hypot( px_raw, py_raw ) );
    }

    c.njet = static_cast< int >( jets -> size() );
    unsigned int ijet = 0;
    for ( const auto & jet : *jets )
    {
        const unsigned int i = ijet++;
        // without a calibration the threshold applies to the jet's own pT
        bool keep = calib.empty() && jet -> get_pt() >= m_min_calib_pt;
        for ( auto * cont : calib )
        {
            keep = keep || cont -> get_jet( i ) -> get_pt() >= m_min_calib_pt;
        }
        if ( !keep )
        {
            continue;
        }
        double px = 0;
        double py = 0;
        double e = 0;
        for ( const auto & [ src, ch ] : jet -> get_comp_vec() )
        {
            int L = -1;
            if ( src == Jet::CEMC_TOWERINFO_SUB1 ) { L = 0; }
            if ( src == Jet::HCALIN_TOWERINFO_SUB1 ) { L = 1; }
            if ( src == Jet::HCALOUT_TOWERINFO_SUB1 ) { L = 2; }
            if ( L < 0 || !towers[L] -> get_tower_at_channel( ch ) -> get_isGood() )
            {
                continue;
            }
            const auto key = towers[L] -> encode_key( ch );
            const int ieta = towers[L] -> getTowerEtaBin( key );
            const int iphi = towers[L] -> getTowerPhiBin( key );
            const double pt = m_tower_E[L][ieta][iphi] / std::cosh( AnaUtils::get_corrected_calo_eta( k_calo[L], ieta, m_zvrtx ) );
            const double phi = AnaUtils::get_calo_phi( k_calo[L], iphi );
            px += pt * std::cos( phi );
            py += pt * std::sin( phi );
            e += m_tower_E[L][ieta][iphi];
        }
        c.pT.push_back( jet -> get_pt() );
        c.eta.push_back( jet -> get_eta() );
        c.phi.push_back( jet -> get_phi() );
        c.E.push_back( jet -> get_e() );
        c.unsub_pT.push_back( std::hypot( px, py ) );
        c.unsub_E.push_back( e );
        c.emfrac.push_back( jet -> get_emcal_frac() );
        c.ihcalfrac.push_back( jet -> get_ihcal_frac() );
        for ( size_t k = 0; k < calib.size(); ++k )
        {
            c.calib_pT[k].push_back( calib[k] -> get_jet( i ) -> get_pt() );
        }
    }
    return Fun4AllReturnCodes::EVENT_OK;
}

int AnaTreev3::End( PHCompositeNode * /*topNode*/ )
{
    PHTFileServer::cd( m_output_filename );
    m_tree -> Write();
    std::string key;
    std::string value;
    auto * prov = new TTree( "provenance", "provenance" );
    prov -> Branch( "key", &key );
    prov -> Branch( "value", &value );
    for ( const auto & [ k, v ] : m_provenance )
    {
        key = k;
        value = v;
        prov -> Fill();
    }
    prov -> Write();
    PHTFileServer::close();
    return Fun4AllReturnCodes::EVENT_OK;
}
