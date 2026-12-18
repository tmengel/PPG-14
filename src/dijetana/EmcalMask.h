#ifndef EMCALMASK_H
#define EMCALMASK_H

// Sets EMCal towers of the embedding bad from a map of jstgtf03 (TH2 bad_CEMC, ieta x iphi, 1 = dead in the data run), on TOWERINFO_CALIB_CEMC before
// RetowerCEMC. Energies are left as they are. Same action as TowerMaskFromMap (jstg03/qa/full_qa/batch2/code/src/rhocalib), EMCal only.

#include <calobase/TowerInfo.h>
#include <calobase/TowerInfoContainer.h>
#include <calobase/TowerInfoDefs.h>

#include <fun4all/Fun4AllReturnCodes.h>
#include <fun4all/SubsysReco.h>

#include <phool/getClass.h>

#include <TFile.h>
#include <TH2.h>

#include <iostream>
#include <string>
#include <vector>

class EmcalMask : public SubsysReco
{
 public:
    explicit EmcalMask( const std::string & mapfile )
        : SubsysReco( "EmcalMask" )
        , m_mapfile( mapfile )
    {
    }

    int InitRun( PHCompositeNode * /*topNode*/ ) override
    {
        TFile f( m_mapfile.c_str() );
        auto * h = f.IsZombie() ? nullptr : dynamic_cast< TH2 * >( f.Get( "bad_CEMC" ) );
        if ( !h || h -> GetNbinsX() != 96 || h -> GetNbinsY() != 256 )
        {
            std::cout << "EmcalMask::InitRun - no 96 x 256 map bad_CEMC in " << m_mapfile << std::endl;
            return Fun4AllReturnCodes::ABORTRUN;
        }
        m_keys.clear();
        for ( int ieta = 0; ieta < 96; ++ieta )
        {
            for ( int iphi = 0; iphi < 256; ++iphi )
            {
                if ( h -> GetBinContent( ieta + 1, iphi + 1 ) > 0.5 )
                {
                    m_keys.push_back( TowerInfoDefs::encode_emcal( ieta, iphi ) );
                }
            }
        }
        std::cout << "EmcalMask::InitRun - " << m_keys.size() << " EMCal towers masked, " << m_mapfile << std::endl;
        return Fun4AllReturnCodes::EVENT_OK;
    }

    int process_event( PHCompositeNode * topNode ) override
    {
        auto * towers = findNode::getClass< TowerInfoContainer >( topNode, "TOWERINFO_CALIB_CEMC" );
        if ( !towers )
        {
            std::cout << "EmcalMask::process_event - no TOWERINFO_CALIB_CEMC" << std::endl;
            return Fun4AllReturnCodes::ABORTRUN;
        }
        for ( const unsigned int key : m_keys )
        {
            towers -> get_tower_at_key( key ) -> set_isHot( true );
        }
        return Fun4AllReturnCodes::EVENT_OK;
    }

 private:
    std::string m_mapfile;
    std::vector< unsigned int > m_keys;
};

#endif
