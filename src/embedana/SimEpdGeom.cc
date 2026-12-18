#include "SimEpdGeom.h"

#include <epd/EpdGeom.h>
#include <epd/EpdGeomV2.h>

#include <calobase/TowerInfoDefs.h>

#include <fun4all/Fun4AllReturnCodes.h>

#include <phool/PHCompositeNode.h>
#include <phool/PHIODataNode.h>
#include <phool/PHNodeIterator.h>
#include <phool/PHObject.h>
#include <phool/getClass.h>
#include <phool/phool.h>

#include <array>
#include <cmath>
#include <iostream>

int SimEpdGeom::InitRun(PHCompositeNode *topNode)
{
  if (findNode::getClass<EpdGeom>(topNode, "TOWERGEOM_EPD"))
  {
    if (Verbosity() > 0)
    {
      std::cout << Name() << ": TOWERGEOM_EPD exists, nothing to do" << std::endl;
    }
    return Fun4AllReturnCodes::EVENT_OK;
  }

  PHNodeIterator iter(topNode);
  auto *runNode = dynamic_cast<PHCompositeNode *>(iter.findFirst("PHCompositeNode", "RUN"));
  if (!runNode)
  {
    std::cout << PHWHERE << "RUN node missing" << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }
  PHNodeIterator runiter(runNode);
  auto *detNode = dynamic_cast<PHCompositeNode *>(runiter.findFirst("PHCompositeNode", "EPD"));
  if (!detNode)
  {
    detNode = new PHCompositeNode("EPD");
    runNode->addNode(detNode);
  }

  auto *geom = new EpdGeomV2();
  detNode->addNode(new PHIODataNode<PHObject>(geom, "TOWERGEOM_EPD", "PHObject"));

  // same tile positions as EpdReco::InitRun
  static const std::array<float, 16> tile_r = {6.8, 11.2, 15.6, 20.565, 26.095, 31.625, 37.155, 42.685,
                                               48.215, 53.745, 59.275, 64.805, 70.335, 75.865, 81.395, 86.925};
  static const std::array<float, 2> tile_z = {-316.0, 316.0};
  for (unsigned int ch = 0; ch < 744; ++ch)
  {
    const unsigned int key = TowerInfoDefs::encode_epd(ch);
    const unsigned int rbin = TowerInfoDefs::get_epd_rbin(key);
    const unsigned int phibin = TowerInfoDefs::get_epd_phibin(key);
    geom->set_z(key, tile_z.at(TowerInfoDefs::get_epd_arm(key)));
    geom->set_r(key, tile_r.at(rbin));
    if (rbin == 0)
    {
      geom->set_phi0(key, static_cast<float>(((2 * phibin) + 1) * M_PI / 12));
    }
    else
    {
      geom->set_phi(key, static_cast<float>(((2 * phibin) + 1) * M_PI / 24));
    }
  }
  std::cout << Name() << ": created TOWERGEOM_EPD" << std::endl;
  return Fun4AllReturnCodes::EVENT_OK;
}
