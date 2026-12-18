#ifndef MYANA_SIMEPDGEOM_H
#define MYANA_SIMEPDGEOM_H

#include <fun4all/SubsysReco.h>

#include <string>

class PHCompositeNode;

/// Creates the sEPD tile geometry node TOWERGEOM_EPD in simulation, where the DSTs do not
/// carry it and EpdReco cannot run (it needs the raw TOWERS_SEPD). EventPlaneReco needs
/// the node. The tile positions are those EpdReco and PHG4EPDModuleReco fill
/// (offline/packages/epd/EpdReco.cc). Does nothing if the node already exists.
class SimEpdGeom : public SubsysReco
{
 public:
  explicit SimEpdGeom(const std::string &name = "SimEpdGeom")
    : SubsysReco(name)
  {
  }
  ~SimEpdGeom() override = default;

  int InitRun(PHCompositeNode *topNode) override;
};

#endif
