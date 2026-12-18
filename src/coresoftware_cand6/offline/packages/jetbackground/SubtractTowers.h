#ifndef JETBACKGROUND_SUBTRACTTOWERS_H
#define JETBACKGROUND_SUBTRACTTOWERS_H

//===========================================================
/// \file SubtractTowers.h
/// \brief creates new UE-subtracted towers
/// \author Dennis V. Perepelitsa
//===========================================================

#include <fun4all/SubsysReco.h>

#include <cstdint>
#include <string>

// forward declarations
class PHCompositeNode;
class TowerInfo;

/// \class SubtractTowers
///
/// \brief creates new UE-subtracted towers
///
/// Using a previously determined background UE density, this module
/// constructs a new set of towers by subtracting the background from
/// existing raw towers
///
class SubtractTowers : public SubsysReco
{
 public:
  SubtractTowers(const std::string &name = "SubtractTowers");
  ~SubtractTowers() override {}

  int InitRun(PHCompositeNode *topNode) override;
  int process_event(PHCompositeNode *topNode) override;
  int End(PHCompositeNode *topNode) override;

  void SetFlowModulation(bool use_flow_modulation) { _use_flow_modulation = use_flow_modulation; }
  // deprecated: TowerInfo input is always used (prints a warning, no effect)
  void set_towerinfo(bool use_towerinfo);
  void set_towerNodePrefix(const std::string &prefix)
  {
    m_towerNodePrefix = prefix;
    return;
  }
  // input tower / geometry nodes; an empty tower node (default) means
  // m_towerNodePrefix + "_CEMC_RETOWER" / "_HCALIN" / "_HCALOUT"
  void set_emcal_input_node(const std::string &name) { m_emcal_input_node = name; }
  void set_ihcal_input_node(const std::string &name) { m_ihcal_input_node = name; }
  void set_ohcal_input_node(const std::string &name) { m_ohcal_input_node = name; }
  void set_ihcal_geom_node(const std::string &name) { m_ihcal_geom_node = name; }
  void set_ohcal_geom_node(const std::string &name) { m_ohcal_geom_node = name; }
  // output tower nodes; empty (default) means
  // m_towerNodePrefix + "_CEMC_RETOWER_SUB1" / "_HCALIN_SUB1" / "_HCALOUT_SUB1"
  void set_emcal_output_node(const std::string &name) { m_emcal_output_node = name; }
  void set_ihcal_output_node(const std::string &name) { m_ihcal_output_node = name; }
  void set_ohcal_output_node(const std::string &name) { m_ohcal_output_node = name; }
  // EMCal: subtract the UE of the live area of a retowered tower only,
  // UE * (1 - dead) * n_good / sum_good (1 - dead) per eta ring, the dead fraction
  // being what RetowerCEMC stores as chi2; the ring's total UE is unchanged, so a
  // calibration averaged over all good towers of the ring stays valid. Use the same setting for
  // CopyAndSubtractJets of the same chain. Not with RetowerCEMC::set_do_rescale(true), whose towers
  // already carry the full-area energy: InitRun refuses that combination (ABORTRUN).
  void set_ue_live_fraction(bool on) { _ue_live_fraction = on; }
  // a non-finite dead fraction (chi2 of a retowered tower, e.g. a TowerInfov4 container that packs it
  // into 8 bits) is taken as 0 (fully live); counted, one message
  uint64_t get_n_nonfinite_dead_fraction() const { return m_n_nonfinite_dead; }

  void set_inputTowerBackgroundNode(const std::string &nodeName)
  {
    m_towerBackgroundNode = nodeName;
  }

 private:
  int CreateNode(PHCompositeNode *topNode);

  bool _use_flow_modulation{false};
  bool _ue_live_fraction{false};
  uint64_t m_n_nonfinite_dead{0};
  // dead fraction of a retowered EMCal tower (its chi2) in [0, 1], 0 if not finite (counted if count)
  float dead_fraction(TowerInfo *tower, bool count);
  std::string m_towerNodePrefix{"TOWERINFO_CALIB"};
  std::string m_towerBackgroundNode{"TowerInfoBackground_Sub2"};
  std::string m_emcal_input_node;
  std::string m_ihcal_input_node;
  std::string m_ohcal_input_node;
  std::string m_ihcal_geom_node{"TOWERGEOM_HCALIN"};
  std::string m_ohcal_geom_node{"TOWERGEOM_HCALOUT"};
  std::string emcal_input_node() const { return m_emcal_input_node.empty() ? m_towerNodePrefix + "_CEMC_RETOWER" : m_emcal_input_node; }
  std::string ihcal_input_node() const { return m_ihcal_input_node.empty() ? m_towerNodePrefix + "_HCALIN" : m_ihcal_input_node; }
  std::string ohcal_input_node() const { return m_ohcal_input_node.empty() ? m_towerNodePrefix + "_HCALOUT" : m_ohcal_input_node; }
  std::string m_emcal_output_node;
  std::string m_ihcal_output_node;
  std::string m_ohcal_output_node;
  std::string emcal_output_node() const { return m_emcal_output_node.empty() ? m_towerNodePrefix + "_CEMC_RETOWER_SUB1" : m_emcal_output_node; }
  std::string ihcal_output_node() const { return m_ihcal_output_node.empty() ? m_towerNodePrefix + "_HCALIN_SUB1" : m_ihcal_output_node; }
  std::string ohcal_output_node() const { return m_ohcal_output_node.empty() ? m_towerNodePrefix + "_HCALOUT_SUB1" : m_ohcal_output_node; }
  std::string EMTowerName;
  std::string IHTowerName;
  std::string OHTowerName;
};

#endif
