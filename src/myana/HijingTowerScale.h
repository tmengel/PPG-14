#ifndef MYANA_HIJINGTOWERSCALE_H
#define MYANA_HIJINGTOWERSCALE_H

#include <fun4all/SubsysReco.h>

#include <string>

class PHCompositeNode;
class TowerInfoContainer;
class TH1;

/// \class HijingTowerScale
///
/// \brief Scales the HIJING part of embedded simulation towers, layer by layer.
///
/// For each layer (CEMC, HCALIN, HCALOUT) it reads the embedded towers
/// <in_prefix>_<layer> (PYTHIA + HIJING + noise) and the HIJING-only towers
/// <hijing_prefix>_<layer> of the same event, and writes <out_prefix>_<layer>:
///   E_out = E_in + (scale_layer - 1) x E_hijing
/// with time, status and channel layout copied from the input tower. The
/// PYTHIA signal and the noise are not scaled. A tower that is not good in
/// either container is copied unchanged. Run it before RetowerCEMC and the
/// jet reconstruction, with their tower prefix set to out_prefix. With
/// out_prefix = in_prefix the input towers are scaled in place (for modules
/// that read TOWERINFO_CALIB by name); the HIJING towers must then be another
/// container.
class HijingTowerScale : public SubsysReco
{
 public:
  explicit HijingTowerScale(const std::string &name = "HijingTowerScale");
  ~HijingTowerScale() override = default;

  int InitRun(PHCompositeNode *topNode) override;
  int process_event(PHCompositeNode *topNode) override;
  int End(PHCompositeNode *topNode) override;

  void set_input_tower_prefix(const std::string &p) { m_in_prefix = p; }
  void set_hijing_tower_prefix(const std::string &p) { m_hij_prefix = p; }
  void set_output_tower_prefix(const std::string &p) { m_out_prefix = p; }
  /// scale of the HIJING energy per layer (1 = unchanged)
  void set_scales(const float cemc, const float hcalin, const float hcalout)
  {
    m_scale[0] = cemc;
    m_scale[1] = hcalin;
    m_scale[2] = hcalout;
  }
  /// centrality-dependent scales (2026-11-21): histograms <hist_prefix>_cemc / _ihcal / _ohcal of file, scale against
  /// centrality in 1 % bins (bin content <= 0, or centrality outside the axis or not available: the flat scale of
  /// set_scales is used). The centrality is the mbd_NS bin of the node cent_node.
  void set_scale_file(const std::string &file, const std::string &hist_prefix, const std::string &cent_node = "CentralityInfo")
  {
    m_scale_file = file;
    m_scale_hist = hist_prefix;
    m_cent_node = cent_node;
  }

 private:
  static constexpr int k_nlayers = 3;

  std::string m_in_prefix{"TOWERINFO_CALIB"};
  std::string m_hij_prefix{"TOWERINFO_CALIB_HIJ"};
  std::string m_out_prefix{"TOWERINFO_SCALED"};
  float m_scale[k_nlayers]{1.0, 1.0, 1.0};

  TowerInfoContainer *m_in_towers[k_nlayers]{nullptr, nullptr, nullptr};
  TowerInfoContainer *m_hij_towers[k_nlayers]{nullptr, nullptr, nullptr};
  TowerInfoContainer *m_out_towers[k_nlayers]{nullptr, nullptr, nullptr};

  std::string m_scale_file;
  std::string m_scale_hist;
  std::string m_cent_node{"CentralityInfo"};
  TH1 *m_scale_vs_cent[k_nlayers]{nullptr, nullptr, nullptr};
  long m_nflat{0};
  long m_nevents{0};
  long m_nunscaled[k_nlayers]{0, 0, 0};
  double m_sum_in[k_nlayers]{0, 0, 0};
  double m_sum_hij[k_nlayers]{0, 0, 0};
  double m_sum_out[k_nlayers]{0, 0, 0};
};

#endif  // MYANA_HIJINGTOWERSCALE_H
