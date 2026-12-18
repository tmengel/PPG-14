#ifndef RHOCALSEL_RHOCALMINBIASSELECT_H
#define RHOCALSEL_RHOCALMINBIASSELECT_H

#include <fun4all/SubsysReco.h>

#include <cstdint>
#include <map>
#include <string>
#include <vector>

class PHCompositeNode;
class MinimumBiasInfo;

/// \class RhoCalMinBiasSelect
///
/// \brief Minimum-bias definition of a dataset for the rho UE calibration, written as
/// MinimumBiasInfo nodes that the calibration makers (RhoUECalibBase::set_minbias_node) read
///
/// An event passes when
///   - one of the GL1 scaled trigger bits is set (set_trigger_bits; the MBD N&S minimum-bias
///     triggers of the dataset), and
///   - the MinimumBiasClassifier accepts it (set_use_classifier, default on; off for pp, where
///     the trigger and the vertex are the definition), and
///   - both MBD arms have at least set_min_mbd_hits() PMTs (default 0 = no cut).
/// Each output class (add_class) adds a bunch-crossing requirement and writes the node
/// "MinimumBiasInfo_<label>" with isAuAuMinimumBias() = passed. The bunch class of an event is
/// the classifier's (MinimumBiasInfo::getBunchClass, when its CentralityScale payload has bunch
/// classes), else from t0' = MbdOut t0 - main-bunch centre of the run (set_t0_table: the knee
/// table, columns "run knee knee_err sigma chi2ndf status events t0 t0_rms"): main |t0'| <=
/// spacing / 2, m5 / p5 the next bunch on either side, none beyond. Without either, every
/// event is in the main bunch and a class that asks for another bunch aborts the run.
/// The vertex range is the makers' own cut (class range in z).
class RhoCalMinBiasSelect : public SubsysReco
{
 public:
  enum BUNCH
  {
    ANY = 0,   // every bunch with a class (main, m5, p5)
    MAIN = 1,
    M5 = 2,
    P5 = 3,
    SEC = 4,    // m5 or p5
    ALLT0 = 5,  // no bunch requirement at all (also events outside the three windows)
    OUT = 6     // outside the three windows (none)
  };

  explicit RhoCalMinBiasSelect(const std::string &name = "RhoCalMinBiasSelect");
  ~RhoCalMinBiasSelect() override = default;

  int InitRun(PHCompositeNode *topNode) override;
  int process_event(PHCompositeNode *topNode) override;
  int End(PHCompositeNode *topNode) override;

  void set_use_classifier(const bool val) { m_use_classifier = val; }
  void set_input_node(const std::string &name) { m_input_node = name; }
  void set_mbd_node(const std::string &name) { m_mbd_node = name; }
  void set_trigger_bits(const std::vector<int> &bits) { m_trigger_bits = bits; }
  void set_min_mbd_hits(const int n) { m_min_hits = n; }
  void set_t0_table(const std::string &file) { m_t0_table = file; }
  void set_bunch_spacing(const double ns) { m_spacing = ns; }
  void add_class(const std::string &label, const BUNCH bunch) { m_classes.emplace_back(label, bunch); }

  static std::string node_name(const std::string &label) { return "MinimumBiasInfo_" + label; }
  static BUNCH bunch_of(const std::string &label);

 private:
  struct Class
  {
    Class(const std::string &l, const BUNCH b)
      : label(l)
      , bunch(b)
    {
    }
    std::string label;
    BUNCH bunch;
    MinimumBiasInfo *node{nullptr};
    uint64_t passed{0};
  };

  bool m_use_classifier{true};
  std::string m_input_node{"MinimumBiasInfo"};
  std::string m_mbd_node{"MbdOut"};
  std::vector<int> m_trigger_bits;
  uint64_t m_trigger_mask{0};
  int m_min_hits{0};
  std::string m_t0_table;
  std::map<int, double> m_t0_centres;
  double m_spacing{5.};
  std::vector<Class> m_classes;

  int m_run{0};
  bool m_have_centre{false};
  double m_centre{0};
  bool m_warned_bunch{false};

  uint64_t m_n_seen{0};
  uint64_t m_n_trigger{0};
  uint64_t m_n_classifier{0};
  uint64_t m_n_hits{0};
  uint64_t m_n_central_bunch{0};  // events whose bunch class came from the classifier
  uint64_t m_n_bunch[4]{};        // main, m5, p5, none (events passing the common cuts)
};

#endif
