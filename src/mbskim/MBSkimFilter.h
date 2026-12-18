#ifndef MBSKIM_MBSKIMFILTER_H
#define MBSKIM_MBSKIMFILTER_H

#include <fun4all/SubsysReco.h>

#include <array>
#include <cstdint>
#include <map>
#include <string>
#include <vector>

class PHCompositeNode;
class TFile;
class TTree;

/// \class MBSkimFilter
///
/// \brief Event filter of the shared minimum-bias skim of DST_CALOFITTING (skim contract of
/// 2026-12-05, /sphenix/user/tmengel/workarea-manager/directives/skim-contract.md)
///
/// Runs after MbdReco, ZdcReco, GlobalVertexReco, MinimumBiasClassifier and RhoCalMinBiasSelect
/// (class "allt0": trigger + classifier + MBD hits, no bunch requirement). An event is kept when
///   1. the RhoCalMinBiasSelect node (set_minbias_node, default MinimumBiasInfo_allt0) says
///      minimum bias (GL1 scaled MB bit, classifier of the species, PMTs per arm),
///   2. the MBD vertex of the GlobalVertexMap is finite and inside [-zmax, zmax) (the
///      calibration makers' class range),
///   3. MBD TDC flag (ppg14 event-level flag, set_tdc_flag_cut): the event is rejected if a hit
///      tube (MbdPmtHit q > 0.5 after MbdReco) has MbdPmtHit::get_badtdc() != 0 (charge but no
///      valid time), on either arm. Only where the input can set the bit (ana588 pass; the pro001
///      raw MBD container has no charge-channel time for tubes without a TDC hit, so the bit is
///      never set there). The untimed hit tubes per arm are counted (event tree, count table).
///      Not used: MbdPmtContainer::get_badtdc(), the OR over all 128 tubes (set in most events).
///      Optional (set_min_good_tdc_hits, default 0 = off): >= n tubes per arm with a valid time.
///   4. bunch (set_bunch_cut): if the run's MinimumBiasClassifier payload has bunch classes
///      (MinimumBiasClassifier::bunchClassesActive()), the classifier's class is not NONE; else,
///      if the run has a main-bunch centre in set_t0_table(), |t0(MbdOut) - t0_main(run)| <
///      set_bunch_half_width() (7.5 ns: main and the two secondary bunches, the +-10 ns
///      satellites out); else no bunch cut for this run (calo002 does not put the main bunch at
///      0 ns in every run), recorded as "bunch_cut none_no_t0" in the count table.
/// Rejected events return ABORTEVENT, so the DST output manager does not write them.
/// Counts after each cut are printed in End and written to set_count_table() ("key value"
/// lines). set_event_tree() writes one entry per event read (cut flags and MBD quantities) for
/// checks of the selection.
class MBSkimFilter : public SubsysReco
{
 public:
  explicit MBSkimFilter(const std::string &name = "MBSkimFilter");
  ~MBSkimFilter() override = default;

  int InitRun(PHCompositeNode *topNode) override;
  int process_event(PHCompositeNode *topNode) override;
  int End(PHCompositeNode *topNode) override;

  void set_minbias_node(const std::string &name) { m_minbias_node = name; }
  void set_classifier_node(const std::string &name) { m_classifier_node = name; }
  void set_classifier_name(const std::string &name) { m_classifier_name = name; }
  void set_trigger_bits(const std::vector<int> &bits) { m_trigger_bits = bits; }
  void set_use_classifier(const bool val) { m_use_classifier = val; }
  void set_zmax(const float z) { m_zmax = z; }
  void set_min_good_tdc_hits(const int n) { m_min_good_tdc = n; }
  void set_tdc_flag_cut(const bool val) { m_tdc_flag_cut = val; }
  void set_hit_charge(const float q) { m_hit_charge = q; }
  void set_bunch_cut(const bool val) { m_bunch_cut = val; }
  void set_bunch_half_width(const float ns) { m_bunch_half_width = ns; }
  void set_t0_table(const std::string &file) { m_t0_table = file; }
  void set_count_table(const std::string &file) { m_count_table = file; }
  void set_event_tree(const std::string &file) { m_event_tree_file = file; }
  void set_label(const std::string &label) { m_label = label; }

  // cut flags of the event tree
  enum FLAG
  {
    TRIGGER = 1U << 0U,
    CLASSIFIER = 1U << 1U,
    MINBIAS = 1U << 2U,
    VERTEX = 1U << 3U,
    TDC = 1U << 4U,
    BUNCH = 1U << 5U,
    KEPT = 1U << 6U,
    BADTDC_EVENT = 1U << 7U,  // MbdPmtContainer::get_badtdc() != 0
    BUNCH_FROM_CLASSIFIER = 1U << 8U,
    TDC_FLAGGED = 1U << 9U  // an untimed hit tube (ppg14 flag), whether cut or not
  };

 private:
  int write_counts() const;

  std::string m_minbias_node{"MinimumBiasInfo_allt0"};
  std::string m_classifier_node{"MinimumBiasInfo"};
  std::string m_classifier_name{"MinimumBiasClassifier"};
  std::string m_vertex_node{"GlobalVertexMap"};
  std::string m_mbd_node{"MbdOut"};
  std::string m_pmt_node{"MbdPmtContainer"};
  std::vector<int> m_trigger_bits;
  uint64_t m_trigger_mask{0};
  bool m_use_classifier{true};
  float m_zmax{60.};
  int m_min_good_tdc{0};
  bool m_tdc_flag_cut{true};
  float m_hit_charge{0.5};  // a hit tube for the TDC flag (ppg14)
  bool m_bunch_cut{true};
  float m_bunch_half_width{7.5};
  float m_pmt_time_window{25.};  // MbdEvent::Calculate: hits with |t| < 25 ns and q > 0
  std::string m_t0_table;
  std::map<int, double> m_t0_main;
  std::string m_count_table;
  std::string m_event_tree_file;
  std::string m_label;

  int m_run{0};
  bool m_classifier_bunches{false};  // this run: the classifier's payload has bunch classes
  std::string m_bunch_mode{"off"};   // this run: off, classifier, t0, none_no_t0
  double m_t0_centre{0};
  bool m_t0_from_table{false};

  uint64_t m_n_seen{0};
  uint64_t m_n_trigger{0};
  uint64_t m_n_classifier{0};
  uint64_t m_n_minbias{0};
  uint64_t m_n_vertex{0};
  uint64_t m_n_tdc{0};
  uint64_t m_n_bunch{0};
  uint64_t m_n_badtdc_event{0};      // events after the vertex cut with the event flag set
  uint64_t m_n_tdc_ge1{0};           // events after the vertex cut with >= 1 good-TDC hit per arm
  uint64_t m_n_tdc_flagged{0};       // events after the vertex cut with an untimed hit tube
  uint64_t m_n_bunch_classifier{0};  // events after the TDC cut whose bunch came from the classifier
  uint64_t m_n_outside_window{0};    // events after the TDC cut outside the t0 window (also when not cut)

  TFile *m_tfile{nullptr};
  TTree *m_tree{nullptr};
  int m_ev_evt{0};
  unsigned int m_ev_flags{0};
  float m_ev_z{0};
  float m_ev_t0{0};
  float m_ev_q{0};
  std::array<short, 2> m_ev_npmt{};
  std::array<short, 2> m_ev_ngood{};
  std::array<short, 2> m_ev_nhit{};
  std::array<short, 2> m_ev_nuntimed{};
  short m_ev_bunch{0};
};

#endif
