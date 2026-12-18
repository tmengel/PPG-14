#ifndef _ANATREEV3_H_
#define _ANATREEV3_H_

// Compact analysis tree of the re-make of 2026-12 (provenance/remake_20261206.md). One entry per
// selected event. Against AnaTreev2: any number of subtracted jet collections, each with any number
// of JetCalib outputs (EM-fraction and legacy JES side by side), only jets with at least one
// calibrated pT above a threshold, sum E_T computed in the job (AnaUtils::calc_sumeT) so that the
// tower maps are optional, GL1 vectors as 64-bit words, and a "provenance" tree (key, value).
// Event and jet branch names are those of AnaTreev2 where the content is the same. There is no
// <coll>_jet_calib_pT on purpose: a macro has to name the calibration it uses.

#include <fun4all/SubsysReco.h>

#include <map>
#include <string>
#include <utility>
#include <vector>

class JetContainer;
class PHCompositeNode;
class TTree;

class AnaTreev3 : public SubsysReco
{
 public:
  explicit AnaTreev3( const std::string & outputfile );
  ~AnaTreev3() override = default;

  int Init( PHCompositeNode * topNode ) override;
  int process_event( PHCompositeNode * topNode ) override;
  int End( PHCompositeNode * topNode ) override;

  // jets of collection <label> and the tower set they were clustered from: <prefix>_<layer>_SUB1
  void add_jets( const std::string & label, const std::string & jet_node, const std::string & tower_prefix );
  // JetCalib output of the collection (same jet order): branch <label>_jet_calib_<calib>_pT
  void add_jet_calib( const std::string & label, const std::string & calib, const std::string & node );
  // v2, Psi2 and flow failure flag of a TowerBackground: <label>_v2, <label>_psi2, <label>_flowfail
  void add_background( const std::string & label, const std::string & node );
  // rho and sigma of a TowerRho node: rho_val_<node>, rho_sigma_<node>
  void add_rho_node( const std::string & node ) { m_rho_nodes.push_back( node ); }

  void set_min_calib_pt( const float pt ) { m_min_calib_pt = pt; }
  void set_jet_radius( const float r ) { m_jet_radius = r; }
  void set_random_cones( const int n ) { m_n_cones = n; }
  void set_save_towers( const bool b ) { m_save_towers = b; }
  // false: the input has no GL1 packet, ZDC or MBD tubes (simulation)
  void set_data( const bool b ) { m_is_data = b; }
  void add_truth_jet_node( const std::string & node ) { m_truth_jet_node = node; }
  void add_provenance( const std::string & key, const std::string & value );

 private:
  struct Collection
  {
    std::string label {};
    std::string jet_node {};
    std::string tower_prefix {};
    std::vector< std::pair< std::string, std::string > > calib {};  // name, node
    std::vector< float > pT {}, eta {}, phi {}, E {}, unsub_pT {}, unsub_E {};
    std::vector< float > emfrac {}, ihcalfrac {};  // Jet::get_emcal_frac / get_ihcal_frac: layer E / jet E, not clamped
    std::vector< std::vector< float > > calib_pT {};
    std::vector< float > rc_pT {}, rc_pT_raw {};
    std::vector< float > rc_pT_layer[3] {};
    std::vector< float > rc_sumpT_layer[3] {};
    int njet { 0 };  // jets of the container before the pT threshold
  };
  struct Background
  {
    std::string label {};
    std::string node {};
    float v2 { 0.0 };
    float psi2 { 0.0 };
    int flowfail { 0 };
  };

  int fill_event( PHCompositeNode * topNode );
  int fill_towers( PHCompositeNode * topNode );
  int fill_collection( PHCompositeNode * topNode, Collection & c );
  void throw_cones();

  std::string m_output_filename {};
  TTree * m_tree { nullptr };
  bool m_is_data { true };
  bool m_save_towers { false };
  float m_min_calib_pt { 5.0 };
  float m_jet_radius { 0.3 };
  int m_n_cones { 1 };
  std::string m_truth_jet_node {};
  std::vector< std::pair< std::string, std::string > > m_provenance {};
  std::vector< Collection > m_coll {};
  std::vector< Background > m_backgrounds {};
  std::vector< std::string > m_rho_nodes {};
  std::vector< float > m_rho_val {}, m_rho_sigma {};

  int m_runnumber { 0 };
  int m_evtsequence { 0 };
  int m_is_minbias { 0 };
  int m_bunch_class { -1 };
  float m_mbd_t0_corr { -999.0 };
  unsigned long long m_scaled_vec { 0 };
  unsigned long long m_live_vec { 0 };
  float m_zvrtx { -999.0 };
  int m_cent { -1 };
  float m_cent_f { -1.0 };
  float m_zdc_e[2] { -999.0, -999.0 };  // [0] = S, [1] = N, as all MBD arrays
  float m_mbd_q[2] { -999.0, -999.0 };
  float m_mbd_t[2] { -999.0, -999.0 };
  int m_mbd_npmt[2] { -1, -1 };
  float m_mbd_t0 { -999.0 };
  int m_pmt_hit[2] { -1, -1 };
  int m_pmt_untimed[2] { -1, -1 };
  int m_pmt_early[2] { -1, -1 };
  float m_pmt_q_untimed[2] { -999.0, -999.0 };

  // [0] retowered EMCal, [1] IHCal, [2] OHCal
  float m_tower_E[3][24][64] {};
  int m_tower_isgood[3][24][64] {};
  float m_sumeT[3] {};   // E / cosh( vertex-corrected eta ), good towers
  float m_sumE[3] {};    // plain E, good towers
  int m_ngood[3] {};

  std::vector< float > m_rc_eta {}, m_rc_phi {};
  std::vector< float > m_truth_pT {}, m_truth_eta {}, m_truth_phi {}, m_truth_E {};
};

#endif  // _ANATREEV3_H_
