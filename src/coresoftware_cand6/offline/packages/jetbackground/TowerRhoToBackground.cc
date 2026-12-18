#include "TowerRhoToBackground.h"

#include "MbdChargeKnee.h"
#include "TowerBackground.h"
#include "TowerBackgroundv1.h"
#include "TowerRho.h"

#include <cdbobjects/CDBHistos.h>

#include <calobase/RawTowerDefs.h>
#include <calobase/TowerInfo.h>
#include <calobase/TowerInfoContainer.h>
#include <calobase/RawTowerGeom.h>
#include <calobase/RawTowerGeomContainer.h>

#include <eventplaneinfo/Eventplaneinfo.h>
#include <eventplaneinfo/EventplaneinfoMap.h>

#include <g4main/PHG4Particle.h>
#include <g4main/PHG4TruthInfoContainer.h>

#include <globalvertex/GlobalVertexMap.h>

#include <jetbase/Jet.h>
#include <jetbase/JetContainer.h>

#include <mbd/MbdOut.h>

#include <ffamodules/CDBInterface.h>

#include <fun4all/Fun4AllReturnCodes.h>

#include <phool/PHCompositeNode.h>
#include <phool/PHIODataNode.h>
#include <phool/PHNodeIterator.h>
#include <phool/getClass.h>
#include <phool/phool.h>
#include <phool/recoConsts.h>

#include <TH1.h>
#include <TH3.h>
#include <TLorentzVector.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

int TowerRhoToBackground::InitRun(PHCompositeNode *topNode)
{
  if (LoadEtaCalib() != Fun4AllReturnCodes::EVENT_OK)
  {
    return Fun4AllReturnCodes::ABORTRUN;
  }
  if (m_flow < 0 || m_flow > 3)
  {
    std::cout << PHWHERE << " flow mode " << m_flow << " not supported (0 none, 1 calorimeter plane, 2 HIJING plane, 3 sEPD plane)" << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }
  if (m_flow != 0 && Verbosity() > 0)
  {
    std::cout << "TowerRhoToBackground::InitRun(" << Name() << ") - flow modulation, Psi2 from the "
              << (m_flow == 3 ? "sEPD (" + m_eventplane_node + ")" : std::string(m_flow == 2 ? "HIJING particles" : "calorimeter"))
              << ", v2 from " << m_flow_tower_nodes[0] << ", " << m_flow_tower_nodes[1] << ", " << m_flow_tower_nodes[2];
    for (const auto &excl : m_flow_excl)
    {
      std::cout << "; towers within dR < " << excl.delta_r << " of " << excl.node << " jets above " << excl.pt_min << " GeV left out";
    }
    std::cout << std::endl;
  }

  PHNodeIterator iter(topNode);
  auto *dstNode = dynamic_cast<PHCompositeNode *>(iter.findFirst("PHCompositeNode", "DST"));
  if (!dstNode)
  {
    std::cout << PHWHERE << " DST node missing, doing nothing." << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }
  auto *bkgNode = dynamic_cast<PHCompositeNode *>(iter.findFirst("PHCompositeNode", "JETBACKGROUND"));
  if (!bkgNode)
  {
    bkgNode = new PHCompositeNode("JETBACKGROUND");
    dstNode->addNode(bkgNode);
  }
  if (!findNode::getClass<TowerBackground>(topNode, m_background_node))
  {
    bkgNode->addNode(new PHIODataNode<PHObject>(new TowerBackgroundv1(), m_background_node, "PHObject"));
  }
  return Fun4AllReturnCodes::EVENT_OK;
}

int TowerRhoToBackground::process_event(PHCompositeNode *topNode)
{
  auto *background = findNode::getClass<TowerBackground>(topNode, m_background_node);
  if (!background)
  {
    std::cout << PHWHERE << " TowerBackground node " << m_background_node << " not found" << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }

  // event vertex z, 0 if there is none
  float vtxz = 0;
  bool have_vertex = false;
  auto *vertexmap = findNode::getClass<GlobalVertexMap>(topNode, "GlobalVertexMap");
  if (vertexmap && !vertexmap->empty())
  {
    GlobalVertex *vtx = vertexmap->begin()->second;
    if (m_use_vertex_type)
    {
      const auto vertices = vertexmap->get_gvtxs_with_type({m_vertex_type});
      vtx = vertices.empty() ? nullptr : vertices.at(0);
    }
    // |z| > 10 m is no vertex: z = 0, as in TowerJetInput
    if (vtx && std::isfinite(vtx->get_z()) && std::abs(vtx->get_z()) <= 1e3)
    {
      vtxz = vtx->get_z();
      have_vertex = true;
    }
  }

  ++m_n_events;

  // calibration nodes of this event in (z, Q'); no calibration (UE = x) if none is
  // configured, without a vertex, or outside the calibrated vertex range
  bool calibrate = m_calib_on;
  Nodes znodes;
  Nodes qnodes;
  if (!m_calib_on)
  {
    ++m_n_no_calib;
  }
  else if (!have_vertex || vtxz < m_zvtx_edges.front() || vtxz >= m_zvtx_edges.back())
  {
    calibrate = false;
    ++m_n_out_of_range;
    if (Verbosity() > 1)
    {
      std::cout << "TowerRhoToBackground::process_event - no calibration: "
                << (have_vertex ? "vertex z = " + std::to_string(vtxz) + " out of range" : std::string("no vertex")) << std::endl;
    }
  }
  else
  {
    auto *mbdout = findNode::getClass<MbdOut>(topNode, m_mbd_node);
    if (!mbdout)
    {
      std::cout << PHWHERE << " MBD node " << m_mbd_node << " needed for the calibration not found" << std::endl;
      return Fun4AllReturnCodes::ABORTRUN;
    }
    const float qprime = (mbdout->get_q(0) + mbdout->get_q(1)) / m_knee;
    if (!std::isfinite(qprime))
    {
      // no usable MBD charge: uncalibrated, as without a vertex (the table lookup needs a finite Q')
      calibrate = false;
      ++m_n_bad_mbdq;
      if (Verbosity() > 1)
      {
        std::cout << "TowerRhoToBackground::process_event - no calibration: MBD charge Q' = " << qprime << std::endl;
      }
    }
    else
    {
      m_n_zvtx_clamped += find_nodes(vtxz, m_zvtx_centres, m_zvtx_edges, m_interpolate, znodes) ? 1 : 0;
      m_n_mbdq_clamped += find_nodes(qprime, m_mbdq_centres, m_mbdq_edges, m_interpolate, qnodes) ? 1 : 0;
    }
  }
  bool event_has_invalid_w = false;
  const int n_mbdq = static_cast<int>(m_mbdq_centres.size());

  // bilinear value of a calibration table at this event's nodes
  auto value = [&](const std::vector<float> &table, const int ieta)
  {
    auto at = [&](const int iz, const int iq)
    { return table[(((iz * n_mbdq) + iq) * m_calib_neta) + ieta]; };
    return ((1 - znodes.f) * (1 - qnodes.f) * at(znodes.i0, qnodes.i0)) + ((1 - znodes.f) * qnodes.f * at(znodes.i0, qnodes.i1)) +
           (znodes.f * (1 - qnodes.f) * at(znodes.i1, qnodes.i0)) + (znodes.f * qnodes.f * at(znodes.i1, qnodes.i1));
  };

  // layer 0 is the retowered EMCal: IHCal strips at the EMCal radius
  const RawTowerDefs::CalorimeterId caloid[3] = {RawTowerDefs::CEMC, RawTowerDefs::HCALIN, RawTowerDefs::HCALOUT};
  const int strip_layer[3] = {1, 1, 2};

  for (int layer = 0; layer < 3; layer++)
  {
    auto *towerrho = findNode::getClass<TowerRho>(topNode, m_rho_nodes[layer]);
    auto *radius_geom = findNode::getClass<RawTowerGeomContainer>(topNode, m_geom_nodes[layer]);
    auto *strip_geom = findNode::getClass<RawTowerGeomContainer>(topNode, m_geom_nodes[strip_layer[layer]]);
    if (!towerrho || !radius_geom || !strip_geom)
    {
      std::cout << PHWHERE << " missing " << m_rho_nodes[layer] << " or tower geometry" << std::endl;
      return Fun4AllReturnCodes::ABORTRUN;
    }

    const double radius = radius_geom->get_tower_geometry(RawTowerDefs::encode_towerid(caloid[layer], 0, 0))->get_center_radius();
    auto corrected_eta = [radius, vtxz](const double eta)
    { return std::asinh(((std::sinh(eta) * radius) - vtxz) / radius); };

    const bool is_area = (towerrho->get_method() == TowerRho::Method::AREA);
    if (is_area && m_calib_on && !m_warned_area)
    {
      m_warned_area = true;
      std::cout << "TowerRhoToBackground::process_event(" << Name() << ") - WARNING AREA rho with a UE calibration: the calibrations are made for the MULT rho" << std::endl;
    }
    const auto phibounds = strip_geom->get_phibounds(0);
    const double dphi = phibounds.second - phibounds.first;

    if (m_calib_on && m_calib_neta != strip_geom->get_etabins())
    {
      std::cout << PHWHERE << " calibration has " << m_calib_neta << " eta bins, "
                << m_geom_nodes[strip_layer[layer]] << " has " << strip_geom->get_etabins() << std::endl;
      return Fun4AllReturnCodes::ABORTRUN;
    }

    std::vector<float> ue(strip_geom->get_etabins(), 0);
    for (int ieta = 0; ieta < strip_geom->get_etabins(); ieta++)
    {
      double ue_tower = towerrho->get_rho() * std::cosh(corrected_eta(strip_geom->get_etacenter(ieta)));
      if (is_area)
      {
        const auto etabounds = strip_geom->get_etabounds(ieta);
        ue_tower *= (corrected_eta(etabounds.second) - corrected_eta(etabounds.first)) * dphi;
      }
      if (calibrate)
      {
        bool valid = false;
        if (m_model == CalibModel::AFFINE)
        {
          const float alpha = value(m_alpha[layer], ieta);
          const float beta = value(m_beta[layer], ieta);
          valid = std::isfinite(alpha) && std::isfinite(beta);
          if (valid)
          {
            ue_tower = (alpha * ue_tower) + beta;
          }
        }
        else
        {
          const float w = value(m_w[layer], ieta);
          valid = std::isfinite(w) && w > 0;
          if (valid)
          {
            ue_tower *= w;
          }
        }
        if (!valid)
        {
          ++m_n_invalid_w;
          event_has_invalid_w = true;
          if (Verbosity() > 1)
          {
            std::cout << "TowerRhoToBackground::process_event - invalid calibration for layer " << layer
                      << ", eta strip " << ieta << ": UE = rho x cosh(eta)" << std::endl;
          }
        }
      }
      ue[ieta] = static_cast<float>(ue_tower);
    }
    background->set_UE(layer, ue);

    if (Verbosity() > 1)
    {
      std::cout << "TowerRhoToBackground::process_event - " << m_rho_nodes[layer] << " rho = " << towerrho->get_rho()
                << (is_area ? " (AREA)" : " (MULT)") << ", vertex z = " << vtxz << std::endl;
    }
  }
  m_n_events_invalid_w += event_has_invalid_w ? 1 : 0;

  // flow: v2 and Psi2 for SubtractTowers (0 and the failure flag without flow or on failure)
  float v2 = 0;
  float psi2 = 0;
  bool flow_failure = false;
  if (m_flow != 0)
  {
    flow_failure = !measure_flow(topNode, vtxz, v2, psi2);
    if (flow_failure)
    {
      v2 = 0;
      psi2 = 0;
      ++m_n_flow_failed;
    }
    else
    {
      m_sum_v2 += v2;
    }
  }
  background->set_v2(v2);
  background->set_Psi2(psi2);
  background->set_flow_failure_flag(flow_failure);

  return Fun4AllReturnCodes::EVENT_OK;
}

bool TowerRhoToBackground::measure_flow(PHCompositeNode *topNode, const float vtxz, float &v2, float &psi2)
{
  // event plane of the HIJING particles or of the sEPD (as DetermineTowerBackground with do_flow = 2, 3)
  double psi_ep = 0;
  if (m_flow == 2)
  {
    auto *truthinfo = findNode::getClass<PHG4TruthInfoContainer>(topNode, "G4TruthInfo");
    if (!truthinfo)
    {
      std::cout << PHWHERE << " flow: G4TruthInfo not found: no modulation" << std::endl;
      ++m_n_flow_no_plane;
      return false;
    }
    float qx = 0;
    float qy = 0;
    const auto range = truthinfo->GetPrimaryParticleRange();
    for (auto iter = range.first; iter != range.second; ++iter)
    {
      const PHG4Particle *particle = iter->second;
      const TLorentzVector p(particle->get_px(), particle->get_py(), particle->get_pz(), particle->get_e());
      const float pt = p.Pt();
      if (truthinfo->isEmbeded(particle->get_track_id()) != 0 || pt < 0.4 || std::abs(static_cast<float>(p.Eta())) > 1.1)
      {
        continue;
      }
      const float phi = p.Phi();
      qx += pt * std::cos(2 * phi);
      qy += pt * std::sin(2 * phi);
    }
    if (!std::isfinite(qx) || !std::isfinite(qy) || (qx == 0 && qy == 0))
    {
      ++m_n_flow_no_plane;
      return false;
    }
    psi_ep = std::atan2(qy, qx) / 2.0;
  }
  else if (m_flow == 3)
  {
    auto *epmap = findNode::getClass<EventplaneinfoMap>(topNode, m_eventplane_node);
    if (!epmap || epmap->empty())
    {
      ++m_n_flow_no_plane;
      if (Verbosity() > 1)
      {
        std::cout << "TowerRhoToBackground::measure_flow - no " << m_eventplane_node << " (or empty): no modulation" << std::endl;
      }
      return false;
    }
    auto *epd = epmap->get(EventplaneinfoMap::sEPDNS);
    psi_ep = epd ? epd->get_shifted_psi(2) : std::numeric_limits<double>::quiet_NaN();
    if (!std::isfinite(psi_ep))
    {
      ++m_n_flow_no_plane;
      return false;
    }
  }

  // jet axes whose neighborhood is left out of the fit
  std::vector<std::array<float, 3>> axes;  // eta, phi, delta_r
  for (const auto &excl : m_flow_excl)
  {
    auto *jets = findNode::getClass<JetContainer>(topNode, excl.node);
    if (!jets)
    {
      std::cout << PHWHERE << " flow exclusion jet node " << excl.node << " not found: no modulation" << std::endl;
      return false;
    }
    for (auto *jet : *jets)
    {
      // as DetermineTowerRho::set_exclusion_jets: positive-energy jets only
      if (jet->get_e() > 0 && jet->get_pt() > excl.pt_min)
      {
        axes.push_back({jet->get_eta(), jet->get_phi(), excl.delta_r});
      }
    }
  }

  // per (layer, eta ring) least-squares fit E_T = a + c cos 2phi + s sin 2phi over the used towers
  const RawTowerDefs::CalorimeterId caloid[3] = {RawTowerDefs::CEMC, RawTowerDefs::HCALIN, RawTowerDefs::HCALOUT};
  const int grid_layer[3] = {1, 1, 2};  // the retowered EMCal sits on the IHCal grid
  double sum_a = 0;
  double sum_c = 0;
  double sum_s = 0;
  int n_rings = 0;
  uint64_t n_used = 0;
  uint64_t n_excluded = 0;
  for (int layer = 0; layer < 3; layer++)
  {
    auto *towers = findNode::getClass<TowerInfoContainer>(topNode, m_flow_tower_nodes[layer]);
    auto *radius_geom = findNode::getClass<RawTowerGeomContainer>(topNode, m_geom_nodes[layer]);
    auto *grid_geom = findNode::getClass<RawTowerGeomContainer>(topNode, m_geom_nodes[grid_layer[layer]]);
    if (!towers || !radius_geom || !grid_geom)
    {
      std::cout << PHWHERE << " flow: missing " << m_flow_tower_nodes[layer] << " or tower geometry: no modulation" << std::endl;
      return false;
    }
    const double radius = radius_geom->get_tower_geometry(RawTowerDefs::encode_towerid(caloid[layer], 0, 0))->get_center_radius();
    const int neta = grid_geom->get_etabins();
    const int nphi = grid_geom->get_phibins();
    // normal-equation sums per ring: n, sum of c, s, cc, ss, cs, E, Ec, Es
    std::vector<std::array<double, 9>> ring(neta, std::array<double, 9>{});
    std::vector<double> ring_eta(neta);
    std::vector<double> ring_icosh(neta);
    for (int ieta = 0; ieta < neta; ieta++)
    {
      ring_eta[ieta] = std::asinh(((std::sinh(grid_geom->get_etacenter(ieta)) * radius) - vtxz) / radius);
      ring_icosh[ieta] = 1. / std::cosh(ring_eta[ieta]);
    }
    const unsigned int nchannels = towers->size();
    for (unsigned int channel = 0; channel < nchannels; channel++)
    {
      auto *tower = towers->get_tower_at_channel(channel);
      if (!tower || !tower->get_isGood() || !std::isfinite(tower->get_energy()))
      {
        continue;
      }
      const unsigned int key = towers->encode_key(channel);
      const int ieta = static_cast<int>(towers->getTowerEtaBin(key));
      const int iphi = static_cast<int>(towers->getTowerPhiBin(key));
      if (ieta < 0 || ieta >= neta || iphi < 0 || iphi >= nphi)
      {
        continue;
      }
      const double phi = grid_geom->get_phicenter(iphi);
      bool excluded = false;
      for (const auto &axis : axes)
      {
        const double dphi = std::remainder(phi - axis[1], 2 * M_PI);
        if (std::hypot(ring_eta[ieta] - axis[0], dphi) < axis[2])
        {
          excluded = true;
          break;
        }
      }
      if (excluded)
      {
        ++n_excluded;
        continue;
      }
      ++n_used;
      const double et = tower->get_energy() * ring_icosh[ieta];
      const double c = std::cos(2 * phi);
      const double s = std::sin(2 * phi);
      auto &r = ring[ieta];
      r[0] += 1;
      r[1] += c;
      r[2] += s;
      r[3] += c * c;
      r[4] += s * s;
      r[5] += c * s;
      r[6] += et;
      r[7] += et * c;
      r[8] += et * s;
    }
    for (int ieta = 0; ieta < neta; ieta++)
    {
      const auto &r = ring[ieta];
      if (r[0] < m_flow_min_ring_fraction * nphi || r[0] < 3)
      {
        continue;
      }
      // solve [[n, C, S], [C, CC, CS], [S, CS, SS]] (a, c, s) = (E, Ec, Es) by Cramer's rule
      const double m[3][3] = {{r[0], r[1], r[2]}, {r[1], r[3], r[5]}, {r[2], r[5], r[4]}};
      const double y[3] = {r[6], r[7], r[8]};
      auto det3 = [](const double a[3][3])
      {
        return (a[0][0] * ((a[1][1] * a[2][2]) - (a[1][2] * a[2][1]))) - (a[0][1] * ((a[1][0] * a[2][2]) - (a[1][2] * a[2][0]))) +
               (a[0][2] * ((a[1][0] * a[2][1]) - (a[1][1] * a[2][0])));
      };
      const double det = det3(m);
      if (!std::isfinite(det) || std::abs(det) < 1e-9 * r[0] * r[0] * r[0])
      {
        continue;
      }
      double sol[3];
      for (int k = 0; k < 3; k++)
      {
        double mk[3][3];
        for (int i = 0; i < 3; i++)
        {
          for (int j = 0; j < 3; j++)
          {
            mk[i][j] = (j == k) ? y[i] : m[i][j];
          }
        }
        sol[k] = det3(mk) / det;
      }
      sum_a += r[0] * sol[0];
      sum_c += r[0] * sol[1];
      sum_s += r[0] * sol[2];
      ++n_rings;
    }
  }
  m_sum_excl_frac += (n_used + n_excluded) > 0 ? static_cast<double>(n_excluded) / static_cast<double>(n_used + n_excluded) : 0;
  if (n_rings == 0 || !(sum_a > 0))
  {
    return false;
  }
  if (m_flow == 1)
  {
    psi2 = static_cast<float>(std::atan2(sum_s, sum_c) / 2.);
    v2 = static_cast<float>(std::hypot(sum_c, sum_s) / (2 * sum_a));
  }
  else
  {
    psi2 = static_cast<float>(psi_ep);
    v2 = static_cast<float>(((sum_c * std::cos(2 * psi_ep)) + (sum_s * std::sin(2 * psi_ep))) / (2 * sum_a));
  }
  if (!std::isfinite(v2) || !std::isfinite(psi2) || std::abs(v2) > m_flow_max_v2)
  {
    return false;
  }
  if (Verbosity() > 1)
  {
    std::cout << "TowerRhoToBackground::measure_flow - Psi2 = " << psi2 << ", v2 = " << v2 << " from " << n_rings << " rings, "
              << n_excluded << " towers excluded near " << axes.size() << " jets" << std::endl;
  }
  return true;
}

int TowerRhoToBackground::End(PHCompositeNode * /*topNode*/)
{
  std::cout << "TowerRhoToBackground::End - " << m_n_events << " events";
  if (m_n_no_calib > 0)
  {
    std::cout << "; no calibration configured, UE = rho x cosh(eta) in all " << m_n_no_calib << " of them";
  }
  std::cout << std::endl;
  if (m_n_events > m_n_no_calib)
  {
    std::cout << "TowerRhoToBackground::End - " << (m_model == CalibModel::AFFINE ? "affine" : "multiplicative")
              << " calibration; no vertex or vertex out of range (uncalibrated): " << m_n_out_of_range
              << "; non-finite MBD charge (uncalibrated): " << m_n_bad_mbdq
              << "; clamped beyond the outermost bin centres: vertex z " << m_n_zvtx_clamped << ", Q' " << m_n_mbdq_clamped
              << "; " << m_n_invalid_w << " invalid calibrations in " << m_n_events_invalid_w << " events" << std::endl;
  }
  if (m_flow != 0)
  {
    const uint64_t n_ok = m_n_events - m_n_flow_failed;
    const std::string truth_or_calo = (m_flow == 2 ? "HIJING particles" : "calorimeter");
    std::cout << "TowerRhoToBackground::End - flow (Psi2 from the " << (m_flow == 3 ? "sEPD" : truth_or_calo) << "): "
              << m_n_flow_failed << " events without modulation (" << m_n_flow_no_plane << " without a plane), mean v2 "
              << (n_ok ? m_sum_v2 / static_cast<double>(n_ok) : 0) << ", mean fraction of towers excluded "
              << (m_n_events ? m_sum_excl_frac / static_cast<double>(m_n_events) : 0) << std::endl;
  }
  return Fun4AllReturnCodes::EVENT_OK;
}

int TowerRhoToBackground::LoadEtaCalib()
{
  m_calib_on = false;
  for (auto *table : {&m_w, &m_alpha, &m_beta})
  {
    for (auto &layer : *table)
    {
      layer.clear();
    }
  }
  if (m_eta_calib_path.empty() && m_eta_calib_tag.empty())
  {
    return Fun4AllReturnCodes::EVENT_OK;  // no calibration, UE = x
  }

  const std::string url = m_eta_calib_path.empty() ? CDBInterface::instance()->getUrl(m_eta_calib_tag) : m_eta_calib_path;
  if (url.empty())
  {
    std::cout << PHWHERE << " no calibration found for CDB tag " << m_eta_calib_tag << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }

  // the payload is only needed here: copy it into flat vectors and release it
  CDBHistos cdb(url);
  cdb.LoadCalibrations();
  TH1 *hzvtx = cdb.getHisto("zvtx_bins");
  TH1 *hmbdq = cdb.getHisto("mbdq_bins");
  TH1 *hknee = cdb.getHisto("mbdq_knee", false);
  if (!hzvtx || !hmbdq)
  {
    std::cout << PHWHERE << " calibration " << url << ": zvtx_bins or mbdq_bins missing" << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }

  // the payload must be made with the rho it is applied to. A payload of the CDB tag that does not record its
  // number of passes is reported too (those made before the second pass); a file set by path is the user's choice
  if (m_rho_passes > 0)
  {
    TH1 *hpass = cdb.getHisto("rho_passes", false);
    const int made_with = hpass ? static_cast<int>(std::lround(hpass->GetBinContent(1))) : 0;
    if (made_with > 0 && made_with != m_rho_passes)
    {
      std::cout << "TowerRhoToBackground::LoadEtaCalib(" << Name() << ") - WARNING " << url << " was made with " << made_with
                << " rho pass(es), this chain runs " << m_rho_passes << ": the UE will be biased" << std::endl;
    }
    else if (made_with <= 0 && (m_eta_calib_path.empty() || Verbosity() > 0))
    {
      std::cout << "TowerRhoToBackground::LoadEtaCalib(" << Name() << ") - " << (m_eta_calib_path.empty() ? "WARNING " : "") << url
                << " does not record its number of rho passes, this chain runs " << m_rho_passes << ": check that it was made with the same" << std::endl;
    }
  }

  // bin edges (finite, strictly increasing) and centres (inside their bins)
  const std::array<std::pair<TH1 *, std::pair<std::vector<float> *, std::vector<float> *>>, 2> axes = {
    std::make_pair(hzvtx, std::make_pair(&m_zvtx_edges, &m_zvtx_centres)),
    std::make_pair(hmbdq, std::make_pair(&m_mbdq_edges, &m_mbdq_centres))};
  for (const auto &[h, vecs] : axes)
  {
    const int nbins = h->GetNbinsX();
    auto &edges = *vecs.first;
    auto &centres = *vecs.second;
    edges.assign(nbins + 1, 0);
    centres.assign(nbins, 0);
    for (int i = 0; i <= nbins; i++)
    {
      edges[i] = static_cast<float>(h->GetXaxis()->GetBinLowEdge(i + 1));
    }
    for (int i = 0; i < nbins; i++)
    {
      centres[i] = static_cast<float>(h->GetBinContent(i + 1));
    }
    for (int i = 0; i <= nbins; i++)
    {
      const bool bad_edge = !std::isfinite(edges[i]) || (i > 0 && edges[i] <= edges[i - 1]);
      const bool bad_centre = (i < nbins) && !(centres[i] >= edges[i] && centres[i] <= h->GetXaxis()->GetBinUpEdge(i + 1));
      if (bad_edge || bad_centre)
      {
        std::cout << PHWHERE << " invalid bin edges or centres in calibration " << url << " (" << h->GetName() << ")" << std::endl;
        return Fun4AllReturnCodes::ABORTRUN;
      }
    }
  }

  // Q_knee of this run
  const int run = recoConsts::instance()->get_IntFlag("RUNNUMBER");
  std::string knee_source;
  bool knee_default = false;
  m_knee = MbdChargeKnee::find(m_knee_user, m_knee_tag, m_knee_path, hknee, run, knee_source, knee_default);
  if (!(m_knee > 0))
  {
    std::cout << PHWHERE << " UE calibration: no MBD charge knee for run " << run << ": " << knee_source << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }
  if (knee_default)
  {
    std::cout << "TowerRhoToBackground::LoadEtaCalib - WARNING run " << run << " Q_knee = " << m_knee << " (" << knee_source << ")" << std::endl;
  }

  // tables per layer: TH3 (ieta, z, Q')
  const int n_zvtx = static_cast<int>(m_zvtx_centres.size());
  const int n_mbdq = static_cast<int>(m_mbdq_centres.size());
  const std::array<std::string, 3> layer_name = {"CEMC", "HCALIN", "HCALOUT"};
  m_calib_neta = 0;
  for (int layer = 0; layer < 3; layer++)
  {
    const std::array<std::pair<std::string, std::vector<float> *>, 3> tables = {
      std::make_pair("w_" + layer_name[layer], &m_w[layer]),
      std::make_pair("alpha_" + layer_name[layer], &m_alpha[layer]),
      std::make_pair("beta_" + layer_name[layer], &m_beta[layer])};
    for (const auto &[name, table] : tables)
    {
      auto *h = dynamic_cast<TH3 *>(cdb.getHisto(name));
      if (!h || h->GetNbinsY() != n_zvtx || h->GetNbinsZ() != n_mbdq || (m_calib_neta > 0 && h->GetNbinsX() != m_calib_neta))
      {
        std::cout << PHWHERE << " calibration " << url << ": " << name << " missing or not n_eta x "
                  << n_zvtx << " x " << n_mbdq << std::endl;
        return Fun4AllReturnCodes::ABORTRUN;
      }
      m_calib_neta = h->GetNbinsX();
      table->assign(static_cast<size_t>(n_zvtx) * n_mbdq * m_calib_neta, 0);
      for (int iz = 0; iz < n_zvtx; iz++)
      {
        for (int iq = 0; iq < n_mbdq; iq++)
        {
          for (int ieta = 0; ieta < m_calib_neta; ieta++)
          {
            (*table)[(((iz * n_mbdq) + iq) * m_calib_neta) + ieta] = static_cast<float>(h->GetBinContent(ieta + 1, iz + 1, iq + 1));
          }
        }
      }
    }
  }
  m_calib_on = true;

  if (Verbosity() > 0)
  {
    std::cout << "TowerRhoToBackground::LoadEtaCalib - " << url << " (" << m_calib_neta << " eta x " << n_zvtx
              << " vertex z x " << n_mbdq << " Q' bins), run " << run << " Q_knee = " << m_knee << " (" << knee_source << "), "
              << (m_model == CalibModel::AFFINE ? "affine" : "multiplicative")
              << (m_interpolate ? ", interpolated" : ", bin lookup") << std::endl;
  }
  return Fun4AllReturnCodes::EVENT_OK;
}

bool TowerRhoToBackground::find_nodes(const float val, const std::vector<float> &centres, const std::vector<float> &edges,
                                      const bool interpolate, Nodes &nodes)
{
  const int nbins = static_cast<int>(centres.size());
  if (!std::isfinite(val))
  {
    // guard: callers pass finite values; a NaN would otherwise index past the table
    nodes = {0, 0, 0};
    return true;
  }
  if (!interpolate)
  {
    // the bin of val, the first / last bin beyond the edges
    const auto it = std::upper_bound(edges.begin(), edges.end(), val);
    const int ibin = std::clamp(static_cast<int>(it - edges.begin()) - 1, 0, nbins - 1);
    nodes = {ibin, ibin, 0};
    return val < edges.front() || val >= edges.back();
  }
  if (val <= centres.front())
  {
    nodes = {0, 0, 0};
    return val < centres.front();
  }
  if (val >= centres.back())
  {
    nodes = {nbins - 1, nbins - 1, 0};
    return val > centres.back();
  }
  const auto it = std::upper_bound(centres.begin(), centres.end(), val);
  const int i1 = static_cast<int>(it - centres.begin());
  const int i0 = i1 - 1;
  nodes = {i0, i1, (val - centres[i0]) / (centres[i1] - centres[i0])};
  return false;
}
