#include "MBSkimFilter.h"

#include <calotrigger/MinimumBiasClassifier.h>
#include <calotrigger/MinimumBiasInfo.h>

#include <ffaobjects/EventHeader.h>

#include <ffarawobjects/Gl1Packet.h>

#include <globalvertex/GlobalVertex.h>
#include <globalvertex/GlobalVertexMap.h>

#include <mbd/MbdOut.h>
#include <mbd/MbdPmtContainer.h>
#include <mbd/MbdPmtHit.h>

#include <fun4all/Fun4AllReturnCodes.h>
#include <fun4all/Fun4AllServer.h>

#include <phool/getClass.h>
#include <phool/phool.h>
#include <phool/recoConsts.h>

#include <TFile.h>
#include <TTree.h>

#include <cmath>
#include <fstream>
#include <iostream>
#include <sstream>

MBSkimFilter::MBSkimFilter(const std::string &name)
  : SubsysReco(name)
{
}

int MBSkimFilter::InitRun(PHCompositeNode * /*topNode*/)
{
  m_run = recoConsts::instance()->get_IntFlag("RUNNUMBER");

  m_trigger_mask = 0;
  for (const int bit : m_trigger_bits)
  {
    if (bit < 0 || bit > 63)
    {
      std::cout << PHWHERE << " " << Name() << ": trigger bit " << bit << " out of range" << std::endl;
      return Fun4AllReturnCodes::ABORTRUN;
    }
    m_trigger_mask |= (1ULL << static_cast<unsigned int>(bit));
  }

  // bunch classes of the classifier: from its payload for this run (its InitRun ran before)
  m_classifier_bunches = false;
  if (m_use_classifier)
  {
    auto *classifier = dynamic_cast<MinimumBiasClassifier *>(Fun4AllServer::instance()->getSubsysReco(m_classifier_name));
    if (!classifier)
    {
      std::cout << PHWHERE << " " << Name() << ": no MinimumBiasClassifier " << m_classifier_name << " registered" << std::endl;
      return Fun4AllReturnCodes::ABORTRUN;
    }
    m_classifier_bunches = classifier->bunchClassesActive();
  }

  // main-bunch t0 per run: "run t0" lines, or a knee table (t0 in column 8)
  if (!m_t0_table.empty() && m_t0_main.empty())
  {
    std::ifstream in(m_t0_table);
    if (!in)
    {
      std::cout << PHWHERE << " " << Name() << ": cannot read t0 table " << m_t0_table << std::endl;
      return Fun4AllReturnCodes::ABORTRUN;
    }
    std::string line;
    while (std::getline(in, line))
    {
      if (line.empty() || line[0] == '#')
      {
        continue;
      }
      std::istringstream ss(line);
      std::vector<double> cols;
      double v = 0;
      while (ss >> v)
      {
        cols.push_back(v);
      }
      if (cols.size() == 2 && std::isfinite(cols[1]))
      {
        m_t0_main[static_cast<int>(cols[0])] = cols[1];
      }
      else if (cols.size() >= 8 && std::isfinite(cols[7]))
      {
        m_t0_main[static_cast<int>(cols[0])] = cols[7];
      }
    }
  }
  const auto it = m_t0_main.find(m_run);
  m_t0_from_table = (it != m_t0_main.end());
  m_t0_centre = m_t0_from_table ? it->second : 0;
  if (!m_bunch_cut)
  {
    m_bunch_mode = "off";
  }
  else if (m_classifier_bunches)
  {
    m_bunch_mode = "classifier";
  }
  else if (m_t0_from_table)
  {
    m_bunch_mode = "t0";
  }
  else
  {
    m_bunch_mode = "none_no_t0";
  }

  if (!m_event_tree_file.empty() && !m_tfile)
  {
    m_tfile = TFile::Open(m_event_tree_file.c_str(), "RECREATE");
    if (!m_tfile || m_tfile->IsZombie())
    {
      std::cout << PHWHERE << " " << Name() << ": cannot open " << m_event_tree_file << std::endl;
      return Fun4AllReturnCodes::ABORTRUN;
    }
    m_tree = new TTree("mbskim", "MB skim selection per event");
    m_tree->Branch("run", &m_run, "run/I");
    m_tree->Branch("evt", &m_ev_evt, "evt/I");
    m_tree->Branch("flags", &m_ev_flags, "flags/i");
    m_tree->Branch("z", &m_ev_z, "z/F");
    m_tree->Branch("t0", &m_ev_t0, "t0/F");
    m_tree->Branch("q", &m_ev_q, "q/F");
    m_tree->Branch("npmt", m_ev_npmt.data(), "npmt[2]/S");
    m_tree->Branch("ngood", m_ev_ngood.data(), "ngood[2]/S");
    m_tree->Branch("nhit", m_ev_nhit.data(), "nhit[2]/S");
    m_tree->Branch("nuntimed", m_ev_nuntimed.data(), "nuntimed[2]/S");
    m_tree->Branch("bunch", &m_ev_bunch, "bunch/S");
  }

  std::string bunch_text = "NOT APPLIED: run has no bunch classes and no main-bunch centre in the t0 table";
  if (m_bunch_mode == "classifier")
  {
    bunch_text = "classifier bunch classes (not NONE)";
  }
  else if (m_bunch_mode == "t0")
  {
    bunch_text = "|t0 - " + std::to_string(m_t0_centre) + "| < " + std::to_string(m_bunch_half_width) + " ns (t0 table)";
  }
  else if (m_bunch_mode == "off")
  {
    bunch_text = "off";
  }
  std::cout << Name() << "::InitRun - run " << m_run << ": minimum bias from " << m_minbias_node << ", |z_MBD| < " << m_zmax
            << " cm, TDC flag (hit tube q > " << m_hit_charge << " without time) "
            << (m_tdc_flag_cut ? "cut" : "not cut (not evaluable)") << ", good-TDC hits per arm >= " << m_min_good_tdc
            << ", bunch cut "
            << ", bunch cut " << bunch_text
            << std::endl;
  return Fun4AllReturnCodes::EVENT_OK;
}

int MBSkimFilter::process_event(PHCompositeNode *topNode)
{
  ++m_n_seen;
  m_ev_flags = 0;
  m_ev_z = std::nanf("");
  m_ev_t0 = std::nanf("");
  m_ev_q = std::nanf("");
  m_ev_npmt = {-1, -1};
  m_ev_ngood = {-1, -1};
  m_ev_nhit = {-1, -1};
  m_ev_nuntimed = {-1, -1};
  m_ev_bunch = -1;
  auto *evthead = findNode::getClass<EventHeader>(topNode, "EventHeader");
  m_ev_evt = evthead ? evthead->get_EvtSequence() : -1;

  // decision helper: fill the event tree, count, return
  auto finish = [this](const bool keep)
  {
    if (keep)
    {
      m_ev_flags |= KEPT;
    }
    if (m_tree)
    {
      m_tree->Fill();
    }
    return keep ? Fun4AllReturnCodes::EVENT_OK : Fun4AllReturnCodes::ABORTEVENT;
  };

  // information only: the trigger and the classifier alone (the decision is the selector's node)
  if (m_trigger_mask != 0)
  {
    auto *gl1 = findNode::getClass<Gl1Packet>(topNode, "14001");
    if (!gl1)
    {
      gl1 = findNode::getClass<Gl1Packet>(topNode, "GL1Packet");
    }
    if (!gl1)
    {
      std::cout << PHWHERE << " " << Name() << ": no GL1 packet (14001 / GL1Packet)" << std::endl;
      return Fun4AllReturnCodes::ABORTRUN;
    }
    if ((gl1->getScaledVector() & m_trigger_mask) != 0)
    {
      m_ev_flags |= TRIGGER;
      ++m_n_trigger;
    }
  }
  MinimumBiasInfo *classinfo = nullptr;
  if (m_use_classifier)
  {
    classinfo = findNode::getClass<MinimumBiasInfo>(topNode, m_classifier_node);
    if (!classinfo)
    {
      std::cout << PHWHERE << " " << Name() << ": classifier node " << m_classifier_node << " not found" << std::endl;
      return Fun4AllReturnCodes::ABORTRUN;
    }
    if ((m_ev_flags & TRIGGER) && classinfo->isAuAuMinimumBias())
    {
      m_ev_flags |= CLASSIFIER;
      ++m_n_classifier;
    }
  }

  // 1. minimum bias (trigger + classifier + MBD hits) of RhoCalMinBiasSelect
  auto *mbinfo = findNode::getClass<MinimumBiasInfo>(topNode, m_minbias_node);
  if (!mbinfo)
  {
    std::cout << PHWHERE << " " << Name() << ": MinimumBiasInfo node " << m_minbias_node << " not found" << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }
  auto *mbdout = findNode::getClass<MbdOut>(topNode, m_mbd_node);
  auto *pmts = findNode::getClass<MbdPmtContainer>(topNode, m_pmt_node);
  if (!mbdout || !pmts)
  {
    std::cout << PHWHERE << " " << Name() << ": MBD nodes " << m_mbd_node << " / " << m_pmt_node << " not found" << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }
  m_ev_t0 = mbdout->get_t0();
  m_ev_q = mbdout->get_q(0) + mbdout->get_q(1);
  m_ev_npmt = {mbdout->get_npmt(0), mbdout->get_npmt(1)};
  if (!mbinfo->isAuAuMinimumBias())
  {
    return finish(false);
  }
  m_ev_flags |= MINBIAS;
  ++m_n_minbias;

  // 2. MBD vertex in range (as the calibration makers: GlobalVertexMap, type MBD)
  auto *vertexmap = findNode::getClass<GlobalVertexMap>(topNode, m_vertex_node);
  if (!vertexmap)
  {
    std::cout << PHWHERE << " " << Name() << ": " << m_vertex_node << " not found" << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }
  const auto vertices = vertexmap->get_gvtxs_with_type({GlobalVertex::MBD});
  if (!vertices.empty())
  {
    m_ev_z = vertices.at(0)->get_z();
  }
  if (!std::isfinite(m_ev_z) || m_ev_z < -m_zmax || m_ev_z >= m_zmax)
  {
    return finish(false);
  }
  m_ev_flags |= VERTEX;
  ++m_n_vertex;

  // 3. MBD TDC flag: a hit tube (q > 0.5) without a valid time on either arm (ppg14)
  if (pmts->get_badtdc() != 0)
  {
    m_ev_flags |= BADTDC_EVENT;
    ++m_n_badtdc_event;
  }
  m_ev_ngood = {0, 0};
  m_ev_nhit = {0, 0};
  m_ev_nuntimed = {0, 0};
  for (int ipmt = 0; ipmt < pmts->get_npmt(); ++ipmt)
  {
    const MbdPmtHit *pmt = pmts->get_pmt(ipmt);
    const int arm = (ipmt < 64) ? 0 : 1;
    if (pmt->get_badtdc() == 0 && pmt->get_q() > 0 && std::fabs(pmt->get_time()) < m_pmt_time_window)
    {
      ++m_ev_ngood[arm];
    }
    if (pmt->get_q() > m_hit_charge)
    {
      ++m_ev_nhit[arm];
      if (pmt->get_badtdc() != 0)
      {
        ++m_ev_nuntimed[arm];
      }
    }
  }
  if (m_ev_ngood[0] >= 1 && m_ev_ngood[1] >= 1)
  {
    ++m_n_tdc_ge1;
  }
  const bool flagged = (m_ev_nuntimed[0] + m_ev_nuntimed[1]) > 0;
  if (flagged)
  {
    m_ev_flags |= TDC_FLAGGED;
    ++m_n_tdc_flagged;
  }
  if ((m_tdc_flag_cut && flagged) || m_ev_ngood[0] < m_min_good_tdc || m_ev_ngood[1] < m_min_good_tdc)
  {
    return finish(false);
  }
  m_ev_flags |= TDC;
  ++m_n_tdc;

  // 4. bunch: the classifier's class where its payload has classes, else the MBD t0
  if (m_classifier_bunches && classinfo)
  {
    m_ev_flags |= BUNCH_FROM_CLASSIFIER;
    ++m_n_bunch_classifier;
    m_ev_bunch = static_cast<short>(classinfo->getBunchClass());
  }
  // t0 window around the run's centre (0 if none), counted in every mode
  const double dt = m_ev_t0 - m_t0_centre;
  const bool in_window = std::isfinite(dt) && std::fabs(dt) < m_bunch_half_width;
  if (!in_window)
  {
    ++m_n_outside_window;
  }
  bool in_bunch = true;
  if (m_bunch_mode == "classifier")
  {
    in_bunch = (classinfo->getBunchClass() != MinimumBiasInfo::BUNCH::NONE);
  }
  else if (m_bunch_mode == "t0")
  {
    in_bunch = in_window;
  }
  if (!in_bunch)
  {
    return finish(false);
  }
  m_ev_flags |= BUNCH;
  ++m_n_bunch;
  return finish(true);
}

int MBSkimFilter::write_counts() const
{
  std::ofstream out(m_count_table);
  if (!out)
  {
    std::cout << PHWHERE << " " << Name() << ": cannot write " << m_count_table << std::endl;
    return 1;
  }
  out << "# MBSkimFilter counts (events after each cut, in order)" << std::endl;
  if (!m_label.empty())
  {
    out << "label " << m_label << std::endl;
  }
  out << "run " << m_run << std::endl;
  out << "trigger_bits";
  for (const int bit : m_trigger_bits)
  {
    out << " " << bit;
  }
  out << std::endl;
  out << "zmax " << m_zmax << std::endl;
  out << "tdc_flag_cut " << (m_tdc_flag_cut ? "on" : "off_counted_only") << std::endl;
  out << "tdc_flag_hit_charge " << m_hit_charge << std::endl;
  out << "min_good_tdc_hits_per_arm " << m_min_good_tdc << std::endl;
  out << "bunch_cut " << m_bunch_mode << std::endl;
  out << "bunch_half_width " << m_bunch_half_width << std::endl;
  out << "t0_main " << m_t0_centre << (m_t0_from_table ? " table" : " none") << std::endl;
  out << "n_in " << m_n_seen << std::endl;
  out << "n_trigger " << m_n_trigger << std::endl;
  out << "n_trigger_classifier " << (m_use_classifier ? m_n_classifier : m_n_trigger) << std::endl;
  out << "n_minbias " << m_n_minbias << std::endl;
  out << "n_vertex " << m_n_vertex << std::endl;
  out << "n_tdc " << m_n_tdc << std::endl;
  out << "n_bunch " << m_n_bunch << std::endl;
  out << "n_out " << m_n_bunch << std::endl;
  out << "info_n_vertex_badtdc_event_flag " << m_n_badtdc_event << std::endl;
  out << "info_n_vertex_good_tdc_ge1_per_arm " << m_n_tdc_ge1 << std::endl;
  out << "info_n_vertex_tdc_flagged " << m_n_tdc_flagged << std::endl;
  out << "info_n_tdc_bunch_from_classifier " << m_n_bunch_classifier << std::endl;
  out << "info_n_tdc_outside_t0_window " << m_n_outside_window << std::endl;
  return 0;
}

int MBSkimFilter::End(PHCompositeNode * /*topNode*/)
{
  std::cout << Name() << "::End - run " << m_run << ": " << m_n_seen << " events, " << m_n_trigger << " with the MB trigger, "
            << (m_use_classifier ? m_n_classifier : m_n_trigger) << " + classifier, " << m_n_minbias << " minimum bias (selector), "
            << m_n_vertex << " |z| < " << m_zmax << " cm, " << m_n_tdc << " after the TDC flag ("
            << (m_tdc_flag_cut ? "cut" : "not evaluable, not cut") << "; flagged " << m_n_tdc_flagged << "), " << m_n_bunch << " after the bunch cut (" << m_bunch_mode << ", kept). Event flag get_badtdc() set in " << m_n_badtdc_event
            << " of the " << m_n_vertex << " events after the vertex cut; >= 1 good-TDC hit per arm in " << m_n_tdc_ge1 << std::endl;
  int ret = Fun4AllReturnCodes::EVENT_OK;
  if (!m_count_table.empty() && write_counts() != 0)
  {
    ret = Fun4AllReturnCodes::ABORTRUN;
  }
  if (m_tfile)
  {
    m_tfile->cd();
    m_tree->Write();
    m_tfile->Close();
    delete m_tfile;
    m_tfile = nullptr;
    m_tree = nullptr;
  }
  return ret;
}
