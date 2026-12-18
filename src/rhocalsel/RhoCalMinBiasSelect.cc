#include "RhoCalMinBiasSelect.h"

#include <calotrigger/MinimumBiasInfo.h>
#include <calotrigger/MinimumBiasInfov2.h>

#include <ffarawobjects/Gl1Packet.h>

#include <mbd/MbdOut.h>

#include <fun4all/Fun4AllReturnCodes.h>

#include <phool/PHCompositeNode.h>
#include <phool/PHIODataNode.h>
#include <phool/PHNodeIterator.h>
#include <phool/PHObject.h>
#include <phool/getClass.h>
#include <phool/phool.h>
#include <phool/recoConsts.h>

#include <cmath>
#include <fstream>
#include <iostream>
#include <sstream>

RhoCalMinBiasSelect::RhoCalMinBiasSelect(const std::string &name)
  : SubsysReco(name)
{
}

RhoCalMinBiasSelect::BUNCH RhoCalMinBiasSelect::bunch_of(const std::string &label)
{
  if (label == "main")
  {
    return MAIN;
  }
  if (label == "m5")
  {
    return M5;
  }
  if (label == "p5")
  {
    return P5;
  }
  if (label == "sec")
  {
    return SEC;
  }
  if (label == "allt0")
  {
    return ALLT0;
  }
  if (label == "out")
  {
    return OUT;
  }
  return ANY;
}

int RhoCalMinBiasSelect::InitRun(PHCompositeNode *topNode)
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
  if (m_classes.empty())
  {
    m_classes.emplace_back("mb", ANY);
  }

  // main-bunch t0 centre of the run (column 8 of the knee table)
  if (!m_t0_table.empty() && m_t0_centres.empty())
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
      int run = 0;
      double knee = 0;
      double knee_err = 0;
      double sigma = 0;
      double chi2ndf = 0;
      double status = 0;
      double events = 0;
      double t0 = std::nan("");
      if ((ss >> run >> knee >> knee_err >> sigma >> chi2ndf >> status >> events >> t0) && std::isfinite(t0))
      {
        m_t0_centres[run] = t0;
      }
    }
  }
  const auto it = m_t0_centres.find(m_run);
  m_have_centre = (it != m_t0_centres.end());
  m_centre = m_have_centre ? it->second : 0;

  PHNodeIterator iter(topNode);
  auto *dstNode = dynamic_cast<PHCompositeNode *>(iter.findFirst("PHCompositeNode", "DST"));
  if (!dstNode)
  {
    std::cout << PHWHERE << " " << Name() << ": DST node missing" << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }
  PHNodeIterator dstIter(dstNode);
  auto *detNode = dynamic_cast<PHCompositeNode *>(dstIter.findFirst("PHCompositeNode", "GLOBAL"));
  if (!detNode)
  {
    detNode = new PHCompositeNode("GLOBAL");
    dstNode->addNode(detNode);
  }
  for (auto &c : m_classes)
  {
    c.node = findNode::getClass<MinimumBiasInfo>(topNode, node_name(c.label));
    if (!c.node)
    {
      c.node = new MinimumBiasInfov2();
      detNode->addNode(new PHIODataNode<PHObject>(c.node, node_name(c.label), "PHObject"));
    }
  }
  std::cout << Name() << "::InitRun - run " << m_run << ": trigger mask 0x" << std::hex << m_trigger_mask << std::dec
            << ", classifier " << (m_use_classifier ? m_input_node : "not used") << ", MBD hits per arm >= " << m_min_hits
            << ", main-bunch t0 centre " << (m_have_centre ? std::to_string(m_centre) : "none (classifier's bunch classes, else one class)")
            << ", classes";
  for (const auto &c : m_classes)
  {
    std::cout << " " << c.label;
  }
  std::cout << std::endl;
  return Fun4AllReturnCodes::EVENT_OK;
}

int RhoCalMinBiasSelect::process_event(PHCompositeNode *topNode)
{
  ++m_n_seen;
  for (auto &c : m_classes)
  {
    c.node->setIsAuAuMinimumBias(false);
    c.node->setBunchClass(MinimumBiasInfo::BUNCH::NONE);
    c.node->setT0Corrected(std::nan(""));
  }

  // GL1 scaled trigger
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
    if ((gl1->getScaledVector() & m_trigger_mask) == 0)
    {
      return Fun4AllReturnCodes::EVENT_OK;
    }
  }
  ++m_n_trigger;

  MinimumBiasInfo *mbinfo = nullptr;
  if (m_use_classifier)
  {
    mbinfo = findNode::getClass<MinimumBiasInfo>(topNode, m_input_node);
    if (!mbinfo)
    {
      std::cout << PHWHERE << " " << Name() << ": MinimumBiasInfo node " << m_input_node << " not found" << std::endl;
      return Fun4AllReturnCodes::ABORTRUN;
    }
    if (!mbinfo->isAuAuMinimumBias())
    {
      return Fun4AllReturnCodes::EVENT_OK;
    }
  }
  ++m_n_classifier;

  auto *mbdout = findNode::getClass<MbdOut>(topNode, m_mbd_node);
  if (!mbdout)
  {
    std::cout << PHWHERE << " " << Name() << ": MBD node " << m_mbd_node << " not found" << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }
  if (mbdout->get_npmt(0) < m_min_hits || mbdout->get_npmt(1) < m_min_hits)
  {
    return Fun4AllReturnCodes::EVENT_OK;
  }
  ++m_n_hits;

  // bunch class: the classifier's when it has bunch classes, else from the run's t0 centre
  int bunch = MinimumBiasInfo::BUNCH::MAIN;
  float t0c = std::nan("");
  if (mbinfo && std::isfinite(mbinfo->getT0Corrected()))
  {
    bunch = mbinfo->getBunchClass();
    t0c = mbinfo->getT0Corrected();
    ++m_n_central_bunch;
  }
  else if (m_have_centre)
  {
    t0c = static_cast<float>(mbdout->get_t0() - m_centre);
    const double h = 0.5 * m_spacing;
    if (t0c >= -h && t0c <= h)
    {
      bunch = MinimumBiasInfo::BUNCH::MAIN;
    }
    else if (t0c >= -3 * h && t0c < -h)
    {
      bunch = MinimumBiasInfo::BUNCH::M5;
    }
    else if (t0c > h && t0c <= 3 * h)
    {
      bunch = MinimumBiasInfo::BUNCH::P5;
    }
    else
    {
      bunch = MinimumBiasInfo::BUNCH::NONE;
    }
  }
  else
  {
    for (const auto &c : m_classes)
    {
      if (c.bunch != ANY && c.bunch != ALLT0)
      {
        std::cout << PHWHERE << " " << Name() << ": class " << c.label << " needs bunch classes, but run " << m_run
                  << " has none from the classifier and no t0 centre (set_t0_table)" << std::endl;
        return Fun4AllReturnCodes::ABORTRUN;
      }
    }
    if (!m_warned_bunch)
    {
      std::cout << Name() << ": run " << m_run << " has no bunch classes: every event counts as main bunch" << std::endl;
      m_warned_bunch = true;
    }
  }
  ++m_n_bunch[bunch == MinimumBiasInfo::BUNCH::NONE ? 3 : bunch];

  for (auto &c : m_classes)
  {
    bool pass = false;
    switch (c.bunch)
    {
    case ANY:
      pass = (bunch != MinimumBiasInfo::BUNCH::NONE);
      break;
    case MAIN:
      pass = (bunch == MinimumBiasInfo::BUNCH::MAIN);
      break;
    case M5:
      pass = (bunch == MinimumBiasInfo::BUNCH::M5);
      break;
    case P5:
      pass = (bunch == MinimumBiasInfo::BUNCH::P5);
      break;
    case SEC:
      pass = (bunch == MinimumBiasInfo::BUNCH::M5 || bunch == MinimumBiasInfo::BUNCH::P5);
      break;
    case ALLT0:
      pass = true;
      break;
    case OUT:
      pass = (bunch == MinimumBiasInfo::BUNCH::NONE);
      break;
    }
    c.node->setIsAuAuMinimumBias(pass);
    c.node->setBunchClass(bunch);
    c.node->setT0Corrected(t0c);
    c.passed += pass ? 1 : 0;
  }
  return Fun4AllReturnCodes::EVENT_OK;
}

int RhoCalMinBiasSelect::End(PHCompositeNode * /*topNode*/)
{
  std::cout << Name() << "::End - " << m_n_seen << " events, " << m_n_trigger << " with the trigger, " << m_n_classifier
            << " minimum bias (classifier), " << m_n_hits << " with the MBD hits; bunch main / m5 / p5 / none: " << m_n_bunch[0]
            << " / " << m_n_bunch[1] << " / " << m_n_bunch[2] << " / " << m_n_bunch[3] << " (" << m_n_central_bunch
            << " from the classifier's bunch classes); classes:";
  for (const auto &c : m_classes)
  {
    std::cout << " " << c.label << " " << c.passed;
  }
  std::cout << std::endl;
  return Fun4AllReturnCodes::EVENT_OK;
}
