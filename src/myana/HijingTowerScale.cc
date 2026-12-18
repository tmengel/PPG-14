#include "HijingTowerScale.h"

#include <fun4all/Fun4AllReturnCodes.h>

#include <calobase/TowerInfo.h>
#include <calobase/TowerInfoContainer.h>

#include <phool/PHCompositeNode.h>
#include <phool/PHIODataNode.h>
#include <phool/PHNodeIterator.h>
#include <phool/getClass.h>
#include <phool/phool.h>

#include <centrality/CentralityInfo.h>
#include <TFile.h>
#include <TH1.h>
#include <cmath>
#include <iostream>

HijingTowerScale::HijingTowerScale(const std::string &name)
  : SubsysReco(name)
{
}

int HijingTowerScale::InitRun(PHCompositeNode *topNode)
{
  const char *const layer[k_nlayers] = {"CEMC", "HCALIN", "HCALOUT"};
  PHNodeIterator iter(topNode);
  auto *dstNode = dynamic_cast<PHCompositeNode *>(iter.findFirst("PHCompositeNode", "DST"));
  if (!dstNode)
  {
    std::cout << PHWHERE << " no DST node, abort" << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }
  for (int il = 0; il < k_nlayers; ++il)
  {
    const std::string in_name = m_in_prefix + "_" + layer[il];
    const std::string hij_name = m_hij_prefix + "_" + layer[il];
    const std::string out_name = m_out_prefix + "_" + layer[il];
    m_in_towers[il] = findNode::getClass<TowerInfoContainer>(topNode, in_name);
    m_hij_towers[il] = findNode::getClass<TowerInfoContainer>(topNode, hij_name);
    if (!m_in_towers[il] || !m_hij_towers[il])
    {
      std::cout << PHWHERE << " missing " << (m_in_towers[il] ? hij_name : in_name) << ", abort" << std::endl;
      return Fun4AllReturnCodes::ABORTRUN;
    }
    if (m_in_towers[il]->size() != m_hij_towers[il]->size())
    {
      std::cout << PHWHERE << " " << in_name << " and " << hij_name << " differ in size, abort" << std::endl;
      return Fun4AllReturnCodes::ABORTRUN;
    }
    // out_prefix = in_prefix: the input towers are scaled in place
    m_out_towers[il] = (out_name == in_name) ? m_in_towers[il] : findNode::getClass<TowerInfoContainer>(topNode, out_name);
    if (!m_out_towers[il])
    {
      // next to the input container, so the layer sub-node layout stays the same
      PHNodeIterator layer_iter(dstNode);
      auto *layerNode = dynamic_cast<PHCompositeNode *>(layer_iter.findFirst("PHCompositeNode", layer[il]));
      if (!layerNode)
      {
        layerNode = new PHCompositeNode(layer[il]);
        dstNode->addNode(layerNode);
      }
      m_out_towers[il] = dynamic_cast<TowerInfoContainer *>(m_in_towers[il]->CloneMe());
      layerNode->addNode(new PHIODataNode<PHObject>(m_out_towers[il], out_name, "PHObject"));
    }
  }
  if (!m_scale_file.empty())
  {
    const char *const lname[k_nlayers] = {"cemc", "ihcal", "ohcal"};
    TFile *fs = TFile::Open(m_scale_file.c_str());
    if (!fs || fs->IsZombie())
    {
      std::cout << PHWHERE << " cannot open scale file " << m_scale_file << ", abort" << std::endl;
      return Fun4AllReturnCodes::ABORTRUN;
    }
    for (int il = 0; il < k_nlayers; ++il)
    {
      auto *hs = dynamic_cast<TH1 *>(fs->Get((m_scale_hist + "_" + lname[il]).c_str()));
      if (!hs)
      {
        std::cout << PHWHERE << " no histogram " << m_scale_hist << "_" << lname[il] << " in " << m_scale_file << ", abort" << std::endl;
        return Fun4AllReturnCodes::ABORTRUN;
      }
      m_scale_vs_cent[il] = dynamic_cast<TH1 *>(hs->Clone((std::string("HijingTowerScale_") + lname[il]).c_str()));
      m_scale_vs_cent[il]->SetDirectory(nullptr);
    }
    fs->Close();
    std::cout << "HijingTowerScale::InitRun - centrality-dependent scales " << m_scale_hist << "_* of " << m_scale_file
              << " (node " << m_cent_node << "); flat fallback below" << std::endl;
  }
  std::cout << "HijingTowerScale::InitRun - " << m_out_prefix << " = " << m_in_prefix << " + (s - 1) x " << m_hij_prefix
            << ", s = " << m_scale[0] << " (CEMC), " << m_scale[1] << " (HCALIN), " << m_scale[2] << " (HCALOUT)" << std::endl;
  return Fun4AllReturnCodes::EVENT_OK;
}

int HijingTowerScale::process_event(PHCompositeNode *topNode)
{
  ++m_nevents;
  float scale[k_nlayers] = {m_scale[0], m_scale[1], m_scale[2]};
  if (m_scale_vs_cent[0])
  {
    bool flat = true;
    auto *cent = findNode::getClass<CentralityInfo>(topNode, m_cent_node);
    if (cent && cent->has_centrality_bin(CentralityInfo::PROP::mbd_NS))
    {
      const int c = cent->get_centrality_bin(CentralityInfo::PROP::mbd_NS);
      const int bin = m_scale_vs_cent[0]->GetXaxis()->FindBin(c + 0.5);
      if (c >= 0 && bin >= 1 && bin <= m_scale_vs_cent[0]->GetNbinsX() && m_scale_vs_cent[0]->GetBinContent(bin) > 0 &&
          m_scale_vs_cent[1]->GetBinContent(bin) > 0 && m_scale_vs_cent[2]->GetBinContent(bin) > 0)
      {
        for (int il = 0; il < k_nlayers; ++il)
        {
          scale[il] = m_scale_vs_cent[il]->GetBinContent(bin);
        }
        flat = false;
      }
    }
    if (flat)
    {
      ++m_nflat;
    }
  }
  for (int il = 0; il < k_nlayers; ++il)
  {
    const unsigned int nch = m_in_towers[il]->size();
    for (unsigned int ich = 0; ich < nch; ++ich)
    {
      auto *in = m_in_towers[il]->get_tower_at_channel(ich);
      auto *hij = m_hij_towers[il]->get_tower_at_channel(ich);
      auto *out = m_out_towers[il]->get_tower_at_channel(ich);
      if (!in || !hij || !out)
      {
        continue;
      }
      if (out != in)
      {
        out->copy_tower(in);
      }
      if (!in->get_isGood())
      {
        continue;
      }
      const float e_hij = hij->get_energy();
      if (!hij->get_isGood() || !std::isfinite(e_hij))
      {
        ++m_nunscaled[il];
        continue;
      }
      const float e_in = in->get_energy();
      out->set_energy(e_in + (scale[il] - 1.0F) * e_hij);
      m_sum_in[il] += e_in;
      m_sum_hij[il] += e_hij;
      m_sum_out[il] += out->get_energy();
    }
  }
  return Fun4AllReturnCodes::EVENT_OK;
}

int HijingTowerScale::End(PHCompositeNode * /*topNode*/)
{
  const char *const layer[k_nlayers] = {"CEMC", "HCALIN", "HCALOUT"};
  std::cout << "HijingTowerScale::End - " << m_nevents << " events" << (m_scale_vs_cent[0] ? ", flat fallback scale used in " + std::to_string(m_nflat) : std::string("")) << std::endl;
  for (int il = 0; il < k_nlayers; ++il)
  {
    const double n = m_nevents > 0 ? m_nevents : 1;
    std::cout << "  " << layer[il] << ": mean tower-energy sum per event in " << m_sum_in[il] / n << " GeV, HIJING " << m_sum_hij[il] / n
              << " GeV, out " << m_sum_out[il] / n << " GeV; good towers left unscaled (HIJING tower not good) " << m_nunscaled[il] << std::endl;
  }
  return Fun4AllReturnCodes::EVENT_OK;
}
