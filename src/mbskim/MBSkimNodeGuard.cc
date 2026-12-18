#include "MBSkimNodeGuard.h"

#include <fun4all/Fun4AllReturnCodes.h>

#include <phool/PHObject.h>
#include <phool/getClass.h>
#include <phool/phool.h>

#include <TBufferFile.h>

#include <cstring>
#include <iostream>

MBSkimNodeGuard::MBSkimNodeGuard(const std::string &name)
  : SubsysReco(name)
{
}

MBSkimNodeGuard::MBSkimNodeGuard(const std::string &name, MBSkimNodeGuard *save)
  : SubsysReco(name)
  , m_save(save)
{
}

MBSkimNodeGuard::~MBSkimNodeGuard() = default;

TBufferFile *MBSkimNodeGuard::saved(const std::string &name) const
{
  const auto it = m_buffers.find(name);
  return (it == m_buffers.end()) ? nullptr : it->second.get();
}

int MBSkimNodeGuard::process_event(PHCompositeNode *topNode)
{
  ++m_n_events;
  const std::vector<std::string> &names = m_save ? m_save->nodes() : m_nodes;
  for (const auto &name : names)
  {
    auto *obj = findNode::getClass<PHObject>(topNode, name);
    if (!obj)
    {
      std::cout << PHWHERE << " " << Name() << ": node " << name << " not found" << std::endl;
      return Fun4AllReturnCodes::ABORTRUN;
    }
    if (!m_save)
    {
      auto &buf = m_buffers[name];
      if (!buf)
      {
        buf = std::make_unique<TBufferFile>(TBuffer::kWrite);
      }
      buf->Reset();
      buf->SetWriteMode();
      obj->Streamer(*buf);
      continue;
    }
    TBufferFile *saved = m_save->saved(name);
    if (!saved)
    {
      std::cout << PHWHERE << " " << Name() << ": nothing saved for " << name << std::endl;
      return Fun4AllReturnCodes::ABORTRUN;
    }
    // changed since the save?
    TBufferFile now(TBuffer::kWrite);
    obj->Streamer(now);
    if (now.Length() == saved->Length() && std::memcmp(now.Buffer(), saved->Buffer(), saved->Length()) == 0)
    {
      continue;
    }
    ++m_n_changed[name];
    TBufferFile in(TBuffer::kRead, saved->Length(), saved->Buffer(), kFALSE);
    obj->Streamer(in);
  }
  return Fun4AllReturnCodes::EVENT_OK;
}

int MBSkimNodeGuard::End(PHCompositeNode * /*topNode*/)
{
  if (m_save)
  {
    std::cout << Name() << "::End - " << m_n_events << " events; restored to the input content:";
    for (const auto &name : m_save->nodes())
    {
      std::cout << " " << name << " in " << m_n_changed[name] << " events";
    }
    std::cout << std::endl;
  }
  return Fun4AllReturnCodes::EVENT_OK;
}
