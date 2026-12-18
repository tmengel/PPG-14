#ifndef MBSKIM_MBSKIMNODEGUARD_H
#define MBSKIM_MBSKIMNODEGUARD_H

#include <fun4all/SubsysReco.h>

#include <cstdint>
#include <map>
#include <memory>
#include <string>
#include <vector>

class PHCompositeNode;
class TBufferFile;

/// \class MBSkimNodeGuard
///
/// \brief Keeps input DST nodes unchanged through the reconstruction of the MB skim job
///
/// MbdReco writes its fit status (chi2/ndf, fit info, bad-TDC bit) back into the input node
/// MbdRawContainer, so a DST written after it would not hold the input's content. A guard in
/// SAVE mode (registered before the reconstruction) streams the listed nodes into memory; a
/// guard in RESTORE mode (registered after the selection, constructed with the SAVE guard)
/// streams the saved bytes back into the same objects before the output manager writes them.
/// RESTORE counts the events in which a node had been changed.
class MBSkimNodeGuard : public SubsysReco
{
 public:
  /// SAVE mode
  explicit MBSkimNodeGuard(const std::string &name = "MBSkimNodeSave");
  /// RESTORE mode: puts back what save stored in this event
  MBSkimNodeGuard(const std::string &name, MBSkimNodeGuard *save);
  ~MBSkimNodeGuard() override;

  int process_event(PHCompositeNode *topNode) override;
  int End(PHCompositeNode *topNode) override;

  void add_node(const std::string &name) { m_nodes.push_back(name); }
  const std::vector<std::string> &nodes() const { return m_nodes; }
  TBufferFile *saved(const std::string &name) const;

 private:
  MBSkimNodeGuard *m_save{nullptr};
  std::vector<std::string> m_nodes;
  std::map<std::string, std::unique_ptr<TBufferFile>> m_buffers;
  std::map<std::string, uint64_t> m_n_changed;
  uint64_t m_n_events{0};
};

#endif
