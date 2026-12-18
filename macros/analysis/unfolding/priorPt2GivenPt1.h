#ifndef _PRIOR_PT2_GIVEN_PT1_H_
#define _PRIOR_PT2_GIVEN_PT1_H_

// Third prior scheme "pt2pt1" (lead 25, 2026-12-14, Tanner's request of 12-14).
//
// Keeps the PYTHIA truth leading-jet spectrum exactly and reweights only the
// subleading spectrum given the leading bin:
//
//   T      = per-bin blend truth + fraction*(unfold - truth), normalized (as prior_qa::build)
//   M      = normalized MC truth
//   w(i,j) = ( T_ij / M_ij ) * ( P_M,i / P_T,i )      for j <= i, M_ij > 0
//   P_X,i  = sum_{j <= i, M_ij > 0} c_j X_ij,  c_j = 1/2 on the diagonal (j = i)
//
// The flat truth is filled in both orderings, so the diagonal holds each pair
// twice; c_j = 1/2 makes P a pair count and the reweighted pT1 marginal
// sum_j w c_j M_ij equals P_M,i, i.e. the PYTHIA pT1 spectrum is unchanged.
// Weights are written symmetrically (both flat orderings); bins with M = 0 or a
// leading bin with no target get weight 1 (nothing to reweight there).
//
// Additive: lives in namespace prior_qa next to build / build_xj and changes
// neither of them.

#include "priorReweightQA.h"

namespace prior_qa
{
  enum { kBlendPt2GivenPt1 = 2 };

  inline weights build_pt2pt1(const TH1D *truth_in, const TH1D *unfold_in,
                              const double fraction, const int nbins,
                              const std::string &tag = "")
  {
    // Per-bin target first; build() also fills truth / unfold / target.
    weights w = build(truth_in, unfold_in, fraction, nbins, tag + "_pt2pt1");
    if (!w.truth || !w.target || !w.weight) { return w; }
    w.space = kBlendPt2GivenPt1;

    auto flat = [nbins](const int i, const int j) { return i + nbins*j + 1; };

    for (int ibin = 1; ibin <= nbins*nbins; ibin++) { w.weight->SetBinContent(ibin, 1.0); }

    for (int i = 0; i < nbins; i++)
    {
      double pm = 0.0;
      double pt = 0.0;
      for (int j = 0; j <= i; j++)
      {
        const double m = w.truth->GetBinContent(flat(i, j));
        if (!(m > 0)) continue;
        const double c = (j == i) ? 0.5 : 1.0;
        pm += c*m;
        pt += c*std::max(0.0, w.target->GetBinContent(flat(i, j)));
      }
      if (!(pm > 0) || !(pt > 0)) continue;
      for (int j = 0; j <= i; j++)
      {
        const double m = w.truth->GetBinContent(flat(i, j));
        if (!(m > 0)) continue;
        const double t = std::max(0.0, w.target->GetBinContent(flat(i, j)));
        const double r = (t/m)*(pm/pt);
        w.weight->SetBinContent(flat(i, j), r);
        w.weight->SetBinContent(flat(j, i), r);
      }
    }

    update_stats(w, nbins);
    return w;
  }
}  // namespace prior_qa

#endif
