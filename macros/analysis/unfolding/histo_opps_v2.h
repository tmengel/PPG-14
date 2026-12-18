// histo_opps_v2.h (ppg14 CEO, 2026-12-17): the candidate's histo_opps.h (install/ana.589/include/dijetana) with the two 30-entry arrays of
// normalize_histo enlarged to 512, for grids of more than 30 bins (fine-bin projection x3, nbins 45). Same include guard on purpose:
// included first, it replaces it. (The main repository's version has other signatures and does not compile with priorReweightQA.h.)
#ifndef HISTO_OPPS_H
#define HISTO_OPPS_H

#include "TLegend.h"
#include "TGraphAsymmErrors.h"
#include "TLine.h"
#include "TCanvas.h"
#include "TEfficiency.h"
#include "TH1D.h"
#include "TProfile.h"
#include "TH2D.h"
#include "TPad.h"
#include "TGraph.h"
#include "TLatex.h"
#include <TROOT.h>
#include <TStyle.h>
#include "TColor.h"
#include "TF1.h"
#include "TMath.h"
#include <iostream>
#include <cmath>

namespace histo_opps
{

  void normalize_histo( TH1D* h, const int nbins )
  {
    Double_t bin_contents[512] = {0};
    Double_t bin_errors[512] = {0};
    Double_t integral = 0;

    for (int i = 0; i < nbins; i++)
    {

      Double_t v = h->GetBinContent(i+1);
      Double_t w = h->GetBinWidth(i+1);
      Double_t err = h->GetBinError(i+1);

      Double_t vw = v/w;
      Double_t ew = err/w;

      integral += v;

      bin_contents[i] = vw;
      bin_errors[i] = ew;

    }

    if (!std::isfinite(integral) || integral == 0)
    {
      // Empty projections occur in proof samples and can occur in a very
      // sparse systematic bin.  Preserve the empty histogram instead of
      // manufacturing NaNs through a 0/0 normalization.
      return;
    }
    for (int i = 0; i < nbins; i++)
    {
      h->SetBinContent(i+1, bin_contents[i]/integral);
      h->SetBinError(i+1, bin_errors[i]/integral);
    }

    return;
  }

  void project_xj( 
    TH2D* h_pt1pt2, 
    TH1D* h_xj, 
    const int nbins, 
    const int start_leading_bin, 
    const int end_leading_bin, 
    const int start_subleading_bin, 
    const int end_subleading_bin
  )
  {

    TH1D *h_unc = (TH1D*) h_xj->Clone();
    h_unc->Reset();

    TH2D *h_asym_pt1pt2 = (TH2D*) h_pt1pt2->Clone();
    h_asym_pt1pt2->Reset();
    for (int ix = 0; ix < nbins; ix++)
    {
	    for (int iy = 0; iy < nbins; iy++)
	    {
	      int bin = h_asym_pt1pt2->GetBin(ix+1, iy+1);

        if (ix == iy)
        {
          h_asym_pt1pt2->SetBinContent(bin, h_pt1pt2->GetBinContent(bin));
          h_asym_pt1pt2->SetBinError(bin, h_pt1pt2->GetBinError(bin));
        }
        else if (ix > iy)
        {
          h_asym_pt1pt2->SetBinContent(bin, h_pt1pt2->GetBinContent(bin)*2.);
          h_asym_pt1pt2->SetBinError(bin, h_pt1pt2->GetBinError(bin)*2);
        }
        else if (ix < iy)
        {
          h_asym_pt1pt2->SetBinContent(bin, 0);
          h_asym_pt1pt2->SetBinError(bin, 0);
        }  
	    }
    }

    for (int ix = 0; ix < nbins; ix++)
    {
	    for (int iy = 0; iy <= ix; iy++)
      {
        int low =  iy - ix - 1;
        //int high = iy - ix + 1;
        int xjbin_low = nbins + low + 1;
        int xjbin_high = nbins + low + 2;

        int bin = h_asym_pt1pt2->GetBin(ix+1, iy+1);

        if (ix < start_leading_bin) continue;
        if (iy < start_subleading_bin) continue;
        if (ix >= end_leading_bin) continue;
        if (iy >= end_subleading_bin) continue;

        if (ix == iy)
        {
          h_xj->Fill(h_xj->GetBinCenter(xjbin_low), h_asym_pt1pt2->GetBinContent(bin));
          h_unc->Fill(h_xj->GetBinCenter(xjbin_low),TMath::Power( h_asym_pt1pt2->GetBinError(bin), 2));
        }
        else
        {
          h_xj->Fill(h_xj->GetBinCenter(xjbin_high), h_asym_pt1pt2->GetBinContent(bin)/2.);
          h_xj->Fill(h_xj->GetBinCenter(xjbin_low), h_asym_pt1pt2->GetBinContent(bin)/2.);
          h_unc->Fill(h_xj->GetBinCenter(xjbin_high),TMath::Power( h_asym_pt1pt2->GetBinError(bin)/sqrt(2), 2));
          h_unc->Fill(h_xj->GetBinCenter(xjbin_low),TMath::Power( h_asym_pt1pt2->GetBinError(bin)/sqrt(2), 2));
        }
      }
    }

    for (int ix = 0; ix < nbins; ix++)
    {
      h_xj->SetBinError(ix+1, sqrt(h_unc->GetBinContent(ix+1)));
    }

    // 2026-11-19: the two working clones were never deleted (about 7 kB per call; the prior refinement calls this ~200 times per
    // weight set, so long toy loops grew by GB)
    delete h_unc;
    delete h_asym_pt1pt2;
    return;
  }
  
  void make_sym_pt1pt2(const TH1D *hflat, TH2D* hpt1pt2, const int nbins)
  {

    for (int ib = 0; ib < nbins*nbins; ib++)
    {
      int xbin = ib/nbins;
      int ybin = ib%nbins;
          
      int b = hpt1pt2->GetBin(xbin+1, ybin+1);

      hpt1pt2->SetBinContent(b, hflat->GetBinContent(ib+1));

      hpt1pt2->SetBinError(b, hflat->GetBinError(ib+1));
    }
    return;
  }
  void skim_down_histo(TH1D *h_skim, TH1D *h_full, TH1D *h_mapping)
  {

    int nbins = h_mapping->GetXaxis()->GetNbins();

    for (int ib = 0; ib < nbins*nbins; ib++)
    {
      if (!(h_mapping->GetBinContent(ib+1) == 0))
      {
        h_skim->SetBinContent(h_mapping->GetBinContent(ib+1), h_full->GetBinContent(ib+1));
        h_skim->SetBinError(h_mapping->GetBinContent(ib+1), h_full->GetBinError(ib+1));
      }
    }
  }

  void fill_up_histo(TH1D *h_skim, TH1D *h_full, TH1D *h_mapping)
  {
    
    int nbins = h_mapping->GetXaxis()->GetNbins();
 
    for (int ib = 0; ib < nbins*nbins; ib++)
    {
      int bin = h_mapping->GetBinContent(ib+1);
      if (bin)
      {
        h_full->SetBinContent(ib+1, h_skim->GetBinContent(bin));
        h_full->SetBinError(ib+1, h_skim->GetBinError(bin));
      }
    }
  }

  double get_average_xj(TH1D *h_xj)
  {
    double mean = 0;
    double sum = 0;
    for (int b=0; b < h_xj->GetNbinsX(); b++)
    {
      double x = h_xj->GetBinCenter(b+1);
      double c = h_xj->GetBinContent(b+1);
      mean += c*x;
      sum += c;
    }
    mean /= sum;
    return mean;
  }
  double get_average_xj(TGraphAsymmErrors *h_xj)
  {
    double mean = 0;
    double sum = 0;
    for (int b=0; b < h_xj->GetN(); b++)
    {
      double x = h_xj->GetPointX(b);
      double c = h_xj->GetPointY(b);
      mean += c*x;
      sum += c;
    }
    mean /= sum;
    return mean;
  }

};

#endif
