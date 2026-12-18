#ifndef READ_BINNING_H
#define READ_BINNING_H
#include <TObjString.h>
#include <TObjArray.h>
#include <vector>
#include "TEnv.h"
#include "TF1.h"
#include "TFile.h"
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include "TMath.h"
#include "TString.h"

class read_binning
{
public:
  explicit read_binning(const std::string & configfile) : fjer(new TFile(jerfile.c_str(), "r")), penv(new TEnv(configfile.c_str()))
  {
    
    
    

  }
  read_binning(const read_binning &) = delete;
  read_binning & operator=(const read_binning &) = delete;
  read_binning(read_binning &&) = delete;
  read_binning & operator=(read_binning &&) = delete;
  // the object lives as long as the macro; the JER file and the TEnv stay open for the histograms and functions read from them
  ~read_binning() = default;
  const std::string & get_tntuple_location() const
  {
    return tntuple_location;      
  }
  const std::string & get_code_location() const
  {
    return code_location;      
  }

  Int_t get_nbins(){ return penv->GetValue("nbins", 1); }
  Int_t get_bbins(){ return penv->GetValue("bbins", 1); }
  Int_t get_minentries(){ return penv->GetValue("minentries", 1); }
  // Truth-side trimming threshold (unweighted counts). Defaults to minentries,
  // i.e. the historical symmetric trimming. Raise it so the number of kept
  // truth bins is <= the number of kept reco bins: with more truth bins than
  // reco bins the unfolding system is under-determined and Bayes iterations
  // wander in the unconstrained directions (large, non-converging prior
  // sensitivity).
  Int_t get_minentries_truth(){ return penv->GetValue("minentries_truth", get_minentries()); }
  // Minimum number of unweighted response fills connecting a truth bin to the
  // KEPT reco bins. 0 (default) disables the requirement. A truth bin that is
  // kept but has (almost) no response link is pure null space for the unfold.
  Int_t get_minentries_link(){ return penv->GetValue("minentries_link", 0); }
  Int_t get_measure_bins(){ return penv->GetValue("measure_bins", 1); }
  Double_t get_minimum(){ return penv->GetValue("minimum", 1.0); }
  Double_t get_maximum_reco(){ return penv->GetValue("maximum", 68.0); }
  Int_t get_maximum_reco_bin() const {return max_reco_bin; }
  
  Double_t get_fixed(){ return penv->GetValue("fixed", 1.0); }
  Int_t get_primer(){ return penv->GetValue("primer", 0); }
  Int_t get_zyam_sys(){ return penv->GetValue("ZYAM", 0); }
  Double_t get_flow_sys(){ return penv->GetValue("FLOW_V22_SCALE", 1.0); }
  Double_t get_flow_v33_sys(){ return penv->GetValue("FLOW_V33_SCALE", 1.0); }
  std::string get_flow_systematic_name()
  {
    return penv->GetValue("FLOW_SYSTEMATIC_NAME", "COMB");
  }
  Int_t get_prior_sys(){ return penv->GetValue("PRIOR", 0); }
  // 2026-11-18, data-constrained prior variations (full reweighting, PRIOR: 0): 2 / 3 = the unfolded target shape moved by its own
  // statistical uncertainty, low x_J down and high x_J up / the reverse; 4 = prior taken from the nominal final unfolded result
  Int_t get_prior_mode(){ return penv->GetValue("PRIOR_MODE", 0); }
  // Event weight of the response: "cent" = centrality cut and z-vertex x centrality weight (nominal);
  // "sumet" = no centrality cut, z-vertex x sum-ET weight (record)
  std::string get_resp_event_weight(){ return penv->GetValue("RESP_EVENT_WEIGHT", "cent"); }
  // Space of the prior weights: "perbin" = one weight per truth (pT1, pT2) bin (nominal); "xj" = x_J-shape weights per leading range (record)
  std::string get_prior_space(){ return penv->GetValue("PRIOR_SPACE", "perbin"); }
  // Bayes iterations of the final unfolding and of the unweighted-prior pass whose result is the prior target
  // Strength of the prior reweighting in the prior variation (PRIOR: 1); the nominal uses 1
  Double_t get_prior_sys_fraction(){ return penv->GetValue("PRIOR_SYS_FRACTION", 0.5); }
  // BAYES_ITERATIONS is the value of every class; BAYES_ITERATIONS_C<class> (optional) replaces it for one class
  Int_t get_bayes_iterations(int centrality_bin = -1)
  {
    const TString key = TString::Format("BAYES_ITERATIONS_C%d", centrality_bin);
    if (centrality_bin >= 0 && penv->Defined(key)) { return penv->GetValue(key, 2); }
    return penv->GetValue("BAYES_ITERATIONS", 2);
  }
  Int_t get_prior_target_iterations(){ return penv->GetValue("PRIOR_TARGET_ITERATIONS", 2); }
  // PRIOR_MODE 4, repeated passes (2026-11-18): the prior target is the final unfolded result named PRIOR_SOURCE, the output is named PRIOR_NAME
  std::string get_prior_source(){ return penv->GetValue("PRIOR_SOURCE", "nominal"); }
  std::string get_prior_name(){ return penv->GetValue("PRIOR_NAME", "PRIORITER"); }
  // PRIOR_GROUPS 1 (2026-11-18): one x_J weight set per leading-pT bin from the lowest truth leading bin upwards, so the prior can also
  // follow the data in leading pT; 0 = one set per measurement range (three ranges, the behaviour before)
  // PRIOR_SMOOTH (2026-11-19): 1 = smooth the x_J target per group before the prior weights are built (prior_qa::build_xj)
  // FLOW_ERR_WHICH (2026-11-19): with FLOW_ERR_SHIFT, 0 = v22 and v33 together (v22 up, v33 down), 2 = v22 only, 3 = v33 only
  Int_t get_flow_err_which(){ return penv->GetValue("FLOW_ERR_WHICH", 0); }
  Int_t get_prior_smooth(){ return penv->GetValue("PRIOR_SMOOTH", 0); }
  Int_t get_prior_groups(){ return penv->GetValue("PRIOR_GROUPS", 0); }
  // 2026-11-18, combinatoric fit variations in units of sigma: harmonics by their fit errors (v22 + n sigma, v33 - n sigma),
  // level by the statistical error of the sideband count
  Double_t get_flow_err_shift(){ return penv->GetValue("FLOW_ERR_SHIFT", 0.0); }
  Double_t get_flow_level_shift(){ return penv->GetValue("FLOW_LEVEL_SHIFT", 0.0); }
  // 2026-11-18, combinatoric fit options (all default to the behaviour before):
  // FLOW_NORM_MODE 1 = level SCALED to the sideband ( p0 *= sideband mean / fit mean ); 0 = the additive rule p0 += sideband mean - fit mean,
  //   which only normalises to the sideband when the mean modulation over the sideband is 1 (it is 0.75-0.9 in central events)
  // FLOW_FIT_V4 1 = add 2 v44 cos(4 dphi); FLOW_FIT_SOURCE 1 = fit the shape to the exclusive pairs in the sideband instead of the eta-gap pairs
  // FLOW_FIT_LOW / FLOW_FIT_HIGH = fit range of the eta-gap shape fit
  Int_t get_flow_norm_mode(){ return penv->GetValue("FLOW_NORM_MODE", 0); }
  Int_t get_flow_fit_v4(){ return penv->GetValue("FLOW_FIT_V4", 0); }
  Int_t get_flow_fit_source(){ return penv->GetValue("FLOW_FIT_SOURCE", 0); }
  
  Int_t get_inclusive_sys(){ return penv->GetValue("INCLUSIVE", 0); }
  Int_t get_flavor_sys(){ return penv->GetValue("FLAVOR", 0); }  // 0 = none, 1 = qq, 2 = qg/gg, 3 = qq/qg+gg mix
  
  // Jet-v2 cross-check: JETV2_SCALE is the injected single-jet v2 itself
  // (0.03 for the 3% cross-check), not a multiplier. The 1.0 default is an
  // out-of-range sentinel meaning "off", the same way FLOW_V22_SCALE flags
  // itself. JETV2_SYSTEMATIC_NAME tags the response/unfold/QA outputs so
  // several v2 values can coexist without colliding (JETV23, JETV25, ...).
  double get_jetv2_scale(){ return penv->GetValue("JETV2_SCALE", 1.0); }
  std::string get_jetv2_systematic_name()
  {
    return penv->GetValue("JETV2_SYSTEMATIC_NAME", "JETV2");
  }

  // Target QQ share (by cross-section-weighted yield, not raw entries) of the
  // response when FLAVOR == 3; the remainder (1 - this) is qg/gg. Unused for
  // FLAVOR == 0/1/2.
  Double_t get_flavor_qq_fraction(){ return penv->GetValue("FLAVOR_QQ_FRAC", 0.5); }
  Double_t get_jes_sys(){ return penv->GetValue("JES", 0.0); }
  Double_t get_jer_sys(){ return penv->GetValue("JER", 0.0); }
  // In-situ JES uncertainty variation (posINSITU / negINSITU): +1 / -1 shifts the reco jets of the response by the
  // per-jet uncertainty INSITU_ERR_UP / INSITU_ERR_DOWN of INSITU_FILE (configs/analysis.config); 0 = off
  Int_t get_jes_insitu_sign(){ return penv->GetValue("JES_INSITU_SIGN", 0); }
  // --- event selection and response switches added 2026-11-16 ---
  // JETVETO: per-jet UE veto (the pre-November selection), default off
  bool get_apply_jet_veto(){ return penv->GetValue("JETVETO", 0) != 0; }
  // UNTIMEDVETO: drop events with a hit MBD tube that has charge and no TDC (branch mbd_untimed), default on
  bool get_apply_untimed_veto(){ return penv->GetValue("UNTIMEDVETO", 1) != 0; }
  // BUNCH: -1 all bunch classes, 0 main bunch only, 1 the +-5 ns satellites only (branch bunch_class)
  Int_t get_bunch_sel(){ return penv->GetValue("BUNCH", -1); }
  // RUNVETO (2026-11-19): comma-separated run numbers dropped in the data stage (drop-the-six-runs cross-check), default none
  std::vector<int> get_run_veto(){ std::vector<int> v; TString s = penv->GetValue("RUNVETO", ""); TObjArray *a = s.Tokenize(","); for (int i = 0; i < a->GetEntries(); i++) { TString t = ((TObjString*) a->At(i))->GetString(); t = t.Strip(TString::kBoth); if (t.IsDigit()) { v.push_back(t.Atoi()); 
}} delete a; return v; }
  // JERSMEAR: extra JER smearing of the simulated reco jets in the response, default off
  bool get_apply_jer_smear(){ return penv->GetValue("JERSMEAR", 0) != 0; }
  // --- simulation samples (2026-11-21): any number of pT-hat samples (up to kMaxSamples), each with its own event count ---
  // SAMPLES: comma-separated sample names in increasing pT-hat, default jet10,jet20,jet30. Files: <set>/<exclusive|inclusive>/<name>_scaled.root.
  // Per sample (NAME = upper case of the name):
  //   NEVENTS_<NAME>   processed (minimum-bias) events; without the key the count is read from <set>/nevents.txt (lines "<name> <N>")
  //   XSEC_<NAME>      cross section in b; defaults for jet5, jet10, jet15, jet20, jet30, jet40, jet50 (none for other names);
  //                    jet15 = 4.0e-7 b from the spectrum continuity with jet10 and jet20 (xsec_stitch.C), jet5 / jet40 / jet50 = MDC2 run-28 table
  //   SAMPLE_LO_<NAME> truth leading pT (GeV) from which the sample is used, up to the start of the next sample; snapped up to the
  //                    next pT bin edge; default <pT-hat> - 0.01, 13.99 for jet10 (the analysis value) and 19.99 for jet15 (its
  //                    truth-jet filter is fully efficient only from the 20.85 GeV bin edge, where jet20 starts too: plotting/unfold_emboct/xsec_stitch.txt)
  // SAMPLE_REF: sample whose weight is 1 (default jet30 if listed, else the last one).
  // SAMPLE_COMBINE: 0 (default) = exclusive windows: sample i fills [lo_i, lo_i+1) with weight (sigma_i / N_i) / (sigma_ref / N_ref).
  //                 1 = combined: sample i fills [lo_i, upper end), and an event with truth leading pT p gets the weight
  //                 (N_ref / sigma_ref) / sum over the samples k with lo_k <= p of (N_k / sigma_k), i.e. every sample is used
  //                 wherever it is fully efficient and the overlapping samples are weighted by their luminosity. Several samples
  //                 of the same pT-hat (two productions) are allowed in this mode: list them under different names with the same
  //                 XSEC and SAMPLE_LO.
  // closure-test options (ported 2026-11-23 from unfolding_closure/). CLOSURE_WEIGHTS 1: the class's vertex / sumET event weights are
  // applied in the closure modes too, so the test is made on the simulation of that class. CLOSURE_PRIOR 1: the nominal prior
  // reweighting on both halves; 2: on the test half only. CLOSURE_SEED: seed of the half split. Defaults = the behavior before.
  Int_t get_closure_weights(){ return penv->GetValue("CLOSURE_WEIGHTS", 0); }
  Int_t get_closure_prior(){ return penv->GetValue("CLOSURE_PRIOR", 0); }
  Int_t get_closure_seed(){ return penv->GetValue("CLOSURE_SEED", 12345); }
  bool get_sample_combine(){ return penv->GetValue("SAMPLE_COMBINE", 0) != 0; }
  // SAMPLE_SNAP: 1 (default) = SAMPLE_LO_<NAME> snapped up to the next pT bin edge; 0 = used as given (fixed thresholds of the samples)
  bool get_sample_snap(){ return penv->GetValue("SAMPLE_SNAP", 1) != 0; }
  static const int kMaxSamples = 16;
  void init_samples()
  {
    if (!sample_names.empty()) { return;
}
    TString l = penv->GetValue("SAMPLES", "jet10,jet20,jet30"); TObjArray *a = l.Tokenize(",");
    for (int i = 0; i < a->GetEntries() && i < kMaxSamples; i++) { TString t = ((TObjString*) a->At(i))->GetString(); t = t.Strip(TString::kBoth); t.ToLower(); if (t.Length() > 0) { sample_names.emplace_back(t.Data()); 
}}
    if (a->GetEntries() > kMaxSamples) { std::cerr << "read_binning: more than " << kMaxSamples << " samples listed, the rest is ignored" << std::endl;
}
    delete a;
    const int n = sample_names.size();
    for (int i = 0; i < n; i++)
    {
      const TString t = sample_names[i].c_str(); TString up = t; up.ToUpper();
      float def = TString(t(3, t.Length() - 3)).Atof() - 0.01;
      if (t == "jet5") { def = 6.99;
}
      if (t == "jet10") { def = 13.99;
}
      if (t == "jet15") { def = 19.99;
}
      if (t == "jet20") { def = 19.99;
}
      if (t == "jet30") { def = 29.99;
}
      if (t == "jet40") { def = 39.99;
}
      if (t == "jet50") { def = 49.99;
}
      sample_boundary_goal[i] = penv->Defined(Form("SAMPLE_LO_%s", up.Data())) ? (float) penv->GetValue(Form("SAMPLE_LO_%s", up.Data()), (double) def) : def;
      sample_boundary[i] = 0;
    }
    sample_boundary_goal[n] = 100; sample_boundary[n] = 100;
  }
  Int_t get_n_samples(){ init_samples(); return sample_names.size(); }
  std::string get_sample_name(int isample){ init_samples(); return sample_names[isample]; }
  Int_t get_sample_ref(){ init_samples(); TString r = penv->GetValue("SAMPLE_REF", "jet30"); r.ToLower(); for (size_t i = 0; i < sample_names.size(); i++) { if (r == sample_names[i].c_str()) { return i; 
}
}return sample_names.size() - 1; }
  // cross section in b; -1 if neither the key nor a default exists
  Float_t get_xsec(int isample)
  {
    init_samples(); const TString t = sample_names[isample].c_str(); TString up = t; up.ToUpper();
    if (penv->Defined(Form("XSEC_%s", up.Data()))) { return penv->GetValue(Form("XSEC_%s", up.Data()), -1.0);
}
    if (t == "jet5") { return 1.3878e-4;
}
    if (t == "jet10") { return 0.000003997;
}
    if (t == "jet15") { return 4.0e-7;
}
    if (t == "jet20") { return 6.218e-8;
}
    if (t == "jet30") { return 2.505e-9;
}
    if (t == "jet40") { return 1.3553e-10;
}
    if (t == "jet50") { return 7.3113e-12;
}
    return -1;
  }
  // processed events of a sample: config key NEVENTS_<NAME>, else <set_dir>/nevents.txt; -1 if neither
  Double_t get_n_events(int isample, const std::string &set_dir = "")
  {
    init_samples(); TString up = sample_names[isample].c_str(); up.ToUpper();
    const double v = penv->GetValue(Form("NEVENTS_%s", up.Data()), -1.0); if (v > 0) { return v;
}
    if (!set_dir.empty()) { std::ifstream in(set_dir + "/nevents.txt"); std::string nm; double n; while (in >> nm >> n) { if (nm == sample_names[isample]) { return n; 
}
}}
    return -1.0;
  }
  
  Double_t get_pt_regions(int reg){ return penv->GetValue(Form("pt1_%d", reg), 1.0); }
  Double_t get_pt2_regions(int reg){ return penv->GetValue(Form("pt2_%d", reg), 1.0); }
  
  Double_t get_low_trigger(int reg){ return low_trigger[reg];}
  Double_t get_low_trigger_goal() { return penv->GetValue("low_trigger", 1.0);}
  
  Int_t get_measure_region(int reg){ return measure_region[reg]; }

  Double_t get_sample_boundary(int ib){ return sample_boundary[ib]; }

  Double_t get_vtx_cut() { return 60; }

  Double_t get_dphicut() { return penv->GetValue("dphi_top", 1.0) * TMath::Pi() / penv->GetValue("dphi_bottom", 2.0); }
  Double_t get_truth_leading_goal(){ return penv->GetValue("truth_leading_goal", 14.0); }

  Int_t get_reco_leading_bin_buffer(){ return penv->GetValue("reco_leading_bin_buffer", 14.0); }
  Int_t get_reco_subleading_bin_buffer(){ return penv->GetValue("reco_subleading_bin_buffer", 14.0); }

  Int_t get_measure_leading_bin_buffer(){ return penv->GetValue("measure_leading_bin_buffer", 14.0); }
  Int_t get_measure_subleading_bin_buffer(){ return penv->GetValue("measure_subleading_bin_buffer", 14.0); }


  int get_truth_leading_bin() const{ return truth_leading_bin;}
  int get_truth_subleading_bin() const{ return truth_subleading_bin;}

  int get_reco_leading_bin() const{ return reco_leading_bin;}
  int get_reco_subleading_bin() const{ return reco_subleading_bin;}

  int get_measure_leading_bin() const{ return measure_leading_bin;}
  int get_measure_subleading_bin() const{ return measure_subleading_bin;}

  
  float get_truth_leading_cut() const{ return truth_leading_cut;}
  float get_truth_subleading_cut() const{ return truth_subleading_cut;}

  float get_reco_leading_cut() const{ return reco_leading_cut;}
  float get_reco_subleading_cut() const{ return reco_subleading_cut;}

  float get_measure_leading_cut() const{ return measure_leading_cut;}
  float get_measure_subleading_cut() const{ return measure_subleading_cut;}

  float get_zyam_low() {return 10.*TMath::Pi()/32.;};
  float get_zyam_high() {return 14.*TMath::Pi()/32.;};

  // Centrality class edges: CENTRALITY_EDGES of the analysis config ($ANALYSIS_CONFIG, set by setup.sh; a key of
  // $ANALYSIS_CONFIG_OVERRIDE replaces it). The one place they are set; no default.
  static std::vector<float> centrality_edges()
  {
    std::vector<float> edges;
    for (const char * var : {"ANALYSIS_CONFIG_OVERRIDE", "ANALYSIS_CONFIG"})
    {
      const char * name = std::getenv(var);
      if (!name || name[0] == 0) { continue; }
      TEnv cfg;
      if (cfg.ReadFile(name, kEnvLocal) < 0 || !cfg.Defined("CENTRALITY_EDGES")) { continue; }
      std::stringstream words(cfg.GetValue("CENTRALITY_EDGES", ""));
      std::string word;
      while (std::getline(words, word, ',')) { edges.push_back(std::atof(word.c_str())); }
      break;
    }
    if (edges.size() < 2)
    {
      std::cout << "ERROR: read_binning: no CENTRALITY_EDGES in the analysis config (ANALYSIS_CONFIG; source setup.sh)" << std::endl;
      std::exit(9);
    }
    return edges;
  }
  int get_number_centrality_bins() const { return (int) centrality_edges().size() - 1; }

  TF1* get_smear_function(int centrality_bin)
  {
    Double_t jer_sys = get_jer_sys();

    std::string sys_name = "f_nominal";
    if (jer_sys < 0)
    {
      sys_name = "f_negative";
    }
    else if (jer_sys > 0)
    {
	    sys_name = "f_positive";
    }
    f_smear_function = (TF1*) fjer->Get(Form("%s_%d", sys_name.c_str(), centrality_bin));

    return f_smear_function;
  }

  void get_centrality_bins(float icentrality_bins[])
  {
    const std::vector<float> edges = centrality_edges();
    for (size_t i = 0; i < edges.size(); ++i) { icentrality_bins[i] = edges[i]; }
  }
  void get_pt_bins(float ipt_bins[])
  {
    Float_t minimum = get_minimum();
    Float_t fixed = get_fixed();
    Int_t beforebin = get_bbins();
    Float_t low_trigger_goal = get_low_trigger_goal();

    Float_t reco_max_goal = get_maximum_reco();
    float alpha = TMath::Power(fixed/minimum, 1/(float)beforebin);

    Float_t truth_leading_goal = get_truth_leading_goal();

    Int_t nbins = get_nbins();
    int ireg = 0;
    int ireg2 = 0;
    for (int i = 0; i < nbins+1; i++)
    {
      float ipt = minimum*TMath::Power(alpha, (float)i);
      ipt_bins[i] = ipt;

      for ( int ib = 0; ib < get_n_samples() + 1; ib++ )
      {
        // SAMPLE_SNAP: 0 (2026-11-21): the stitching thresholds are those of the samples (leading R = 0.3 truth jet from which a
        // sample is fully efficient), used as given; 1 (default, the earlier behavior): snapped up to the next pT bin edge
        if ( !get_sample_snap() ) { sample_boundary[ib] = sample_boundary_goal[ib]; continue; }
        if (sample_boundary[ib] == 0 && ipt >= sample_boundary_goal[ib])
        {
          sample_boundary[ib] = ipt;
        }
      }

      if ( low_trigger_goal <= ipt && low_trigger_bin == 0 ) 
      {
        low_trigger_bin = i;
      }
      
      if ( ireg2 <= get_measure_bins() 
        && subleading_measure_region[ireg2] == 0 
        && ipt >= get_pt2_regions(ireg2)
      )
      { 
        subleading_measure_region[ireg2++] = i;
      }
      
      if ( 
        ireg <= get_measure_bins() 
        && measure_region[ireg] == 0 
        && ipt >= get_pt_regions(ireg)
      )
      {
        measure_region[ireg++] = i;
      }
      
      
      if (truth_leading_bin == 0 && ipt >= truth_leading_goal){ truth_leading_bin = i;}
      if (ipt >= reco_max_goal && max_reco_bin == 0){ max_reco_bin = i;}
    }
    if ( max_reco_bin == 0 )
    { 
      max_reco_bin = nbins - 1; 
    }
    low_trigger[0] = ipt_bins[low_trigger_bin];
    low_trigger[1] = ipt_bins[low_trigger_bin+1];
    low_trigger[2] = ipt_bins[low_trigger_bin+2];

    truth_subleading_bin = 0;
        
    reco_leading_bin = truth_leading_bin + get_reco_leading_bin_buffer();
    measure_leading_bin = truth_leading_bin + get_measure_leading_bin_buffer();
    reco_subleading_bin = truth_subleading_bin + get_reco_subleading_bin_buffer();
    measure_subleading_bin = truth_subleading_bin + get_measure_subleading_bin_buffer();

    truth_leading_cut = ipt_bins[truth_leading_bin];
    reco_leading_cut = ipt_bins[reco_leading_bin];
    measure_leading_cut = ipt_bins[measure_leading_bin];
    truth_subleading_cut = ipt_bins[truth_subleading_bin];
    reco_subleading_cut = ipt_bins[reco_subleading_bin];
    measure_subleading_cut = ipt_bins[measure_subleading_bin];


    return;
  }

  void get_xj_bins(float ixj_bins[])
  {
    Int_t nbins = get_nbins();
    Float_t minimum = get_minimum();
    Float_t fixed = get_fixed();
    Int_t beforebin = get_bbins();

    float alpha = TMath::Power(fixed/minimum, 1/(float)beforebin);
    float maximum = minimum*TMath::Power(alpha, nbins );
    //float bin_xj10 = 1.0;
    float bin_xj1 = 1.0*(minimum/maximum);

    for (int i = 0; i < nbins+1; i++)
    {
      float ixj = bin_xj1*TMath::Power(alpha, (float)i);
      ixj_bins[i] = ixj;
    }
    return;
  }

  std::string get_system_string( const int cent = -1 )
  {
    std::string system_string = (cent < 0 ? "pp" : "AA_cent_" + std::to_string(cent));
    return system_string;
  }

  float get_reco_pt_min_cut() const { return reco_min_pt_cut; }
  float get_eta_cut_bkg() const { return etacut_bkg; }

  // Trends of the combinatoric harmonics: the keys FLOW_A<2|3>_TREND{,_COV,_MAX}_C<class> are read from the file named by
  // FLOW_TREND_FILE of the config (TEnv text, one file per sample under output/calibrations/combinatoric; a path that is not
  // absolute is below $DIJET_ANA). A key given in the config itself is kept (the variation COMBFLAT3 sets the class-3 keys).
  // Returns false if the file is named and cannot be read; without FLOW_TREND_FILE the config is used as it is.
  static bool add_trend_file(TEnv & env)
  {
    std::string file = env.GetValue("FLOW_TREND_FILE", "");
    if (file.empty()) { return true; }
    if (file[0] != '/' && std::getenv("DIJET_ANA")) { file = std::string(std::getenv("DIJET_ANA")) + "/" + file; }
    TEnv trend;
    if (trend.ReadFile(file.c_str(), kEnvLocal) < 0)
    {
      std::cout << "read_binning::add_trend_file: cannot read " << file << std::endl;
      return false;
    }
    for (int n = 2; n <= 3; ++n)
    {
      for (const char * kind : {"", "_COV", "_MAX"})
      {
        for (int c = 0; c < 4; ++c)
        {
          const TString key = TString::Format("FLOW_A%d_TREND%s_C%d", n, kind, c);
          if (!env.Defined(key) && trend.Defined(key)) { env.SetValue(key, trend.GetValue(key, "")); }
        }
      }
    }
    return true;
  }
  float get_flow_fit_low() { return penv->GetValue("FLOW_FIT_LOW", (double) flow_fit_low); }
  float get_flow_fit_high() { return penv->GetValue("FLOW_FIT_HIGH", (double) flow_fit_high); }
  float get_zyam_region_low() const { return zyam_region_low; }
  float get_zyam_region_high() const { return zyam_region_high; }

  bool accept_jet_ue_sub( const float sub_pt , const int cent )
  {
    const double cutval =  40.0*TMath::Exp(-0.038*cent);
    return sub_pt < cutval;
  }

 private:

  // Resolution functions f_nominal / f_negative / f_positive per centrality class: $UNFOLD_JER_FILE, copied to
  // <run directory>/jer/ by make_rundir.sh. With JERSMEAR: 0 (the nominal) the response macro does not apply them:
  // the resolution smearing is done when the response trees are made.
  std::string jerfile = "jer/jer_smear_functions.root";
  TFile *fjer{nullptr};
  TEnv *penv{nullptr};
  TF1 *f_smear_function{nullptr};

  std::string tntuple_location = ".";
  std::string code_location = ".";

  
  // sample boundaries: filled by init_samples() (defaults 13.99, 19.99, 29.99 for jet10, jet20, jet30; upper end 100)
  std::vector<std::string> sample_names;
  float sample_boundary_goal[kMaxSamples + 1] = {0};
  float sample_boundary[kMaxSamples + 1] = {0};

  int max_reco_bin = 0;
  float low_trigger[3] = {0};
  int low_trigger_bin = 0;
  int measure_region[10] = {0};
  int subleading_measure_region[10] = {0};

  float truth_leading_cut = 0;
  float truth_subleading_cut = 0;

  float reco_leading_cut = 0;
  float reco_subleading_cut = 0;

  float measure_leading_cut = 0;
  float measure_subleading_cut = 0;

  
  int truth_leading_bin = 0;
  int truth_subleading_bin = 0;

  int reco_leading_bin = 0;
  int reco_subleading_bin = 0;

  int measure_leading_bin = 0;
  int measure_subleading_bin = 0;


  float reco_min_pt_cut = 8.0;
  float etacut_bkg = 0.8;

  float flow_fit_low = 0.0;
  float flow_fit_high = 2.5;
  float zyam_region_low = 0.8;
  float zyam_region_high = 2.5;
};
#endif
