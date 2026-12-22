// makeUnfoldingHists_v3.C (2026-12-21): data stage of the chain "final_v2". makeUnfoldingHists_v2.C with its two check hooks turned
// into config keys, so that the configuration file alone defines a result (no environment variable changes the physics):
//   EFF_PER_PAIR: 1      sub-leading efficiency per pair in 1 GeV bins (h_pt2_bin_correction_<class>) instead of one value per
//                        analysis bin: signal = W(window) - B(window) x W(sideband) / N(sideband), W = sum of 1 / eff(pT2).
//                        Nominal of final_v2 (Tanner 12-21, J. Nagle review item B6). Default 0 = makeUnfoldingHists.C.
//   FLOW_SB_HIGH: <rad>  upper edge of the level sideband (default: read_binning, 2.5). Variations COMBSB20 / COMBSB22 (items B1 / B10).
// With neither key set it is makeUnfoldingHists.C, statement for statement.
// makeUnfoldingHists.C: data stage of the unfolding: delta-phi fits, combinatoric subtraction (v22 / v33 linear trends in the
// sub-leading pT with a plateau, keys FLOW_A<n>_TREND_C<class> / _MAX_C<class>), sub-leading efficiency correction, reco histograms.
// The variations of the combinatoric subtraction are config keys (FLOW_LEVEL_SHIFT, FLOW_ERR_SHIFT, FLOW_FIT_*, COMB_NC_*);
// with none of them set the macro makes the nominal.
#ifndef _MAKEUNFOLDINGHISTS_V3_C_
#define _MAKEUNFOLDINGHISTS_V3_C_

#include <iostream>
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <string>
#include <vector>

#include <TCanvas.h>
#include <TFile.h>
#include <TF1.h>
#include <TEnv.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TMath.h>
#include <TTree.h>

#include <dijetana/read_binning.h>


struct jet
{
  int id;
  float pt = 0;
  float eta = 0;
  float phi = 0;
  float emcal = 0;
  int matched = 0;
  float dR = 1;
  int ptbin = -1;

  void print()
  {
    std::cout << "jet " << id << " : " << pt << " ( " << ptbin << " ) " << std::endl;
  }
};


void makeUnfoldingHists_v3(
  const int cone_size = 3, 
  const int centrality_bin = 0,
  const std::string & configfile = "binning_AA.config",  
  const std::string & infile = "/home/tmengel/PPG14/rootfiles/v001_20260720/run2auau_rho_jet.root"
)
{
  const bool ispp = ( centrality_bin < 0 );


  read_binning rb(configfile.c_str());

  std::string system_string = rb.get_system_string(centrality_bin);
  std::cout << "System string: " << system_string << std::endl;

  const double dphicut = rb.get_dphicut();
  const int nbins = rb.get_nbins();

  const float vertex_cut = static_cast<float>( rb.get_vtx_cut() );
  // Per-jet fiducial |eta| acceptance now comes from the jet_accept_eta flag
  // in the input tree rather than a hard cut computed from the cone size.
  const float etacut_bkg = rb.get_eta_cut_bkg();
  const float reco_cut = static_cast<float>( rb.get_reco_pt_min_cut() );

  int zyam_sys = rb.get_zyam_sys();

  double flow_v22_scale = rb.get_flow_sys();
  double flow_v33_scale = rb.get_flow_v33_sys();
  const bool flow_sys = std::fabs(flow_v22_scale - 1.0) > 1e-6 || std::fabs(flow_v33_scale - 1.0) > 1e-6 || std::fabs(rb.get_flow_err_shift()) > 1e-6 || std::fabs(rb.get_flow_level_shift()) > 1e-6 || rb.get_flow_systematic_name() != "COMB";   /* any named combinatoric variation */
  const double flow_err_shift = rb.get_flow_err_shift();
  const double flow_level_shift = rb.get_flow_level_shift();
  // 2026-12-15: scale kappa of the combinatoric level for the correlated soft-pair term (route A, first
  // prototype: one constant per class); unset = 1 = the nominal chain unchanged.
  // COMB_KAPPA_C<class> = one value, or a comma list of kappa per sub-leading bin j = 0, 1, 2, ... (bins beyond the list take the last).
  std::vector<double> comb_kappa_j;
  { const char * kv = std::getenv(("COMB_KAPPA_C" + std::to_string(centrality_bin)).c_str());
    if (kv) { std::string ks(kv); size_t p0 = 0; while (p0 <= ks.size()) { const size_t p1 = ks.find(',', p0); comb_kappa_j.push_back(std::atof(ks.substr(p0, p1 == std::string::npos ? std::string::npos : p1 - p0).c_str())); if (p1 == std::string::npos) break; p0 = p1 + 1; } } }
  auto kappa_of = [&](int jb) { if (comb_kappa_j.empty()) return 1.0; return comb_kappa_j[std::min<size_t>(jb, comb_kappa_j.size() - 1)]; };
  std::cout << "COMB_KAPPA (desk copy):"; for (int jb = 0; jb < 15; ++jb) std::cout << " " << kappa_of(jb); std::cout << std::endl;
  const int flow_norm_mode = rb.get_flow_norm_mode(), flow_fit_v4 = rb.get_flow_fit_v4(), flow_fit_source = rb.get_flow_fit_source();
  
  int prior_sys = rb.get_prior_sys();

  double JES_sys = rb.get_jes_sys();
  double JER_sys = rb.get_jer_sys();
  std::cout << "JES = " << JES_sys << std::endl;
  std::cout << "JER = " << JER_sys << std::endl;

  std::string sys_name = "nominal";
  
  if (prior_sys) sys_name = "PRIOR";
  if (zyam_sys) sys_name = "ZYAM";
  if (flow_sys) sys_name = rb.get_flow_systematic_name();
  if (JER_sys < 0) sys_name = "negJER";
  if (JER_sys > 0) sys_name = "posJER";
  if (JES_sys < 0) sys_name = "negJES";
  if (JES_sys > 0) sys_name = "posJES";
    
  float low_fit = rb.get_flow_fit_low();
  float high_fit = rb.get_flow_fit_high();
  float zyam_integral_low = rb.get_zyam_region_low();
  float zyam_integral_high = rb.get_zyam_region_high();
  TEnv env_v3(configfile.c_str());
  if (env_v3.Defined("FLOW_SB_HIGH"))
  {
    zyam_integral_high = env_v3.GetValue("FLOW_SB_HIGH", (double) zyam_integral_high);
    std::cout << "FLOW_SB_HIGH: level sideband " << zyam_integral_low << " - " << zyam_integral_high << std::endl;
  }
  const bool eff_fine = (env_v3.GetValue("EFF_PER_PAIR", 0) == 1);
  std::cout << "EFF_PER_PAIR: " << (eff_fine ? 1 : 0) << std::endl;
  
  float dphicut_z_low = rb.get_zyam_low();
  float dphicut_z_high = rb.get_zyam_high();

  float nbins_diff = (TMath::Pi() - dphicut)/(TMath::Pi()/32.);
  float nbins_zyam = (zyam_integral_high - zyam_integral_low)/(TMath::Pi()/32.);
 
  float ZYAM_scale = (TMath::Pi() - dphicut)/(dphicut_z_high - dphicut_z_low);

  const int n_centrality_bins = rb.get_number_centrality_bins();  
  float icentrality_bins[n_centrality_bins+1];
  rb.get_centrality_bins(icentrality_bins);
  for (int i = 0; i < n_centrality_bins + 1; i++)
  {
    std::cout << "Centrality bin " << i << ": " << icentrality_bins[i] << std::endl;
  }
  
  float ipt_bins[nbins+1];
  float ixj_bins[nbins+1];

  rb.get_pt_bins(ipt_bins);
  rb.get_xj_bins(ixj_bins);
  for (int i = 0 ; i < nbins + 1; i++)
  {
    std::cout << ipt_bins[i] << " -- " << ixj_bins[i] << std::endl;
  }

  float truth_leading_cut = rb.get_truth_leading_cut();
  float truth_subleading_cut = rb.get_truth_subleading_cut();

  float reco_leading_cut = rb.get_reco_leading_cut();
  float reco_subleading_cut = rb.get_reco_subleading_cut();

  float measure_leading_cut = rb.get_measure_leading_cut();
  float measure_subleading_cut = rb.get_measure_subleading_cut();
    
  int truth_leading_bin = rb.get_truth_leading_bin();
  int truth_subleading_bin = rb.get_truth_subleading_bin();

  int reco_leading_bin = rb.get_reco_leading_bin();
  int reco_subleading_bin = rb.get_reco_subleading_bin();

  int measure_leading_bin = rb.get_measure_leading_bin();
  int measure_subleading_bin = rb.get_measure_subleading_bin();

  float sample_boundary[4] = {0};
  float low_trigger[3] = {0};
  for (int ib = 0; ib < 4; ib++)
  {
    sample_boundary[ib] = rb.get_sample_boundary(ib);
    std::cout <<  sample_boundary[ib] << std::endl;
  }

  int max_reco_bin = rb.get_maximum_reco_bin();
  std::cout << "Max reco: " << max_reco_bin << " - ( " << ipt_bins[max_reco_bin] << ")" << std::endl;
  std::cout << "Truth1: " << truth_leading_cut << std::endl;
  std::cout << "Reco 1: " <<  reco_leading_cut << std::endl;
  std::cout << "Meas 1: " <<  measure_leading_cut << std::endl;
  std::cout << "Truth2: " <<  truth_subleading_cut << std::endl;
  std::cout << "Reco 2: " <<  reco_subleading_cut << std::endl;
  std::cout << "Meas 2: " <<  measure_subleading_cut << std::endl;

  double scale_to_signal[nbins][nbins];
  for (int i = 0; i < nbins; i++)
  {
    for (int j = 0; j < nbins; j++)
    {
      scale_to_signal[i][j] = 1;
    }
  }

  TH1D *h_pt2_prob = nullptr;
  TH1D *h_pt2_prob_fine = nullptr;   // EFF_PER_PAIR
  
  if (!ispp)
  {

    TString probpath = rb.get_code_location() + "/unfolding_hists/probability_hists_AA_r0" + std::to_string(cone_size) + ".root";

    TFile *fprob = new TFile(probpath.Data(),"read");
    if (!fprob || fprob->IsZombie())
    {
      std::cerr << "Missing probability-correction file: " << probpath << std::endl;
      return;
    }
    h_pt2_prob = (TH1D*) fprob->Get(Form("h_pt2_bin_log_correction_%d", centrality_bin));
    if (eff_fine)
    {
      h_pt2_prob_fine = (TH1D*) fprob->Get(Form("h_pt2_bin_correction_%d", centrality_bin));
      if (!h_pt2_prob_fine)
      {
        std::cerr << "EFF_PER_PAIR: missing h_pt2_bin_correction_" << centrality_bin << std::endl;
        return;
      }
      std::cout << "EFF_PER_PAIR: per-pair efficiency from " << h_pt2_prob_fine->GetName() << std::endl;
    }
    if (!h_pt2_prob)
    {
      std::cerr << "Missing correction histogram for centrality bin " << centrality_bin
                << " in " << probpath << std::endl;
      return;
    }

  }

  TFile *f = new TFile(infile.c_str(), "r");
  TTree *t = (TTree*) f->Get("T");
  if (!t)
  {
    std::cerr << "Could not find tree T in " << infile << std::endl;
    return;
  }
  if (cone_size != 3)
  {
    std::cerr << "This input file contains R=0.3 jets only; use cone_size = 3." << std::endl;
    return;
  }
  t->SetBranchStatus("*", 0);
  t->SetBranchStatus("cent", 1);
  t->SetBranchStatus("zvrtx", 1);
  t->SetBranchStatus("sumeT", 1);
  t->SetBranchStatus("jet_pT", 1);
  bool has_jet_comp_pT = (t->GetBranch("jet_comp_pT") != nullptr);
  if ( has_jet_comp_pT ) t->SetBranchStatus("jet_comp_pT", 1);
  else t->SetBranchStatus("jet_unsub_pT", 1);

  t->SetBranchStatus("jet_E", 1);
  t->SetBranchStatus("jet_unsub_E", 1);
  t->SetBranchStatus("jet_eta", 1);
  t->SetBranchStatus("jet_phi", 1);
  const bool has_jet_accept_eta = (t->GetBranch("jet_accept_eta") != nullptr);
  if ( has_jet_accept_eta ) t->SetBranchStatus("jet_accept_eta", 1);
  std::cout << "Has jet_accept_eta branch: " << has_jet_accept_eta << std::endl;
  t->SetCacheSize(256 * 1024 * 1024);
  t->AddBranchToCache("*", kTRUE);
  std::vector<float> *reco_jet_pt = 0;
  std::vector<float> *reco_jet_pt_unsub = 0;
  std::vector<float> *reco_jet_e = 0;
  std::vector<float> *reco_jet_e_unsub = 0;
  std::vector<float> *reco_jet_eta = 0;
  std::vector<float> *reco_jet_phi = 0;
  std::vector<int>   *reco_jet_accept_eta = 0;
  int centrality;
  float mbd_vertex_z;
  float sumeT = 0;
  t->SetBranchAddress("cent", &centrality);
  t->SetBranchAddress("jet_pT", &reco_jet_pt);
  // t->SetBranchAddress("jet_comp_pT", &reco_jet_pt_unsub); // renamed: v004 background-quality discriminant is jet_comp_pT, not jet_unsub_pT
  if ( has_jet_comp_pT ) t->SetBranchAddress("jet_comp_pT", &reco_jet_pt_unsub);
  else t->SetBranchAddress("jet_unsub_pT", &reco_jet_pt_unsub);

  t->SetBranchAddress("jet_E", &reco_jet_e);
  t->SetBranchAddress("jet_unsub_E", &reco_jet_e_unsub);
  t->SetBranchAddress("jet_eta", &reco_jet_eta);
  t->SetBranchAddress("jet_phi", &reco_jet_phi);
  // t->SetBranchAddress("jet_accept_eta", &reco_jet_accept_eta);
  if ( has_jet_accept_eta ) t->SetBranchAddress("jet_accept_eta", &reco_jet_accept_eta);
  t->SetBranchAddress("zvrtx", &mbd_vertex_z);
  t->SetBranchAddress("sumeT", &sumeT);

  // event-level selection (config keys JETVETO, UNTIMEDVETO, BUNCH; read_binning.h)
  const bool apply_jet_veto = rb.get_apply_jet_veto();
  const bool apply_untimed_veto = rb.get_apply_untimed_veto();
  const int bunch_sel = rb.get_bunch_sel();
  int mbd_untimed = 0, bunch_class = 0;
  const bool has_mbd_untimed = (t->GetBranch("mbd_untimed") != nullptr), has_bunch_class = (t->GetBranch("bunch_class") != nullptr);
  if (has_mbd_untimed) { t->SetBranchStatus("mbd_untimed", 1); t->SetBranchAddress("mbd_untimed", &mbd_untimed); }
  if (has_bunch_class) { t->SetBranchStatus("bunch_class", 1); t->SetBranchAddress("bunch_class", &bunch_class); }
  // RUNVETO (2026-11-19): runs dropped in the data stage
  const std::vector<int> run_veto = rb.get_run_veto(); int runnumber = 0;
  if (!run_veto.empty()) { if (!t->GetBranch("runnumber")) { std::cerr << "RUNVETO needs the runnumber branch" << std::endl; return; } t->SetBranchStatus("runnumber", 1); t->SetBranchAddress("runnumber", &runnumber); std::cout << "RUNVETO: dropping " << run_veto.size() << " runs" << std::endl; }
  long n_run_vetoed = 0;
  if ((apply_untimed_veto && !has_mbd_untimed) || (bunch_sel >= 0 && !has_bunch_class)) { std::cerr << "Input tree lacks mbd_untimed / bunch_class needed by UNTIMEDVETO / BUNCH" << std::endl; return; }
  std::cout << "Event selection: per-jet veto " << apply_jet_veto << ", untimed-tube veto " << apply_untimed_veto << ", bunch selection " << bunch_sel << std::endl;

  // This reduced tree has no minbias, gl1_scaled, or mbd_time_zero branches.
  // mbd_time_zero was unused.  The min-bias and GL1-trigger cuts below are
  // therefore treated as already applied when this input format is used.
  std::cout << "Input tree has no minbias or GL1 trigger branch; assuming the input is preselected." << std::endl;

  std::vector<struct jet> myrecojets_inclusive;
  std::vector<struct jet> myrecojets;

  std::vector<std::pair<struct jet, struct jet>> matched_dijets;
  
  int entries = t->GetEntries();
  

  TH1D *h_dphi_exclusive_all = new TH1D("h_dphi_exclusive_all",";#Delta#phi; #frac{1}{N_{lead}}#frac{dN_{pair}}{d#Delta#phi}", 32, 0, TMath::Pi());
  TH1D *h_dphi_eta_exclusive_all = new TH1D("h_dphi_eta_exclusive_all",";#Delta#phi; #frac{1}{N_{lead}}#frac{dN_{pair}}{d#Delta#phi}", 32, 0, TMath::Pi());

  TH1D *h_dphi_inclusive_all = new TH1D("h_dphi_inclusive_all",";#Delta#phi; #frac{1}{N_{lead}}#frac{dN_{pair}}{d#Delta#phi}", 32, 0, TMath::Pi());
  TH1D *h_dphi_eta_inclusive_all = new TH1D("h_dphi_eta_inclusive_all",";#Delta#phi; #frac{1}{N_{lead}}#frac{dN_{pair}}{d#Delta#phi}", 32, 0, TMath::Pi());

  TH1D *h_dphi_exclusive[nbins][nbins];
  TH1D *h_dphi_exclusive_w[nbins][nbins];   // EFF_PER_PAIR: pairs weighted by 1 / efficiency(sub-leading pT)
  TH1D *h_dphi_eta_exclusive[nbins][nbins];

  TH1D *h_dphi_inclusive[nbins][nbins];
  TH1D *h_dphi_eta_inclusive[nbins][nbins];
  
  for (int i = 0; i < nbins; i++)
  {
    for (int j = 0; j < nbins; j++)
    {
      h_dphi_exclusive_w[i][j] = new TH1D(Form("h_dphi_exclusive_w_%d_%d", i, j), ";#Delta#phi;weighted pairs", 32, 0, TMath::Pi()); h_dphi_exclusive_w[i][j]->Sumw2();
      h_dphi_exclusive[i][j] = new TH1D(Form("h_dphi_exclusive_%d_%d", i, j),";#Delta#phi; #frac{1}{N_{lead}}#frac{dN_{pair}}{d#Delta#phi}", 32, 0, TMath::Pi());
      h_dphi_eta_exclusive[i][j] = new TH1D(Form("h_dphi_eta_exclusive_%d_%d", i, j),";#Delta#phi; #frac{1}{N_{lead}}#frac{dN_{pair}}{d#Delta#phi}", 32, 0, TMath::Pi());
      
      h_dphi_inclusive[i][j] = new TH1D(Form("h_dphi_inclusive_%d_%d", i, j),";#Delta#phi; #frac{1}{N_{lead}}#frac{dN_{pair}}{d#Delta#phi}", 32, 0, TMath::Pi());
      h_dphi_eta_inclusive[i][j] = new TH1D(Form("h_dphi_eta_inclusive_%d_%d", i, j),";#Delta#phi; #frac{1}{N_{lead}}#frac{dN_{pair}}{d#Delta#phi}", 32, 0, TMath::Pi());
    }
  }

  TH2D *h_pt1_pt2_signal_zyam_exclusive = new TH2D("h_pt1_pt2_signal_zyam_exclusive",";#it{p}_{T,1}; #it{p}_{T,2};", nbins, ipt_bins, nbins, ipt_bins);
  TH2D *h_pt1_pt2_signal_exclusive = new TH2D("h_pt1_pt2_signal_exclusive",";#it{p}_{T,1}; #it{p}_{T,2};", nbins, ipt_bins, nbins, ipt_bins);
  TH2D *h_pt1_pt2_zyam_exclusive = new TH2D("h_pt1_pt2_zyam_exclusive",";#it{p}_{T,1}; #it{p}_{T,2};", nbins, ipt_bins, nbins, ipt_bins);

  TH2D *h_pt1_pt2_signal_zyam_inclusive = new TH2D("h_pt1_pt2_signal_zyam_inclusive",";#it{p}_{T,1}; #it{p}_{T,2};", nbins, ipt_bins, nbins, ipt_bins);
  TH2D *h_pt1_pt2_signal_inclusive = new TH2D("h_pt1_pt2_signal_inclusive",";#it{p}_{T,1}; #it{p}_{T,2};", nbins, ipt_bins, nbins, ipt_bins);
  TH2D *h_pt1_pt2_zyam_inclusive = new TH2D("h_pt1_pt2_zyam_inclusive",";#it{p}_{T,1}; #it{p}_{T,2};", nbins, ipt_bins, nbins, ipt_bins);

  TH1D *h_mbd_vertex = new TH1D("h_mbd_vertex", ";z_{vtx}; counts", 120, -60, 60);
  TH1D *h_centrality = new TH1D("h_centrality", ";Centrality; counts", 20, 0, 100);
  TH1D *h_sumeT = new TH1D("h_sumeT", ";#Sigma E_{T}; counts", 200, 0, 2000);

  TH1D *h_flat_data_pt1pt2_signal_zyam_exclusive = new TH1D("h_data_flat_pt1pt2_signal_zyam_exclusive",";#it{p}_{T,1, smear} + #it{p}_{T,2, smear}", nbins*nbins, 0, nbins*nbins);
  TH1D *h_flat_data_pt1pt2_signal_exclusive = new TH1D("h_data_flat_pt1pt2_signal_exclusive",";#it{p}_{T,1, smear} + #it{p}_{T,2, smear}", nbins*nbins, 0, nbins*nbins);
  TH1D *h_flat_data_pt1pt2_zyam_exclusive = new TH1D("h_data_flat_pt1pt2_zyam_exclusive",";#it{p}_{T,1, smear} + #it{p}_{T,2, smear}", nbins*nbins, 0, nbins*nbins);

  TH1D *h_flat_data_pt1pt2_signal_zyam_inclusive = new TH1D("h_data_flat_pt1pt2_signal_zyam_inclusive",";#it{p}_{T,1, smear} + #it{p}_{T,2, smear}", nbins*nbins, 0, nbins*nbins);
  TH1D *h_flat_data_pt1pt2_signal_inclusive = new TH1D("h_data_flat_pt1pt2_signal_inclusive",";#it{p}_{T,1, smear} + #it{p}_{T,2, smear}", nbins*nbins, 0, nbins*nbins);
  TH1D *h_flat_data_pt1pt2_zyam_inclusive = new TH1D("h_data_flat_pt1pt2_zyam_inclusive",";#it{p}_{T,1, smear} + #it{p}_{T,2, smear}", nbins*nbins, 0, nbins*nbins);
  
  std::pair<int, float> id_leaders[2];

  TF1 *fcut = new TF1("fcut","[0]+[1]*TMath::Exp(-[2]*x)",0.0,100.0);
  if ( has_jet_accept_eta ) 
  {
    // new verison of file
    fcut -> SetParameters( -2.29, 41.7,0.029 );
    // fcut -> SetParameters( 7.95, 34.3, 0.047 );
  }
  else 
  {
    fcut -> SetParameters( 0, 40.0, 0.035 );
  }
  std::cout << "fcut parameters: " << fcut->GetParameter(0) << ", " << fcut->GetParameter(1) << ", " << fcut->GetParameter(2) << std::endl;

  for (int i = 0; i < entries; i++)
  {
    t->GetEntry( i);

    if (i % int(entries/10) == 0) std::cout << "Event: " << i << " / " << entries << "\r" << std::flush;

    if (fabs(mbd_vertex_z) > vertex_cut) continue;
    if (apply_untimed_veto && mbd_untimed > 0) continue;
    if (bunch_sel == 0 && bunch_class != 0) continue;
    if (bunch_sel == 1 && bunch_class == 0) continue;
    if (!run_veto.empty() && std::find(run_veto.begin(), run_veto.end(), runnumber) != run_veto.end()) { ++n_run_vetoed; continue; }
    if (centrality < icentrality_bins[centrality_bin] || centrality >= icentrality_bins[centrality_bin+1]) continue;
    
    int nrecojets = reco_jet_pt->size();
    
    myrecojets.clear();
    myrecojets_inclusive.clear();
    
    bool found_reco_dijet = false;
    
    id_leaders[0] = std::make_pair(0, 0);
    id_leaders[1] = std::make_pair(0, 0);

    int njet_good = 0;
    int bad_event = 0;
    float cut_value = fcut->Eval(centrality);

    for (int j = 0; j < nrecojets;j++)
	  {
      if (reco_jet_pt->at(j) < reco_cut) continue;
      if (reco_jet_e->at(j) < 0) continue;
      if (reco_jet_e_unsub->at(j) < 0) continue;
      // if (!reco_jet_accept_eta->at(j)) continue;
      bool eta_good = has_jet_accept_eta ? (reco_jet_accept_eta->at(j) == 1)  : (fabs(reco_jet_eta->at(j)) < 0.8f);
      if (!eta_good) continue;

	    float pt_unsub = reco_jet_pt_unsub->at(j) - reco_jet_pt->at(j);

      if (apply_jet_veto && pt_unsub > cut_value)
      {
        bad_event = 1;
        continue;
      }


	    njet_good++;

      if (reco_jet_pt->at(j) > id_leaders[0].second)
      {
        id_leaders[1] = id_leaders[0];
        id_leaders[0] = std::make_pair(j, reco_jet_pt->at(j));
      }
      else if (reco_jet_pt->at(j) > id_leaders[1].second)
      {
        id_leaders[1] = std::make_pair(j, reco_jet_pt->at(j));
      } 	  

      struct jet tempjet;
      tempjet.pt = reco_jet_pt->at(j);
      tempjet.eta = reco_jet_eta->at(j);
      tempjet.phi = reco_jet_phi->at(j);
      tempjet.id = j;
      int pt_reco_bin = nbins;

	    float es = tempjet.pt;

      if (es >= ipt_bins[max_reco_bin] )
      {
        bad_event = 1;
        continue;
      }
	    
      for (int ib = 0; ib < nbins; ib++)
	    {

	      if ( es < ipt_bins[ib+1] && es >= ipt_bins[ib])
        {
          pt_reco_bin = ib;
        }
	    }
      tempjet.ptbin = pt_reco_bin;
      myrecojets_inclusive.push_back(tempjet);
	  
	  }

    if (id_leaders[0].second < reco_leading_cut)
    {
      continue;
    }
    if (bad_event) continue;
    if (njet_good < 2) continue;

    h_centrality->Fill(centrality);
    h_mbd_vertex->Fill(mbd_vertex_z);
    h_sumeT->Fill(sumeT);
    struct jet tempjet1;
    tempjet1.pt = reco_jet_pt->at(id_leaders[0].first);
    tempjet1.eta = reco_jet_eta->at(id_leaders[0].first);
    tempjet1.phi = reco_jet_phi->at(id_leaders[0].first);
    tempjet1.id = id_leaders[0].first;

    int pt_reco_bin1 = nbins;

    float es1 = tempjet1.pt;

    for (int ib = 0; ib < nbins; ib++)
	  {

      if ( es1 < ipt_bins[ib+1] && es1 >= ipt_bins[ib])
      {
        pt_reco_bin1 = ib;
      }
    }
    tempjet1.ptbin = pt_reco_bin1;
    
    myrecojets.push_back(tempjet1);
    struct jet tempjet2;
    tempjet2.pt = reco_jet_pt->at(id_leaders[1].first);
    tempjet2.eta = reco_jet_eta->at(id_leaders[1].first);
    tempjet2.phi = reco_jet_phi->at(id_leaders[1].first);
    tempjet2.id = id_leaders[1].first;;

    int pt_reco_bin2 = nbins;

    float es2 = tempjet2.pt;

    for (int ib = 0; ib < nbins; ib++)
    {

      if ( es2 < ipt_bins[ib+1] && es2 >= ipt_bins[ib])
      {
        pt_reco_bin2 = ib;
      }
    }

    tempjet2.ptbin = pt_reco_bin2;
    
    myrecojets.push_back(tempjet2);

    double dphir = 0;
    double detar = 0;
    auto leading_iter = myrecojets.begin();


    auto subleading_iter = myrecojets.begin() + 1;
    if (subleading_iter != myrecojets.end())
	  {
      detar = fabs(leading_iter->eta - subleading_iter->eta);
      dphir = fabs(leading_iter->phi - subleading_iter->phi);
      if (dphir > TMath::Pi())
      {
        dphir = 2*TMath::Pi() - dphir;
      }

      float pt1_reco_bin = leading_iter->ptbin;;
      float pt2_reco_bin = subleading_iter->ptbin;

      bool fill_good = (leading_iter->pt >= reco_leading_cut && subleading_iter->pt >= reco_subleading_cut);
      bool signal_good = (leading_iter->pt >= reco_leading_cut && subleading_iter->pt >= reco_subleading_cut && dphir >= dphicut);
      bool ZYAM_good = (leading_iter->pt >= reco_leading_cut && subleading_iter->pt >= reco_subleading_cut && dphir >= dphicut_z_low && dphir < dphicut_z_high);

      if (fill_good)
      {
        h_dphi_exclusive_all->Fill(dphir);
        h_dphi_exclusive[leading_iter->ptbin][subleading_iter->ptbin]->Fill(dphir);
        if (eff_fine)
        {
          // per-pair weight 1 / efficiency at the sub-leading pT; above the histogram range the efficiency is 1; a bin without
          // efficiency falls back to the analysis-bin value
          double eff = 1.0;
          const double pt2 = subleading_iter->pt;
          if (pt2 < h_pt2_prob_fine->GetXaxis()->GetXmax())
          {
            eff = h_pt2_prob_fine->GetBinContent(h_pt2_prob_fine->FindBin(pt2));
            if (eff <= 0) eff = h_pt2_prob->GetBinContent(subleading_iter->ptbin + 1);
          }
          if (eff > 0) h_dphi_exclusive_w[leading_iter->ptbin][subleading_iter->ptbin]->Fill(dphir, 1.0 / eff);
        }
        if (detar > etacut_bkg)
        {
          h_dphi_eta_exclusive_all->Fill(dphir);
          h_dphi_eta_exclusive[leading_iter->ptbin][subleading_iter->ptbin]->Fill(dphir);
        }
      }
      if (signal_good)
      {
        h_flat_data_pt1pt2_signal_zyam_exclusive->Fill(leading_iter->ptbin + nbins*subleading_iter->ptbin);
        h_flat_data_pt1pt2_signal_zyam_exclusive->Fill(subleading_iter->ptbin + nbins*leading_iter->ptbin);
        h_pt1_pt2_signal_zyam_exclusive->Fill(leading_iter->pt, subleading_iter->pt);
        h_pt1_pt2_signal_zyam_exclusive->Fill(subleading_iter->pt, leading_iter->pt);
      }

	    if (ZYAM_good)
	    {
	      h_flat_data_pt1pt2_zyam_exclusive->Fill(leading_iter->ptbin + nbins*subleading_iter->ptbin);
	      h_flat_data_pt1pt2_zyam_exclusive->Fill(subleading_iter->ptbin + nbins*leading_iter->ptbin);
	      h_pt1_pt2_zyam_exclusive->Fill(leading_iter->pt, subleading_iter->pt);
	      h_pt1_pt2_zyam_exclusive->Fill(subleading_iter->pt, leading_iter->pt);
	    }
	  }
      
    for (auto sub_iter :  myrecojets_inclusive)
	  {
      if (sub_iter.id == leading_iter->id) continue;

      detar = fabs(leading_iter->eta - sub_iter.eta);
      dphir = fabs(leading_iter->phi - sub_iter.phi);
      if (dphir > TMath::Pi())
      {
        dphir = 2*TMath::Pi() - dphir;
      }
      
      bool fill_good = (leading_iter->pt >= reco_leading_cut && sub_iter.pt >= reco_subleading_cut);
      bool signal_good = (leading_iter->pt >= reco_leading_cut && sub_iter.pt >= reco_subleading_cut && dphir >= dphicut);
      bool ZYAM_good = (leading_iter->pt >= reco_leading_cut && sub_iter.pt >= reco_subleading_cut && dphir >= dphicut_z_low && dphir < dphicut_z_high);

      if (fill_good)
      {
        h_dphi_inclusive_all->Fill(dphir);
        h_dphi_inclusive[leading_iter->ptbin][sub_iter.ptbin]->Fill(dphir);
        if (detar > etacut_bkg)
        {
          h_dphi_eta_inclusive_all->Fill(dphir);
          h_dphi_eta_inclusive[leading_iter->ptbin][sub_iter.ptbin]->Fill(dphir);
        }
      }
      if (signal_good)
      {
        h_flat_data_pt1pt2_signal_zyam_inclusive->Fill(leading_iter->ptbin + nbins*sub_iter.ptbin);
        h_flat_data_pt1pt2_signal_zyam_inclusive->Fill(sub_iter.ptbin + nbins*leading_iter->ptbin);
        h_pt1_pt2_signal_zyam_inclusive->Fill(leading_iter->pt, sub_iter.pt);
        h_pt1_pt2_signal_zyam_inclusive->Fill(sub_iter.pt, leading_iter->pt);
      }

      if (ZYAM_good)
      {
        h_flat_data_pt1pt2_zyam_inclusive->Fill(leading_iter->ptbin + nbins*sub_iter.ptbin);
        h_flat_data_pt1pt2_zyam_inclusive->Fill(sub_iter.ptbin + nbins*leading_iter->ptbin);
        h_pt1_pt2_zyam_inclusive->Fill(leading_iter->pt, sub_iter.pt);
        h_pt1_pt2_zyam_inclusive->Fill(sub_iter.pt, leading_iter->pt);
      }
	  }
	  
  } // end of event loop


  // Variations COMBPT2Up / COMBPT2Dn (cross check): the per-pT2 non-closure of the combinatoric subtraction (reco closure on
  // embedded PYTHIA; values in configs/unfolding/comb_nonclosure.txt). Config keys
  //   COMB_NC_SIGN: +1 | -1                      SUBTRACTED SIGNAL x (1 + sign * delta), i.e. the background changes by -sign * delta * signal (S/MM of the closure is a signal ratio)
  //   COMB_NC_C<class>_W<w>: d0:d1:...:d11       delta per sub-leading bin j (0..11); w = 0: leading bin 7 (25-30 GeV), 1: bins 8-9, 2: bins >= 10
  // delta = max(|1 - S/MM|, error) of the closure (slides/comb_closure_embed_20261213/plots/persample/comb_persample_scaled.txt), 0 where absent.
  // sign +1: signal up (the direction of the closure: S/MM < 1 is over-subtraction), -1: signal down. The background is kept in [0, window].
  // Leading bins < 7 (below the closure windows) get no change. Without the keys nothing changes.
  double nc_sign = 0; std::vector<double> nc_delta[3];
  { TEnv env_n(configfile.c_str()); nc_sign = env_n.GetValue("COMB_NC_SIGN", 0.0);
    for (int w = 0; w < 3; w++)
    {
      const std::string v = env_n.GetValue(Form("COMB_NC_C%d_W%d", centrality_bin, w), "");
      size_t pos = 0; while (pos < v.size()) { size_t q = v.find(':', pos); if (q == std::string::npos) q = v.size(); nc_delta[w].push_back(atof(v.substr(pos, q - pos).c_str())); pos = q + 1; }
    }
    // cppcheck-suppress uninitvar ; the vectors are default constructed
    std::cout << "COMB_NC: sign " << nc_sign << ", deltas " << nc_delta[0].size() << " " << nc_delta[1].size() << " " << nc_delta[2].size() << std::endl; }
  auto nc_bkg = [&](int i, int j, float bkg, float window) -> float
  {
    if (nc_sign == 0 || i < 7) return bkg;
    const int w = (i == 7) ? 0 : (i <= 9 ? 1 : 2);
    if (j < 0 || j >= (int) nc_delta[w].size() || nc_delta[w][j] <= 0) return bkg;
    const double sig = std::max(0.0, (double) window - (double) bkg);
    const double nb = std::min((double) window, std::max(0.0, (double) window - sig * (1.0 + nc_sign * nc_delta[w][j])));
    std::cout << "COMB_NC bin " << i << "," << j << ": background " << bkg << " -> " << nb << " of " << window << " (delta " << nc_delta[w][j] << ")" << std::endl; return (float) nb;
  };
  TF1 *ffit = new TF1("ffit", "[0] * ( 1 + 2 * [1] * cos(2.0 * x) + 2 * [2] * cos(3.0 * x) + 2 * [3] * cos(4.0 * x))", low_fit, high_fit);
  ffit->FixParameter(3, 0);   // fourth harmonic only with FLOW_FIT_V4: 1

  TF1 *fits_ex[nbins][nbins];
  TF1 *fits_in[nbins][nbins];

  ffit->SetParLimits(0, 0, 10000);
  ffit->SetParLimits(1, 0, 0.5);
  ffit->SetParLimits(2, 0, 0.5);
  // 2026-12-01 (a3 study, meeting of Nov 30): FLOW_A3_CAP = upper limit of the cos 3 coefficient in the per-bin fit (default 0.5, the
  // historical limit); FLOW_A3_TREND_C<class>: "p0:p1" fixes a3 = p0 + p1 x (center of the sub-leading bin in GeV) in every fitted bin of
  // that class (trend of the 25-30 GeV leading bin, plotting/campaign/layer_f84d/dphi_deta/a3_trend.txt).
  double a2_p0 = 0, a2_p1 = 0, a2_c00 = 0, a2_c01 = 0, a2_c11 = 0; bool a2_trend_on = false;
  double a2_max = 1e9, a3_max = 1e9;   // plateau of the trends (FLOW_A*_TREND_MAX_C<class>)
  double a3_cap = 0.5, a3_p0 = 0, a3_p1 = 0; bool a3_trend_on = false; double a3_c00 = 0, a3_c01 = 0, a3_c11 = 0;   // 2026-12-01: covariance of the trend (FLOW_A3_TREND_COV_C<class> "v00:v01:v11"), used as the a3 error in the harmonic variations
  { TEnv env_a(configfile.c_str()); a3_cap = env_a.GetValue("FLOW_A3_CAP", 0.5); const std::string tr = env_a.GetValue(Form("FLOW_A3_TREND_C%d", centrality_bin), "");
    if (!tr.empty() && sscanf(tr.c_str(), "%lf:%lf", &a3_p0, &a3_p1) == 2) a3_trend_on = true;
    { const std::string cv = env_a.GetValue(Form("FLOW_A3_TREND_COV_C%d", centrality_bin), ""); if (!cv.empty()) sscanf(cv.c_str(), "%lf:%lf:%lf", &a3_c00, &a3_c01, &a3_c11); }
    // 2026-12-02 (test, this copy directory only): FLOW_A2_TREND_C<class> "q0:q1" fixes v22 = q0 + q1 x (center of the sub-leading bin) in every fitted bin
    { const std::string tr2 = env_a.GetValue(Form("FLOW_A2_TREND_C%d", centrality_bin), ""); if (!tr2.empty() && sscanf(tr2.c_str(), "%lf:%lf", &a2_p0, &a2_p1) == 2) a2_trend_on = true; { const std::string cv2 = env_a.GetValue(Form("FLOW_A2_TREND_COV_C%d", centrality_bin), ""); if (!cv2.empty()) sscanf(cv2.c_str(), "%lf:%lf:%lf", &a2_c00, &a2_c01, &a2_c11); } std::cout << "a2 of the per-bin fit: " << (a2_trend_on ? Form("fixed to %.4f + %.5f x pT2", a2_p0, a2_p1) : "free") << std::endl; }
    // FLOW_A2_TREND_MAX_C<class> / FLOW_A3_TREND_MAX_C<class> [GeV] hold the trend and its error (FLOW_ERR_SHIFT) at
    // min(p_T,2 centre, max). Key absent = no plateau.
    a2_max = env_a.GetValue(Form("FLOW_A2_TREND_MAX_C%d", centrality_bin), 1e9); a3_max = env_a.GetValue(Form("FLOW_A3_TREND_MAX_C%d", centrality_bin), 1e9);
    if (a2_max < 1e9 || a3_max < 1e9) std::cout << "trend plateau: v22 above " << a2_max << " GeV, v33 above " << a3_max << " GeV" << std::endl;
    std::cout << "a3 of the per-bin fit: cap " << a3_cap << (a3_trend_on ? Form(", fixed to %.4f + %.5f x pT2", a3_p0, a3_p1) : ", free") << std::endl; }
  // iterate through leading bins
  for (int i = 0; i < nbins; i++)
  {
    // iterate through subleading bins
    for (int j = 0; j <= i; j++)
	  {
      std::cout << " ---------- " << i << " - " << j << " -----------" << std::endl;
      
      int nbins_over = h_dphi_eta_inclusive[i][j]->FindBin(high_fit) - h_dphi_eta_inclusive[i][j]->FindBin(low_fit);
      int ncounts = h_dphi_eta_inclusive[i][j]->Integral(h_dphi_eta_inclusive[i][j]->FindBin(low_fit), h_dphi_eta_inclusive[i][j]->FindBin(high_fit));

      // if below this count - use linear fit of fit region
      std::cout << ncounts << std::endl;	  
      if (ncounts < nbins_over)
      {
        ffit->SetParameters(0, 0, 0);
        ffit->FixParameter(1, 0);
        ffit->FixParameter(2, 0);
        ffit->FixParameter(3, 0);
      }
      else
      {
        ffit->ReleaseParameter(1);
        ffit->ReleaseParameter(2);
        ffit->ReleaseParameter(0);
        ffit->SetParLimits(0, 0, 10000);
        ffit->SetParLimits(1, 0, 0.5);
        ffit->SetParLimits(2, 0, a3_cap);
        ffit->SetParameters(0, 0, 0);
        if (a3_trend_on) { const double ptc = std::min(0.5 * (ipt_bins[j] + ipt_bins[j+1]), a3_max); const double a3t = std::min(0.5, std::max(0.0, a3_p0 + a3_p1 * ptc)); ffit->FixParameter(2, a3t); std::cout << "FLOW_A3_TREND bin " << i << "," << j << ": a3 fixed to " << a3t << std::endl; }
        if (a2_trend_on) { const double ptc = std::min(0.5 * (ipt_bins[j] + ipt_bins[j+1]), a2_max); const double a2t = std::min(0.5, std::max(0.0, a2_p0 + a2_p1 * ptc)); ffit->FixParameter(1, a2t); std::cout << "FLOW_A2_TREND bin " << i << "," << j << ": a2 fixed to " << a2t << std::endl; }
        if (flow_fit_v4) { ffit->ReleaseParameter(3); ffit->SetParLimits(3, -0.5, 0.5); ffit->SetParameter(3, 0); }
        else ffit->FixParameter(3, 0);
      }


	    if (flow_fit_source == 1) { ffit->SetRange(zyam_integral_low, zyam_integral_high); h_dphi_exclusive[i][j]->Fit("ffit", "0RlQ"); }   // shape from the exclusive sideband itself
	    else { ffit->SetRange(low_fit, high_fit); h_dphi_eta_inclusive[i][j]->Fit("ffit", "0RlQ"); }
      if (flow_sys)
      {
        std::cout << sys_name << " flow systematic: scaling fitted (v22,v33) from ("
                  << ffit->GetParameter(1) << "," << ffit->GetParameter(2) << ") to ("
                  << flow_v22_scale * ffit->GetParameter(1) << ","
                  << flow_v33_scale * ffit->GetParameter(2) << ")"
                  << " for bin " << i << "," << j << std::endl;
        ffit->SetParameter(1, flow_v22_scale * ffit->GetParameter(1));
        ffit->SetParameter(2, flow_v33_scale * ffit->GetParameter(2));
      }
      if (std::fabs(flow_err_shift) > 1e-6)
      {
        // harmonics moved by their fit errors, in the direction that changes the away side the most (v22 up with v33 down)
        const double v22 = ffit->GetParameter(1), v33 = ffit->GetParameter(2); double e22 = ffit->GetParError(1), e33 = ffit->GetParError(2);
        if (a2_trend_on) { const double ptc = std::min(0.5 * (ipt_bins[j] + ipt_bins[j+1]), a2_max); e22 = std::sqrt(std::max(0.0, a2_c00 + 2 * ptc * a2_c01 + ptc * ptc * a2_c11)); }   // v22 fixed to its trend: error of the trend
        if (a3_trend_on) { const double ptc = std::min(0.5 * (ipt_bins[j] + ipt_bins[j+1]), a3_max); e33 = std::sqrt(std::max(0.0, a3_c00 + 2 * ptc * a3_c01 + ptc * ptc * a3_c11)); }   // a3 fixed to the trend: its error is the error of the trend at this pT2
        std::cout << sys_name << " flow fit-error shift: (v22,v33) = (" << v22 << " +- " << e22 << ", " << v33 << " +- " << e33 << ") for bin " << i << "," << j << std::endl;
        // FLOW_ERR_WHICH (2026-11-19): 0 = both (v22 up, v33 down), 2 = v22 only, 3 = v33 only (the harmonics varied one at a time)
        const int err_which = rb.get_flow_err_which();
        if (err_which != 3) ffit->SetParameter(1, std::min(0.5, std::max(0.0, v22 + flow_err_shift * e22)));
        if (err_which == 0) ffit->SetParameter(2, std::min(0.5, std::max(0.0, v33 - flow_err_shift * e33)));
        if (err_which == 3) ffit->SetParameter(2, std::min(0.5, std::max(0.0, v33 + flow_err_shift * e33)));
      }

      fits_ex[i][j] = (TF1*) ffit->Clone();
      fits_ex[i][j]->SetName(Form("ffit_ex_%d_%d", i, j));

      fits_ex[i][j]->SetParameters(ffit->GetParameter(0),ffit->GetParameter(1),ffit->GetParameter(2));

      // get first and second bin
      
      int first_bin = h_dphi_exclusive[i][j]->FindBin(zyam_integral_low);
      int second_bin = h_dphi_exclusive[i][j]->FindBin(zyam_integral_high);
      
      float bin_diff = second_bin - first_bin + 1;  // Integral(first,second) includes both endpoints: it sums (second-first+1) bins
      
      //calculate the difference and scale up the histogram
      float dphi_zyam_integral = h_dphi_exclusive[i][j]->Integral(first_bin, second_bin)/bin_diff;
      float dphi_flow_integral = ffit->Integral(zyam_integral_low, zyam_integral_high)/(zyam_integral_high -  zyam_integral_low);
      
      float par1 = ffit->GetParameter(0);
      
      float integral_diff = dphi_zyam_integral - dphi_flow_integral;

      if (flow_norm_mode == 1 && dphi_flow_integral > 0) par1 *= dphi_zyam_integral / dphi_flow_integral;   // level scaled to the sideband
      else par1 += integral_diff;
      if (std::fabs(flow_level_shift) > 1e-6 && dphi_zyam_integral * bin_diff > 0) par1 *= (1.0 + flow_level_shift / std::sqrt(dphi_zyam_integral * bin_diff));   // level by the sideband statistical error
      par1 *= kappa_of(j);   // 12-15: correlated soft-pair term as a scale of the level, env COMB_KAPPA_C<class>; 1 = nominal

      fits_ex[i][j]->SetParameter(0,par1);
      fits_ex[i][j]->SetRange(0, TMath::Pi());

      // now get the signal
          
      first_bin = h_dphi_exclusive[i][j]->FindBin(dphicut);
      second_bin = -1;
      
      float flow_signal = nbins_diff*fits_ex[i][j]->Integral(dphicut, TMath::Pi())/(TMath::Pi() - dphicut);
      float dphi_signal_integral = h_dphi_exclusive[i][j]->Integral(first_bin, second_bin);
      flow_signal = nc_bkg(i, j, flow_signal, dphi_signal_integral);
      
      float signal_from_fit = dphi_signal_integral - flow_signal;
      if (signal_from_fit < 0) signal_from_fit = 0;

      int sbin = std::min(i, j);
      signal_from_fit /= h_pt2_prob->GetBinContent(sbin + 1);
      float nerr = sqrt(dphi_signal_integral)/h_pt2_prob->GetBinContent(sbin + 1);
      if (eff_fine)
      {
        // weighted window minus the background with the mean weight of the sideband pairs
        const int sb1 = h_dphi_exclusive[i][j]->FindBin(zyam_integral_low), sb2 = h_dphi_exclusive[i][j]->FindBin(zyam_integral_high);
        const double n_sb = h_dphi_exclusive[i][j]->Integral(sb1, sb2);
        const double w_sb = h_dphi_exclusive_w[i][j]->Integral(sb1, sb2);
        double w_err = 0;
        const double w_win = h_dphi_exclusive_w[i][j]->IntegralAndError(first_bin, h_dphi_exclusive_w[i][j]->GetNbinsX(), w_err);
        const double mean_w = (n_sb > 0) ? w_sb / n_sb : 1.0 / h_pt2_prob->GetBinContent(sbin + 1);
        const double sig_fine = std::max(0.0, w_win - flow_signal * mean_w);
        std::cout << "EFF_PER_PAIR bin " << i << "," << j << ": signal " << signal_from_fit << " -> " << sig_fine
                  << " (window " << dphi_signal_integral << ", weighted " << w_win << ", background " << flow_signal << " x " << mean_w << ")" << std::endl;
        signal_from_fit = sig_fine;
        nerr = w_err;
      }

      // Symmetrization convention. An off-diagonal pair is stored in BOTH mirror
      // bins (i,j) and (j,i); a diagonal pair (i == j) has only the one bin, and
      // setting it twice is idempotent. unfoldData_noempty_AA.cxx applies a single
      // Scale(.5) to the whole histogram, which correctly splits an off-diagonal
      // pair into s/2 + s/2 but would leave a diagonal pair at s/2 instead of s.
      // The response (createResponse_exclusive_v2_AA.cxx) *fills* both mirrors, so
      // a diagonal pair is entered twice and survives its own Scale(.5) at full
      // weight w. Store the diagonal at 2s here so the data matches the response;
      // the zyam path below gets this for free because it fills instead of sets.
      const float diag_w = (i == j) ? 2.0f : 1.0f;

      int gbin1 = h_pt1_pt2_signal_exclusive->GetBin(i+1, j+1);
      int gbin2 = h_pt1_pt2_signal_exclusive->GetBin(j+1, i+1);
      h_pt1_pt2_signal_exclusive->SetBinContent(gbin1, diag_w*signal_from_fit);
      h_pt1_pt2_signal_exclusive->SetBinError(gbin1, diag_w*nerr);
      h_pt1_pt2_signal_exclusive->SetBinContent(gbin2, diag_w*signal_from_fit);
      h_pt1_pt2_signal_exclusive->SetBinError(gbin2, diag_w*nerr);
	  
      int ggbin1 = 1 + i + nbins*j;
      int ggbin2 = 1 + j + nbins*i;
      h_flat_data_pt1pt2_signal_exclusive->SetBinContent(ggbin1, diag_w*signal_from_fit);
      h_flat_data_pt1pt2_signal_exclusive->SetBinContent(ggbin2, diag_w*signal_from_fit);
      h_flat_data_pt1pt2_signal_exclusive->SetBinError(ggbin1, diag_w*nerr);
      h_flat_data_pt1pt2_signal_exclusive->SetBinError(ggbin2, diag_w*nerr);
      
      // now inclusive
      fits_in[i][j] = (TF1*) ffit->Clone();
      fits_in[i][j]->SetName(Form("ffit_ex_%d_%d", i, j));

      fits_in[i][j]->SetParameters(ffit->GetParameter(0), ffit->GetParameter(1), ffit->GetParameter(2));

      // get first and second bin
      
      first_bin = h_dphi_inclusive[i][j]->FindBin(zyam_integral_low);
      second_bin = h_dphi_inclusive[i][j]->FindBin(zyam_integral_high);
      
      bin_diff = second_bin - first_bin + 1;  // Integral(first,second) includes both endpoints: it sums (second-first+1) bins
      
      //calculate the difference and scale up the histogram
      dphi_zyam_integral = h_dphi_inclusive[i][j]->Integral(first_bin, second_bin)/bin_diff;
      dphi_flow_integral = ffit->Integral(zyam_integral_low, zyam_integral_high)/(zyam_integral_high -  zyam_integral_low);
      
      par1 = ffit->GetParameter(0);
      
      integral_diff = dphi_zyam_integral - dphi_flow_integral;
      
      if (flow_norm_mode == 1 && dphi_flow_integral > 0) par1 *= dphi_zyam_integral / dphi_flow_integral;   // level scaled to the sideband
      else par1 += integral_diff;
      if (std::fabs(flow_level_shift) > 1e-6 && dphi_zyam_integral * bin_diff > 0) par1 *= (1.0 + flow_level_shift / std::sqrt(dphi_zyam_integral * bin_diff));   // level by the sideband statistical error
      par1 *= kappa_of(j);   // as for the exclusive fit
      
      fits_in[i][j]->SetParameter(0,par1);
      fits_in[i][j]->SetRange(0, TMath::Pi());
      
      // now get the signal
      
      first_bin = h_dphi_inclusive[i][j]->FindBin(dphicut);
      second_bin = -1;
      
      flow_signal = nbins_diff*fits_in[i][j]->Integral(dphicut, TMath::Pi())/(TMath::Pi() - dphicut);
      dphi_signal_integral = h_dphi_inclusive[i][j]->Integral(first_bin, second_bin);
      flow_signal = nc_bkg(i, j, flow_signal, dphi_signal_integral);
      
      signal_from_fit = dphi_signal_integral - flow_signal;
      if (signal_from_fit < 0) signal_from_fit = 0;

      nerr = sqrt(dphi_signal_integral);

      h_pt1_pt2_signal_inclusive->SetBinContent(gbin1, diag_w*signal_from_fit);
      h_pt1_pt2_signal_inclusive->SetBinError(gbin1, diag_w*nerr);
      h_pt1_pt2_signal_inclusive->SetBinContent(gbin2, diag_w*signal_from_fit);
      h_pt1_pt2_signal_inclusive->SetBinError(gbin2, diag_w*nerr);
      
      h_flat_data_pt1pt2_signal_inclusive->SetBinContent(ggbin1, diag_w*signal_from_fit);
      h_flat_data_pt1pt2_signal_inclusive->SetBinContent(ggbin2, diag_w*signal_from_fit);
      h_flat_data_pt1pt2_signal_inclusive->SetBinError(ggbin1, diag_w*nerr);
      h_flat_data_pt1pt2_signal_inclusive->SetBinError(ggbin2, diag_w*nerr);
	  
	  }
  } // end of leading/subleading bin loop
  
  std::cout << "subtracting_zyam" << std::endl;  
  // now the regular signal is done, not to just subtract the zyam
  h_pt1_pt2_signal_zyam_exclusive->Add(h_pt1_pt2_zyam_exclusive, -1);
  h_pt1_pt2_signal_zyam_inclusive->Add(h_pt1_pt2_zyam_inclusive, -1);
  h_flat_data_pt1pt2_signal_zyam_exclusive->Add(h_flat_data_pt1pt2_zyam_exclusive, -1);
  h_flat_data_pt1pt2_signal_zyam_inclusive->Add(h_flat_data_pt1pt2_zyam_inclusive, -1);

  int nbins_1 = h_flat_data_pt1pt2_signal_zyam_exclusive->GetXaxis()->GetNbins();
  int nbins_2 = h_pt1_pt2_signal_zyam_exclusive->GetXaxis()->GetNbins();
  std::cout << "checking_zyam" << std::endl;  
  for (int ix = 0; ix < nbins; ix++)
  {
    for (int iy = 0; iy < nbins; iy++)
	  {
      int gbin = 1 + ix + nbins*iy;

      if (h_flat_data_pt1pt2_signal_zyam_exclusive->GetBinContent(gbin) < 0)
      {
        h_flat_data_pt1pt2_signal_zyam_exclusive->SetBinContent(gbin, 0);
        h_flat_data_pt1pt2_signal_zyam_exclusive->SetBinError(gbin, 0);
      }
      if (h_flat_data_pt1pt2_signal_zyam_inclusive->GetBinContent(gbin) < 0)
      {
        h_flat_data_pt1pt2_signal_zyam_inclusive->SetBinContent(gbin, 0);
        h_flat_data_pt1pt2_signal_zyam_inclusive->SetBinError(gbin, 0);
      }
      int sbin = std::min(ix, iy);
      float nen = h_flat_data_pt1pt2_signal_zyam_exclusive->GetBinContent(gbin);
      float nerr = h_flat_data_pt1pt2_signal_zyam_exclusive->GetBinError(gbin);

      nen /= h_pt2_prob->GetBinContent(sbin + 1);
      nerr /= h_pt2_prob->GetBinContent(sbin + 1);
        
      h_flat_data_pt1pt2_signal_zyam_exclusive->SetBinContent(gbin, nen);
      h_flat_data_pt1pt2_signal_zyam_exclusive->SetBinError(gbin, nerr);
	  }
  } // end of loop over bins
 
  std::cout << "checking_zyam" << std::endl;  
  for (int ix = 0 ; ix < nbins_2; ix++)
  {
    for (int iy = 0 ; iy < nbins_2; iy++)
	  {

      int gbin = h_pt1_pt2_signal_zyam_exclusive->GetBin(ix+1, iy+1);
      if (h_pt1_pt2_signal_zyam_exclusive->GetBinContent(gbin) < 0)
        {
          h_pt1_pt2_signal_zyam_exclusive->SetBinContent(gbin, 0);
          h_pt1_pt2_signal_zyam_exclusive->SetBinError(gbin, 0);
        }
      if (h_pt1_pt2_signal_zyam_inclusive->GetBinContent(gbin) < 0)
        {
          h_pt1_pt2_signal_zyam_inclusive->SetBinContent(gbin, 0);
          h_pt1_pt2_signal_zyam_inclusive->SetBinError(gbin, 0);
        }
      int sbin = std::min(ix, iy);
      float nen = h_pt1_pt2_signal_zyam_exclusive->GetBinContent(gbin);
      float nerr = h_pt1_pt2_signal_zyam_exclusive->GetBinError(gbin);

      nen /= h_pt2_prob->GetBinContent(sbin + 1);
      nerr /= h_pt2_prob->GetBinContent(sbin + 1);

      h_pt1_pt2_signal_zyam_exclusive->SetBinContent(gbin, nen);
      h_pt1_pt2_signal_zyam_exclusive->SetBinError(gbin, nerr);

    }
  } // end of loop over bins

  std::cout << "writing" << std::endl;
  TString unfoldpath = rb.get_code_location() + "/unfolding_hists/unfolding_hists_preload_" + system_string + "_r0" + std::to_string(cone_size);

  unfoldpath += "_" + sys_name;
  unfoldpath += ".root";

  TFile *fout = new TFile(unfoldpath.Data(), "recreate");
  // 12-15: env CENT_SIGNAL_FILE replaces the written h_centrality (events with a leading jet >= the reco
  // cut, any dphi: mostly combinatoric) by the signal-like centrality distribution h_cent_signal_c<class> (window minus kappa x flow
  // estimate, 5 % bins), which getCentralityReweighting.C then divides by the response's pair centrality.
  if (std::getenv("CENT_SIGNAL_FILE"))
  {
    TFile * fcs = TFile::Open(std::getenv("CENT_SIGNAL_FILE"));
    TH1D * hcs = fcs ? (TH1D *) fcs->Get(Form("h_cent_signal_c%d", centrality_bin)) : nullptr;
    if (!hcs || hcs->GetNbinsX() != h_centrality->GetNbinsX()) { std::cout << "ERROR: CENT_SIGNAL_FILE without h_cent_signal_c" << centrality_bin << std::endl; return; }
    for (int b = 0; b <= h_centrality->GetNbinsX() + 1; ++b) { h_centrality->SetBinContent(b, hcs->GetBinContent(b)); h_centrality->SetBinError(b, hcs->GetBinError(b)); }
    std::cout << "CENT_SIGNAL (desk copy): h_centrality replaced from " << std::getenv("CENT_SIGNAL_FILE") << std::endl;
    fout->cd();
  }
  // 12-16: env SUMET_SIGNAL_FILE (+ SUMET_SIGNAL_HIST, a name pattern with %d for the class, default
  // h_sumeT_signal_c%d) replaces the written h_sumeT (events with a leading jet, mostly combinatoric) by the signal-like dijet sum E_T of the
  // class (response_weights_20261216/data_targets_signal_v1.root, l21_response_targets_v1.C): the target of the response's sum-E_T weight.
  if (std::getenv("SUMET_SIGNAL_FILE"))
  {
    const char * pat = std::getenv("SUMET_SIGNAL_HIST") ? std::getenv("SUMET_SIGNAL_HIST") : "h_sumeT_signal_c%d";
    TFile * fss = TFile::Open(std::getenv("SUMET_SIGNAL_FILE"));
    TH1D * hss = fss ? (TH1D *) fss->Get(Form(pat, centrality_bin)) : nullptr;
    if (!hss || hss->GetNbinsX() != h_sumeT->GetNbinsX()) { std::cout << "ERROR: SUMET_SIGNAL_FILE without " << Form(pat, centrality_bin) << std::endl; return; }
    for (int b = 0; b <= h_sumeT->GetNbinsX() + 1; ++b) { h_sumeT->SetBinContent(b, std::max(0.0, hss->GetBinContent(b))); h_sumeT->SetBinError(b, hss->GetBinError(b)); }
    std::cout << "SUMET_SIGNAL (desk copy): h_sumeT replaced from " << std::getenv("SUMET_SIGNAL_FILE") << " " << Form(pat, centrality_bin) << std::endl;
    fout->cd();
  }
  h_centrality->Write();
  h_mbd_vertex->Write();
  h_sumeT->Write();
  h_flat_data_pt1pt2_signal_zyam_exclusive->Write();
  h_flat_data_pt1pt2_signal_exclusive->Write();
  h_flat_data_pt1pt2_zyam_exclusive->Write();
  h_pt1_pt2_signal_zyam_exclusive->Write();
  h_pt1_pt2_signal_exclusive->Write();
  h_pt1_pt2_zyam_exclusive->Write();
  h_flat_data_pt1pt2_signal_zyam_inclusive->Write();
  h_flat_data_pt1pt2_signal_inclusive->Write();
  h_flat_data_pt1pt2_zyam_inclusive->Write();
  h_pt1_pt2_signal_zyam_inclusive->Write();
  h_pt1_pt2_signal_inclusive->Write();
  h_pt1_pt2_zyam_inclusive->Write();
  for (int i = 0; i < nbins; i++)
  {
    for (int j = 0; j < nbins; j++)
	  {

      h_dphi_exclusive[i][j]->Write();
      h_dphi_eta_exclusive[i][j]->Write();	  
      h_dphi_inclusive[i][j]->Write();
      h_dphi_eta_inclusive[i][j]->Write();
    }
  } // end of loop over bins
  
  fout->Close();
  
}

#endif
