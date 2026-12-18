#ifndef FUN4ALL_DIJETTREE_MDC2_C
#define FUN4ALL_DIJETTREE_MDC2_C

// Analysis tree of one MDC2 segment (PYTHIA jet10 / jet20 / jet30 in HIJING run 31) read directly from the central DSTs
// (DST_CALO_CLUSTER, DST_GLOBAL, DST_MBD_EPD, DST_TRUTH_JET; located by FROG from the bare names, as pass 2 did).
// The central TOWERINFO_CALIB_* carry the calibration of the central production and are used as they are (no re-calibration).
// The HIJING-only towers of the pass-1 tree (TOWERINFO_CALIB_HIJ_CEMC) were made without CEMC_MC_RECALIB: that payload
// is applied to them here (CaloTowerCalib, calibration only) so that total and HIJING-only towers stay on one scale.
// Environment: setup.sh. Jet chain, jet energy scales and tree maker as Fun4All_DijetTree_Embed.C; what differs, because the
// DST has calibrated towers but no centrality and no event plane:
//   HijingTowerLoader (HIJING-only towers of the pass-1 tree, matched by evtsequence) -> HijingTowerScale in place;
//   MinimumBiasClassifier and CentralityReco with the simulated scales ($SIM_CENTRALITY_DIR), as in
//   Fun4All_Dijets_Sim_jstg03_scale.C (no minimum-bias cut here: is_minbias is in the tree);
//   SimEpdGeom + EventPlaneReco on TOWERINFO_CALIB_EPD, as in the embedding production.
// The truth jets in the tree are those of the DST (eta and K0 missing in jet20 / jet30): mdc2_truth.C + embed_skim.C replace them.
//
//   root -l -b -q 'Fun4All_DijetTree_MDC2.C(0, 30, 100, "CALO_TREE_noNoise_hijing31_pass1-00100.root", "tree.root", "knee.txt", "smap.root", "ue.root")'

#include <GlobalVariables.C>

#include <HIJetReco.C>

#include <caloreco/CaloTowerCalib.h>

#include <calotrigger/MinimumBiasClassifier.h>

#include <centrality/CentralityReco.h>

#include <embedana/HijingTowerLoader.h>
#include <embedana/SimEpdGeom.h>

#include <eventplaneinfo/EventPlaneReco.h>

#include <ffamodules/CDBInterface.h>
#include <ffamodules/FlagHandler.h>

#include <fun4all/Fun4AllDstInputManager.h>
#include <fun4all/Fun4AllReturnCodes.h>
#include <fun4all/Fun4AllRunNodeInputManager.h>
#include <fun4all/Fun4AllServer.h>

#include <globalvertex/GlobalVertex.h>

#include <jetbackground/DetermineTowerRho.h>
#include <jetbackground/SubtractTowers.h>
#include <jetbackground/TowerRhoToBackground.h>

#include <jetbase/JetCalib.h>
#include <jetbase/JetReco.h>
#include <jetbase/TowerJetInput.h>

#include <myana/AnaTreev3.h>
#include <myana/HijingTowerScale.h>

#include <phool/recoConsts.h>

#include <TSystem.h>

#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

R__LOAD_LIBRARY(libfun4all.so)
R__LOAD_LIBRARY(libffamodules.so)
R__LOAD_LIBRARY(libcalo_io.so)
R__LOAD_LIBRARY(libcalotrigger.so)
R__LOAD_LIBRARY(libcentrality.so)
R__LOAD_LIBRARY(libeventplaneinfo.so)
R__LOAD_LIBRARY(libglobalvertex.so)
R__LOAD_LIBRARY(libcalo_reco.so)
R__LOAD_LIBRARY(libjetbase.so)
R__LOAD_LIBRARY(libjetbackground.so)
R__LOAD_LIBRARY(libmyana.so)
R__LOAD_LIBRARY(libembedana.so)

void Fun4All_DijetTree_MDC2(
    const int nEvents = 0,
    const int jet_flag = 30,
    const int segment = 100,
    // pass-1 tree of the same segment: the HIJING-only towers
    const std::string &hijingfile = "CALO_TREE_noNoise_hijing31_pass1-00100.root",
    const std::string &outfile = "anatree.root",
    const std::string &knee_table = "",
    const std::string &smap_payload = "",
    const std::string &ue_payload = "",
    // R = 0.4: the check of the truth join in embed_skim.C
    const std::string &truth_node = "AntiKt_Truth_r04",
    const bool save_towers = false,
    const float s_cemc = 0.990, const float s_ihcal = 1.272, const float s_ohcal = 1.318,
    // CEMC_MC_RECALIB of the central production (CdbUrl node of DST_CALO_CLUSTER), applied to the pass-1 HIJING towers
    const std::string &recalib_url = "/cvmfs/sphenix.sdcc.bnl.gov/calibrations/sphnxpro/cdb/CEMC_MC_RECALIB/9d/a3/9da399a997843edcf878697cc29ba721_CEMC_MC_EMscale_fineTune.root")
{
  if (!gSystem->Getenv("SIM_CENTRALITY_DIR"))
  {
    std::cout << "Fun4All_DijetTree_MDC2: needs SIM_CENTRALITY_DIR" << std::endl;
    gSystem->Exit(1);
  }
  const std::string centdir = gSystem->Getenv("SIM_CENTRALITY_DIR");
  for (const std::string &f : {hijingfile, knee_table, smap_payload, ue_payload, recalib_url})
  {
    if (f.empty() || gSystem->AccessPathName(f.c_str()))
    {
      std::cout << "Fun4All_DijetTree_MDC2: file \"" << f << "\" missing" << std::endl;
      gSystem->Exit(1);
    }
  }
  float run_knee = -1;
  {
    std::ifstream in(knee_table);
    std::string line;
    while (std::getline(in, line))
    {
      std::istringstream ss(line);
      int r = 0;
      double k = -1;
      if ((ss >> r >> k) && r == 31)
      {
        run_knee = k;
      }
    }
  }
  if (!(run_knee > 0))
  {
    std::cout << "Fun4All_DijetTree_MDC2: no knee for run 31 in " << knee_table << std::endl;
    gSystem->Exit(1);
  }

  Enable::VERBOSITY = 0;
  auto *se = Fun4AllServer::instance();
  se->Verbosity(0);
  auto *rc = recoConsts::instance();
  rc->set_StringFlag("CDB_GLOBALTAG", "MDC2");
  rc->set_uint64Flag("TIMESTAMP", 31);
  CDBInterface::instance()->Verbosity(0);
  se->registerSubsystem(new FlagHandler());
  for (const std::string type : {"DST_CALO_CLUSTER", "DST_GLOBAL", "DST_MBD_EPD", "DST_TRUTH_JET"})
  {
    const std::string infile = Form("%s_pythia8_Jet%d_sHijing_0_20fm-0000000031-%06d.root", type.c_str(), jet_flag, segment);
    std::cout << "Fun4All_DijetTree_MDC2: input " << infile << std::endl;
    auto *in = new Fun4AllDstInputManager("DSTINPUT_" + type);
    in->AddFile(infile);
    se->registerInputManager(in);
  }
  auto *ingeom = new Fun4AllRunNodeInputManager("DST_GEO");
  ingeom->AddFile(CDBInterface::instance()->getUrl("calo_geo"));
  se->registerInputManager(ingeom);

  auto *mb = new MinimumBiasClassifier();
  mb->setIsSim(true);
  mb->setOverwriteScale(centdir + "/cdb_centrality_scale_1.root");
  mb->setOverwriteVtx(centdir + "/cdb_centrality_vertex_scale_1.root");
  se->registerSubsystem(mb);
  auto *cr = new CentralityReco();
  cr->setOverwriteScale(centdir + "/cdb_centrality_scale_1.root");
  cr->setOverwriteVtx(centdir + "/cdb_centrality_vertex_scale_1.root");
  cr->setOverwriteDivs(centdir + "/cdb_centrality_1.root");
  se->registerSubsystem(cr);
  se->registerSubsystem(new SimEpdGeom());
  auto *ep = new EventPlaneReco();
  ep->set_inputNode("TOWERINFO_CALIB_EPD");
  se->registerSubsystem(ep);

  auto *htl = new HijingTowerLoader(hijingfile);
  htl->set_scale_factor(1.0);
  htl->set_input_tower_prefix("TOWERINFO_CALIB");
  htl->set_output_tower_prefix("TOWERINFO_CALIB_HIJ");
  se->registerSubsystem(htl);
  // pass-1 HIJING EMCal towers onto the scale of the central towers (see header)
  auto *hij_recalib = new CaloTowerCalib("CEMCCALIB_MC_HIJ");
  hij_recalib->set_detector_type(CaloTowerDefs::CEMC);
  hij_recalib->set_inputNodePrefix("TOWERINFO_CALIB_HIJ_");
  hij_recalib->set_outputNodePrefix("TOWERINFO_CALIB_HIJ_");
  hij_recalib->set_directURL(recalib_url);
  hij_recalib->set_doCalibOnly(true);
  se->registerSubsystem(hij_recalib);
  auto *hs = new HijingTowerScale();
  hs->set_input_tower_prefix("TOWERINFO_CALIB");
  hs->set_hijing_tower_prefix("TOWERINFO_CALIB_HIJ");
  hs->set_output_tower_prefix("TOWERINFO_CALIB");
  hs->set_scales(s_cemc, s_ihcal, s_ohcal);
  se->registerSubsystem(hs);

  Enable::HIJETS = true;
  Enable::HIJETS_MC = false;
  Enable::HIJETS_TRUTH = false;
  Enable::HIJETS_TOWER = true;
  HIJETS::is_pp = false;
  HIJETS::do_flow = 0;
  HIJETS::do_flow_variant = false;
  HIJETS::do_raw_jets = false;
  HIJETS::do_vertex_type = true;
  HIJETS::vertex_type = GlobalVertex::MBD;
  HIJETS::tower_prefix = "TOWERINFO_CALIB";
  HIJETS::do_rho_sub = true;
  HIJETS::rho_sub_flow = 3;
  HIJETS::rho_sub_eventplane_reco = false;  // registered above
  HIJETS::rho_sub_eta_calib_path = ue_payload;
  HIJETS::rho_sub_tower_shape_path = smap_payload;
  HIJetReco();
  for (const std::string &name : {"DetermineTowerRho_Pass1_CEMC", "DetermineTowerRho_Pass1_HCALIN", "DetermineTowerRho_Pass1_HCALOUT", "DetermineTowerRho_CEMC", "DetermineTowerRho_HCALIN", "DetermineTowerRho_HCALOUT"})
  {
    auto *rho = dynamic_cast<DetermineTowerRho *>(se->getSubsysReco(name));
    if (!rho)
    {
      std::cout << "Fun4All_DijetTree_MDC2: no " << name << std::endl;
      gSystem->Exit(1);
    }
    rho->set_mbd_knee(run_knee);
  }
  for (const std::string &name : {"TowerRhoToBackground_RhoSubPass1", "TowerRhoToBackground_RhoSub"})
  {
    auto *bkg = dynamic_cast<TowerRhoToBackground *>(se->getSubsysReco(name));
    if (!bkg)
    {
      std::cout << "Fun4All_DijetTree_MDC2: no " << name << std::endl;
      gSystem->Exit(1);
    }
    bkg->set_mbd_knee(run_knee);
  }
  auto *st = new SubtractTowers("SubtractTowers_RhoSubNoFlow");
  st->SetFlowModulation(false);
  st->set_ue_live_fraction(HIJETS::ue_live_fraction);
  st->set_towerNodePrefix(HIJETS::tower_prefix);
  st->set_inputTowerBackgroundNode("TowerInfoBackground_RhoSub");
  st->set_emcal_output_node("TOWERINFO_RHOSUBNF_CEMC_RETOWER_SUB1");
  st->set_ihcal_output_node("TOWERINFO_RHOSUBNF_HCALIN_SUB1");
  st->set_ohcal_output_node("TOWERINFO_RHOSUBNF_HCALOUT_SUB1");
  se->registerSubsystem(st);
  auto *jr = new JetReco("TowerJetReco_RhoSubNoFlow");
  for (const auto src : {Jet::CEMC_TOWERINFO_SUB1, Jet::HCALIN_TOWERINFO_SUB1, Jet::HCALOUT_TOWERINFO_SUB1})
  {
    auto *jin = new TowerJetInput(src, "TOWERINFO_RHOSUBNF");
    jin->set_GlobalVertexType(GlobalVertex::MBD);
    jr->add_input(jin);
  }
  jr->add_algo(HIJETS::GetFJAlgo(0.3), "AntiKt_Tower_r03_RhoSubNoFlow");
  jr->set_algo_node(HIJETS::jet_node);
  jr->set_input_node("TOWER");
  se->registerSubsystem(jr);

  auto *ana = new AnaTreev3(outfile);
  ana->set_data(false);
  ana->set_jet_radius(0.3);
  ana->set_random_cones(1);
  ana->set_min_calib_pt(5.0);
  ana->set_save_towers(save_towers);
  ana->add_truth_jet_node(truth_node);
  const std::vector<std::vector<std::string>> colls = {{"rho", "RhoSub", "TOWERINFO_RHOSUB"}, {"rhonf", "RhoSubNoFlow", "TOWERINFO_RHOSUBNF"}, {"sub1", "Sub1", "TOWERINFO_CALIB"}};
  for (const auto &c : colls)
  {
    const std::string node = "AntiKt_Tower_r03_" + c[1];
    ana->add_jets(c[0], node, c[2]);
    for (const std::string &method : {"emfrac", "legacy"})
    {
      auto *jc = new JetCalib("JetCalib_" + c[1] + "_" + method);
      jc->set_InputNode(node);
      jc->set_OutputNode(node + "_" + method);
      jc->set_JetRadius(0.3);
      jc->set_UseEMfracCalib(method == "emfrac");
      se->registerSubsystem(jc);
      ana->add_jet_calib(c[0], method, node + "_" + method);
    }
  }
  ana->add_background("rhoflow", "TowerInfoBackground_RhoSub");
  for (const std::string &layer : {"CEMC", "HCALIN", "HCALOUT"})
  {
    ana->add_rho_node("TowerRho_" + layer + "_MULT");
    ana->add_rho_node("TowerRho_" + layer + "_MULT_Pass1");
  }
  ana->add_provenance("input", Form("central MDC2 run 31 Jet%d segment %d (DST_CALO_CLUSTER, DST_GLOBAL, DST_MBD_EPD, DST_TRUTH_JET)", jet_flag, segment));
  ana->add_provenance("hijing_recalib", recalib_url);
  ana->add_provenance("hijing_towers", hijingfile);
  ana->add_provenance("release", gSystem->Getenv("OFFLINE_MAIN"));
  ana->add_provenance("install", gSystem->Getenv("INSTALLDIR"));
  ana->add_provenance("cdbtag", "MDC2");
  ana->add_provenance("knee", std::to_string(run_knee));
  ana->add_provenance("smap_payload", smap_payload);
  ana->add_provenance("ue_payload", ue_payload);
  ana->add_provenance("hijing_scale", std::to_string(s_cemc) + " " + std::to_string(s_ihcal) + " " + std::to_string(s_ohcal));
  se->registerSubsystem(ana);

  const int status = se->run(nEvents);
  const int nread = se->EventCounter();
  se->End();
  CDBInterface::instance()->Print();
  delete se;
  std::cout << "Fun4All_DijetTree_MDC2: " << nread << " events read, run status " << status << std::endl;
  if (nread <= 0 || status == Fun4AllReturnCodes::ABORTRUN)
  {
    gSystem->Exit(1);
  }
  std::cout << "Done4All" << std::endl;
  gSystem->Exit(0);
}

#endif
