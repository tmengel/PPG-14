#ifndef FUN4ALL_DIJETTREE_EMBED_C
#define FUN4ALL_DIJETTREE_EMBED_C

// Analysis tree from one embedded DST (PYTHIA8 jets in HIJING).
// Environment: setup.sh. Same jet chain, jet energy scales and tree maker as Fun4All_DijetTree_Data.C:
// HijingTowerScale in place (flat per-layer scales on the HIJING-only towers, nominal 1.00 / 1.29 / 1.32)
// -> HIJetReco (iterative; two-pass rho with sEPD flow and, here, without) -> JetCalib EM-fraction and legacy -> AnaTreev3.
// Towers are calibrated in the DST; MBD, vertex, centrality, minimum bias and event plane are read from it.
// Payloads, scales and the EMCal mask of the production: configs/paths/sim.env (condor/sim/make_embed_trees.sh).
//
//   root -l -b -q 'Fun4All_DijetTree_Embed.C(0, "DST_EMBEDCALO_Jet30_...root", "tree.root", "knee.txt", "smap.root", "ue.root", "AntiKt_Truth_r04")'

#include <dijetana/EmcalMask.h>

#include <GlobalVariables.C>

#include <HIJetReco.C>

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
R__LOAD_LIBRARY(libcalotrigger_io.so)
R__LOAD_LIBRARY(libcentrality_io.so)
R__LOAD_LIBRARY(libeventplaneinfo.so)
R__LOAD_LIBRARY(libglobalvertex.so)
R__LOAD_LIBRARY(libjetbase.so)
R__LOAD_LIBRARY(libjetbackground.so)
R__LOAD_LIBRARY(libmyana.so)

void Fun4All_DijetTree_Embed(
    const int nEvents = 0,
    const std::string &infile = "DST_EMBEDCALO_Jet30_sHijing_0_20fm-0000000031-000000-0.root",
    const std::string &outfile = "anatree.root",
    const std::string &knee_table = "",
    const std::string &smap_payload = "",
    const std::string &ue_payload = "",
    // AntiKt_Truth_r04 for the October DSTs (no R = 0.3 truth jets), AntiKt_Truth_r03 for the later ones
    const std::string &truth_node = "AntiKt_Truth_r03",
    const bool save_towers = false,
    const float s_cemc = 1.00, const float s_ihcal = 1.29, const float s_ohcal = 1.32,
    // EMCal dead-tower map of a data run; "" = none (default). Needs the UE payload made for the same mask
    const std::string &emcal_mask = "")
{
  for (const std::string &f : {infile, knee_table, smap_payload, ue_payload})
  {
    if (f.empty() || gSystem->AccessPathName(f.c_str()))
    {
      std::cout << "Fun4All_DijetTree_Embed: file \"" << f << "\" missing" << std::endl;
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
    std::cout << "Fun4All_DijetTree_Embed: no knee for run 31 in " << knee_table << std::endl;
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
  auto *in = new Fun4AllDstInputManager("DSTINPUT");
  in->AddFile(infile);
  se->registerInputManager(in);
  auto *ingeom = new Fun4AllRunNodeInputManager("DST_GEO");
  ingeom->AddFile(CDBInterface::instance()->getUrl("calo_geo"));
  se->registerInputManager(ingeom);

  auto *hs = new HijingTowerScale();
  hs->set_input_tower_prefix("TOWERINFO_CALIB");
  hs->set_hijing_tower_prefix("TOWERINFO_CALIB_HIJ");
  hs->set_output_tower_prefix("TOWERINFO_CALIB");
  hs->set_scales(s_cemc, s_ihcal, s_ohcal);
  se->registerSubsystem(hs);
  if (!emcal_mask.empty())
  {
    se->registerSubsystem(new EmcalMask(emcal_mask));
  }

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
  HIJETS::rho_sub_eventplane_reco = false;  // EventplaneinfoMap of the DST
  HIJETS::rho_sub_eta_calib_path = ue_payload;
  HIJETS::rho_sub_tower_shape_path = smap_payload;
  HIJetReco();
  for (const std::string &name : {"DetermineTowerRho_Pass1_CEMC", "DetermineTowerRho_Pass1_HCALIN", "DetermineTowerRho_Pass1_HCALOUT", "DetermineTowerRho_CEMC", "DetermineTowerRho_HCALIN", "DetermineTowerRho_HCALOUT"})
  {
    auto *rho = dynamic_cast<DetermineTowerRho *>(se->getSubsysReco(name));
    if (!rho)
    {
      std::cout << "Fun4All_DijetTree_Embed: no " << name << std::endl;
      gSystem->Exit(1);
    }
    rho->set_mbd_knee(run_knee);
  }
  for (const std::string &name : {"TowerRhoToBackground_RhoSubPass1", "TowerRhoToBackground_RhoSub"})
  {
    auto *bkg = dynamic_cast<TowerRhoToBackground *>(se->getSubsysReco(name));
    if (!bkg)
    {
      std::cout << "Fun4All_DijetTree_Embed: no " << name << std::endl;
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
  ana->add_provenance("input", infile);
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
  std::cout << "Fun4All_DijetTree_Embed: " << nread << " events read, run status " << status << std::endl;
  if (nread <= 0 || status == Fun4AllReturnCodes::ABORTRUN)
  {
    gSystem->Exit(1);
  }
  std::cout << "Done4All" << std::endl;
  gSystem->Exit(0);
}

#endif
