#ifndef FUN4ALL_RHOUECALIB_MDC2CENTRAL_C
#define FUN4ALL_RHOUECALIB_MDC2CENTRAL_C

// UE calibration of the MDC2 jet samples on the CENTRAL run-31 minimum-bias HIJING towers (2026-12-09, lead 9).
// Replaces the payloads made on our own pass-2 DSTs (output/calibrations/sim/rho_cand4_mdc2_scaled_20261206): those towers have
// no CEMC_MC_RECALIB and 546 bad EMCal towers, the central jet DSTs the jet trees are made from have the recalibration and the
// central hot map (337 towers; provenance/mdc2_remake_20261209/). Copy of jstg03 perf_final_RhoUECalib_SimMB.C (steps ue2, ue,
// rho chain unchanged) and of the smap step of Fun4All_RhoUECalib_Sim.C, with:
//   - input = a list of central DST_CALO_CLUSTER files (nopileup/calocluster/run0031); DST_GLOBAL (vertex) and DST_MBD_EPD (MBD,
//     for the minimum-bias classifier) of the same segment are added by name (global/, mbdepd/)
//   - CaloTowerCalib, calibration only, with CEMC_MC_RECALIB (fineTune payload, direct URL) on TOWERINFO_CALIB_CEMC, in place.
//     The EMCal bad towers are the status of the central DST (central hot map): no status module needed.
//   - per-layer scale of the whole (pure HIJING) towers by HijingTowerScale after the recalibration, steps ue / ue2 only
//     (the s-map is scale-free per layer, made on the recalibrated towers without scale, as before)
// Steps: "smap" (tower shape map), "ue" (one-pass rho), "ue2" (two-pass rho of HIJetReco.C; pass-1 payload "uncalibrated" =
// UE rho cosh(eta) in pass 1, as the stored payload). The knee is MBD only and taken from the knee table of the repository.
//   root -l -b -q 'Fun4All_RhoUECalib_MDC2Central.C(100, "<list>", "ue2_31_0.root", "ue2", "knee.txt", "smap_payload.root", "uncalibrated")'

#include <GlobalVariables.C>

#include <caloreco/CaloTowerCalib.h>

#include <calotrigger/MinimumBiasClassifier.h>

#include <ffamodules/CDBInterface.h>
#include <ffamodules/FlagHandler.h>

#include <fun4all/Fun4AllDstInputManager.h>
#include <fun4all/Fun4AllRunNodeInputManager.h>
#include <fun4all/Fun4AllServer.h>

#include <globalvertex/GlobalVertex.h>

#include <jetbackground/DetermineTowerRho.h>
#include <jetbackground/FastJetAlgoSub.h>
#include <jetbackground/RetowerCEMC.h>
#include <jetbackground/SubtractTowers.h>
#include <jetbackground/TowerRho.h>
#include <jetbackground/TowerRhoToBackground.h>

#include <jetbase/FastJetOptions.h>
#include <jetbase/Jet.h>
#include <jetbase/JetReco.h>
#include <jetbase/TowerJetInput.h>

#include <myana/HijingTowerScale.h>

#include <phool/recoConsts.h>

#include <rhouecalib/RhoUECalibMaker.h>
#include <rhouecalib/TowerShapeMapMaker.h>

#include <TSystem.h>

#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

R__LOAD_LIBRARY(libfun4all.so)
R__LOAD_LIBRARY(libffamodules.so)
R__LOAD_LIBRARY(libglobalvertex.so)
R__LOAD_LIBRARY(libcalo_reco.so)
R__LOAD_LIBRARY(libcalotrigger.so)
R__LOAD_LIBRARY(libjetbase.so)
R__LOAD_LIBRARY(libjetbackground.so)
R__LOAD_LIBRARY(librhouecalib.so)
R__LOAD_LIBRARY(libmyana.so)

void Fun4All_RhoUECalib_MDC2Central(
    const int nEvents = 0,
    // central DST_CALO_CLUSTER file, or a ".list" of them
    const std::string &infile = "DST_CALO_CLUSTER_sHijing_0_20fm-0000000031-000000.root",
    const std::string &outfile = "ue_mdc2_central.root",
    // "smap", "ue" or "ue2"
    const std::string &step = "ue2",
    // knee table (run 31, MBD only)
    const std::string &knee_table = "",
    // tower shape map payload (ue, ue2)
    const std::string &tower_shape_payload = "",
    // ue2: payload of the "ue" step, or "uncalibrated"
    const std::string &pass1_ue_payload = "",
    // CEMC_MC_RECALIB of the central production (fineTune)
    const std::string &recalib_url = "/cvmfs/sphenix.sdcc.bnl.gov/calibrations/sphnxpro/cdb/CEMC_MC_RECALIB/9d/a3/9da399a997843edcf878697cc29ba721_CEMC_MC_EMscale_fineTune.root",
    // scales on the whole towers (ue, ue2); EMCal = MDC2_EMCAL_SCALE of the job (open question: 1.00 or 1.03 / <R>)
    const float scale_cemc = 1.00,
    const float scale_ihcal = 1.24,
    const float scale_ohcal = 1.31,
    // directory with cdb_centrality_scale_1.root and cdb_centrality_vertex_scale_1.root
    const std::string &centrality_dir = "output/calibrations/sim/centrality_sim",
    const int run_number = 31,
    const std::string &cdbtag = "MDC2",
    const float exclusion_pt = 7.0,
    const float exclusion_dr = 0.4)
{
  if (step != "smap" && step != "ue" && step != "ue2")
  {
    std::cout << "Fun4All_RhoUECalib_MDC2Central: unknown step " << step << std::endl;
    gSystem->Exit(1);
  }
  if (knee_table.empty() || (step != "smap" && tower_shape_payload.empty()) || (step == "ue2" && pass1_ue_payload.empty()))
  {
    std::cout << "Fun4All_RhoUECalib_MDC2Central: knee table, s-map (ue, ue2) and pass-1 payload (ue2) are required" << std::endl;
    gSystem->Exit(1);
  }
  if (gSystem->AccessPathName(recalib_url.c_str()))
  {
    std::cout << "Fun4All_RhoUECalib_MDC2Central: recalibration payload " << recalib_url << " missing" << std::endl;
    gSystem->Exit(1);
  }
  std::vector<std::string> files;
  if (infile.size() > 5 && infile.compare(infile.size() - 5, 5, ".list") == 0)
  {
    std::ifstream list(infile);
    std::string line;
    while (list >> line)
    {
      files.push_back(line);
    }
  }
  else
  {
    files.push_back(infile);
  }
  if (files.empty())
  {
    std::cout << "Fun4All_RhoUECalib_MDC2Central: no input files in " << infile << std::endl;
    gSystem->Exit(1);
  }
  float run_knee = -1;
  {
    std::ifstream kin(knee_table);
    std::string line;
    while (std::getline(kin, line))
    {
      std::istringstream ss(line);
      int krun = 0;
      double knee = -1;
      if ((ss >> krun >> knee) && krun == run_number && knee > 0)
      {
        run_knee = knee;
      }
    }
  }
  if (!(run_knee > 0))
  {
    std::cout << "Fun4All_RhoUECalib_MDC2Central: no knee for run " << run_number << " in " << knee_table << std::endl;
    gSystem->Exit(1);
  }

  Enable::VERBOSITY = 0;
  auto *se = Fun4AllServer::instance();
  se->Verbosity(0);
  auto *rc = recoConsts::instance();
  rc->set_StringFlag("CDB_GLOBALTAG", cdbtag);
  rc->set_uint64Flag("TIMESTAMP", run_number);
  CDBInterface::instance()->Verbosity(0);
  se->registerSubsystem(new FlagHandler());

  // one input manager per DST type; the companion files are found by name
  auto *in_calo = new Fun4AllDstInputManager("DSTINPUT_CALO");
  auto *in_glob = new Fun4AllDstInputManager("DSTINPUT_GLOBAL");
  auto *in_mbd = new Fun4AllDstInputManager("DSTINPUT_MBDEPD");
  for (const auto &file : files)
  {
    in_calo->AddFile(file);
    std::string glob = file;
    std::string mbd = file;
    for (auto *s : {&glob, &mbd})
    {
      const auto p = s->find("calocluster");
      const auto q = s->find("DST_CALO_CLUSTER");
      if (p == std::string::npos || q == std::string::npos)
      {
        std::cout << "Fun4All_RhoUECalib_MDC2Central: not a central DST_CALO_CLUSTER path: " << file << std::endl;
        gSystem->Exit(1);
      }
    }
    glob.replace(glob.find("calocluster"), 11, "global");
    glob.replace(glob.find("DST_CALO_CLUSTER"), 16, "DST_GLOBAL");
    mbd.replace(mbd.find("calocluster"), 11, "mbdepd");
    mbd.replace(mbd.find("DST_CALO_CLUSTER"), 16, "DST_MBD_EPD");
    in_glob->AddFile(glob);
    in_mbd->AddFile(mbd);
  }
  se->registerInputManager(in_calo);
  se->registerInputManager(in_glob);
  se->registerInputManager(in_mbd);
  auto *ingeom = new Fun4AllRunNodeInputManager("DST_GEO");
  ingeom->AddFile(CDBInterface::instance()->getUrl("calo_geo"));
  se->registerInputManager(ingeom);

  // minimum bias with the simulation centrality scales
  auto *mb = new MinimumBiasClassifier();
  mb->setIsSim(true);
  mb->setOverwriteScale(centrality_dir + "/cdb_centrality_scale_1.root");
  mb->setOverwriteVtx(centrality_dir + "/cdb_centrality_vertex_scale_1.root");
  se->registerSubsystem(mb);

  // CEMC_MC_RECALIB on the EMCal towers of the central production, in place (calibration only)
  auto *recalib = new CaloTowerCalib("CEMCCALIB_MC_RECALIB");
  recalib->set_detector_type(CaloTowerDefs::CEMC);
  recalib->set_inputNodePrefix("TOWERINFO_CALIB_");
  recalib->set_outputNodePrefix("TOWERINFO_CALIB_");
  recalib->set_directURL(recalib_url);
  recalib->set_doCalibOnly(true);
  se->registerSubsystem(recalib);

  // per-layer scale of the whole towers (pure HIJING), after the recalibration
  std::string prefix = "TOWERINFO_CALIB";
  if (step != "smap")
  {
    auto *hs = new HijingTowerScale();
    hs->set_input_tower_prefix("TOWERINFO_CALIB");
    hs->set_hijing_tower_prefix("TOWERINFO_CALIB");
    hs->set_output_tower_prefix("TOWERINFO_HIJSCALED");
    hs->set_scales(scale_cemc, scale_ihcal, scale_ohcal);
    se->registerSubsystem(hs);
    prefix = "TOWERINFO_HIJSCALED";
  }
  auto *rcemc = new RetowerCEMC();
  rcemc->set_towerinfo(true);
  rcemc->set_frac_cut(1.0);
  rcemc->set_do_rescale(false);
  rcemc->set_towerNodePrefix(prefix);
  se->registerSubsystem(rcemc);
  std::cout << "Fun4All_RhoUECalib_MDC2Central: step " << step << ", towers " << prefix << ", Q_knee " << run_knee << ", recalibration " << recalib_url << std::endl;
  if (step != "smap")
  {
    std::cout << "Fun4All_RhoUECalib_MDC2Central: tower scales " << scale_cemc << " (CEMC), " << scale_ihcal << " (HCALIN), " << scale_ohcal << " (HCALOUT)" << std::endl;
  }

  if (step == "smap")
  {
    auto *maker = new TowerShapeMapMaker(outfile);
    maker->set_vertex_type(GlobalVertex::MBD);
    maker->set_tower_prefix(prefix);
    maker->set_knee_table(knee_table);
    se->registerSubsystem(maker);
  }
  else
  {
    // rho as HIJetReco.C (same block as jstg03 perf_final_RhoUECalib_SimMB.C)
    const std::vector<std::pair<Jet::SRC, std::string>> layers = {
        {Jet::CEMC_TOWERINFO_RETOWER, "CEMC"},
        {Jet::HCALIN_TOWERINFO, "HCALIN"},
        {Jet::HCALOUT_TOWERINFO, "HCALOUT"}};
    const bool second_pass = (step == "ue2");
    const std::string tag1 = second_pass ? "_Pass1" : "";
    const std::string excl_jets = "AntiKt_Tower_r02_RhoSubPass1";
    auto add_rho = [&](const std::string &tag, const bool exclude)
    {
      for (const auto &[src, layer] : layers)
      {
        auto *rho = new DetermineTowerRho("DetermineTowerRho" + tag + "_" + layer);
        // estimator of the rho UE subtraction (signed sum, background jets written); needed by the tower shape map and the exclusion
        rho->set_estimator(DetermineTowerRho::Estimator::SIGNED_SUM);
        rho->add_method(TowerRho::Method::MULT, "TowerRho_" + layer + "_MULT" + tag);
        auto *tin = new TowerJetInput(src, prefix);
        tin->set_GlobalVertexType(GlobalVertex::MBD);
        rho->add_input(tin);
        rho->set_tower_shape_path(tower_shape_payload);
        rho->set_vertex_type(GlobalVertex::MBD);
        rho->set_mbd_knee(run_knee);
        if (exclude)
        {
          rho->set_exclusion_jets(excl_jets, exclusion_pt, exclusion_dr);
          rho->set_background_jets("TowerRho_" + layer + "_MULT" + tag1 + "_SeedJets");
        }
        se->registerSubsystem(rho);
      }
    };
    add_rho(tag1, false);
    if (second_pass)
    {
      auto *rho2bkg = new TowerRhoToBackground("TowerRhoToBackground_Pass1");
      rho2bkg->set_emcal_rho_node("TowerRho_CEMC_MULT" + tag1);
      rho2bkg->set_ihcal_rho_node("TowerRho_HCALIN_MULT" + tag1);
      rho2bkg->set_ohcal_rho_node("TowerRho_HCALOUT_MULT" + tag1);
      rho2bkg->set_background_node("TowerInfoBackground_RhoSubPass1");
      rho2bkg->set_vertex_type(GlobalVertex::MBD);
      if (pass1_ue_payload != "uncalibrated")
      {
        rho2bkg->set_eta_calib_path(pass1_ue_payload);
      }
      rho2bkg->set_calib_model(TowerRhoToBackground::CalibModel::AFFINE);
      rho2bkg->set_mbd_knee(run_knee);
      se->registerSubsystem(rho2bkg);

      const std::string prefix1 = "TOWERINFO_RHOSUBPASS1";
      auto *st = new SubtractTowers("SubtractTowers_RhoSubPass1");
      st->set_ue_live_fraction(true);
      st->set_towerNodePrefix(prefix);
      st->set_inputTowerBackgroundNode("TowerInfoBackground_RhoSubPass1");
      st->set_emcal_output_node(prefix1 + "_CEMC_RETOWER_SUB1");
      st->set_ihcal_output_node(prefix1 + "_HCALIN_SUB1");
      st->set_ohcal_output_node(prefix1 + "_HCALOUT_SUB1");
      se->registerSubsystem(st);

      auto *jetreco = new JetReco("TowerJetReco_RhoSubPass1");
      for (const auto jsrc : {Jet::CEMC_TOWERINFO_SUB1, Jet::HCALIN_TOWERINFO_SUB1, Jet::HCALOUT_TOWERINFO_SUB1})
      {
        auto *jin = new TowerJetInput(jsrc, prefix1);
        jin->set_GlobalVertexType(GlobalVertex::MBD);
        jetreco->add_input(jin);
      }
      jetreco->add_algo(new FastJetAlgoSub(FastJetOptions({Jet::ANTIKT, JET_R, 0.2F})), excl_jets);
      jetreco->set_algo_node("ANTIKT");
      jetreco->set_input_node("TOWER");
      se->registerSubsystem(jetreco);

      add_rho("", true);
    }

    auto *maker = new RhoUECalibMaker(outfile);
    maker->set_vertex_type(GlobalVertex::MBD);
    maker->set_tower_prefix(prefix);
    maker->set_knee_table(knee_table);
    se->registerSubsystem(maker);
  }

  se->run(nEvents);
  const int nread = se->EventCounter();
  se->End();
  se->PrintTimer();
  delete se;
  if (nread <= 0)
  {
    std::cout << "Fun4All_RhoUECalib_MDC2Central: failed, no events read from " << infile << std::endl;
    gSystem->Exit(1);
  }
  std::cout << "Fun4All_RhoUECalib_MDC2Central: " << nread << " events read" << std::endl;
  std::cout << "Done4All" << std::endl;
  gSystem->Exit(0);
}

#endif  // FUN4ALL_RHOUECALIB_MDC2CENTRAL_C
