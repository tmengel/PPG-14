#ifndef FUN4ALL_DIJETTREE_DATA_C
#define FUN4ALL_DIJETTREE_DATA_C

// PPG14 Run 2024 Au+Au analysis tree: one step from DST_CALOFITTING (ana588_pcdb004_v001) to the tree, no skim.
// Called by condor/data/make_trees.sh; environment from setup.sh (ana.589, CDB tag calo004).
//
//   1. MbdReco on the stored MbdRawContainer (release defaults: TT gain, vertex method), ZdcReco on the TOWERS_ZDC of
//      the DST, GlobalVertexReco, MinimumBiasClassifier (Au+Au)
//   2. event selection (RhoUECalibEventVeto): minimum bias, |z_MBD| < 60 cm, bunch class main or +-5 ns satellite. The
//      class is the classifier's (centrality payload with bunch classes); for the runs whose payload has none it is
//      |t0 - t0(run)| < 7.5 ns with t0(run) of the t0 fallback table, t0' and class written into MinimumBiasInfo. A run
//      without classes that is not in the table stops the job. Then (RhoCalMinBiasSelect + MBSkimFilter)
//      GL1 scaled bits 10, 12, 13 or 14 and the MBD TDC-flag cut (no hit tube, q > 0.5, without a time)
//   3. CentralityReco, EpdReco, EventPlaneReco (sEPD Psi2)
//   4. Calo_Calib with the release's ZS cross calibration; the job aborts if the run has no payload
//   5. HIJetReco of the rho candidate 4: iterative subtraction without flow (Sub1); two-pass rho with sEPD flow
//      (RhoSub); and here the same rho background without modulation (RhoSubNoFlow)
//   6. JetCalib on the R = 0.3 jets of the three, twice: EM-fraction method ("emfrac") and legacy ("legacy")
//   7. AnaTreev3
//
//   root -l -b -q 'Fun4All_DijetTree_Data.C(1000, "DST_CALOFITTING_run2auau_ana588_pcdb004_v001-00054912-00000.root", "tree.root", "<knee payload directory>", "t0_fallback.txt", "smap.root", "ue.root")'

#include <GlobalVariables.C>

#include <Calo_Calib.C>
#include <HIJetReco.C>

#include <caloreco/CaloTowerCalib.h>

#include <calotrigger/MinimumBiasClassifier.h>
#include <calotrigger/MinimumBiasInfo.h>

#include <centrality/CentralityReco.h>

#include <epd/EpdReco.h>

#include <eventplaneinfo/EventPlaneReco.h>

#include <ffamodules/CDBInterface.h>
#include <ffamodules/FlagHandler.h>

#include <fun4all/Fun4AllDstInputManager.h>
#include <fun4all/Fun4AllReturnCodes.h>
#include <fun4all/Fun4AllServer.h>
#include <fun4all/Fun4AllUtils.h>

#include <globalvertex/GlobalVertex.h>
#include <globalvertex/GlobalVertexReco.h>

#include <jetbackground/DetermineTowerRho.h>
#include <jetbackground/SubtractTowers.h>
#include <jetbackground/TowerRhoToBackground.h>

#include <jetbase/JetCalib.h>
#include <jetbase/JetReco.h>
#include <jetbase/TowerJetInput.h>

#include <mbskim/MBSkimFilter.h>

#include <mbd/MbdReco.h>

#include <myana/AnaTreev3.h>
#include <myana/RhoUECalibEventVeto.h>

#include <phool/recoConsts.h>

#include <rhocalsel/RhoCalMinBiasSelect.h>

#include <zdcinfo/ZdcReco.h>

#include <TFile.h>
#include <TLeaf.h>
#include <TSystem.h>
#include <TTree.h>

#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

R__LOAD_LIBRARY(libfun4all.so)
R__LOAD_LIBRARY(libffamodules.so)
R__LOAD_LIBRARY(libcalo_reco.so)
R__LOAD_LIBRARY(libcalotrigger.so)
R__LOAD_LIBRARY(libcentrality.so)
R__LOAD_LIBRARY(libepd.so)
R__LOAD_LIBRARY(libeventplaneinfo.so)
R__LOAD_LIBRARY(libglobalvertex.so)
R__LOAD_LIBRARY(libmbd.so)
R__LOAD_LIBRARY(libzdcinfo.so)
R__LOAD_LIBRARY(libjetbase.so)
R__LOAD_LIBRARY(libjetbackground.so)
R__LOAD_LIBRARY(librhocalsel.so)
R__LOAD_LIBRARY(libmbskim.so)
R__LOAD_LIBRARY(libmyana.so)

void Fun4All_DijetTree_Data(
    const int nEvents = 1000,
    // DST_CALOFITTING file or a ".list" of files of one run
    const std::string &infile = "DST_CALOFITTING_run2auau_ana588_pcdb004_v001-00054912-00000.root",
    const std::string &outfile = "anatree.root",
    // directory of the per-run knee payloads of the rho calibration (jet_rho_mbdq_knee_<run, 6 digits>.root, tree Single)
    const std::string &knee_dir = "",
    // main-bunch t0 centre of the runs whose centrality payload has no bunch classes: "# run t0 ..." (only those runs)
    const std::string &t0_fallback = "",
    const std::string &smap_payload = "",
    const std::string &ue_payload = "",
    const bool save_towers = false,
    const std::string &cdbtag = "calo004",
    // key-value counts of the selection ("" = none)
    const std::string &count_table = "",
    // GL1 scaled trigger bits (any of them), comma separated
    const std::string &trigger_bits = "10,12,13,14")
{
  std::vector<std::string> files;
  if (infile.size() > 5 && infile.substr(infile.size() - 5) == ".list")
  {
    std::ifstream in(infile);
    std::string line;
    while (in >> line)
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
    std::cout << "Fun4All_DijetTree_Data: no input in " << infile << std::endl;
    gSystem->Exit(1);
  }
  const auto runseg = Fun4AllUtils::GetRunSegment(files.front());
  for (const auto &f : files)
  {
    if (f.find("DST_CALOFITTING_run2auau_ana588_pcdb004") == std::string::npos || Fun4AllUtils::GetRunSegment(f).first != runseg.first)
    {
      std::cout << "Fun4All_DijetTree_Data: " << f << " is not an ana588_pcdb004 DST_CALOFITTING of run " << runseg.first << std::endl;
      gSystem->Exit(1);
    }
  }
  // every payload must exist and the run needs its own knee: no silent fallback to a median
  const std::string knee_payload = knee_dir + Form("/jet_rho_mbdq_knee_%06d.root", runseg.first);
  for (const std::string &f : {knee_payload, t0_fallback, smap_payload, ue_payload})
  {
    if (f.empty() || gSystem->AccessPathName(f.c_str()))
    {
      std::cout << "Fun4All_DijetTree_Data: calibration file \"" << f << "\" missing" << std::endl;
      gSystem->Exit(1);
    }
  }
  float run_knee = -1;
  {
    // payload written by RhoUECalibPayload::MakeKneePayloads: one entry, knee and the status of its fit (0 = good)
    auto *fk = TFile::Open(knee_payload.c_str());
    auto *tk = (fk && !fk->IsZombie()) ? dynamic_cast<TTree *>(fk->Get("Single")) : nullptr;
    if (tk && tk->GetEntries() == 1 && tk->GetLeaf("Fmbdq_knee") && tk->GetLeaf("Istatus") && tk->GetLeaf("Irun"))
    {
      tk->GetEntry(0);
      if (tk->GetLeaf("Istatus")->GetValue() == 0 && tk->GetLeaf("Irun")->GetValue() == runseg.first)
      {
        run_knee = static_cast<float>(tk->GetLeaf("Fmbdq_knee")->GetValue());
      }
    }
    if (fk)
    {
      fk->Close();
    }
  }
  if (!(run_knee > 0))
  {
    std::cout << "Fun4All_DijetTree_Data: run " << runseg.first << " has no good knee (status 0) in " << knee_payload << std::endl;
    gSystem->Exit(1);
  }

  Enable::VERBOSITY = 0;
  auto *se = Fun4AllServer::instance();
  se->Verbosity(0);
  auto *rc = recoConsts::instance();
  rc->set_StringFlag("CDB_GLOBALTAG", cdbtag);
  rc->set_uint64Flag("TIMESTAMP", runseg.first);
  CDBInterface::instance()->Verbosity(0);
  se->registerSubsystem(new FlagHandler());
  auto *in = new Fun4AllDstInputManager("DSTINPUT");
  for (const auto &f : files)
  {
    in->AddFile(f);
  }
  se->registerInputManager(in);

  // 1. MBD, ZDC, vertex, minimum bias (ZDC thresholds 0 as in the v2 skim and the rho calibration)
  se->registerSubsystem(new MbdReco());
  auto *zdcreco = new ZdcReco();
  zdcreco->set_zdc1_cut(0.0);
  zdcreco->set_zdc2_cut(0.0);
  se->registerSubsystem(zdcreco);
  se->registerSubsystem(new GlobalVertexReco());
  auto *mb = new MinimumBiasClassifier();
  mb->setSpecies(MinimumBiasInfo::SPECIES::AUAU);
  se->registerSubsystem(mb);

  // 2. event selection, before any calorimeter reconstruction
  auto *veto = new RhoUECalibEventVeto();
  veto->set_require_minbias(true);
  veto->set_vertex_type(GlobalVertex::MBD);
  veto->set_zvtx_max(60.);
  veto->set_main_bunch(true);
  veto->set_t0_window(7.5);
  veto->set_accept_satellites(true);
  veto->set_t0_fallback_table(t0_fallback);
  veto->set_tag_bunch_class(true);
  veto->set_bunch_class_windows(2.5, 7.5);
  veto->set_offband_cut(-1);
  se->registerSubsystem(veto);
  {
    std::vector<int> bits;
    std::stringstream bit_list(trigger_bits);
    for (std::string b; std::getline(bit_list, b, ',');)
    {
      bits.push_back(std::stoi(b));
    }
    auto *sel = new RhoCalMinBiasSelect();
    sel->set_trigger_bits(bits);
    sel->set_use_classifier(true);
    sel->add_class("allt0", RhoCalMinBiasSelect::ALLT0);
    se->registerSubsystem(sel);
    auto *filter = new MBSkimFilter();
    filter->set_minbias_node(RhoCalMinBiasSelect::node_name("allt0"));
    filter->set_trigger_bits(bits);
    filter->set_use_classifier(true);
    filter->set_zmax(60.);
    filter->set_tdc_flag_cut(true);
    filter->set_hit_charge(0.5);
    filter->set_bunch_cut(false);  // done above
    filter->set_count_table(count_table);
    filter->set_label("DijetTree_Data");
    se->registerSubsystem(filter);
  }

  // 3. centrality (needed by the event plane), sEPD event plane
  se->registerSubsystem(new CentralityReco());
  se->registerSubsystem(new EpdReco());
  se->registerSubsystem(new EventPlaneReco());

  // 4. calorimeters. The DST has TOWERS_ZDC and no ZDC packet: the ZDC builder of Calo_Calib.C is taken out, as in the
  //    production's own copy of that macro
  Process_Calo_Calib();
  if (auto *zdcbuilder = se->getSubsysReco("ZDCBUILDER"))
  {
    se->unregisterSubsystem(zdcbuilder);
  }
  for (const char *name : {"CEMCCALIB", "HCALOUT", "HCALIN"})
  {
    auto *calib = dynamic_cast<CaloTowerCalib *>(se->getSubsysReco(name));
    if (!calib)
    {
      std::cout << "Fun4All_DijetTree_Data: no CaloTowerCalib " << name << std::endl;
      gSystem->Exit(1);
    }
    calib->set_doZScrosscalib(true);
    calib->set_doAbortNoZSCalib(true);
  }

  // 5. jets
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
  HIJETS::do_rho_sub = true;  // two passes, exclusion 7 GeV / dR 0.4, affine payload, live fraction: the macro's defaults
  HIJETS::rho_sub_flow = 3;
  HIJETS::rho_sub_eventplane_reco = false;  // registered above
  HIJETS::rho_sub_eta_calib_path = ue_payload;
  HIJETS::rho_sub_tower_shape_path = smap_payload;
  HIJetReco();
  // the run's knee on every rho and UE module, as in the derivation of the payload
  for (const std::string &name : {"DetermineTowerRho_Pass1_CEMC", "DetermineTowerRho_Pass1_HCALIN", "DetermineTowerRho_Pass1_HCALOUT", "DetermineTowerRho_CEMC", "DetermineTowerRho_HCALIN", "DetermineTowerRho_HCALOUT"})
  {
    auto *rho = dynamic_cast<DetermineTowerRho *>(se->getSubsysReco(name));
    if (!rho)
    {
      std::cout << "Fun4All_DijetTree_Data: no " << name << std::endl;
      gSystem->Exit(1);
    }
    rho->set_mbd_knee(run_knee);
  }
  for (const std::string &name : {"TowerRhoToBackground_RhoSubPass1", "TowerRhoToBackground_RhoSub"})
  {
    auto *bkg = dynamic_cast<TowerRhoToBackground *>(se->getSubsysReco(name));
    if (!bkg)
    {
      std::cout << "Fun4All_DijetTree_Data: no " << name << std::endl;
      gSystem->Exit(1);
    }
    bkg->set_mbd_knee(run_knee);
  }
  // the same two-pass background without modulation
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

  // 6. + 7. both jet energy scales, tree
  auto *ana = new AnaTreev3(outfile);
  ana->set_jet_radius(0.3);
  ana->set_random_cones(1);
  ana->set_min_calib_pt(5.0);
  ana->set_save_towers(save_towers);
  const std::vector<std::vector<std::string>> colls = {
      {"rho", "RhoSub", "TOWERINFO_RHOSUB"},            // two-pass rho, sEPD flow
      {"rhonf", "RhoSubNoFlow", "TOWERINFO_RHOSUBNF"},  // two-pass rho, no flow
      {"sub1", "Sub1", "TOWERINFO_CALIB"}};             // iterative, no flow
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
  for (const auto &f : files)
  {
    ana->add_provenance("input", f);
  }
  ana->add_provenance("release", gSystem->Getenv("OFFLINE_MAIN"));
  ana->add_provenance("install", gSystem->Getenv("INSTALLDIR"));
  ana->add_provenance("cdbtag", cdbtag);
  ana->add_provenance("selection", "minbias, |z|<60, |t0|<7.5, GL1 " + trigger_bits + ", TDC flag");
  ana->add_provenance("knee_payload", knee_payload);
  ana->add_provenance("t0_fallback", t0_fallback);
  ana->add_provenance("knee", std::to_string(run_knee));
  ana->add_provenance("smap_payload", smap_payload);
  ana->add_provenance("ue_payload", ue_payload);
  se->registerSubsystem(ana);

  const int status = se->run(nEvents);
  const int nread = se->EventCounter();
  se->End();
  CDBInterface::instance()->Print();
  se->PrintTimer();
  delete se;
  std::cout << "Fun4All_DijetTree_Data: " << nread << " events read, run status " << status << std::endl;
  if (nread <= 0 || status == Fun4AllReturnCodes::ABORTRUN)
  {
    gSystem->Exit(1);
  }
  std::cout << "Done4All" << std::endl;
  gSystem->Exit(0);
}

#endif
