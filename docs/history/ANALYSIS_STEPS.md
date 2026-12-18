# What the analysis does at each step

> **2026-12-17:** the nominal is now the A2W_JER_SUMW chain; its analysis stage (unfolding, systematics, response weight) is set in `condor/analysis/unfold.sh` and `configs/unfolding`, see `docs/NOMINAL_A2W_20261217.md`. What this file says about the analysis stage describes the archived A1_scaled stage (`../archive/full-analysis/analysis_stage_a1_20261216/`); the data stage is unchanged.

Result: x_J = pT,2 / pT,1 of anti-kT R = 0.3 calorimeter jets, Run 2024 Au+Au, 0-10 / 10-30 / 30-50 / 50-90 %, unfolded to
truth level. Release `ana.589`, CDB `calo004` (data), `MDC2` (simulation). Store
`N = /sphenix/tg/tg01/jets/tmengel/ppg14/remake_20261211_calo004`. Commands: `../README.md`; job counts and lengths: headers of
the job files. What is not settled: `OUTSTANDING.md`. The chain is the nominal of 2026-12-15 (decisions of Tanner: data set,
response, prior and iterations 12-15; JES in-situ factor, JES systematic, release and tag 12-11; systematics rule 12-12).
The description of the chain before (12-12) is `../../archive/full-analysis/ANALYSIS_STEPS_20261212.md`.

## 1. Data trees
- **Input:** DST_CALOFITTING `ana588_pcdb004_v001`; 118 runs in 9,581 segments (`$DATA_JOBS_MAIN`) and the nine late runs in
  2,132 segments (`$DATA_JOBS_NINE`).
- **Does:** tower calibration from calo004; underlying-event subtraction with the rho candidate 6 code
  (`src/coresoftware_cand6`) and the rho payloads `$DATA_RHO_CALIB`; R = 0.3 jets; EM-fraction-dependent JES; event selection
  GL1 bits 10 | 12 | 13 | 14 and the MBD TDC flag.
- **Code:** `macros/fun4all/data/Fun4All_DijetTree_Data.C`, `condor/data/make_trees.{job,sh}`.
- **Produced:** `N/data_v002`, `N/data_v002_nine`.

## 2. Simulation trees (13 samples)
- **Embedding (10 samples):** PYTHIA jets embedded in HIJING; flat HIJING tower scales 1.00 / 1.29 / 1.32 (EMCal / IHCal /
  OHCal), EMCal dead mask of run 54424, payloads `$EMBED_CALIB`. `macros/fun4all/sim/Fun4All_DijetTree_Embed.C`,
  `macros/preprocessing/sim/embed_skim.C`, `condor/sim/make_embed_trees.{job,sh}`. -> `N/embed_v002`.
- **MDC2 jet10 / 20 / 30:** reconstruction and repaired truth; HIJING scales 0.99 / 1.29 / 1.34 (0.990 / 1.272 / 1.318 on the
  pass-1 towers), UE payload made on the central towers (`macros/calibrations`). `macros/fun4all/sim/Fun4All_DijetTree_MDC2.C`,
  `macros/preprocessing/sim/{mdc2_truth,retruth_skim}.C`, `condor/sim/make_mdc2_trees.{job,sh}`. -> `N/mdc2_v003`.

## 3. Data pass, centrality of the nine runs, merge, sub-leading efficiency
- **Does:** per run `macros/preprocessing/data/data_tree.C` (jet pT = calibrated pT / 0.935, z-vertex cut, dijet selection,
  centrality; main and +-5 ns bunches together) and `macros/preprocessing/efficiency/dijet_ntuple.C`. The nine late runs take
  their centrality from the neighbour table `$CENT_TABLE_NINE` (`centcalib_skim.C`, `centcalib_derive.C`, `centcalib_table.C`;
  run by hand on 12-13, no job file). `condor/data/merge.sh` adds the 127 runs and runs `subleading_eff.C`.
- **Values:** `configs/analysis.config`.
- **Code:** `condor/data/{perrun_main,perrun_nine,merge}.job`, `perrun_group.sh`, `perrun.sh`, `merge.sh`.
- **Produced:** `N/candidate_v002/data`, `N/candidate_v002_nine_cnn/data`, `N/candidate_v002_127cnn/data` (unfolding input,
  dijet ntuple, `efficiency/`).

## 4. Resolution smearing and its UE term
- **Does:** the matched simulation is smeared by a flat JER term of 6.0 % (variation +-2.4 points) plus a UE term per
  centrality class from random cones in min-bias data against simulation; negative values are set to 0.
- **Code:** `macros/preprocessing/ue_smearing/{rc_cones.C,ue_mb_terms.C,make_ue_applied.sh}`.
- **Produced:** `output/ue_smearing/ue_mb_lead24_20261213/ueterm_A1_scaled` (README there: how the stored terms were made).

## 5. Matched response trees
- **Does:** truth-reco jet matching with the smearing of step 4 (`sim_match_calib.C`), dijet pair categories (matched, miss,
  fake; `dijet_pair_matching.C`), slimming; the 13 samples in 5 groups, sets nom / jerUp / jerDn.
- **Code:** `condor/sim/match.{job,sh}`, `match_group.sh`, `match_groups.txt`; `macros/preprocessing/matching/`.
- **Produced:** `N/fill_lead25_20261213/A1_scaled/response_sets/{nom,jerUp,jerDn}_emf_rhonf`.

## 6. Combinatoric subtraction
- **Does:** per (pT1, pT2) bin a delta-phi fit over 0-2.5 gives the combinatoric pairs: level from the sideband 0.8-2.5,
  modulation v22 / v33 from linear trends in pT2 (bins merged to N_eff >= 400, constant above the last point). In 50-90 % the
  flow shape is nominal and a flat background a labelled variation. The trend parameters are keys of
  `configs/unfolding/binning_AA.config` (`configs/unfolding/README.md`).
- **Code:** `macros/analysis/combinatoric/{v22_trend.C,a3_trend_allpt1.C,run_trend.sh}` (trends),
  `macros/analysis/unfolding/{getBackground.C,makeUnfoldingHists.C}` (subtraction, 1 / eff per pT2 bin on the subtracted data,
  measured histograms).
- **Produced:** delta-phi fits `output/combinatoric/candidate_v003_127cnn/emf_div`.

## 7. Unfolding
- **Does:** 3-dimensional iterative Bayes unfolding with RooUnfold (library of the release) in (pT1, pT2) with the
  stitched response of the 13 samples; event weight z-vertex x centrality; fakes and misses filled into the response
  (`createResponse_exclusive_AA.cxx`); per-bin (pT1, pT2) prior from one primer pass; 2 iterations in every class;
  leading 30-43.2 GeV, reco underflow bin 25-30 GeV, truth leading floor 8.4 GeV.
- **Code:** `condor/analysis/unfold.{job,sh}` per class: `macros/analysis/unfolding/make_rundir.sh`,
  `macros/analysis/run_one_update.sh` (response, `unfoldData_noempty_AA.cxx`, prior update `unfoldDataStatPrior_AA.C`, final
  pass), statistical toys (`unfoldDataStat_noempty_AA.cxx`, `unfoldDataUncertainties_noempty_AA.cxx`).
- **Values:** `configs/unfolding/binning_AA.config`.
- **Produced:** `output/unfolding/<run base>/A1_scaled/perbin/one_update_perbin`.

## 8. Systematics and tables
- **Does:** every variation is a full re-unfolding at the fixed nominal prior, one config per variation
  (`configs/unfolding/binning_<name>_AA.config`). JES +-2.6 % and JER +-2.4 points: per-side signed envelope (per x_J bin,
  upper side = max(0, up, down), lower side = max(0, -up, -down)), not symmetrized. Prior: reweighting at half strength,
  symmetric. Combinatoric: quadrature of level +-1 sigma, v22 and v33 fit errors, and the largest of the fit-range / source
  variants. The combinatoric non-closure in pT2 is a cross check and not in the total. Totals: quadratic sums per side.
- **Code:** `macros/analysis/unfolding/xjSystematics.C`, `plotting/make_results.sh`.
- **Produced:** `<run base>/sys/A1_scaled_perbin_w30{.txt,_mean.txt,.root}`:

  | Class | <x_J> | stat | sys |
  |---|---|---|---|
  | 0-10 % | 0.5920 | 0.0073 | +0.0336 -0.0343 |
  | 10-30 % | 0.6694 | 0.0049 | +0.0104 -0.0066 |
  | 30-50 % | 0.7000 | 0.0064 | +0.0067 -0.0050 |
  | 50-90 % | 0.7365 | 0.0081 | +0.0054 -0.0049 |

  0-10 % and 10-30 % do not pass the refolding test (`OUTSTANDING.md`, item 1).

## 9. Cross checks kept here (not part of the result)
`macros/analysis/crosschecks/`: combinatoric closure at reco level in simulation (`comb_closure_*.C`,
`condor/analysis/comb_closure.{job,sh}`), flavor split of the response (`split_flavor_f84.C`, `xjFlavorCompare.C`,
`scripts/make_flavor_split.sh`), reco control distributions (`control_reco.C`), per-bin JES diagnostic
(`jes_perbin_diag.C`). Bunch selection: `bunch=main|sat` of `condor/analysis/unfold.job`. They were renamed and re-pointed
in the cleanup and not rerun (`CLEANUP_REPORT.md`).
