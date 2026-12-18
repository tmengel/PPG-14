# Where the analysis decisions are set

> **2026-12-17 evening:** the nominal is A2W_AAJES_IS (Tanner 12-17); its settings are in section 0 below and in `docs/NOMINAL_A2W_AAJES_IS_20261217.md`. Sections 1-7 describe the earlier stages (see the next note).

> **2026-12-17:** the nominal is now the A2W_JER_SUMW chain; its analysis stage (unfolding, systematics, response weight) is set in `condor/analysis/unfold.sh` and `configs/unfolding`, see `docs/NOMINAL_A2W_20261217.md`. What this file says about the analysis stage describes the archived A1_scaled stage (`../archive/full-analysis/analysis_stage_a1_20261216/`); the data stage is unchanged.

One row per decision: the file and key (or line of code) that sets it, the nominal value, and how to change it. Paths are
relative to `full-analysis/`. Written 2026-12-16 from the files as committed; rows on the in-situ factor, the JER and the
systematics updated 12-16 after the order of that day (switches, file modes).

**The stored tables (0.5920 / 0.6694 / 0.7000 / 0.7365) are the result with the in-situ constant 0.935 and the flat JER
6.0 +- 2.4 points.** The defaults of `configs/analysis.config` are now the file modes (`INSITU_SOURCE: file`,
`JER_SOURCE: file`); no result exists with them. `DIJET_MODE=stored` before `source setup.sh` reads
`configs/stored_result.config` on top (`constant`, `flat`) and reproduces the stored tables; the benchmark runs in that
mode. Steps for a result with the new defaults: `docs/RERUN_NEW_NOMINAL.md`.

Three kinds of place:
- **config**: a key of a text file; change the value, nothing else. `configs/analysis.config` (data pre-processing),
  `configs/unfolding/binning_AA.config` (unfolding; after a change run `configs/unfolding/make_variations.sh`, which
  rewrites the variation files), `configs/paths/{data,sim,analysis}.env` (inputs; every variable can be overridden from
  the shell before `source setup.sh`).
- **code**: a constant or argument in a macro or wrapper. Named with its file; a change is an edit of that file.
- **not in the chain**: no setting exists; said plainly.

A setting of an early step acts only when that step is rerun: the stored trees, response sets and efficiency on tg01 were
made with the values listed here. Order of the steps: `ANALYSIS_STEPS.md`.

## 0. A2W_AAJES_IS nominal (2026-12-17, ppg14 worker w1)

All values are fixed in the files named; none is a key of `configs/analysis.config`.

| Decision | Nominal | Set in | Kind |
|---|---|---|---|
| In-situ factor (data only) | divide by 0.9311 (`fJES_pa_R03` of `jes_insitu_v3.root`) | `configs/analysis.config` `INSITU_SOURCE: file`, read by `macros/preprocessing/data/data_tree_v2.C` and `macros/preprocessing/efficiency/dijet_ntuple_v2.C` | config |
| Residual Au+Au JES | pT -> c(class, pT, f_EM) x pT, on data (after the in-situ factor) and on the simulation's calibrated reco pT | `AAJES_FILE` (default `output/calibrations/aa_residual_jes/aa_residual_jes_v1.root`) in `condor/data/aajes_chunk_v1.sh`, `condor/sim/match_aajes_v1.sh` | environment |
| Residual JES derivation | Gaussian core fit +-1.5 sigma of calib / truth per class, EM-fraction bin (5 bins), truth pT; mu = a + b / pT + c / pT^2, inverted | `macros/calibrations/aa_residual_jes/aa_residual_jes_v1.C` | code |
| JER | `JERSmear_dlis_2026-12-09.root` nominal; jerUp / jerDn response sets for the JER systematic | `JER_FILE` in `condor/sim/match_aajes_v1.sh`; set chosen by `unfold_task_v2.sh` | environment / code |
| UE term | from the event's HIJING-only sum E_T, clamped at 0 | `UE_TABLE` in `condor/sim/match_aajes_v1.sh` | environment |
| Response weight | class cut x z-vertex x in-class sum E_T to `h_sumeTue_signal_c<c>` of `output/calibrations/response_weights/data_targets_signal_v1.root` | `DESK_RESP_WEIGHT=classsumet` in `condor/analysis/unfold_v3.sh` | code |
| Inputs of the unfolding | data `N/../desk03_aaJES_20261217/data_v2`, response `N/a2w_aajes_is_20261217/response_sets` | `condor/analysis/unfold_v3.sh` | code |
| Unfolding configuration | binning, trend2 constants (`trendcov_data127cnn.txt`), per-bin prior, iterations 2 / 2 / 2 / 2, window 30-43.2 GeV | `configs/unfolding_aajes_is/binning_AA.config` | config |
| Variations | posJES / negJES +-2.6 %, posJER / negJER, COMB*, PRIMER2_nominal (first pass, written by every nominal run); PRIORJEWD (PRIOR_MODE 4, PRIOR_SOURCE JEWDTGT) only for the superseded record | `configs/unfolding_aajes_is/binning_<name>_AA.config`; task lists `condor/analysis/list_aajes_is_*.txt` | config |
| Systematic total | JES, JER (mean of the envelope), comb = max(NSB, NR20, NR04) (+) level (+) fit2 (+) fit3, prior update \|PRIMER2_nominal / nominal - 1\|; symmetric, quadrature (Tanner 12-17 final; lower bound of the prior bias at the x_J extremes in 0-30 %) | `macros/analysis/unfolding/unfold_sys_v3.C` | code |
| Not in the total | JEWEL prior, mirrored response (superseded recipe `unfold_sys_v2.C`), comb non-closure (COMBPT2Up/Dn), iterations, UE, response model, projection, parton tag | `unfold_sys_v3.C` | code |
| Quoted <x_J> and stat | `xjSystematics.C`, truth window bins 8-10 in every class | `plotting/make_results_aajes_v2.sh` | code |
| Mirrored-response inputs (superseded record only) | class-0 nominals of desk03's `MIRROR_A2WN`, `A2W_V11_SUMW` | `MIRROR_BASE` in `plotting/make_results_aajes_v1.sh` (default `N/a2w_aajes_is_20261217/mirror_inputs`) | environment |

## 1. Global analysis settings

| Decision | Nominal | Set in | Kind |
|---|---|---|---|
| Centrality classes | 0-10, 10-30, 30-50, 50-90 % | `src/dijetana/read_binning.h`, `get_centrality_bins()` and `centrality_bins = 4`; repeated as `ce[5]` in `macros/analysis/unfolding/xjSystematics.C`, `macros/analysis/combinatoric/a3_trend_allpt1.C`, `macros/analysis/crosschecks/{control_reco,xjFlavorCompare}.C`; class index 0-3 is the argument of `condor/analysis/unfold.sh` | code (no key) |
| Centrality of the nine late runs | neighbour table | `CENT_TABLE_NINE` in `configs/paths/data.env` | config |
| z-vertex selection | \|z\| < 60 cm | data pass: `MAX_ABS_ZVTX` in `configs/analysis.config`; tree maker: `set_zvtx_max(60.)` and `set_zmax(60.)` in `macros/fun4all/data/Fun4All_DijetTree_Data.C` | config + code (keep equal) |
| Jet reconstruction | anti-kT R = 0.3 tower jets, two-pass rho subtraction without flow (`rhonf`) | collections and `set_JetRadius(0.3)` in `macros/fun4all/data/Fun4All_DijetTree_Data.C` (same in `macros/fun4all/sim/Fun4All_DijetTree_{Embed,MDC2}.C`), switches in `macros/fun4all/common/HIJetReco.C`; the collection used downstream is the argument `"rhonf"` in `condor/data/perrun.sh` and the file names `*_rhonf_*`; `cone_size = 3` is an argument default of the unfolding macros | code |
| Rho / UE payloads of the subtraction | candidate 6 code, v4 payloads | `DATA_RHO_CALIB`, `DATA_KNEE_TABLE` (`data.env`); `EMBED_CALIB`, `MDC2_CALIB` (`sim.env`) | config |
| Jet acceptance in eta | z-dependent calorimeter acceptance (`jet_accept_eta`) | lambda `accept_eta` in `macros/preprocessing/data/data_tree.C` and `macros/preprocessing/matching/sim_match_calib.C`; fallback \|eta\| < 0.8 in `makeUnfoldingHists.C` / `getBackground.C` when the branch is missing | code |
| Dijet delta-phi cut | \|delta phi\| > 7 pi / 8 | `dphi_top`, `dphi_bottom` in `binning_AA.config`; the pairing macro `macros/preprocessing/matching/dijet_pair_matching.C` has its own 7 pi / 8 | config + code |
| JES calibration | EM-fraction-dependent calibration from the CDB | `jc->set_UseEMfracCalib( method == "emfrac" )` in the three Fun4All macros; payload chosen by the CDB tag (`DIJET_CDBTAG` of `setup.sh`: calo004 data, MDC2 simulation), no file path of ours; the branch read downstream is `rhonf_jet_calib_emfrac_pT` (`data_tree.C`, `dijet_ntuple.C`, `sim_match_calib.C`) | code + CDB tag |
| In-situ factor, data jets only | `INSITU_SOURCE: file`: pT / f( pT ), f = `INSITU_FUNCTION` of `INSITU_FILE` (0.9311 for 10.5-91 GeV, clamped outside); `constant`: pT / `INSITU_DIVISOR` (0.935, the stored result) | `configs/analysis.config`, read by `data_tree.C` and `dijet_ntuple.C`; never applied to simulation, no multiply option exists; `docs/CALIBRATIONS.md` | config |
| pT binning (truth = reco grid) | 15 bins from 7 GeV, ratio 1.19951, one edge at 30 GeV | `nbins`, `minimum`, `alpha`, `fixed` in `binning_AA.config` | config |
| Truth floor | 8.4 GeV (first edge above 8.0) | `truth_leading_goal`, `truth_subleading_goal` in `binning_AA.config`. In the code the floor gates only QA fills; the truth range of the response is set by the response trimming (section 5) | config |
| Reco region and underflow bin | reco leading from 25 GeV, one underflow bin 25-30 GeV | `reco_leading_bin_buffer` (6), `reco_subleading_bin_buffer` (1) in `binning_AA.config` | config |
| Measurement region | leading from 30 GeV | `measure_leading_bin_buffer` (7), `measure_subleading_bin_buffer` (2) in `binning_AA.config` | config |
| Leading window of the result | 30-43.2 GeV, all classes | the string `"8,10;8,10;8,10;8,10"` in `plotting/make_results.sh` (argument `windows` of `xjSystematics.C`) | code |
| x_J range of <x_J> | 0.28-1.0 | `xmean` in `xjSystematics.C` (`x < 0.28 \|\| x > 1.0`); first shown bin `first_xj` in `binning_AA.config` | code |
| Jet pT thresholds of the data pass | stored from 5 GeV, event needs 20 GeV; ntuple 7 / 20 GeV | `DATA_TREE_MIN_*`, `NTUPLE_MIN_*` in `configs/analysis.config` | config |
| Release, CDB tag | ana.589, calo004 (MDC2 for simulation) | `setup.sh` (`DIJET_RELEASE`, `DIJET_CDBTAG`) | config |

## 2. Data

| Decision | Nominal | Set in | Kind |
|---|---|---|---|
| Runs | 127 = 118 "main" + 9 "nine" | segment lists `DATA_JOBS_MAIN`, `DATA_JOBS_NINE`; run tables `DATA_RUNTABLE_MAIN`, `DATA_RUNTABLE_NINE`; run groups `DATA_RUN_GROUPS_MAIN`, `DATA_RUN_GROUPS_NINE`; expected count `DATA_NRUNS` (all in `configs/paths/data.env`). The merge writes `runs_merged.txt` next to the merged file | config (lists) |
| Dropping runs without a new merge | none | key `RUNVETO` of `binning_AA.config` (not in the file; comma list read by `makeUnfoldingHists.C`) | config |
| Merged data file the unfolding reads | `N/candidate_v002_127cnn/data/unfold_input_rhonf_emf_div.root` | `AUAU_DATA_FILE` (`analysis.env`), from `DATA_MERGED` (`data.env`) | config |
| Trigger bits | GL1 scaled bits 10, 12, 13, 14 | `DATA_TRIGGER_BITS` in `data.env`, passed by `condor/data/make_trees.sh` to `Fun4All_DijetTree_Data.C` | config |
| Bunches | main + the two +-5 ns bunches | `BUNCH` in `binning_AA.config` (-1 all, 0 main, 1 satellites), applied in `makeUnfoldingHists.C`; for a cross check `bunch=main` or `bunch=sat` with a `tb` of its own in `condor/analysis/unfold.job` (the wrapper copies the configs with the key set; main takes the `_main_notube` efficiency) | config |
| MBD TDC-flag veto | on | `UNTIMEDVETO: 1` in `binning_AA.config`; also in the tree maker's event selection | config + code |
| Main-bunch t0 window | \|t0 - t0(run)\| < 7.5 ns | `Fun4All_DijetTree_Data.C` (RhoUECalibEventVeto), t0 per run from `DATA_KNEE_TABLE` | code |
| Input DSTs | DST_CALOFITTING `ana588_pcdb004_v001` | the segment lists above | config (lists) |

## 3. Combinatoric subtraction

| Decision | Nominal | Set in | Kind |
|---|---|---|---|
| Method | flow-modulated background, v22 and v33 as linear trends in pT2 with a plateau | `FLOW: 1` and the keys `FLOW_A2_TREND_C<c>`, `FLOW_A3_TREND_C<c>`, `_COV_`, `_MAX_` in `binning_AA.config`; code `macros/analysis/unfolding/makeUnfoldingHists.C` | config |
| Trend calibration file | fit on the 127-run data | `configs/unfolding/trendcov_data127cnn.txt` is the record of the fit; the values that act are the keys above (copied by hand). Re-derivation: `macros/analysis/combinatoric/run_trend.sh` (output below `COMB_DIR` of `analysis.env`), then copy the printed lines into `binning_AA.config` and run `make_variations.sh` | config |
| Level | scaled to the delta-phi sideband | `FLOW_NORM_MODE: 1` in `binning_AA.config` | config |
| Fit range, sideband | fit 0-2.5; level sideband 0.8-2.5 in delta phi; shape from pairs with an eta gap > 0.8 | fit: `flow_fit_low`, `flow_fit_high` defaults in `src/dijetana/read_binning.h`, overridden by keys `FLOW_FIT_LOW`, `FLOW_FIT_HIGH`; sideband: `zyam_region_low`, `zyam_region_high` and eta gap `etacut_bkg` in `read_binning.h` (no key) | code default, config override for the fit |
| 50-90 % | flow nominal; flat is the labelled variation `COMBFLAT3` | `FLOW_A*_TREND_C3` keys; `COMBFLAT3` row of `make_variations.sh`, run for class 3 only in `unfold.sh` | config |

## 4. Sub-leading jet efficiency (SLE)

| Decision | Nominal | Set in | Kind |
|---|---|---|---|
| Method | Poisson probability that no other jet hides the sub-leading jet; 1 / eff per pT2 bin on the subtracted data | `macros/preprocessing/efficiency/subleading_eff.C` (formula in its header), run by `condor/data/merge.sh` on the ntuple of `dijet_ntuple.C` | code |
| File the unfolding reads | all three bunch classes (`_notube`) | `SUBLEADING_EFF_FILE` in `configs/analysis.config` (file in `output/calibrations/efficiency/`), exported as `UNFOLD_EFF_FILE` by `analysis.env`; copied into the run directory by `macros/analysis/unfolding/make_rundir.sh`, applied in `makeUnfoldingHists.C` | config |
| On / off | on | no switch | not in the chain |

## 5. Response

| Decision | Nominal | Set in | Kind |
|---|---|---|---|
| Scheme (tower scaling, fill) | `A1_scaled`: scaled HIJING towers | response store `UNFOLD_SIM_BASE` (`analysis.env`) and `RESPONSE_STORE` (`sim.env`); the scales themselves are `EMBED_HIJ_SCALE` (1.00, 1.29, 1.32) and `MDC2_HIJ_SCALE` in `sim.env`, with the matching UE payloads `EMBED_CALIB`, `MDC2_CALIB`. The file suffix `_scaled.root` and the run-directory name `A1_scaled` are written in `condor/sim/match.sh` and `condor/analysis/unfold.sh`: an unscaled response needs its own store and these names changed | config + code |
| Samples (pT-hat) | jet5, jet10 (x4), jet15 (x2), jet20 (x2), jet30 (x2), jet40, jet50; stitched on the truth leading pT | `SAMPLES`, `XSEC_<S>`, `SAMPLE_LO_<S>`, `SAMPLE_MAX`, `SAMPLE_TURNON`, `SAMPLE_COMBINE`, `SAMPLE_REF` in `binning_AA.config`; which samples are matched: `condor/sim/match_groups.txt` | config |
| Matching scheme | exclusive leading pair, truth pair = two hardest truth jets | `macros/preprocessing/matching/dijet_pair_matching.C` (algorithm in its header); thresholds per sample in `condor/sim/match.sh` (reco 17.38 / 7.0 GeV, truth 7 GeV for the jet5 / jet10 samples) | code |
| Fill / Miss / Fake / FakeMiss | Fill = reco pair is the truth pair; Miss = no reco candidate; Fake = no truth candidate; FakeMiss = both, wrong jets (counted as fake and as miss) | assigned in `dijet_pair_matching.C` (branch `category`); used in `macros/analysis/unfolding/createResponse_exclusive_AA.cxx` (`real_pair`, `miss_pair`, `fake_pair`) | code |
| Fake handling in the unfolding | fakes = measured minus the projection of the response; `handleFakes = true` | last argument of every `RooUnfoldBayes( ..., false, true )` in `createResponse_exclusive_AA.cxx` and `unfoldData_noempty_AA.cxx` (and the toy macros) | code |
| JER smearing | `JER_SOURCE: file`: per jet from the histogram `JER_HIST_NOMINAL` of `JER_FILE` at the truth pT (`JER_HIST_UP`, `JER_HIST_DOWN` for the variation sets); `flat`: `JER_FLAT` 6.0 % and `JER_STEP` 2.4 points (the stored result). Added when the response trees are matched | `configs/analysis.config`, used by `condor/sim/match.sh`; `JERSMEAR: 0` in `binning_AA.config` means nothing more is added in the response macro | config |
| UE term of the JER | per centrality class (`UE_TERM_MODE: class`; `sumet` = by HIJING reco sum E_T), from min-bias random cones, negative set to 0 | `UE_TERM_FILE`, `UE_TERM_MODE` in `configs/analysis.config`; made by `macros/preprocessing/ue_smearing/` | config |
| Event weight and class cut | class cut on the simulation, weight z-vertex x centrality | `RESP_EVENT_WEIGHT: cent` in `binning_AA.config` (`sumet` = no class cut, z-vertex x sum-E_T weight; a record). Code: `DO_CENT_CUT`, `DO_SUMET_EVENT_WEIGHT` in `createResponse_exclusive_AA.cxx`; weights made by `getCentralityReweighting.C` in the run directory. `unfold.sh` stops if the log does not show `cent` | config |
| Prior | per (pT1, pT2) truth bin, reweighted to the unweighted-prior result | `PRIOR_SPACE: perbin` (`xj` = x_J-shape prior, a record) in `binning_AA.config`. `unfold.sh` stops if the log does not show `perbin` | config |
| Primer file | the unweighted-prior unfolding of the same run | not an input: `unfolding_hists/unfolding_hists_AA_cent_<c>_r03_PRIMER2_nominal.root` in the run directory, made by passes 1 and 2 of `macros/analysis/run_one_update.sh`; another source through the keys `PRIOR_SOURCE`, `PRIOR_MODE` (read by `read_binning.h`, not in the file) | code |
| Response trimming | a truth bin is kept with at least 5 unweighted matched fills into the kept reco bins | `minentries`, `minentries_link` (and `minentries_truth`, default = `minentries`) in `binning_AA.config` | config |

## 6. Unfolding

| Decision | Nominal | Set in | Kind |
|---|---|---|---|
| Primer iterations (iterations of the unweighted-prior result the prior is made from) | 2 | `PRIOR_TARGET_ITERATIONS` in `binning_AA.config`; read by `run_one_update.sh` and `unfold.sh`, which check the log | config |
| Nominal iterations | 2 in all four classes | `BAYES_ITERATIONS` in `binning_AA.config`; one value for all classes (a per-class value needs code) | config |
| Iterations stored | 1-10 | argument `10` of the macro calls in `run_one_update.sh` and `unfold.sh` | code |
| Statistical error | toys of `unfoldDataStat_noempty_AA.cxx` and toys that re-derive the prior (200 toys, seed 4357) | calls of both macros in `macros/analysis/run_one_update.sh`; method choice in `xjSystematics.C` | code |
| Run base and output | `output/unfolding/final_trend2_127cnn_it2222` | `UNFOLD_RUN_BASE` in `analysis.env`, or `tb=<name>` in `condor/analysis/unfold.job` | config |

## 7. Systematics

Each source has a switch `SYS_<SOURCE>: 0 | 1` in `configs/analysis.config`, read by `condor/analysis/unfold.sh` (the
variation is run) and by `macros/analysis/unfolding/xjSystematics.C` (it enters the total; a source that is on without
its outputs is an error). `SYS_RUN_AS_CROSSCHECK` lists sources that are run and tabulated without entering the total.
Sizes are rows of `configs/unfolding/make_variations.sh`. Sources without a rule for the uncertainty cannot be set to 1
(`unfold.sh` stops); their options are in `docs/SYSTEMATICS_OPTIONS.md`, none is chosen.

| Source | State | Size set in | In the total |
|---|---|---|---|
| JES up, down | **enabled** | `JES: +-0.026` in `make_variations.sh` (`posJES`, `negJES`) | per-side envelope, not symmetrized |
| JES, additional qq / gg term | `SYS_FLAVOR: 0`, `SYS_FLAVOR_RULE: none` (no rule decided). When on: added in quadrature per side into the JES entry, no column or curve of its own (`docs/SYSTEMATICS_OPTIONS.md`). **Cross check**: `XCHECK=flavor` of `unfold.sh` (variations `QQ`, `QGGG`, `MIX38`; response set `UNFOLD_FLAVOR_SIM_BASE`), `crosschecks/{split_flavor_f84,xjFlavorCompare}.C` | `FLAVOR`, `FLAVOR_QQ_FRAC`, `FLAVOR_MIX_QQ_FRACTION` | no |
| JER up, down | **enabled** | `JER_STEP` (0.024) in `sim.env` makes the response sets `POSJER_SET`, `NEGJER_SET` (`analysis.env`); `JER: +-0.024` in `make_variations.sh` names the variation | per-side envelope, not symmetrized |
| In-situ factor uncertainty | `SYS_INSITU: 0` (**off**; next to the flat 2.6 % JES it may double count, undecided) | `posINSITU`, `negINSITU` (`JES_INSITU_SIGN: +-1`): reco pT of the simulation scaled by 1 +- `INSITU_ERR_UP/DOWN`( pT ) | per side, when on: added in quadrature into the JES entry, no column or curve of its own |
| Comb v22, v33 fit errors | **enabled** | `COMBFIT2Up/Dn`, `COMBFIT3Up/Dn` (`FLOW_ERR_SHIFT: +-1`, `FLOW_ERR_WHICH`), errors from the `_COV_` keys | mean of \|up\|, \|down\| each, in quadrature |
| Comb level | **enabled** | `COMBLVLUp/Down` (`FLOW_LEVEL_SHIFT: +-1` sigma of the sideband count) | mean of \|up\|, \|down\|, in quadrature |
| Comb shape (fit range, source) | **enabled** | `COMBNR04` (`FLOW_FIT_LOW: 0.4`), `COMBNR20` (`FLOW_FIT_HIGH: 2.0`), `COMBNSB` (`FLOW_FIT_SOURCE: 1`) | largest of the three, in quadrature |
| Comb flat background, 50-90 % | run for class 3, **labelled variation** | `COMBFLAT3` | no |
| Comb non-closure in pT2 (nc) | run, **cross check** | `COMBPT2Up/Dn`: `COMB_NC_SIGN` and the table `configs/unfolding/comb_nonclosure.txt` | no: listed and given as a second total "tot+nc" (argument `ncdir` of `xjSystematics.C`, set in `plotting/make_results.sh`; empty string = off) |
| Inclusive selection | `SYS_INCLUSIVE: 0`, no rule. **Cross check**: listed in `SYS_RUN_AS_CROSSCHECK` it is run by `unfold.sh` (run directory `inclusive_perbin`, `createResponse_inclusive_AA.cxx`, the `inclusive/` response trees of `dijet_pair_matching_inclusive.C`) | `INCLUSIVE: 1` | no |
| Prior dependence | **enabled** at 50 % | `PRIOR: 1` (`prior` row of `make_variations.sh`) with `PRIOR_SYS_FRACTION: 0.5` in `binning_AA.config`; 1.0 = full reweighting. `unfold.sh` checks "Prior fraction: 0.5" in the log: change that line with the key | symmetric, \|shift\| |
| Unfolding iterations | `SYS_ITERATIONS: 0`, no rule; results of 1-10 iterations are stored in every run directory | - | no |
| Non-closure of the response (refold) | `SYS_RESPONSE_NONCLOSURE: 0`, no rule. Cross check `crosschecks/refold_lead.C` | - | no |
| Finite (pT1, pT2) -> x_J projection | `SYS_PROJECTION: 0`, no rule. Cross check `crosschecks/xj_projection.C` | - | no |
| Bunch, main vs +-5 ns | `SYS_BUNCH: 0`, no rule. **Cross check**: `bunch=main`, `bunch=sat` in `unfold.job` give two results to compare | key `BUNCH` | no |
| UE term of the JER, efficiency correction | **not in the chain** as systematics | - | no |

Combination rule (all in `xjSystematics.C`): total per side = quadrature of JES, JER (per side), prior and comb
(symmetric); the same rules on the shifts of <x_J>. Every variation is a full re-unfolding with the prior target of
the nominal (`unfold.sh`, function `variation`).

## Not configurable without an edit (summary)

The eta acceptance (from the calorimeter geometry and the z vertex, `accept_jet_eta` of the tree macros); the matching
algorithm and its categories; the combination rules of the systematic sources (which sources enter is the `SYS_*` keys).

Keys since 12-16 (`configs/analysis.config` unless said): `CENTRALITY_EDGES`, `JET_RADIUS`, `JET_COLLECTION`,
`RESPONSE_SCHEME` (directory of the response store and of the run base), `RESPONSE_TOWER_SUFFIX`, `RESULT_LEADING_BINS`
(8,10 = 30-43.2 GeV), `MEAN_XJ_MIN`, `MEAN_XJ_MAX`; `BAYES_ITERATIONS_C<class>` in `binning_AA.config` replaces
`BAYES_ITERATIONS` for one class. `PRIOR_TARGET_ITERATIONS` is one value for all classes.
