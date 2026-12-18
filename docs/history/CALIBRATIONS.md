# Calibrations and small inputs of `full-analysis`

State of 2026-12-16 (cleanup worker; order of Tanner of 12-16, package 3). **The table describes the stored result
(`cleanup_final_20261215`: in-situ constant 0.935, flat JER 6.0 %).** Tanner, 12-16 (addendum 1): the nominal becomes the
in-situ factor from the file (0.9311 for R = 0.3, still a division, data only) and the pT-dependent JER from the file; the
combinatoric trends and the UE term are read from files under `output/calibrations/{combinatoric,ue_term}/`. These are
set up (milestone 2, 12-16) and are the defaults of `configs/analysis.config`; `DIJET_MODE=stored` selects the stored settings. Nothing is re-run. The rows below name both. "Opened" means: a script or macro of the
nominal chain opens the file with the default settings (grep of `condor/`, `macros/`, `configs/`, `scripts/`,
`plotting/`). `R` = `/sphenix/user/tmengel/jstgtf03/calibrations/rho_ue_cdb_v4` (the rho_v4 calibration
directory; read only, nothing is copied from it). Paths are relative to `full-analysis/`.

## Answer to Tanner's list

| Statement | Finding |
|---|---|
| Fun4All data: none of ours; t0 from the CDB; knee, s-map and UE payloads in the rho_v4 files; in-situ a constant | State of 12-16 (addendum 5). **Knee**: the rho_v4 payload per run, by path (`DATA_KNEE_PAYLOAD_DIR` = `/sphenix/user/tmengel/jstgtf03/calibrations/rho_ue_cdb_v4/JET_RHO_MBDQ_KNEE/run2auau/jet_rho_mbdq_knee_<run>.root`; no fallback; equal by value to the former `knee_v6.txt` for all 127 runs). Q' = Q_MBD / knee indexes the s-map and the UE payload in `DetermineTowerRho` / `TowerRhoToBackground`, i.e. it enters the jet pT. **t0**: the data macro runs `MbdReco` on the stored `MbdRawContainer`, so the MBD time, charge and vertex of the trees are reconstructed in the macro with the MBD calibrations of calo004; the bunch class of an event (main, satellites; other events are rejected) comes from the `MinimumBiasClassifier` in the 112 runs whose calo004 `CentralityScale` payload has bunch classes (`t0offset`, `_m5`, `_p5` leaves). For the 15 runs whose payload has none (54423, 54485, 54487, 54488, 54591, 54932 and the nine late runs) `RhoUECalibEventVeto` subtracts the main-bunch t0 of the run, read from `output/calibrations/data/t0_fallback/t0_fallback.txt` (`DATA_T0_FALLBACK`), and sets the class from t0' (\|t0'\| < 2.5 ns main, up to 7.5 ns satellites). So the t0 is not from the CDB only for these 15 runs. Check: `T` of 3000 events identical to the stored trees for runs 54361 and 54485; details in `output/calibrations/data/t0_fallback/README.md`. The s-map and UE payloads are files of `R`, named per run in the run tables. JES: CDB EM-fraction calibration by the tag calo004. In-situ: `INSITU_SOURCE` (`file`: `fJES_pa_R03` of `jes_insitu_v3.root`, 0.9311, division, data only; `constant`: 0.935, the stored result) |
| Fun4All sim: knee, s-map and UE payloads per sample; no duplicates of rho_v4 | Embedding and MDC2 each have one payload directory here. Two embedding files are byte-identical copies of files in `R` (table below); the masked UE payload, the EMCal mask and both MDC2 payloads are self-made and exist only here |
| Combinatoric: trends in pT2 for both simulation samples and data | Data: yes (keys `FLOW_A2/A3_TREND*_C<c>` in `configs/unfolding/binning_AA.config`, record `configs/unfolding/trendcov_data127cnn.txt`). Simulation (state before 2026-12-16; now `output/calibrations/combinatoric/sim_A1_closure_v8/trend.config`, row below): no trend table existed, neither here nor in the working area (searched `configs/`, `output/combinatoric`, `slides/comb_*`). `condor/analysis/comb_closure.sh` runs with the data config. A table per simulation sample would be written by `macros/analysis/crosschecks/comb_closure_plots.C` (`trendcov_<tag>.txt`); not produced |
| UE term for A1_scaled, A1_unscaled, A2w | `ueterm_{A1_scaled, A1_unscaled, A2_scaled, A2_unscaled}` exist. **A2w has no own term**: `A2w_unscaled` = the pairs of `A2_unscaled` (term `ueterm_A2_unscaled`) plus a HIJING sum-E_T weight (working area `condor/sim/cand_match_v12*`) |
| HIJING truth-to-reco E_T map | `output/ue_smearing/ue_mb_lead24_20261213/map_mb_<scaled,unscaled>_<vtx,eta>_v3.txt`. Read only by the working-area macros of the A2w and B fills (`mdc2_hijsumet_friend_v{2,3}.C`); not by A1_scaled and by no code in `full-analysis`. The files without `_v3` are marked wrong in the README of that directory |

## Table

| Calibration | File | Made by | Used by | In the nominal |
|---|---|---|---|---|
| MBD charge knee per run | rho_v4 payload by path (`DATA_KNEE_PAYLOAD_DIR`, read only, not copied) | rho_v4 calibration (`RhoUECalibPayload::FitMbdKnees`) | data trees (`Fun4All_DijetTree_Data.C`: rho / UE modules) | yes |
| Main-bunch t0 of the 15 runs without a calo004 centrality payload | `output/calibrations/data/t0_fallback/t0_fallback.txt` (`DATA_T0_FALLBACK`) | values of the former knee table | `RhoUECalibEventVeto` (bunch class) | yes |
| Former knee and t0 table | `output/calibrations/data/rho_v4_cand6_20261211/knee_v6.txt` (`DATA_KNEE_TABLE`) | rho_v4 calibration | nothing (record; source of the t0 file) | no |
| Run tables (s-map and UE payload per run, flag) | `.../rho_v4_cand6_20261211/runtable_v7.txt` (118), `runtable_v7_nine.txt` (9) | rho_v4 calibration | data trees (`condor/data/make_trees.sh`) | yes |
| Tower shape (s-map), data | `R/JET_RHO_TOWER_SHAPE/...` (per run, path in the run table) | rho_v4 calibration | data trees | yes (read from `R`) |
| rho / UE calibration, data | `R/JET_RHO_UE_CALIB/...` (per run) | rho_v4 calibration | data trees | yes (read from `R`) |
| JES, EM-fraction dependent | CDB, tag calo004 (MDC2 for simulation) | calo group | data and simulation trees | yes (CDB) |
| In-situ factor | constant `INSITU_DIVISOR: 0.935` in `configs/analysis.config` | Tanner's decision of 12-11 | `data_tree.C`, `dijet_ntuple.C` (data only, division) | yes |
| In-situ functions (file) | `output/calibrations/insitu/jes_insitu_v3.root` (`fJES_pa_R03` = 0.9311, `gJES_err_{up,down}_R03`), `funcs_insitu.root` | copy of the CDB JES_Insitu v3 | nothing yet (reader `INSITU_SOURCE: file` is package 4; default stays the constant) | no |
| Centrality, nine late runs | `$N/centcalib_lead24_20261213/tables/centcalib_tables_nn_v1.root` (tg01) | `centcalib_{skim,derive,table}.C` | `data_tree.C`, `dijet_ntuple.C` for group nine | yes (tg01) |
| Embedding: knee | `output/calibrations/sim/rho_v4_emb_scaled_20261211/knee.txt` | rho_v4 calibration (embedding) | embedding trees | yes |
| Embedding: s-map | `.../rho_v4_emb_scaled_20261211/smap_payload_emb_unscaled_v4.root` | rho_v4; **identical (md5) to** `R/JET_RHO_TOWER_SHAPE_EMB/jet_rho_tower_shape_emb_hijing31_unscaled_v4_000030_000031.root` | embedding trees | yes |
| Embedding: UE payload with the EMCal mask of run 54424 | `.../rho_ue_payload_emb_scaled_mask54424_v4.root` | self-made (`make_masked_payload.C`, working area) | embedding trees (`EMCAL_MASK=54424`) | yes |
| Embedding: EMCal dead-tower mask | `.../emcal_mask_54424.root` | self-made | embedding trees | yes |
| Embedding: UE payload without mask | `.../rho_ue_payload_emb_scaled_v4.root` | rho_v4; **identical (md5) to** `R/JET_RHO_UE_CALIB_EMB_SCALED/jet_rho_ue_calib_emb_hijing31_scaled_v4_000030_000031.root` | only with `EMCAL_MASK` empty | no |
| MDC2: knee, s-map, UE payload | `output/calibrations/sim/rho_v4_mdc2_central_20261211/{knee.txt, smap_payload.root, rho_ue_payload.root}` | self-made (`condor/sim/mdc2_ue_central.job`, `macros/calibrations/mdc2_ue_central`); no copy in `R` | MDC2 trees | yes |
| MDC2: knee of the calibration pass | `output/calibrations/sim/rho_cand4_mdc2_central_20261209/knee.txt` | 12-09 | only the re-derivation of the MDC2 payload (`mdc2_ue_payload.sh`, `mdc2_ue_central.job`) | no (re-derivation input) |
| Simulation centrality scales | `output/calibrations/sim/centrality_sim/cdb_centrality{,_scale,_vertex_scale}_1.root` | copies of CDB payloads | `Fun4All_DijetTree_MDC2.C`, MDC2 UE calibration | yes |
| JES payload copy | `output/calibrations/jes/JES_Calib_Default_47289-53864_v6.root`, `output/calibrations/sim/jes/` (same file) | copy of the CDB payload | nothing | no |
| JER, flat | `JER_FLAT=0.060`, `JER_STEP=0.024` in `configs/paths/sim.env` | Tanner's decision | `condor/sim/match.sh` (sets nom, jerUp, jerDn) | yes |
| JER, pT dependent (file) | `output/calibrations/jer/JERSmear_dlis_2026-12-09.root` (`h_jer_smear_r03_EMfracJES_{nominal,sysup,sysdown}`, 3-100 GeV, evaluated at the truth pT, first / last bin outside) | D. Lis, copy | `sim_match_calib.C` through `condor/sim/match.sh` (`JER_SOURCE: file`) | new nominal (not yet run); stored result: flat 6.0 % |
| In-situ factor (file) | `output/calibrations/insitu/jes_insitu_v3.root` (`fJES_pa_R03`, `gJES_err_{up,down}_R03`) | copy | `data_tree.C`, `dijet_ntuple.C` (`INSITU_SOURCE: file`; jets outside the range of the function take the edge value and are counted) | new nominal (not yet run); stored result: constant 0.935 |
| JER functions of the 12-12 chain | `output/unfolding/inputs/jer_smear_functions.root` | D. Lis's chain | opened by the unfolding macros, **not applied**; copied by `make_rundir.sh`, compared in `unfold.sh` | no (opened only) |
| UE term of the JER, nominal response | `output/calibrations/ue_term/A1_scaled/ue_term.config` (`UE_TERM_FILE`; `UE_TERM_MODE: class` = the four class values, `sumet` = the table `ue_term_sumet.txt` against the HIJING reco sum E_T) | `rc_cones.C`, `ue_mb_terms.C`, `make_ue_applied.sh`; values copied from `output/ue_smearing/ue_mb_lead24_20261213/ueterm_A1_scaled` | `condor/sim/match.sh`, `condor/analysis/comb_closure.sh` | yes (class mode; matching reproduced identically) |
| UE terms of the other responses | `output/calibrations/ue_term/{A1_unscaled,A2w_unscaled}/` (A2w: table against the HIJING reco sum E_T') | same | records | no |
| UE tables per scheme, HIJING E_T maps | `.../ue_mb_mb_*.txt`, `.../map_mb_*` | `rc_cones.C`, `ue_mb_terms.C`; maps: working area | inputs of `make_ue_applied.sh`; maps: A2w / B fills only | no (source of the terms) |
| UE terms of the 12-12 chain | `output/ue_smearing/ueterm_v4_calo004_20261211/{chain45,chain45_mdc2}` | 12-11 | nothing | no |
| Combinatoric trends, data | `output/calibrations/combinatoric/data_127cnn/trend.config` (`FLOW_TREND_FILE` in `configs/unfolding/binning_AA.config`) | `macros/analysis/combinatoric/run_trend.sh` (`v22_trend.C`, `a3_trend_allpt1.C`) | `makeUnfoldingHists.C`, `v22_trend.C`, comb closure macros | yes |
| Combinatoric trends, simulation | `output/calibrations/combinatoric/sim_A1_closure_v8/trend.config` | `comb_closure_plots.C` (mode `sim`) on the closure fills `${N}/comb_closure_v8_A1` | closure of the combinatoric subtraction (own trend) | yes (2026-12-16; fills of 12-14, flat JER) |
| Combinatoric fits of the 12-12 chain | `output/combinatoric/candidate_v003/emf_div` | 12-12 | `COMB_DIR` points to `candidate_v003_127cnn/emf_div`, which does not exist here (exists in the working area) | no |
| Sub-leading efficiency | `output/calibrations/efficiency/probability_hists_AA_r03_rhonf_emf_div_notube.root` (`SUBLEADING_EFF_FILE`; byte-identical copy of `$DATA_MERGED/efficiency/`) | `subleading_eff.C` (`condor/data/merge.sh`) | `makeUnfoldingHists.C` (through `UNFOLD_EFF_FILE`, `make_rundir.sh`) | yes |
| Static unfolding inputs | `output/unfolding/inputs/{final_plots_pp_r03, probability_hists_AA_r03, probability_hists_AA_r03_main}.root`, `model_truth/` | preliminary / September chains | nothing (`model_truth` only by `makeModelTruth_AA.C`, which nothing calls) | no |

For the unscaled-tower responses (records) two more payload directories are needed; they exist only in the working
area: `output/calibrations/sim/rho_v4_emb_unscaled_20261211` (UE payload identical to
`R/JET_RHO_UE_CALIB_EMB/..._unscaled_v4...`, masked payload self-made; the file names there say "scaled") and
`output/calibrations/sim/rho_v4_mdc2_central_unscaled_20261211`.

## Proposed layout (not carried out; needs a yes)

```
output/calibrations/
  data/rho_v4_cand6_20261211/      knee_v6.txt, runtable_v7{,_nine}.txt                      (as now)
  sim/embedding_scaled/            knee.txt, emcal_mask_54424.root, masked UE payload; s-map by path to R
  sim/mdc2_scaled/                 knee.txt, smap_payload.root, rho_ue_payload.root
  sim/centrality_sim/              (as now)
  insitu/  jer/                    (as now; read once INSITU_SOURCE / JER_SOURCE = file)
  not_in_nominal/                  jes/, sim/jes/, sim/rho_cand4_mdc2_central_20261209/ (if the re-derivation is dropped),
                                   the two duplicates of R, README with the reason per file
output/ue_smearing/ue_mb_lead24_20261213/ueterm_A1_scaled   stays; the other schemes and the maps -> not_in_nominal/
output/unfolding/inputs/           only what the chain opens (empty after the jer_smear_functions path is replaced)
```

Two points need a decision before any move:
1. Replacing the two duplicate embedding files by paths into `R` makes `full-analysis` depend on that directory for the
   simulation as it already does for the data. Renaming the directories changes `EMBED_CALIB` / `MDC2_CALIB`; the
   one-segment byte test of the trees covers it.
2. `rho_cand4_mdc2_central_20261209/knee.txt` is the input of the MDC2 payload re-derivation: keep it in place if that
   re-derivation stays part of `full-analysis`.

Nothing was moved in milestone 1. Every directory above has a `MANIFEST.md5` or gets one when files move.
