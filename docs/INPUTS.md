# Inputs of the chain

N = `/sphenix/tg/tg01/jets/tmengel/ppg14/remake_20261211_calo004` (`configs/paths/store.env`). What each of its directories is: `docs/STORE.md` (also `N/README.md`). Everything on tg01 is read only for
this chain. Variables are those of `configs/paths/*.env`.

## 1. Large inputs on tg01 (analysis trees; made with the Fun4All stage, not remade here)

| Directory | Variable | Content | Made by |
|---|---|---|---|
| `N/data_v002` | `DATA_TREES_MAIN` | analysis trees `anatree_v5_<run>_<chunk>.root` of the 118 runs with CDB centrality, 9,581 files | `condor/data/make_trees.sh` (`macros/fun4all/data`) from DST_CALOFITTING `ana588_pcdb004_v001`, ana.589, calo004 |
| `N/data_v002_nine` | `DATA_TREES_NINE` | the same for the nine late runs, 2,132 files | same |
| `N/centcalib_lead24_20261213/tables/centcalib_tables_nn_v1.root` | `CENT_TABLE_NINE` | centrality table of the nine runs (table of a neighbouring run) | `macros/preprocessing/data/centcalib_*.C` |
| `N/embed_v002_unscaled` | `EMBED_DIR` | PYTHIA8 + HIJING embedding trees, unscaled HIJING towers, 2,014 files | `condor/sim/make_embed_trees.sh` with the payloads `output/calibrations/sim/rho_v4_emb_unscaled_20261211` |
| `N/embed_v002_hijsumet` | `HIJ_EMB` | friend trees: HIJING-only sum E_T per event, 2,014 files | `condor/sim/hijsumet_v1.job` (HIJING-only tower sums from the embedding DSTs, `macros/fun4all/sim/Fun4All_HijSumET_v1.C`), `hijsumet_merge_v2.job`; see "Friend trees" below |
| `N/mdc2_v003_unscaled` | `MDC2_DIR` | MDC2 jet10 / jet20 / jet30 trees, unscaled towers, 4,500 files | `condor/sim/make_mdc2_trees.sh` with `output/calibrations/sim/rho_v4_mdc2_central_unscaled_20261211` |
| `N/mdc2_v003_unscaled_hijsumet` | `HIJ_MDC2` | friend trees: HIJING-only sum E_T, 4,500 files | `condor/sim/hijsumet_truth_v2{,_mdc2extra}.job` and `mdc2_hijsumet_friend_v3.job` (truth sum E_T mapped to the reconstructed one with `output/ue_smearing/ue_mb_lead24_20261213`) |
| `/sphenix/user/dlis/Projects/jet/skimmer/skim_w_emcalib` | `PP_DLIS_DIR` | D. Lis's p+p data tree and seven PYTHIA samples (ana.583, calo001) | D. Lis; another user's area, read only |
| `N/candidate_v002_127cnn/data/efficiency/probability_hists_AA_r03_rhonf_emf_div_notube.root` | `PP_EFF_TEMPLATE` | template whose efficiency histograms are set to 1 for p+p | data pass of 2026-12-15 |
| `/sphenix/user/tmengel/jstgtf03/calibrations/rho_ue_cdb_v4/JET_RHO_MBDQ_KNEE/run2auau` | `DATA_KNEE_PAYLOAD_DIR` | MBD charge knee per run (read by the data pass) | rho / UE calibration v4 |
| `N/a2w_jer_sumw_v1/flavor_sets` | `FSET` (`condor/analysis/unfold_task_v2.sh`) | response trees of the nine parton-tagged samples, cross check FLAVOR only | matching of 2026-12-17 (A2W_JER_SUMW), not remade here |
| `/sphenix/tg/tg01/jets/tmengel/hijing_emb/truth_regen` | `SIM_TRUTH_REGEN` | regenerated (repaired) truth jets of the embedding samples | tree stage only |
| `/sphenix/tg/tg01/jets/tmengel/ppg14/sim_scaling/08_14_2026_v001` | `SIM_MDC2_DST` | MDC2 HIJING calorimeter trees | tree stage only |
| `/sphenix/lustre01/sphnxpro/mdc2/js_pp200_signal` | `MDC2_CENTRAL` | central MDC2 production (DSTs) | sPHENIX production; tree stage only |
| `/sphenix/user/tmengel/jstgtf03/...` | `SCALES_V4`, `RHO_V4` (`plotting/make_note_plots.sh`) | tower scales and rho payload tables of the rho / UE calibration v4 | note figures of the UE section only |

Friend trees. The chain that made them is in this repository since the final check (2026-12-17): `condor/sim/hijsumet_v1`,
`hijsumet_truth_v2`, `hijsumet_merge_v2`, `mdc2_hijsumet_friend_v3` with the lists in `condor/lists/sim/hijsumet_v1/`. Tested against the
stored trees: the merge and the MDC2 mapping (identical). Not rerun: `Fun4All_HijSumET_v1.C`, `hijing_truth_sumet_v2.C`,
`ue_truth_reco_map_v3.C`.

Not in this repository: the macro of the record task QPRIOR (`make_qprior_v1.C`, quenched prior; not part of the result or its
systematics). The p+p reference needs D. Lis's trees (`PP_DLIS_DIR`) and `PP_EFF_TEMPLATE`; both are outside the stores of this chain.

## 2. Small inputs in this repository (`output/`, `configs/`)

| File | Used by | What it is |
|---|---|---|
| `output/calibrations/aa_residual_jes/aa_residual_jes_v1.root` | data pass, matching | residual Au+Au JES c(class, pT, f_EM); from `emf_response_maps_merged_v1.root` with `macros/calibrations/aa_residual_jes/aa_residual_jes_v1.C` (rerun: identical) |
| `output/calibrations/insitu/jes_insitu_v3.root` | data pass | in-situ factor (0.9311 for R = 0.3) |
| `output/calibrations/jes/JES_Calib_Default_47289-53864_v6.root` | tree makers | EM-fraction-dependent JES |
| `output/calibrations/jer/JERSmear_dlis_2026-12-09.root` | matching, p+p | per-jet JER, nominal / sysup / sysdown (D. Lis) |
| `output/calibrations/ue_term/A2w_unscaled_sumet/ue_mb_mb_unscaled_uesumet_core_applied.txt` | matching | UE fluctuation term against HIJING-only sum E_T |
| `output/calibrations/response_weights/data_targets_signal_v1.root` | unfolding | sum-E_T distribution of the signal-like dijets of the data, target of the response weight (from the 12-15 data pass) |
| `output/calibrations/sim/rho_v4_*`, `output/calibrations/data/rho_v4_cand6_20261211` | tree makers | rho / UE payloads and run tables (record of the tree stage) |
| `output/calibrations/efficiency/` | record | sub-leading efficiency of the 12-15 data pass (the result uses the one of step 2) |
| `configs/unfolding_aajes_is/trendcov_data127cnn.txt` | config keys `FLOW_A2/A3_TREND*` | v22 / v33 trend constants, fitted to the data of the 12-15 pass (`macros/analysis/combinatoric/run_trend.sh`); frozen |
| `configs/unfolding_aajes_is/binning_*_AA.config` | unfolding | binning, selection and one file per variation (`make_variations.sh`, `check_variations.sh`) |
| `output/unfolding/inputs/model_truth/` | figures | JEWEL and Hybrid x_J curves as received from the authors (`JEWEL_xj_centrality.root`, `XJ_YIELDS.root`); not remade for the final selection |
| `output/comparisons/{september,preliminary,records}` | figures | earlier results, for comparison plots only |

## 3. Stored products of the published result (2026-12-17)

The numbers in the note and the paper were made from these files. Steps 1-3 of the README remake the first two.

| Product | Where |
|---|---|
| Data: unfolding input, dijet ntuple, sub-leading efficiency | `/sphenix/tg/tg01/jets/tmengel/ppg14/desk03_aaJES_20261217/data_v2` |
| Response trees (`nom`, `jerUp`, `jerDn`) | `N/a2w_aajes_is_20261217/response_sets` |
| Unfolding run (4 classes, all variations), tables, figures | `N/a2w_aajes_is_20261217/runs/aajes_is_20261217` (`A1_scaled/perbin/one_update_perbin`, `sys/`, `plots/final_v2/`) |
| p+p trees and response | `N/pp_aajes_20261217` |
| p+p run directories | `/sphenix/user/tmengel/ppg14/output/unfolding/pp_aajes_20261217/{nominal,jerup,jerdown,jesup,jesdown}` |

## 4. Products of this repository

`FINAL_STORE` (default `/sphenix/tg/tg01/jets/tmengel/ppg14/PPG-14_final_20261217`): `data/`, `response_sets/`, `runs/<RUN_NAME>`,
`pp/`. The directory does not exist until the full pass (README) is run; it is created by the first job. Run directories appear in `output/unfolding/<RUN_NAME>` as links.

## 5. Inputs of the note figures outside the result chain (2026-12-18)

Figure by figure: `docs/FIGURES.md`. Read only; nothing below was copied into this repository or moved. `N` as in `configs/paths/store.env`.

| Input | Size | Used by | Where |
|---|---|---|---|
| Cross-check runs of 12-17 (`chain/output/unfolding/{AAJES_IS_MAIN,AAJES_IS_SAT,AAJES_IS/flavor,AAJES_IS/A1_scaled/perbin/{inclusive,proj_direct,proj_x3}}`, `flavor_sets/`) | 745 MB (whole area) | `w2_xchk_run_v2.sh`, `w2_xchk_var_v2.sh`, `w2_xchk_var_v3.sh` (`XCHK_STORE`) | `N/w2_aajes_crosschecks_20261217` |
| Inclusive run for the refold comparison | links into the area above | `refold_compare_v1.sh` (3rd argument) | `N/w2_aajes_crosschecks_20261217/refold/incl_as_nominal` |
| Iteration scan, FULL closure, flow points of the note run | 3.2 MB, 11 MB, 2.5 MB | `make_note_figures_aajes.sh` (`ITERSCAN_DIR`, `CLOSURE_DIR`, step `flow` reads the run) | `N/w3_notefigs_20261217/{iterscan_npnf/A2W_AAJES_IS,closure_full,flow_v9}` |
| Sub-leading efficiency (SLE) | 105 kB | `closure_half_v2.sh`, `make_note_plots.sh` (`SUBEFF_FILE`) | `/sphenix/tg/tg01/jets/tmengel/ppg14/desk03_aaJES_20261217/data_v2/efficiency/probability_hists_AA_r03_rhonf_emf_div_notube.root` |
| Centrality calibration of the nine late runs | 261 kB | `plot_centcalib_v2.C` | `N/centcalib_lead24_20261213/derive/{centcalib_derive.root,centcalib_scales.txt}` |
| p+p EM-fraction JES payload | small | `make_note_figures_aajes.sh` step `calib` (`EMF_FILE`) | CDB `JES_Calibration_EMfrac` of the tag in use; resolve with `CDBInterface::instance()->getUrl("JES_Calibration_EMfrac")` (a cvmfs path) |
| 12-15 result table | 39 kB | `closure_half_v2.sh` (published sys file), `overview_plots_lead26_v2.C` | in this repository: `output/comparisons/records/A1_scaled_perbin_w30.root` (identical to the 12-15 file of `tmengel/ppg14`) |
| September per-source systematics | 1.1 MB | `overview_plots_lead26_v2.C` (relative path `results/september/uncertainties/`) | `tmengel/ppg14`: `results/september/uncertainties/systematics_AA_cent_<c>_r03.root`; not in this repository |
| Preliminary totals (D. Lis) | 3.0 MB | `overview_plots_lead26_v2.C` (6th argument) | `/sphenix/user/dlis/Projects/jet/ppg08-analysis/forJamie/uncertainties` (another user's area, read in place) |

Inputs that exist only in the development area (`tmengel/ppg14`, untracked directory `desks/work-sphnxuser03/`; not copied, not on tg01):

| Input | Size | Used by |
|---|---|---|
| Even / odd simulation halves of the note's half closure (`condor_kappasim/out/A2wv16/{even,odd}`) | 29 MB + 29 MB | `closure_half_v2.sh` (1st, 2nd argument); remade by `condor/sim/kappasim_A2wv16.sh` |
| A2W_AAJES development run (`fa_copy/output/unfolding/A2W_AAJES`), whose `centrality/ vertex/ sumeT/` reweights the halves used | 405 MB | `kappasim_A2wv16.sh` (`CC_RWDIR`); for a remake with the final weights use `S/A1_scaled/perbin/one_update_perbin` |
| A2W_AAJES_IS development run (`fa_copy/output/unfolding/A2W_AAJES_IS`), on which the cross-check figures were first drawn; the drivers here read `S` instead | 405 MB | none (record) |
