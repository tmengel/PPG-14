# Inputs of the chain

N = `/sphenix/tg/tg01/jets/tmengel/ppg14/remake_20261211_calo004` (`configs/paths/store.env`). Everything on tg01 is read only for
this chain. Variables are those of `configs/paths/*.env`.

## 1. Large inputs on tg01 (analysis trees; made with the Fun4All stage, not remade here)

| Directory | Variable | Content | Made by |
|---|---|---|---|
| `N/data_v002` | `DATA_TREES_MAIN` | analysis trees `anatree_v5_<run>_<chunk>.root` of the 118 runs with CDB centrality, 9,581 files | `condor/data/make_trees.sh` (`macros/fun4all/data`) from DST_CALOFITTING `ana588_pcdb004_v001`, ana.589, calo004 |
| `N/data_v002_nine` | `DATA_TREES_NINE` | the same for the nine late runs, 2,132 files | same |
| `N/centcalib_lead24_20261213/tables/centcalib_tables_nn_v1.root` | `CENT_TABLE_NINE` | centrality table of the nine runs (table of a neighbouring run) | `macros/preprocessing/data/centcalib_*.C` |
| `N/embed_v002_unscaled` | `EMBED_DIR` | PYTHIA8 + HIJING embedding trees, unscaled HIJING towers, 2,014 files | `condor/sim/make_embed_trees.sh` with the payloads `output/calibrations/sim/rho_v4_emb_unscaled_20261211` |
| `N/embed_v002_hijsumet` | `HIJ_EMB` | friend trees: HIJING-only sum E_T per event, 2,014 files | made 2026-12-16 in the development repository; the maker is not in this repository |
| `N/mdc2_v003_unscaled` | `MDC2_DIR` | MDC2 jet10 / jet20 / jet30 trees, unscaled towers, 4,500 files | `condor/sim/make_mdc2_trees.sh` with `output/calibrations/sim/rho_v4_mdc2_central_unscaled_20261211` |
| `N/mdc2_v003_unscaled_hijsumet` | `HIJ_MDC2` | friend trees: HIJING-only sum E_T, 4,500 files | as the embedding friends |
| `/sphenix/user/dlis/Projects/jet/skimmer/skim_w_emcalib` | `PP_DLIS_DIR` | D. Lis's p+p data tree and seven PYTHIA samples (ana.583, calo001) | D. Lis; another user's area, read only |
| `N/candidate_v002_127cnn/data/efficiency/probability_hists_AA_r03_rhonf_emf_div_notube.root` | `PP_EFF_TEMPLATE` | template whose efficiency histograms are set to 1 for p+p | data pass of 2026-12-15 |
| `/sphenix/user/tmengel/jstgtf03/calibrations/rho_ue_cdb_v4/JET_RHO_MBDQ_KNEE/run2auau` | `DATA_KNEE_PAYLOAD_DIR` | MBD charge knee per run (read by the data pass) | rho / UE calibration v4 |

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
| `output/unfolding/inputs/model_truth/` | figures | JEWEL and Hybrid x_J curves |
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
`pp/`. Run directories appear in `output/unfolding/<RUN_NAME>` as links.
