# The tg01 store: what is where

N = `/sphenix/tg/tg01/jets/tmengel/ppg14/remake_20261211_calo004`. This file is also `N/README.md` (same text; edit here, then copy).
Written 2026-12-18, before anything was added to the store.

## Rule

No directory of N is moved, renamed, deleted or overwritten: configs, file lists, condor logs and the stored run directories hold the
absolute paths. The store is organized by four view directories that contain only symbolic links to the unchanged directories:

| View (in N) | What it holds |
|---|---|
| `_final_inputs/` | what the final chain (repository `tmengel/PPG-14`) reads |
| `_final_products/` | what the final chain made: the published result, its cross checks and note figures |
| `_records/` | inputs and products of earlier nominal chains, and the steps that made the final inputs |
| `_studies/` | closed studies; not used by the final result |

Every directory of N is in exactly one view. New output of the final chain does not go into N: it goes to `FINAL_STORE`
(`/sphenix/tg/tg01/jets/tmengel/ppg14/PPG-14_final_20261217`, `configs/paths/store.env`), which is created by the first full rerun.

## _final_inputs (9)

| Directory | Variable | Content |
|---|---|---|
| `data_v002` | `DATA_TREES_MAIN` | analysis trees of the 118 runs, 9,581 files |
| `data_v002_nine` | `DATA_TREES_NINE` | analysis trees of the nine late runs, 2,132 files |
| `centcalib_lead24_20261213` | `CENT_TABLE_NINE` (`tables/centcalib_tables_nn_v1.root`) | centrality table of the nine runs, with its skim and derivation |
| `embed_v002_unscaled` | `EMBED_DIR` | embedding trees, unscaled HIJING towers, 2,014 files |
| `embed_v002_hijsumet` | `HIJ_EMB` | friend trees: HIJING-only sum E_T, embedding |
| `mdc2_v003_unscaled` | `MDC2_DIR` | MDC2 jet10 / jet20 / jet30 trees, unscaled towers, 4,500 files |
| `mdc2_v003_unscaled_hijsumet` | `HIJ_MDC2` | friend trees: HIJING-only sum E_T, MDC2 |
| `candidate_v002_127cnn` | `PP_EFF_TEMPLATE` (`data/efficiency/...notube.root`) | data pass of 12-15 (127 runs); the final chain reads only the efficiency template for p+p |
| `a2w_jer_sumw_v1` | `FSET` (`flavor_sets`) | A2W_JER_SUMW chain of 12-17; the final chain reads only the parton-tagged response trees (cross check) |

Final inputs outside N: `../desk03_aaJES_20261217/data_v2` (data stage of the published result), `../sim_scaling/08_14_2026_v001`
(MDC2 HIJING trees, tree stage), `/sphenix/tg/tg01/jets/tmengel/hijing_emb/truth_regen` (repaired truth). Full table: `docs/INPUTS.md`.

## _final_products (6)

| Directory | Content |
|---|---|
| `a2w_aajes_is_20261217` | the published result: `residual_jes`, `response_sets/{nom,jerUp,jerDn}_emf_rhonf`, `runs/aajes_is_20261217` (four classes, all variations, tables, figures), `mirror_inputs`, `tests` |
| `pp_aajes_20261217` | p+p reference: trees and response (nominal, JER and JES variations) |
| `pp_aajes_runs_20261217` | p+p reference: the unfolding run directories (nominal, JER and JES variations), read by `plotting/make_paper_figures.sh` |
| `closure_half_A2wv16_20261217` | half closure of the note: even / odd simulation halves and the reweights they used (`reweight/`) |
| `w2_aajes_crosschecks_20261217` | cross-check runs of 12-17: main / satellite bunch, parton tag, inclusive, projection, half closure, in-situ |
| `w3_notefigs_20261217` | note figures that need a run: iteration scan, full closure, flow points |

## _records (22)

| Directory | Content |
|---|---|
| `fa_insitu_v3_20261216` | data stage of 12-16 (per-jet in-situ; per run, merged); source of the response-weight targets |
| `candidate_v002`, `candidate_v002_nine_cnn` | per-run data passes (118 runs; nine runs with the neighbor-table centrality) merged into `candidate_v002_127cnn` |
| `fill_lead25_20261213` | response sets of the schemes A1 / A2 / A2w / B (scaled, unscaled); A1_scaled was the nominal of 12-15 |
| `embed_v002`, `mdc2_v003` | embedding and MDC2 trees with scaled HIJING towers (A1_scaled, B_scaled) |
| `mdc2_v003_hijsumet` | sum-E_T friends of the scaled MDC2 trees |
| `embed_v002_hijsumet_parts`, `embed_v002_hijsumet_parts_fix` | per-job parts merged into `embed_v002_hijsumet` |
| `embed_v002_hijtruth_v2`, `mdc2_jet_hijtruth_v2` | HIJING truth sum E_T, input of the MDC2 friend trees |
| `embed_v002_hijtruth`, `mdc2_jet_hijtruth` | first version of the same, empty |
| `mdc2_mb_tree_v1_scaled`, `mdc2_mb_tree_v1_unscaled`, `mdc2_mb_truth_v1`, `mdc2_mb_truth_v2` | MDC2 minimum-bias trees and truth: input of the truth-to-reco sum-E_T map and of the UE term |
| `ue_mb_lead24_20261213`, `ue_sumet_lead24_20261212` | random cones and tables of the sum-E_T dependent UE term (tables in the repository: `output/ue_smearing`) |
| `mdc2_ue_central_v002`, `mdc2_ue_central_v003_unscaled` | UE step behind the simulation rho payloads (`output/calibrations/sim/rho_v4_mdc2_central*`) |
| `check_beta_scaling_20261211` | why the unscaled payload was remade and not rescaled (README inside) |

## _studies (43)

| Directory | Study |
|---|---|
| `audit_lead25_20261213`, `floor7_lead25_20261213`, `jet5_lead27_20261212`, `candidate_v002_jer090`, `mdc2_partial_t1_k469` | response audits: truth floor 7 GeV, Jet5 sample, JER x 0.9, partial MDC2 |
| `bunch127_lead24_20261213`, `bunch_hunt_lead24_20261213`, `bunch_lead26_20261212`, `bunch_split_lead24_20261213` | main vs satellite bunch |
| `candidate_v002_127`, `candidate_v002_nine`, `candidate_v002_b19`, `candidate_v002_127cnn_b19`, `candidate_v002_six_lead26`, `data_v002_six`, `centcalib_lead26_20261215` | other run selections and centrality tables: CDB table for the nine runs, 19 more runs, six more runs (trees only) |
| `comb_closure_v3`, `comb_closure_v4`, `comb_closure_v4_all`, `comb_closure_v4b`, `comb_closure_v5_unscaled`, `comb_closure_v7_A1`, `comb_closure_v7_A2`, `comb_closure_v7_A2w`, `comb_closure_v8_A1` | closure of the combinatoric subtraction per sample |
| `datalike_unfold_lead25_20261214`, `fill_datalike_lead25_20261214`, `pairfold_lead25_20261214`, `mirror_lead25_20261216` | data-like response, pair fold, mirrored response |
| `fiveidx_lead26_20261214`, `fiveidx_label_lead26_20261215`, `fiveidx_unfold_lead26_20261215`, `flavor_lead26_20261215` | five-index unfolding, parton tag on A1_scaled |
| `fo3_lead25_20261213`, `fo3_lead24_20261214_A1s060` | third-jet / fake-pair fractions |
| `uesumet_lead24_20261212`, `unscaled_class_lead24_20261212`, `rc_etprime_v1` | UE-term variants and random-cone inputs of 12-11 / 12-12 |
| `pp_lead26_20261215` | p+p unfolding of 12-15 (replaced by `pp_aajes_20261217`) |
| `zvertex_20261212`, `trace_mb_v001_v002_20261211` | z-vertex distributions; minimum-bias count v001 vs v002 (README inside) |
| `scratch_saved_20261212` | scratch of sphnxuser05 saved on 12-12 |
| `sepd_epcalib_20261215` | sEPD event-plane calibration; belongs to another study, not to this analysis |

## Outside N (same parent directory)

| Directory | Content |
|---|---|
| `desk03_aaJES_20261217` | data stage of the published result (`data_v2`: unfolding input, dijet ntuple, sub-leading efficiency) |
| `sim_scaling` | MDC2 HIJING calorimeter trees and the tower scaling study |
| `final_v2_20261221` | final_v2 runs and all inputs of the recipe v9-v14 post-processing (`docs/INPUTS.md`, section 6; own `README.md`) |
| `final_v2_overlayclosure_mix_20261229`, `final_v2_overlayeff_20261229`, `final_v2_ppmbdeff_v2_20261229` | embedded-data closure (mixed scale), sub-leading efficiency, p+p MBD efficiency of recipe v14 |
| `PPG-14_final_20261217` | R37 reproduction pass (`FINAL_STORE`) |
| other `final_v2_*_202612*` | studies and cross checks of 12-22 to 12-29 (not read by the published result) |
| `remake_20261206`, `mbskim_v001`, `rho_calib`, `data`, `organized`, `working` | earlier productions (September result, 12-06 remake, rho calibration); not read by the final chain |
