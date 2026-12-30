# Inputs of the chain

The stores and their variable names (`S`, `N`, `DSTAGE`, `RESP`, `STORE`, `PPMBD`, `PPSTAT`, `OVLMIX`, `OVLEFF`, `FINAL_STORE`) are defined in
`docs/STORE.md`. Everything on tg01 and in other users' areas is read only for this chain. The variables in the second column below
are those of `configs/paths/*.env`.

## 1. Large inputs (analysis trees; made with the Fun4All stage, not remade here)

| Directory | Variable | Content | Made by |
|---|---|---|---|
| `N/data_v002` | `DATA_TREES_MAIN` | analysis trees `anatree_v5_<run>_<chunk>.root` of the 118 runs with CDB centrality, 9,581 files | `condor/data/make_trees.sh` (`macros/fun4all/data`) from DST_CALOFITTING `ana588_pcdb004_v001`, ana.589, calo004 |
| `N/data_v002_nine` | `DATA_TREES_NINE` | the same for the nine late runs, 2,132 files | same |
| `N/centcalib_lead24_20261213/tables/centcalib_tables_nn_v1.root` | `CENT_TABLE_NINE` | centrality table of the nine runs (table of a neighboring run) | `macros/preprocessing/data/centcalib_*.C` |
| `N/embed_v002_unscaled` | `EMBED_DIR` | PYTHIA8 + HIJING embedding trees, unscaled HIJING towers, 2,014 files | `condor/sim/make_embed_trees.sh` with the payloads `output/calibrations/sim/rho_v4_emb_unscaled_20261211` |
| `N/embed_v002_hijsumet` | `HIJ_EMB` | friend trees: HIJING-only sum E_T per event, 2,014 files | `condor/sim/hijsumet_v1.job` (`macros/fun4all/sim/Fun4All_HijSumET_v1.C`), `hijsumet_merge_v2.job` |
| `N/mdc2_v003_unscaled` | `MDC2_DIR` | MDC2 jet10 / jet20 / jet30 trees, unscaled towers, 4,500 files | `condor/sim/make_mdc2_trees.sh` with `output/calibrations/sim/rho_v4_mdc2_central_unscaled_20261211` |
| `N/mdc2_v003_unscaled_hijsumet` | `HIJ_MDC2` | friend trees: HIJING-only sum E_T, 4,500 files | `condor/sim/hijsumet_truth_v2{,_mdc2extra}.job` and `mdc2_hijsumet_friend_v3.job` (truth sum E_T mapped to the reconstructed one with `output/ue_smearing/ue_mb_lead24_20261213`) |
| `/sphenix/user/dlis/Projects/jet/skimmer/skim_w_emcalib` | `PP_DLIS_DIR` | p+p data tree and seven PYTHIA samples (D. Lis; ana.583, calo001) | another user's area, read only |
| `N/candidate_v002_127cnn/data/efficiency/probability_hists_AA_r03_rhonf_emf_div_notube.root` | `PP_EFF_TEMPLATE` | template whose efficiency histograms are set to 1 for p+p | earlier data pass of the 127 runs |
| `/sphenix/user/tmengel/jstgtf03/calibrations/rho_ue_cdb_v4/JET_RHO_MBDQ_KNEE/run2auau` | `DATA_KNEE_PAYLOAD_DIR` | MBD charge knee per run (read by the data pass) | rho / UE calibration v4 |
| `N/a2w_jer_sumw_v1/flavor_sets` | `FSET` | response trees of the nine parton-tagged samples (parton-tag cross check only) | earlier matching, not remade here |
| `/sphenix/tg/tg01/jets/tmengel/hijing_emb/truth_regen` | `SIM_TRUTH_REGEN` | regenerated (repaired) truth jets of the embedding samples | tree stage only |
| `S/sim_scaling/08_14_2026_v001` | `SIM_MDC2_DST` | MDC2 HIJING calorimeter trees | tree stage only |
| `/sphenix/lustre01/sphnxpro/mdc2/js_pp200_signal` | `MDC2_CENTRAL` | central MDC2 production (DSTs) | sPHENIX production; tree stage only |
| `/sphenix/user/tmengel/jstgtf03/...` | `SCALES_V4`, `RHO_V4` (`plotting/make_note_plots.sh`) | tower scales and rho payload tables of the rho / UE calibration v4 | note figures of the UE section only |
| `/sphenix/tg/tg01/jets/tmengel/ppg04/auau/overlay_v001/trees` (PYTHIA jets embedded into minimum-bias Au+Au data) | `OVL_TREES` (`condor/sim/overlay_{closure,eff}_fill_v2.sh`) | input of the comb non-closure and efficiency fills (`OVLMIX`, `OVLEFF`) | another analysis' production, read only |

Friend trees: tested against the stored trees for the merge and the MDC2 mapping (identical); `Fun4All_HijSumET_v1.C`,
`hijing_truth_sumet_v2.C` and `ue_truth_reco_map_v3.C` were not rerun.

## 2. Small inputs in this repository

| File | Used by | What it is |
|---|---|---|
| `output/calibrations/aa_residual_jes/aa_residual_jes_v1.root` | data pass, matching | residual Au+Au JES c(class, pT, f_EM); from `emf_response_maps_merged_v1.root` with `macros/calibrations/aa_residual_jes/aa_residual_jes_v1.C` (rerun: identical) |
| `output/calibrations/insitu/jes_insitu_v3.root` | data pass | in-situ factor (0.9311 for R = 0.3) |
| `output/calibrations/jes/JES_Calib_Default_47289-53864_v6.root` | tree makers | EM-fraction-dependent JES |
| `output/calibrations/jer/JERSmear_dlis_2026-12-09.root` | matching, p+p | per-jet JER, nominal / sysup / sysdown (D. Lis) |
| `output/calibrations/ue_term/A2w_unscaled_sumet/ue_mb_mb_unscaled_uesumet_core_applied.txt` | matching | UE fluctuation term against HIJING-only sum E_T |
| `output/calibrations/response_weights/data_targets_signal_v1.root` | unfolding (`SUMET_SIGNAL_FILE`) | sum-E_T distribution of the signal-like dijets of the data, target of the response weight; frozen |
| `output/calibrations/sim/rho_v4_*`, `output/calibrations/data/rho_v4_cand6_20261211` | tree makers | rho / UE payloads and run tables (tree stage) |
| `configs/unfolding_final_v2/binning_AA.config` | unfolding, all systematic steps | binning, selection, comb subtraction, per-pair efficiency; one `binning_<name>_AA.config` per variation (`make_variations.sh`) |
| `configs/unfolding_final_v2/trendcov_aajes127.txt` | config keys `FLOW_A2/A3_TREND*` | v22 / v33 trend constants refit on the data of the result, and their uncertainties |
| `configs/unfolding_ncorr_v1/<name>/binning_AA.config` | variation runs | comb non-closure (`OVLUP`, `OVLDN`, `OVLMIXUP`, `OVLMIXDN`) and efficiency (`EFFK`, `EFFKOWN`) variations; written by `macros/analysis/systematics/make_variation_configs.py` |
| `output/systematics/inputs/embedded_data/closure_*.txt` | `make_variation_configs.py closure` | comb closure on the embedded-data sample, one jet scale (`closure_grouped_lead{0,1}.txt`) and two jet scales (`closure_mixed_scale.txt`); from `overlay_closure_ana_v3.C` |
| `output/systematics/inputs/embedded_data/subleading_efficiency.txt` | `make_variation_configs.py efficiency` | true and Poisson sub-leading efficiency on the embedded-data sample; from `overlay_eff_ana_v2.C` |
| `output/systematics/inputs/pp_final_hists_aajes.root` | `sys_binning_correction.C` | p+p unfolded result with its JER / JES variations, before the binning correction (output of the p+p runs and `macros/analysis/figures/note_pp_compare_aajes_v2.C`) |
| `output/systematics/inputs/mean_xj_parts.txt` | `sys_signed_cov.C` | `<x_J>` parts of the published table, the reference the signed shifts are checked against |
| `output/unfolding/inputs/model_truth/` | figures | JEWEL and Hybrid-C x_J curves from the authors (`JEWEL_xj_centrality.root`, `XJ_YIELDS.root`, `models_nagle_20261218.root`) |
| `output/comparisons/{preliminary,records,september}` | figures | earlier results, for comparison plots only |

## 3. Stored products the published result is made from

Data stage `DSTAGE`, response trees `RESP`, unfolding runs `STORE` (every directory and the job that made it: `docs/STORE.md`),
p+p MBD efficiency `PPMBD`, p+p toys with the prior re-derived in every data toy `PPSTAT` (made from the nominal p+p run and
`N/a2w_aajes_is_20261217/runs/proj_correction_20261218/pp`), p+p runs `N/pp_aajes_runs_20261217/{nominal,jerup,jerdown,jesup,jesdown}`
(trees and response `N/pp_aajes_20261217`). Stage 3 (`macros/analysis/make_final_results.sh`) reads `STORE`, `PPMBD`, `PPSTAT` and the
small inputs of section 2. The statistical uncertainties of both systems use the prior re-derived in every data toy.

## 4. Products of this repository

`FINAL_STORE` holds a rerun of stage 1 (`data/`, `response_sets/`, `compare/`; `docs/REPRODUCTION.md`). A new rerun sets its own
`FINAL_STORE`. Run directories appear in `output/unfolding/<RUN_NAME>` as links and are not tracked.

## 5. Inputs of the note figures outside the result chain

Figure by figure: `docs/FIGURES.md`. Read only.

| Input | Used by | Where |
|---|---|---|
| Cross-check runs (bunch, saturation, parton tag, inclusive, projection) | `w2_xchk_run_v2.sh`, `w2_xchk_var_v2.sh`, `w2_xchk_var_v3.sh` (`XCHK_STORE`) | `N/w2_aajes_crosschecks_20261217` |
| Inclusive run for the refold comparison | `refold_compare_v1.sh` (3rd argument) | `N/w2_aajes_crosschecks_20261217/refold/incl_as_nominal` |
| Iteration scan, full closure, flow points of the note | `make_note_figures_aajes.sh` (`ITERSCAN_DIR`, `CLOSURE_DIR`, step `flow`) | `N/w3_notefigs_20261217/{iterscan_npnf/A2W_AAJES_IS,closure_full,flow_v9}` |
| Sub-leading efficiency | `closure_half_v2.sh`, `make_note_plots.sh` (`SUBEFF_FILE`) | `DSTAGE/efficiency/probability_hists_AA_r03_rhonf_emf_div_notube.root` |
| Centrality calibration of the nine late runs | `plot_centcalib_v2.C` | `N/centcalib_lead24_20261213/derive/{centcalib_derive.root,centcalib_scales.txt}` |
| p+p EM-fraction JES payload | `make_note_figures_aajes.sh` step `calib` (`EMF_FILE`) | CDB `JES_Calibration_EMfrac` of the tag in use (`CDBInterface::instance()->getUrl("JES_Calibration_EMfrac")`) |
| Earlier result table | `closure_half_v2.sh`, `overview_plots_lead26_v2.C` | `output/comparisons/records/A1_scaled_perbin_w30.root` |
| Per-source systematics of the September result | `overview_plots_lead26_v2.C` (relative path `results/september/uncertainties/`) | not in this repository |
| Preliminary totals (D. Lis) | `overview_plots_lead26_v2.C` (6th argument) | `/sphenix/user/dlis/Projects/jet/ppg08-analysis/forJamie/uncertainties` (another user's area) |
| Even / odd simulation halves of the half closure, and their reweights | `closure_half_v2.sh`; remade by `condor/sim/kappasim_A2wv16.sh` (`CC_RWDIR`) | `N/closure_half_A2wv16_20261217/{even,odd,reweight}` (the reweights are from an earlier response weight) |
