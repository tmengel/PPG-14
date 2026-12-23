# Cross check: final_v2 nominal with the sub1 jets

Written 2026-12-22. This is a cross check, not part of the result or of the systematics.

## What it is

The final_v2 nominal (four centrality classes, variation "nominal" only) is run a second time with the reconstructed jet collection
`sub1` in place of `rhonf`. `sub1` is the iterative underlying-event subtraction without flow modulation (`AntiKt_Tower_r03_Sub1`,
`TOWERINFO_CALIB`). The tree makers (`Fun4All_DijetTree_{Data,Embed,MDC2}.C`) write it next to `rhonf`, with the same jet calibration
(EM-fraction and legacy, R = 0.3, `set_jet_radius(0.3)`, minimum calibrated pT 5 GeV). Everything downstream of the trees reads it
by name, so no new trees are needed.

Branch check, 2026-12-22, on one data tree, one embedding skim and one MDC2 skim: every `sub1_jet_*`, `sub1_rc_*` and `sub1_njet`
branch is filled. There is no empty branch and no missing calibration.

## What is re-derived for sub1

| Step | rhonf product | sub1 product (`$FINAL_STORE/...`) |
|---|---|---|
| Residual Au+Au JES, response maps | `output/calibrations/aa_residual_jes/emf_response_maps_merged_v1.root` | `calibrations/aa_residual_jes/emfmap_sub1/` (18 parts), `emf_response_maps_merged_sub1.root` |
| Residual Au+Au JES, fit (`aa_residual_jes_v1.C`) | `output/calibrations/aa_residual_jes/aa_residual_jes_v1.root` | `calibrations/aa_residual_jes/aa_residual_jes_sub1_v1.{root,txt}` |
| Data: unfolding input, dijet ntuple | `data/unfold_input_rhonf_emf_div.root`, `dijetnt_rhonf_emf_div.root` | `data/unfold_input_sub1_emf_div.root`, `dijetnt_sub1_emf_div.root` |
| Sub-leading jet efficiency | `data/efficiency/probability_hists_AA_r03_rhonf_emf_div_notube.root` | `data/efficiency/probability_hists_AA_r03_sub1_emf_div_notube.root` |
| Response sets (nominal) | `response_sets/nom_emf_rhonf` | `response_sets/nom_emf_sub1` |
| Unfolding, nominal chain | `final_v2_20261221/runs/nominal` | `unfold/runs/nominal`, `unfold/views/nominal` |

## What is reused from rhonf (limitations)

These inputs were derived for rhonf and are used unchanged:

- **In-situ correction.** `output/calibrations/insitu/jes_insitu_v3.root`, function `fJES_pa_R03` (the "0.9311"). It is applied to
  the data in `data_tree_v2.C` and `dijet_ntuple_v2.C`.
- **UE term.** `UE_TABLE` = `output/calibrations/ue_term/A2w_unscaled_sumet/ue_mb_mb_unscaled_uesumet_core_applied.txt`. The
  matching uses it. It comes from the rhonf random cones (`rc_cones.C` hard-codes `rhonf_rc_sumpT_*`). The data trees also hold
  `sub1_rc_*`, so it could be re-derived. That needs a new `rc_cones` version.
- **JER smearing.** `JER_FILE` (D. Lis, `JERSmear_dlis_2026-12-09.root`) and the unfolding JER file.
- **Sum-E_T weight targets.** `output/calibrations/response_weights/data_targets_signal_v1.root`. These are event-level quantities
  and do not depend on the collection.
- **Trend constants.** `FLOW_A2/A3_TREND_C<c>` of `configs/unfolding_final_v2/binning_AA.config`, the v22 / v33 trend of the
  combinatoric background. They were fit on the rhonf data (`trendcov_aajes127.txt`). The refit for sub1 is optional and described
  below.
- **The rest of the analysis setup.** Binning, iterations (2 / 2 / 2 / 2), the per-bin (pT1, pT2) prior with one update, centrality
  tables, event selection, sample cross sections and turn-ons.

## Files

| File | Role |
|---|---|
| `macros/calibrations/aa_residual_jes/emf_response_maps_v2.C` | `emf_response_maps_v1.C` (the desk's `l28_emf_maps_v1.C`) with a 5th argument for the collection. With "rhonf" it gives the same 156 histograms as v1, bin for bin |
| `condor/sim/emfmap_sub1_v1.{sh,job}` | 18 map parts, staged like the desk job that made the rhonf maps |
| `condor/sim/aajes_fit_sub1_v1.{sh,job}` | checks the part count, hadds the parts, runs `aa_residual_jes_v1.C` |
| `condor/data/aajes_chunk_sub1_v1.{sh,job}` | `aajes_chunk_v1` with `JET_COLL` and the sub1 residual JES (358 chunks) |
| `condor/data/aajes_merge_sub1_v1.{sh,job}` | `aajes_merge_v1` with `JET_COLL` (also passed to `subleading_eff.C`) |
| `condor/sim/match_sub1_v1.sh`, `match_sub1_group_v1.sh`, `match_sub1_v1.job`, `match_sub1_groups_v1.txt` | `match_aajes_v1` with `JET_COLL` and the sub1 residual JES. Runs the 8 "nom" groups only |
| `condor/analysis/final_v2_chain_v6.sh` | `final_v2_chain_v5.sh`, with three new environment inputs: `FINAL_V2_SIM`, `FINAL_V2_NOMSET`, `FINAL_V2_CFGDIR`. With none of them set it is the same as v5 |
| `condor/analysis/sub1_unfold_v1.{sh,job}` | sets the sub1 inputs and runs the v6 chain for "nominal", one job per class |

How the scripts behave:

- **Collection.** Every wrapper takes it from `JET_COLL` (default `sub1`).
- **Residual JES.** By default they read `$FINAL_STORE/calibrations/aa_residual_jes/aa_residual_jes_${JET_COLL}_v1.root`.
  `AAJES_COLL_FILE` overrides that path.
- **Store guard.** They stop when `FINAL_STORE` is unset or is a published store (`PPG-14_final_20261217`, `final_v2_20261221`).
- **No overwriting.** They stop when an output already exists.

## How to run

Store: `FINAL_STORE=/sphenix/tg/tg01/jets/tmengel/ppg14/final_v2_sub1_20261222`. Export `FINAL_STORE` **before** you source
`setup.sh`, because `RESP_STORE` and `AAJES_OUT` are derived from it at that moment. The condor jobs pass only `FINAL_STORE`, `N` and
`JET_COLL`, so a job derives them itself.

```
cd /sphenix/user/tmengel/PPG-14
unset FINAL_STORE RESP_STORE AAJES_OUT
export FINAL_STORE=/sphenix/tg/tg01/jets/tmengel/ppg14/final_v2_sub1_20261222 JET_COLL=sub1
source setup.sh
mkdir -p condor/logs/{sim,data,analysis}
condor_submit condor/sim/emfmap_sub1_v1.job          # 1. 18 jobs
condor_submit condor/sim/aajes_fit_sub1_v1.job       # 2. 1 job, after 1 (or run the script locally, about 1 min)
condor_submit condor/data/aajes_chunk_sub1_v1.job    # 3a. 358 jobs, after 2
condor_submit condor/sim/match_sub1_v1.job           # 3b. 8 jobs, after 2, in parallel with 3a
condor_submit condor/data/aajes_merge_sub1_v1.job    # 4. 1 job, after 3a
macros/analysis/unfolding/make_rundir.sh ${FINAL_STORE}/unfold/runs/nominal \
    ${FINAL_STORE}/data/efficiency/probability_hists_AA_r03_sub1_emf_div_notube.root   # 5. after 4
condor_submit condor/analysis/sub1_unfold_v1.job     # 6. 4 jobs, after 3b and 5
```

Before step 6, check the response sets: `${FINAL_STORE}/response_sets/nom_emf_sub1/nevents.txt` must list the same 13 samples as the rhonf set (`jet5`, `jet10e`, `jet10m`, `jet10n`,
`jet15e`, `jet15n`, `jet20e`, `jet30e`, `jet40e`, `jet50e`, `jet10`, `jet20`, `jet30`).

Downstream: the statistical toys and the projection correction (`proj_correction_stat_v1.sh`, `proj_correction_v9.C`) read a
nominal run. Point them at `${FINAL_STORE}/unfold/views/nominal`. That part is not prepared here.

### Optional: trend refit for sub1

1. Run `macros/analysis/crosschecks/comb_closure_plots.C` in mode "data" on the preload files of the sub1 run
   (`${FINAL_STORE}/unfold/runs/nominal/unfolding_hists/unfolding_hists_preload_AA_cent_<c>_r03_nominal.root`). Use the same settings
   that made `trendcov_aajes127.txt` (`configs/unfolding_final_v2/README.md`).
2. Copy `configs/unfolding_final_v2` to a new directory and put the `FLOW_A2/A3_TREND*` lines of the new `trendcov_<tag>.txt` into its
   `binning_AA.config`.
3. Run step 6 again with `SUB1_CFGDIR=<new dir>` and `SUB1_UNFOLD_BASE=${FINAL_STORE}/unfold_trendsub1`, after `make_rundir.sh` for
   that base.

## Local tests (2026-12-22, sphnxuser02, outputs in /tmp/sub1_xchk)

- **Maps.** On 2 Jet30 files, `emf_response_maps_v2.C` with "rhonf" equals v1 in all 156 histograms. With "sub1", 59 of the 156
  differ.
- **Map wrapper and fit.** The wrapper ran on 5 parts with 2 files each, about 30 s and 0.5 GB each. The fit wrapper with
  `EMFMAP_NPARTS=5` took 30 s. Fit values from this test are not meaningful.
- **One data chunk.** Chunk `main 54936 01`, 2 segments:
  - `aajes_chunk_v1` (rhonf) equals the stored chunk of `PPG-14_final_20261217`: kept events, jets, means.
  - `aajes_chunk_sub1_v1` runs with the rhonf residual JES and with the test sub1 fit.
  - 70-80 s and 0.57 GB each.
- **Merge.** `aajes_merge_sub1_v1` with `NCHUNKS=1` gives the efficiency file names the unfolding wrapper expects.
- **Matching.** `match_sub1_v1` and the group wrapper ran with `MATCH_MAXFILES=2` (Jet30): about 50 s and 0.53 GB.
- **Unfolding.** `sub1_unfold_v1` passes its argument and path checks and runs the data stage on the test store (13 s). Pass 1 stops,
  as expected, at the samples missing from the test response set ("no event count for sample jet5").
