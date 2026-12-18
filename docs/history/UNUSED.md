# Files in `full-analysis` that the nominal chain does not use

State of 2026-12-16 (cleanup worker; order of Tanner of 12-16, package 7). **Nothing on this list was moved or
deleted.** "Not referenced" = no script, job file, macro or config below `condor/`, `macros/`, `configs/`, `scripts/`,
`plotting/`, `build.sh`, `setup.sh` names the file (grep on the file name; READMEs and `docs/` not counted). A file
that is run by hand is "entry point by hand", not unused. Calibration files: reasons in `docs/CALIBRATIONS.md`.

Refined after Tanner's answer of 12-16 (addendum 1 of the brief): the trend derivation, the UE-term producers, the p+p
and model-truth inputs, and the cross-check code of the systematic options (bunch, inclusive, flavor, non-closure /
refold) are **in use**; they are listed in the first table only to record why. Candidates that still need a yes or no
are in "Open candidates".

## In use (kept; listed for the record)

| File | What | Why here | Proposal |
|---|---|---|---|
| `macros/analysis/unfolding/makeModelTruth_AA.C` | truth x_J of JEWEL / hybrid for the model-shaped prior | prior check of the September chain | kept (Tanner 12-16): model comparison of the result plots; to be wired into `plotting/` (package 6) |
| `macros/analysis/crosschecks/comb_closure_{fill,plots}.C`, `condor/analysis/comb_closure.{sh,job}` | comb closure in simulation; `comb_closure_plots.C` writes the trend table `trendcov_<tag>.txt` | cross check of 12-14 | kept: the non-closure recheck and the writer of the trend file per sample (addendum B, E) |
| `macros/analysis/crosschecks/{split_flavor_f84,xjFlavorCompare}.C`, `scripts/make_flavor_split.sh` | qq vs qg+gg response | cross check of 12-15 | kept (addendum E): input of the switch `SYS_FLAVOR` |
| `macros/analysis/combinatoric/run_trend.sh`, `v22_trend.C`, `a3_trend_allpt1.C` | derivation of the pT2 trends | source of the `FLOW_*_TREND` keys | kept (addendum B): writer of the trend file |
| `macros/preprocessing/ue_smearing/{rc_cones,ue_mb_terms}.C`, `make_ue_applied.sh` | producers of the UE term | source of the `ueterm_*` files | kept (addendum C) |
| `macros/preprocessing/matching/dijet_pair_matching_inclusive.C`, `response_sets/*/inclusive` | inclusive pair matching | inclusive vs exclusive cross check | kept (addendum E; `docs/OUTSTANDING.md` item 31 closes as kept). The inclusive response macro removed on 12-15 comes back in milestone 2 |
| `macros/preprocessing/sim/retruth_skim.C` | repaired truth of the 2025-08 MDC2 samples | its functions are included by `mdc2_truth.C` | used as a header only; its own entry point is not called: keep |
| `configs/unfolding/binning_COMBFLAT3_AA.config` | flat v3 variant | labelled variation of 50-90 % | read by `unfold.sh`, no term in `xjSystematics.C`: keep, gets the switch `SYS_COMB_FLAT` |
| `configs/unfolding/check_variations.sh` | compares the variation configs with the nominal | written in the 12-15 cleanup | by hand: keep |
| `scripts/make_manifest.sh` | writes `docs/MANIFEST.tsv` | 12-15 cleanup | by hand: keep |

## Open candidates (need a yes or no; nothing moved)

| File | What | Proposal |
|---|---|---|
| `macros/analysis/crosschecks/comb_closure_ana.C` | analysis step of the comb closure | called by nothing (`comb_closure.sh` runs `comb_closure_fill.C`; `comb_closure_plots.C` reads its output by hand). If it is part of the non-closure recheck: keep and name it in the README; else archive |
| `macros/analysis/crosschecks/control_reco.C` | reco-level control distributions | by hand; own `ce[5]` copy. Keep as plotting macro (the note needs a reco leading-pT control plot) or archive |
| `macros/analysis/crosschecks/jes_perbin_diag.C` | per-bin JES diagnosis of 12-12 | by hand: archive |
| `macros/preprocessing/data/plot_centcalib.C` | plots of the neighbour-table centrality | by hand: move to `plotting/`. `centcalib_{skim,derive,table}.C` themselves are used (`data_tree.C`, `dijet_ntuple.C`, `benchmark.sh`) |
| `macros/calibrations/mdc2_ue_central/*` (incl. `make_todo_files.sh`), `macros/calibrations/rho_ue_calib_sim/{make_rho_ue_payload,make_tower_shape_payload}.C`, `condor/sim/mdc2_ue_{central,payload}.*`, `output/calibrations/sim/rho_cand4_mdc2_central_20261209/` | re-derivation of the MDC2 rho / UE payload | not part of the tree chain (the payload is stored); referenced only among themselves. Keep as the producer of `rho_v4_mdc2_central_20261211` (same logic as the UE-term producers) or archive together |
| `src/myana/MbdTTGainOverride.{h,cc}` | MBD gain override of the bunch studies | built into `libmyana`, constructed by no macro: remove from `Makefile.am` and archive |
| `src/mbskim/MBSkimNodeGuard.{h,cc}` | node guard of the min-bias skim | built, constructed by no macro: same |
| `src/RooUnfold/` | snapshot f9fd812c of RooUnfold | moved to `archive/full-analysis/src/RooUnfold` on 2026-12-16 (Tanner: the chain uses the release library) |

## Lists

| File | What | Proposal |
|---|---|---|
| `lists/sim/embed_dsts/blocks_<Sample>.txt` (10 files) | block names per sample | not referenced; the same block names are column 4 of `<Sample>.txt` and column 2 of `jobs_embed.txt`: archive |

`lists/sim/embed_dsts/<Sample>.txt` are used (`make_embed_trees.sh` builds the name from the sample).

## Configuration variables

| Item | State |
|---|---|
| `DATA_RUN_GROUPS_MAIN`, `DATA_RUN_GROUPS_NINE` (`configs/paths/data.env`) | were read by no code while `perrun_{main,nine}.job` hard-coded the same paths. **Fixed 12-16:** the two job files queue from `$ENV(DATA_RUN_GROUPS_*)`; `condor_submit -dry-run` gives 45 and 7 jobs as before |
| `COMB_DIR` default `output/combinatoric/candidate_v003_127cnn/emf_div` | the directory does not exist in `full-analysis` (it exists in the working area); `output/combinatoric/candidate_v003/emf_div` exists here. To be checked in package 4 which code reads `COMB_DIR` |
| `UNFOLD_JER_FILE` / `output/unfolding/inputs/jer_smear_functions.root` | opened by the unfolding macros and not applied; replaced by `JER_SOURCE` in package 4 |

## Outputs and small inputs: open candidates (reasons in `docs/CALIBRATIONS.md`)

| Path | Proposal |
|---|---|
| `output/calibrations/jes/`, `output/calibrations/sim/jes/` | `not_in_nominal/` |
| `output/calibrations/sim/rho_v4_emb_scaled_20261211/rho_ue_payload_emb_scaled_v4.root` | duplicate of the rho_v4 directory, read only without mask: `not_in_nominal/` |
| `output/calibrations/insitu/funcs_insitu.root` | not referenced; `jes_insitu_v3.root` is the file of the reader |
| `output/unfolding/inputs/{probability_hists_AA_r03,probability_hists_AA_r03_main}.root` | archive. (`final_plots_pp_r03.root` and `model_truth/` are kept: Tanner 12-16) |
| `output/ue_smearing/ueterm_v4_calo004_20261211/` | UE terms of the 12-12 chain: archive (the mode `cand3` was removed in the 12-15 cleanup) |
| `output/ue_smearing/ue_mb_lead24_20261213/ueterm_{A1_unscaled,A2_scaled,A2_unscaled}`, `map_mb_*`, `ue_mb_mb_unscaled*` | in use after addendum C: they move into `output/calibrations/ue_term/<scheme>/` in milestone 2 (copies; the producer outputs stay) |
| `output/combinatoric/candidate_v003/` | fits of the 12-12 chain: archive (ignored by git) |
| `output/unfolding/{candidate_v003, candidate_v003_FULL_it2primer_repro, bench_*, repro_*, cleanup_check_20261215}` | run directories of tests (ignored by git); `cleanup_final_20261215` is the benchmark reference and stays |
| `condor/logs/analysis/{cand3,cand3_cross_v1,cand3_v2,comb_closure_v3}`, `condor/logs/sim/cand3_response*` | logs of the 12-12 chain (ignored by git) |

## Stale text found on the way (not edited in milestone 1)

- `output/calibrations/sim/rho_v4_emb_scaled_20261211/README.md` names `condor/sim/embed_reco_v5.sh`; the wrapper is `make_embed_trees.sh`.
- `output/calibrations/sim/rho_v4_mdc2_central_20261211/README.md` names `mdc2_reco_v5_v4rho_campaign.job`; the job file is `make_mdc2_trees.job`.
- `configs/paths/sim.env` comments name `embed_reco.sh` and `mdc2_reco.sh`.
- `output/README.md` names `final_trend2_127cnn_it2222` and `candidate_v003*` as the run bases and the 12-12 UE terms.
