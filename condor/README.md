# condor: everything that runs in batch

## Final chain

Order, commands and sizes: top-level `README.md`, "How to rerun". Files:

| Step | Job file | Wrapper |
|---|---|---|
| Data pass, 358 chunks | `data/aajes_chunk_v1.job` | `data/aajes_chunk_v1.sh` |
| Merge, sub-leading efficiency | `data/aajes_merge_v1.job` | `data/aajes_merge_v1.sh` |
| Data pass with the residual JES at unity below 25 GeV (JES part below 25 GeV) | `data/aajes_chunk_v2.job`, `data/aajes_merge_v2.job` | `data/aajes_chunk_v2.sh`, `data/aajes_merge_v2.sh` |
| Response trees, 24 groups | `sim/match_aajes_v1.job` (`sim/match_aajes_groups_v1.txt`) | `sim/match_aajes_group_v1.sh`, `sim/match_aajes_v1.sh` |
| Unfolding: nominal and variations, each with its own prior update | `analysis/final_v2_chain_v1.job` (`final_v2_chain_v1.txt`) | `analysis/final_v2_chain_v1.sh`; the later versions `final_v2_chain_v{2..8}.sh` add inputs from the environment for the jobs below |
| Finer unfoldings of the binning correction and their toys | `analysis/proj_correction_v3.job`, `analysis/proj_correction_stat_v3.job` | `analysis/proj_correction_v3.sh`, `analysis/proj_correction_stat_v1.sh` |
| Residual JES at unity below 25 GeV, unfolding | `analysis/b11_unfold_v1.job` | `analysis/b11_unfold_v1.sh` |
| Run without the efficiency correction | `analysis/final_v2_noeff_v1.job` | `analysis/final_v2_noeff_v1.sh` |
| Toys on the variations | `analysis/var_shift_stat_v1.job` | `analysis/var_shift_stat_v1.sh` |
| Comb non-closure and efficiency variations (configs `configs/unfolding_ncorr_v1/`) | `analysis/final_v2_ncorr_v{4,5,6,7}.job` | `analysis/final_v2_ncorr_v1.sh` |
| Embedded-data fills behind those configs | `sim/overlay_closure_fill_v2.job`, `sim/overlay_eff_fill_v2.job` | the `.sh` of the same names |
| p+p | `analysis/pp_unfold_v2.job` (= `pp_unfold.job` + `FINAL_STORE`, `PP_STORE`, `PP_OUT` passed to the job) | `analysis/pp_unfold.sh` |
| p+p MBD efficiency | `analysis/pp_mbd_eff.job` | `analysis/pp_mbd_eff.sh` |
| p+p toys with the prior re-derived in every data toy (and the fixed-prior pass on the same toys) | `analysis/pp_stat_prior_per_toy.job` | `analysis/pp_stat_prior_per_toy.sh` |

The iteration scans (`macros/analysis/crosschecks/iterscan_npnf_run_all_v2.sh`) and the reweighted-truth closure
(`closure_reweighted_run_v1.sh`) run interactively. Tables and figures: `macros/analysis/make_final_results.sh`.

## Development record

Everything below describes the steps as they were run during the development, including earlier nominals. The tree-making steps
show how the inputs on tg01 were made. `analysis/unfold.job` / `unfold.sh` (an earlier nominal) are not in this repository.

Submit from the top directory after `source setup.sh`; create the log directory first (a missing one holds the batch). Each job
file carries its submit command, job count, length and memory in its header. `Log` is in `/tmp`. Paths come from
`configs/paths/*.env`; a job file's `env="NAME=value ..."` overrides one of them for a remake into a new directory. No step
overwrites an existing output.

| Step | Job file | Wrapper | Jobs, time, memory (measured) |
|---|---|---|---|
| Data trees, 118 runs | `data/make_trees.job` (`group=main njobs=9581`) | `data/make_trees.sh` | 9,581, 2 GB |
| Data trees, nine late runs | `data/make_trees.job` (`group=nine njobs=2132`) | `data/make_trees.sh` | 2,132, 2 GB |
| Data pass per run, 118 runs | `data/perrun_main.job` | `data/perrun_group.sh`, `data/perrun.sh` | 45, about 22 min, 1 GB |
| Data pass per run, nine runs (neighbor-table centrality) | `data/perrun_nine.job` | `data/perrun_group.sh`, `data/perrun.sh` | 7, 20-45 min, 1 GB |
| Merge to 127 runs, sub-leading efficiency | `data/merge.job` | `data/merge.sh` (`data/count_entries.C` checks the merge) | 1, about 10 min, 1 GB |
| MDC2 UE calibration (stored payload; not rerun) | `sim/mdc2_ue_central.job` | `sim/mdc2_ue_central.sh`, then `sim/mdc2_ue_payload.sh` | 300, 26-73 min, 2 GB |
| Embedding trees and skims | `sim/make_embed_trees.job` | `sim/make_embed_trees.sh` | one block of about 50 DSTs per job, 2 GB |
| MDC2 trees and skims | `sim/make_mdc2_trees.job` | `sim/make_mdc2_trees.sh` | 4,500, about 50 min, 3.5 GB |
| HIJING-only sum-E_T friend trees (stored on tg01; merge and MDC2 mapping tested identical, the rest not rerun) | `sim/hijsumet_v1.job`, `sim/hijsumet_truth_v2.job`, `sim/hijsumet_truth_v2_mdc2extra.job`, `sim/hijsumet_merge_v2.job`, `sim/mdc2_hijsumet_friend_v3.job` | the `.sh` of the same names; lists `lists/sim/hijsumet_v1/` | not measured here |
| Matched response trees (nominal, JER up, JER down) | `sim/match.job` + `sim/match_groups.txt` | `sim/match_group.sh`, `sim/match.sh` | 15, 16-25 min, 600 MB |
| Unfolding and systematics of an earlier nominal | `analysis/unfold.job` with `list=list_nominal.txt`, then `list_sys.txt`, `list_bunch.txt` (lines: profile class task) | `analysis/unfold.sh` -> `analysis/unfold_task.sh` | 4 + 74 + 8, about 12 min, 3 GB |
| Cross check: closure of the combinatoric subtraction | `analysis/comb_closure.job` | `analysis/comb_closure.sh` | 13, 2 GB; not rerun after the cleanup |
| Data pass with the residual JES, 127 runs in 358 chunks | `data/aajes_chunk_v1.job` (`lists/data/aajes_chunks_v1/chunk_list.txt`) | `data/aajes_chunk_v1.sh` (`data_tree_v2.C`, `dijet_ntuple_v2.C`) | 358, 1 GB; one chunk of each group rerun as a check, the full pass is the stored `data_v2` |
| Merge of the chunks, sub-leading efficiency | `data/aajes_merge_v1.job` | `data/aajes_merge_v1.sh` | 1, 2 GB; not rerun |
| Matched response trees (residual JES, sum-E_T UE, per-jet JER nominal / up / down) | `sim/match_aajes_v1.job` + `sim/match_aajes_groups_v1.txt` | `sim/match_aajes_group_v1.sh`, `sim/match_aajes_v1.sh` (`sim_match_calib_v2.C`, `dijet_pair_matching{,_inclusive}_v3.C`) | 24, 600 MB; one file per sample checked, the full set is the stored |
| Unfolding of the nominal before the per-variation prior update (the stored run of the earlier result) | `analysis/unfold_v4.job` (= `unfold_v3.job` + `FINAL_STORE` passed to the job) with `list=list_aajes_is_c0.txt`, `list_aajes_is_c123.txt`, then `list_aajes_is_sys.txt`, `list_aajes_is_priorjewd.txt` | `analysis/unfold_v3.sh` -> `analysis/unfold_task_v2.sh` | 1 + 3 + 68 + 4, 11-12 min, at most 733 MB measured (3 GB requested); clusters 789177-789180 |
| Cross checks of review group B (not part of the result) | `analysis/nagle_bcheck_v2.job` (4 jobs, one per class, about 30 min, 3 GB; v1 staged the inputs and was not matched) | `analysis/nagle_bcheck_v2.sh`: seven checks per class without toys (`ref`, `jesup`, `jesdn`, `sb20`, `sb22`, `trend`, `efffine`), data stage `macros/analysis/unfolding/makeUnfoldingHists_v2.C` (hooks `BCHECK_ZYAM_HIGH`, `BCHECK_EFF_FINE`), check config `configs/unfolding_bchecks_20261221/`; output `/sphenix/tg/tg01/jets/tmengel/ppg14/nagle_bchecks_20261221/runs/<check>` |
| Chain of the result: nominal and every variation with its own prior update | `analysis/final_v2_chain_v1.job` (12 jobs = 4 classes x 3 groups of 6 variations in `final_v2_chain_v1.txt`, about 36 min, 3 GB) | `analysis/final_v2_chain_v1.sh <class> <variations>`: data stage `makeUnfoldingHists_v3.C`, passes 1, 2, 0 per variation, config `configs/unfolding_final_v2/`; output `/sphenix/tg/tg01/jets/tmengel/ppg14/final_v2_20261221/{runs/<variation>,views/}`; run directories made with `make_rundir.sh` before submitting |
| Residual Au+Au JES at unity below 25 GeV (JES part of the result), data stage | `data/aajes_chunk_v2.job` (358 jobs, about 25 min, 1 GB; both treatments per job), then `data/aajes_merge_v2.job` (2 jobs, about 30 min, 2 GB) | `data/aajes_chunk_v2.sh` (`data_tree_v3.C`, `dijet_ntuple_v3.C`, argument `aajes_low` = `unity` or `map`), `data/aajes_merge_v2.sh <low>`; `B11_OUT` = `/sphenix/tg/tg01/jets/tmengel/ppg14/final_v2_20261221/b11_jes_low_v1/data` | one chunk tested 12-21: `frozen` identical to the stored chunk |
| Residual JES below 25 GeV: unfolding of the two treatments | `analysis/b11_unfold_v1.job` (4 jobs, about 12 min, 3 GB) | `analysis/b11_unfold_v1.sh <class>` -> `analysis/final_v2_chain_v2.sh` (= v1 with `FINAL_V2_DATA`, `FINAL_V2_EFF`); `B11_BASE` = the directory above; run directories with `make_rundir.sh` first | |
| Cross check B12: mirrored (all-jet) response with the final systematics | `analysis/mirror_final_v1.job` (8 matching jobs, 8-20 min), then `analysis/mirror_final_chain_v1.sh prepare` and `analysis/mirror_final_chain_v1.job` (1 job, about 20 min, 2 GB) | `analysis/mirror_final_v1.sh`, `analysis/mirror_final_chain_v1.sh`; output `final_v2_20261221/mirror_v1/` | r table class-averaged (`MIRROR_RTAB=cls`) |
| Cross check D5: flavor mix QQMIX38 with its own prior update | `analysis/final_v2_qqmix_v1.job` (1 job, four classes, about 30 min, 3 GB) | `analysis/final_v2_qqmix_v1.sh` -> `final_v2_chain_v1.sh <class> QQMIX38`. The response macro reads the prior target of a flavor variation under the name `PRIMER2_nominal`; the wrapper links that name to the variation's own `PRIMER2_MIX38` result in `runs/QQMIX38/unfolding_hists` and checks the prior-target line of the log. Reference: FLAVNOM (the nine parton-tagged samples) |
| Cross check D6: JEWEL-shaped prior on the new nominal | `analysis/final_v2_priorjewd_v1.job` (1 job, four classes, about 12 min, 3 GB) | `analysis/final_v2_priorjewd_v1.sh`: `makeModelTruth_v2desk.C` (JEWEL x_J per class -> `JEWDTGT`), pass 0 with `configs/unfolding_final_v2/binning_priorjewd_AA.config` in `runs/nominal` (adds files named PRIORJEWD, changes none), result linked into `views/all` |
| Cross check: full closure of the nominal response (note figures `closure_FULL_cent<c>`) | none (interactive, a few minutes per class) | `analysis/closure_full_v1.sh <run base> <outdir> [class]` | ported 12-18, syntax-checked only; the note figures are drawn from the 12-17 run of the same code (`N/w3_notefigs_20261217/closure_full`) |
| Cross check: even / odd simulation halves for the half closure (`closure_half_v1.sh`) | `sim/kappasim_A2wv16.job` | `sim/kappasim_A2wv16.sh` (`sim_match_calib_v2.C`, `comb_closure_fill_v11.C`) | ported 12-18, not run here; the stored halves (29 + 29 MB) are in `N/closure_half_A2wv16_20261217`, `docs/INPUTS.md` section 5 |

Not in batch: the centrality tables of the nine runs (`macros/preprocessing/data/centcalib_*.C`) and the min-bias UE terms
(`macros/preprocessing/ue_smearing/`) were made by hand; their outputs are stored inputs.

`lists/`: DST and job lists (`data/remake_20261206/jobs_1seg_v4.txt`: 9,581 data segments; `cand_run_groups.txt`: 45 run groups;
`data/remake_20261212/`: the nine runs; `sim/remake_20261206/`: embedding and MDC2 job lists). `logs/` is created for the jobs
and ignored by git.
