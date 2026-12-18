# full-analysis: the nominal PPG14 chain in one place

Code, lists, job files, configurations and small inputs of the nominal chain of the Au+Au dijet x_J analysis. Since 2026-12-17
(evening) the nominal is **A2W_AAJES_IS** (Tanner 12-17: residual Au+Au JES x calibrated pT / in-situ 0.9311 from the file, desk03's
proposal), ported as new versioned files: `docs/NOMINAL_A2W_AAJES_IS_20261217.md`. The A2W_JER_SUMW chain of earlier on 12-17
(`docs/NOMINAL_A2W_20261217.md`, `condor/analysis/unfold{,_v2}.sh`, `plotting/make_results_v{2,3}.sh`) stays in place unchanged as a record.
The A1_scaled analysis stage of 12-15 / 12-16 is in `../archive/full-analysis/analysis_stage_a1_20261216/`.
It holds the nominal chain (and the records named above): one file per step, called by its name, the nominal choice as the default, every
value in `configs/`. Development and studies are in the parent directory (`..`); nothing here reads code from there.
The directory was cleaned on 2026-12-15 (`docs/CLEANUP_REPORT.md`: what changed, benchmark of every artifact against the state
before, baseline commit 1494530).

- What each step does: `docs/ANALYSIS_STEPS.md`
- Where every analysis decision is set (file, key, nominal value; which systematics are on): `docs/ANALYSIS_SETTINGS.md`
- What is still open in the chain: `docs/OUTSTANDING.md`
- Every file, its origin, and every file removed or renamed: `docs/MANIFEST.tsv`

## The nominal: A2W_AAJES_IS (Tanner 12-17; details and files in `docs/NOMINAL_A2W_AAJES_IS_20261217.md`)

| Item | Choice | Where it is set |
|---|---|---|
| Data | 127 runs (`candidate_v002_127cnn`), the nine late runs with the neighbour-table centrality; main and +-5 ns bunches together | `condor/lists/data/aajes_chunks_v1/` |
| Jets | anti-kT R = 0.3, ana.589, calo004 (MDC2 for simulation), EM-fraction JES; data pT = c(class, pT0, f_EM) x pT0 with pT0 = calibrated pT / 0.9311 (in situ R = 0.3, `jes_insitu_v3.root`) | `macros/preprocessing/data/data_tree_v2.C`, `condor/data/aajes_chunk_v1.sh` |
| Residual JES c | from the A2w response maps per class, EM fraction and pT; same c on the simulation's calibrated reco pT | `macros/calibrations/aa_residual_jes/`, `output/calibrations/aa_residual_jes/aa_residual_jes_v1.root` |
| Resolution | per-jet JER `JERSmear_dlis_2026-12-09.root`; UE term from the event's HIJING-only sum E_T | `macros/preprocessing/matching/sim_match_calib_v2.C`, `condor/sim/match_aajes_v1.sh` |
| Response | A2w unscaled towers + MDC2 jet10/20/30, matched only, existing pair categories; weight class cut x z-vertex x in-class sum E_T to the signal-like dijets (`data_targets_signal_v1.root`) | `condor/analysis/unfold_v3.sh` |
| Combinatoric subtraction | trend2, constants `trendcov_data127cnn.txt` | `configs/unfolding_aajes_is/binning_AA.config` |
| Sub-leading efficiency | from the same data | `condor/data/aajes_merge_v1.sh` |
| Unfolding | per-bin (pT1, pT2) prior, 2 / 2 / 2 / 2 iterations, leading 30-43.2 GeV, reco underflow 25-30 GeV, truth floor 8.4 GeV | `configs/unfolding_aajes_is/binning_AA.config` |
| Systematics | JES +-2.6 %, JER (sysup / sysdown), comb (max of NSB / NR20 / NR04, level, fit2, fit3), prior update (PRIMER2_nominal vs nominal); symmetric, quadrature (Tanner 12-17 final; JEWEL / mirror recipe of `unfold_sys_v2.C` superseded) | `macros/analysis/unfolding/unfold_sys_v3.C` |

Result (`<x_J>`, x_J 0.28-1.0, leading 30-43.2 GeV; `../results/final/`):

| 0-10 % | 10-30 % | 30-50 % | 50-90 % |
|---|---|---|---|
| 0.575 +- 0.007 +- 0.036 | 0.659 +- 0.005 +- 0.010 | 0.703 +- 0.006 +- 0.004 | 0.730 +- 0.008 +- 0.007 |

The prior-update term dominates the systematic in 0-10 % and 50-90 %; it is a lower bound of the prior bias at the x_J extremes
in 0-30 % (quenched-truth closure). Superseded JEWEL / mirror systematic: 0.036 / 0.013 / 0.012 / 0.004. Previous results: A2W_JER_SUMW 0.567 / 0.646 / 0.701 / 0.731;
A1_scaled (12-15) 0.592 / 0.669 / 0.700 / 0.737.

## Layout

| Path | Content |
|---|---|
| `setup.sh`, `build.sh` | environment (ana.589, calo004 / MDC2, `install/ana.589`, `configs/paths/*.env`); build of all local packages |
| `src/` | `coresoftware_cand6` (jetbase, jetbackground, rhouecalib), `myana`, `mbskim`, `rhocalsel`, `embedana`, `dijetana` (headers shared by the macros). RooUnfold: library of the release (snapshot archived 12-16) |
| `install/` | the only prefix the chain uses; made by `./build.sh` |
| `macros/` | Fun4All macros, calibrations, pre-processing, analysis; `macros/README.md` |
| `condor/` | job files and wrappers, one pair per step; `condor/README.md`. `lists` is a link to `condor/lists` |
| `configs/` | `analysis.config`, `unfolding/`, `paths/`; `configs/README.md` |
| `output/` | small inputs kept with the code (payloads, UE terms, prior inputs, delta-phi fits) and the run directories |
| `plotting/` | `make_results_aajes_v2.sh`: the result tables and figures of the nominal; older drivers; `plotting/README.md` |
| `scripts/` | benchmark of the chain's artifacts; `scripts/README.md` |

Large files are on tg01, `N = /sphenix/tg/tg01/jets/tmengel/ppg14/remake_20261211_calo004`, and are reached only through
`configs/paths/*.env` and `lists/`.

## Rules

- **Never write into an existing directory of the store.** Every step stops if its output exists; a remake gets a new directory
  through `env="NAME=<new directory>"` (job files) or `tb=<name>` (unfolding).
- Jet pT of data = EM-fraction-calibrated pT divided by the in-situ factor (nominal: 0.9311 from `jes_insitu_v3.root`, then x the residual c); older stages used 0.935. There is no option that multiplies by the in-situ factor.
- Condor: `Log` in `/tmp`; create the log directory before `condor_submit`; at most 10,000 jobs per submit node.
- Run from this directory after `source setup.sh`; job files take `DIJET_ANA` from the shell (= this directory).

## Quick start: from the stored inputs to the result table

```
cd /sphenix/user/tmengel/ppg14/full-analysis && source setup.sh
mkdir -p condor/logs/analysis && cd condor/analysis
condor_submit list=list_aajes_is_c0.txt unfold_v3.job        # class 0 first (static inputs), then list_aajes_is_c123.txt,
                                                             # then list_aajes_is_sys.txt (68); add run_name=<new> for a remake
cd ../.. && plotting/make_results_aajes_v2.sh results <run base>   # <run base>/sys/unfold_sys_v3_mean.txt, <run base>/plots/final_v2
```

Expected `<x_J>`: 0.5754 / 0.6594 / 0.7031 / 0.7298 (stored run `output/unfolding/aajes_is_20261217`, clusters 789177-789180).
Order and details: `docs/NOMINAL_A2W_AAJES_IS_20261217.md`. The A2W_JER_SUMW quick start (`unfold.job`, `make_results_v2.sh`) is in
`docs/NOMINAL_A2W_20261217.md`.

## The full chain

Jobs, time per job and memory as measured in the productions of 12-11 to 12-15; the submit lines are in the header of each job file.

| Step | Job file | Jobs | Makes |
|---|---|---|---|
| 1. UE calibration of the simulation (stored payloads in `output/calibrations`; not rerun) | `condor/sim/mdc2_ue_central.job`, then `condor/sim/mdc2_ue_payload.sh` | 300, 26-73 min, 2 GB | MDC2 rho payload |
| 2. Trees | `condor/data/make_trees.job` (`group=main`, `group=nine`) | 9,581 + 2,132, 2 GB | data trees |
| | `condor/sim/make_embed_trees.job` | one per 50 DSTs, 2 GB | embedding trees |
| | `condor/sim/make_mdc2_trees.job` | 4,500, 50 min, 3.5 GB | MDC2 trees |
| 3. Data pass per run | `condor/data/perrun_main.job` | 45, 22 min, 1 GB | unfolding input and dijet ntuple, 118 runs |
| | `condor/data/perrun_nine.job` | 7, 20-45 min, 1 GB | the same for the nine runs (centrality table `$CENT_TABLE_NINE`, made by `macros/preprocessing/data/centcalib_*.C`) |
| | `condor/data/merge.job` | 1, 10 min, 1 GB | merged input of the 127 runs, sub-leading efficiency |
| 4. UE term of the smearing | `macros/preprocessing/ue_smearing/make_ue_applied.sh` (stored terms: `output/ue_smearing`) | by hand | per-class UE term |
| 4a. Data pass with the residual JES (nominal; replaces 3 for this result) | `condor/data/aajes_chunk_v1.job`, then `condor/data/aajes_merge_v1.job` (residual from `macros/calibrations/aa_residual_jes/`) | 358, about 12 min, 1 GB; 1 | unfolding input, ntuple, SLE (stored: desk03 `data_v2`; not rerun in full) |
| 5. Matched response trees | nominal: `condor/sim/match_aajes_v1.job` (24 groups, 600 MB; not rerun in full, sets copied to `N/a2w_aajes_is_20261217/response_sets`); A2W_JER_SUMW as run: `condor/sim/a2w_response_as_run/`; `condor/sim/match.job` is the A1_scaled step | | response sets |
| 6. Combinatoric trends | `macros/analysis/combinatoric/run_trend.sh` | by hand | trend keys of `binning_AA.config` (`configs/unfolding/README.md`) |
| 7. Unfolding and systematics | nominal: `condor/analysis/unfold_v3.job` with `list_aajes_is_{c0,c123,sys}.txt` (`priorjewd` only for the superseded JEWEL record) (A2W_JER_SUMW: `unfold.job`) | 1 + 3 + 68 + 4, 11-12 min, < 1 GB used (3 GB requested) | run base `output/unfolding/<run_name>` |
| 8. Tables and figures | `plotting/make_results_aajes_v2.sh results <run base>` (superseded JEWEL / mirror: `make_results_aajes_v1.sh`; A2W_JER_SUMW: `make_results_v2.sh`) | interactive, a few min | `<run base>/sys/unfold_sys_v3*`, `<run base>/plots/final_v2/` |

One data segment by hand: `condor/data/make_trees.sh` (usage in its header). The data jobs have to be split over submit nodes.
Step 7 per class: data stage with the combinatoric subtraction (`makeUnfoldingHists.C`), primer and final pass
(`macros/analysis/run_one_update_v2.sh`), statistical toys, JES / JER, combinatoric variations, prior, comb non-closure, flavor split (task list in `condor/analysis/unfold_task.sh`).
Bunch cross check: `list_bunch.txt` (profiles MAIN, SAT).

## Not in this directory

The 12-12 chain (118 runs, JER 10.7 %), the record response fillings and the cross checks of 12-15 (inclusive, p+p, projection,
iteration scan, label radius) are in the parent directory and its `archive/`; the files of them that were here until the
cleanup are listed in `docs/MANIFEST.tsv` and exist in commit 1494530. Kept here as cross checks, outside the result chain:
`macros/analysis/crosschecks/` and `condor/analysis/comb_closure.job`.
