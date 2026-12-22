# PPG-14: dijet momentum balance x_J in Au+Au at 200 GeV (sPHENIX Run 2024), final analysis chain

Code, job files, configurations, lists and small inputs that make the final result of PPG14: x_J = pT,2 / pT,1 of anti-kT R = 0.3
calorimeter dijets in 0-10, 10-30, 30-50 and 50-90 % Au+Au, unfolded to the truth-jet level, and the p+p reference in the same
binning. Private repository; sPHENIX internal. Frozen on 2026-12-17 ("The analysis is final. These are the final results.").
It matches the analysis note at commit `f3effa4` and the paper draft at `3d26cd6` (Overleaf).

The chain starts from the analysis trees on tg01 (made with the Fun4All macros in `macros/fun4all`, which are included as the
record of how the trees were made and are not part of the rerun).

| Document | Content |
|---|---|
| `docs/INPUTS.md` | every input: the tg01 directories and the small inputs in `output/` |
| `docs/STORE.md` | what each directory of the tg01 store is (final inputs, final products, records, studies) |
| `docs/REPRODUCTION.md` | what was rerun from this repository and compared with the published result |
| `docs/FIGURES.md` | which figures of the note and the paper come from here, and how |

## Result

`<x_J>` over 0.28 < x_J < 1, truth leading jet 30-43.2 GeV, +- stat +- sys, after the binning correction of the projection:

| 0-10 % | 10-30 % | 30-50 % | 50-90 % | p+p |
|---|---|---|---|---|
| 0.5920 +- 0.0123 +- 0.0371 | 0.6762 +- 0.0095 +- 0.0097 | 0.7218 +- 0.0104 +- 0.0040 | 0.7475 +- 0.0145 +- 0.0074 | 0.7747 +- 0.0013 +0.0043 -0.0063 |

Binning correction (as in PPG-08): per x_J bin, the mean of three finer unfoldings (truth grid x2, truth grid x3, direct x_J
cells) over the projection of the (pT1, pT2) grid; one correction per result (nominal, every variation, the result without the
prior update, in each class; p+p nominal, JES and JER up / down); systematics rebuilt from the corrected results with the same recipe.
Statistical uncertainty from toys that include the correction (200 data toys, prior re-derived per toy in Au+Au; 100 response toys
per method); the `<x_J>` uncertainty is the toy spread. Code: `macros/analysis/crosschecks/{finebin_unfold_v2,direct_xj_unfold_v2,
proj_correction_stat_v1,proj_correction_v4}.C`, `condor/analysis/proj_correction_{v2,pp_v2}.job`, `proj_correction_stat_v2.job`;
figures `plotting/results/plot_final_aajes_v4.C` (`docs/FIGURES.md`).

Before the correction (steps 1-8 below; the unfolding run is the same): 0.5754 / 0.6594 / 0.7031 / 0.7298, p+p 0.7547 (p+p JER up /
down 0.7581 / 0.7499, JES up / down 0.7511 / 0.7567). Per-bin values of that stage: `<run base>/sys/unfold_sys_v3.txt`.

Refolding chi2/ndf: 16.1 / 9.3 / 1.7 / 0.7. Closure on independent halves of the simulation (2+2 iterations): within its
statistical uncertainty in all four classes (`macros/analysis/crosschecks/closure_half_v2.sh`). Both are made on the projection.

## What the chain does

| Item | Choice | Where it is set |
|---|---|---|
| Data | 127 runs; nine late runs with the centrality table of a neighbouring run; main and +-5 ns bunches | `lists/data/aajes_chunks_v1/`, `configs/paths/data.env` |
| Jets | anti-kT R = 0.3, release ana.589, CDB calo004 (MDC2 for simulation), EM-fraction-dependent JES | `setup.sh`, `macros/fun4all` |
| Data jet pT | c(class, pT0, f_EM) x pT0, pT0 = calibrated pT / 0.9311 (in-situ factor; divided, never multiplied) | `macros/preprocessing/data/data_tree_v2.C`, `condor/data/aajes_chunk_v1.sh` |
| Residual Au+Au JES c | from the response maps of the unscaled-tower simulation; the same c on the simulation's reco pT | `macros/calibrations/aa_residual_jes/`, `output/calibrations/aa_residual_jes/` |
| Resolution | per-jet JER (D. Lis, `JERSmear_dlis_2026-12-09.root`) and a UE term that depends on the event's HIJING-only sum E_T | `macros/preprocessing/matching/sim_match_calib_v2.C`, `condor/sim/match_aajes_v1.sh` |
| Response | PYTHIA8 + HIJING embedding and MDC2 jet10/20/30 with unscaled HIJING towers, matched pairs; event weight = class cut x z-vertex x sum E_T reweighted to the signal-like dijets of the data | `condor/analysis/unfold_v3.sh`, `configs/paths/analysis.env` |
| Combinatoric subtraction | flow-modulated background, v22 and v33 from linear trends in pT,2 (`trendcov_data127cnn.txt`) | `configs/unfolding_aajes_is/binning_AA.config`, `macros/analysis/unfolding/makeUnfoldingHists.C` |
| Sub-leading jet efficiency | from the same data | `condor/data/aajes_merge_v1.sh` |
| Unfolding | 2D Bayes in (pT,1, pT,2), per-bin prior updated once, 2 iterations in every class, reco underflow 25-30 GeV, truth floor 8.4 GeV | `macros/analysis/run_one_update_v2.sh`, `configs/unfolding_aajes_is/binning_AA.config` |
| Statistical error | 100 response toys (+) 200 data toys, prior re-derived in every data toy (`unfoldDataStatPrior_AA.C`); p+p: prior fixed | `macros/analysis/unfolding/xjSystematics.C` |
| Systematics | JES +-2.6 % (+) JER up / down (+) combinatoric (largest of three sideband / normalisation choices, level, v22 fit, v33 fit) (+) prior update (result without the update vs nominal); symmetric, quadrature, per x_J bin | `macros/analysis/unfolding/unfold_sys_v3.C` |
| p+p reference | D. Lis's p+p trees through the same unfolding code and binning; data pT / 0.9311; JER and JES +-2.6 % variations | `condor/analysis/pp_unfold.sh`, `macros/analysis/pp/` |

## Layout

| Path | Content |
|---|---|
| `setup.sh`, `build.sh` | environment (ana.589, calo004, `install/ana.589`, `configs/paths/*.env`); build of the local packages |
| `src/` | local packages: jet / background code of the release with this analysis' changes, tree makers, `dijetana` (headers shared by the macros) |
| `macros/` | Fun4All macros (record), calibrations, pre-processing (data, matching), analysis (unfolding, systematics, p+p, figures) |
| `condor/` | one job file and one wrapper per step |
| `configs/` | `paths/*.env` (every path), `unfolding_aajes_is/` (binning, selection, one file per variation), `unfolding_pp_lead26_v1/` (p+p) |
| `lists/` | chunk lists of the data, sample lists of the simulation |
| `output/` | small inputs kept with the code (payloads, residual JES, JER, UE term, response-weight target, model curves, earlier results for comparison); run directories are created here as links to tg01 and are ignored by git |
| `plotting/` | `make_results_aajes_v2.sh` (tables and result figures), `make_paper_figures.sh` (paper figures, p+p comparison) |
| `scripts/` | `compare_root.sh`: object-by-object comparison of two ROOT files or directories |

## How to rerun

On an SDCC sPHENIX node. Every step refuses to overwrite an existing output; a remake goes to a new `FINAL_STORE`
(`export FINAL_STORE=<new directory on tg01>` before `source setup.sh`). Set it always: the default of `setup.sh`
(`/sphenix/tg/tg01/jets/tmengel/ppg14/PPG-14_final_20261217`) is reserved for the full verification rerun, which has not been run, so that
directory does not exist (state in `docs/REPRODUCTION.md`). The job files pass `FINAL_STORE` of the submitting shell to the jobs.

```
git clone git@github.com:tmengel/PPG-14.git && cd PPG-14
source setup.sh            # release, CDB tag, paths; prints the configuration
./build.sh                 # once: local packages into install/ana.589 (about 10 min)
mkdir -p condor/logs/{data,sim,analysis}
```

| Step | Command (after `source setup.sh`) | Jobs, time, memory | Output |
|---|---|---|---|
| 1. Data pass | `cd condor/data && condor_submit aajes_chunk_v1.job` | 358, about 12 min, 1 GB | `$FINAL_STORE/data/{unfold_input,dijetnt}` |
| 2. Merge, efficiency | `condor_submit aajes_merge_v1.job` (after all of step 1) | 1, about 30 min, 2 GB | `$FINAL_STORE/data/unfold_input_rhonf_emf_div.root`, `efficiency/` |
| 3. Response trees | `cd condor/sim && condor_submit match_aajes_v1.job` (independent of 1-2) | 24, 600 MB, 30 GB disk | `$FINAL_STORE/response_sets/{nom,jerUp,jerDn}_emf_rhonf` |
| 4. Unfolding, class 0 | `cd condor/analysis && condor_submit list=list_aajes_is_c0.txt unfold_v4.job` (after 2 and 3) | 1, about 12 min, 3 GB requested | run directory `output/unfolding/final` -> `$FINAL_STORE/runs/final` |
| 5. Classes 1-3 | `condor_submit list=list_aajes_is_c123.txt unfold_v4.job` (after 4) | 3, about 12 min | same |
| 6. Variations | `condor_submit list=list_aajes_is_sys_grouped.txt unfold_v4.job` (after 5) | 4, 20-40 min | same |
| 7. p+p | `condor_submit pp_unfold_v2.job` (independent) | 1, 4 cores, about 45 min, 2 GB | `output/unfolding/pp/<variant>`, `$FINAL_STORE/pp` |
| 8. Tables, result figures | `plotting/make_results_aajes_v2.sh results final` | interactive, 1-2 min | `output/unfolding/final/sys/unfold_sys_v3{.txt,_mean.txt,.root}`, `plots/final_v2/` |
| 9. Paper figures, p+p comparison | `plotting/make_paper_figures.sh final output/unfolding/pp <outdir>` | interactive, 2 min | `<outdir>/{paper,pp}` |

Expected output of step 8:

```
class    <x_J>   stat    sys    | JES    JER    comb   prior-update
0-10 %   0.5754  0.0071  0.0360 | 0.0029 0.0032 0.0054 0.0354
10-30 %  0.6594  0.0054  0.0098 | 0.0043 0.0067 0.0057 0.0008
30-50 %  0.7031  0.0059  0.0038 | 0.0011 0.0014 0.0019 0.0028
50-90 %  0.7298  0.0081  0.0074 | 0.0023 0.0024 0.0004 0.0066
```

One job by hand, as a test (each wrapper's header gives its arguments): `condor/data/aajes_chunk_v1.sh`,
`condor/sim/match_aajes_v1.sh` (`MATCH_MAXFILES=2`), `RUN_NAME=<test> condor/analysis/unfold_v3.sh AAJES_IS 0 nominal`,
`PP_MAXEV=20000 PP_STORE=<scratch> PP_OUT=<scratch> condor/analysis/pp_unfold.sh nominal`.
Comparison with an earlier product: `scripts/compare_root.sh <A> <B> [name pattern]`.

**From the stored products instead of steps 1-3** (the files the published numbers were made from; `docs/INPUTS.md`, section 3).
`unfold_v3.sh` takes the data and the response only from `$FINAL_STORE`, so make a new store that links them:

```
S=<new directory on tg01>; mkdir -p $S
ln -s /sphenix/tg/tg01/jets/tmengel/ppg14/desk03_aaJES_20261217/data_v2 $S/data
ln -s /sphenix/tg/tg01/jets/tmengel/ppg14/remake_20261211_calo004/a2w_aajes_is_20261217/response_sets $S/response_sets
export FINAL_STORE=$S; source setup.sh     # then steps 4-9
```

**Tables and figures of the stored run without any unfolding** (steps 8-9 never overwrite, so work on a copy; 119 MB):

```
cp -r /sphenix/tg/tg01/jets/tmengel/ppg14/remake_20261211_calo004/a2w_aajes_is_20261217/runs/aajes_is_20261217/A1_scaled <scratch>/stored/
ln -s <scratch>/stored output/unfolding/stored
plotting/make_results_aajes_v2.sh results stored
plotting/make_paper_figures.sh stored /sphenix/tg/tg01/jets/tmengel/ppg14/remake_20261211_calo004/pp_aajes_runs_20261217 <outdir>
```

The run directory below the run base is called `A1_scaled/perbin/one_update_perbin` for historical reasons; the name carries no
meaning (the towers are unscaled).

## Rules

- Never write into an existing directory of a store; a remake is a new directory.
- The in-situ factor divides the calibrated pT of data only. No option multiplies by it.
- Condor: `Log` in `/tmp`; create `condor/logs/<step>` before submitting; inputs are staged to the job's scratch directory.
- No plot from here carries "Preliminary"; the label is `sPHENIX Internal`.
