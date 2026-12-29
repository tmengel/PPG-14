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

Published result: **"final_v2" with the systematic recipe v14 (2026-12-29 evening)**. `<x_J>` over 0.28 < x_J < 1, truth leading
jet 30-43.2 GeV, sub-leading above 10.1 GeV, +- stat +- sys, after the binning correction of the projection:

| 0-10 % | 10-30 % | 30-50 % | 50-90 % | p+p |
|---|---|---|---|---|
| 0.5732 +- 0.0135 +- 0.0536 | 0.6713 +- 0.0098 +- 0.0454 | 0.7226 +- 0.0104 +- 0.0105 | 0.7476 +- 0.0145 +- 0.0108 | 0.7737 +- 0.0013 +0.0078 -0.0090 |

Parts of the Au+Au systematic uncertainty on `<x_J>`:

| Class | JES | JER | comb | unfolding | method | efficiency |
|---|---|---|---|---|---|---|
| 0-10 % | 0.0228 | 0.0073 | 0.0219 | 0.0411 | 0.0020 | 0.0115 |
| 10-30 % | 0.0166 | 0.0134 | 0.0155 | 0.0363 | 0.0020 | 0.0063 |
| 30-50 % | 0.0076 | 0.0044 | 0.0036 | 0.0037 | 0.0020 | 0.0005 |
| 50-90 % | 0.0068 | 0.0049 | 0.0010 | 0.0064 | 0.0021 | 0 |

p+p is corrected for the MBD efficiency of the triggered dijets (`pp_mbd_eff_v2`; 0.7747 before, shift -0.0011 +- 0.0004).
`<x_J>`(Au+Au) - `<x_J>`(p+p): -0.2004 / -0.1024 / -0.0510 / -0.0261 (JES and JER correlated between the two systems;
`sys_corr_update_v1.txt` of the publication). The tables and figures of the publication are in the analysis working directory,
`ppg14/results/final` (`README.md` there has the history of the recipes, `PUBLISHED.txt` the md5 sums and sources); the v13
publication is `ppg14/archive/results/final_v2_v13_20261229/`.

The chain "final_v2" (after the review of 2026-12-21): `condor/analysis/final_v2_chain_v7.sh` with `configs/unfolding_final_v2/`
(per-pair sub-leading efficiency, flow trend refitted on the final data, every variation with its own prior update, Bayes 2 / 2).
Binning correction: per x_J bin, the mean of three finer unfoldings (truth grid x2, truth grid x3, direct x_J cells) over the
projection of the (pT1, pT2) grid, one correction per result. Statistical uncertainty from toys that include the correction
(200 data toys with the prior re-derived per toy in Au+Au, 100 response toys per method).

Systematic recipe v14, in quadrature per x_J bin: JES (larger of the +-2.6 % shifts (+) residual Au+Au correction set to unity below
25 GeV) (+) JER (+) combinatoric (level, v22, v33, sideband range (+) non-closure of the subtraction on PYTHIA jets embedded into
minimum-bias Au+Au data, with the matched jets at 1.37 and the other jets at 1.55 times the raw pT: runs `OVLMIXUP` / `OVLMIXDN`)
(+) unfolding = max(prior update, closure on a reweighted truth, iterations) (+) spread of the three binning-correction methods
(+) sub-leading efficiency = larger of the runs `EFFK` / `EFFKOWN`, in which the efficiency correction is divided by the ratio
kappa of the true to the Poisson efficiency measured on PYTHIA embedded into minimum-bias data (replaces the inclusive-selection term
of v11-v13). Each variation run is the full chain with its own prior update; the term is |variation / nominal - 1| (larger of up and
down) after the nominal binning correction.

Code: `macros/analysis/crosschecks/proj_correction_v{9,11,12,13,14}.C`, `sys_signed_cov_v2.C`, `sys_corr_update_v1.C`,
`overlay_closure_{fill_v2,ana_v3}.C`, `make_ovl_configs_v1.py`, `overlay_eff_ana_v2.C`, `pp_mbd_eff_v2.C`, `pp_mbd_apply_v1.C`,
`configs/unfolding_ncorr_v1/{OVLMIXUP,OVLMIXDN,EFFK,EFFKOWN}`; figures `plotting/results/plot_final_aajes_v7.C`,
`macros/analysis/figures/{make_paper_model_curves_v2,paper_xj_aajes_v2,paper_f123_drafts_v12,paper_dxj_vs_raa_v6,note_pp_compare_projcorr_v2}.C`
(`docs/FIGURES.md`). Everything after the unfolding runs, from the stored runs to the published tables and figures, is one script:
`macros/analysis/make_final_v2_v14.sh <new directory>` (2026-12-29: tables and ROOT files identical to `ppg14/results/final`, 30
figures pixel-identical; `docs/REPRODUCTION.md`, section "final_v2").

Known limits of the central classes (studies of 2026-12-23 to 12-29, cross checks only; `docs/FIGURES.md`, section "Studies after
2026-12-22"): the refolded result does not describe the reconstructed data in 0-10 % and 10-30 % (chi2 / ndf 2508 / 41 and 665 / 43 with
data errors, 204 and 115 with the statistical errors of the simulation; 64 / 37 and 25 / 33 in 30-50 % and 50-90 %), and in 0-10 % the
result at two iterations depends strongly on the prior.

**Which sections describe what.** "What the chain does" and "How to rerun" below describe the chain of 2026-12-17 (`unfold_v3.sh`,
`configs/unfolding_aajes_is`, step 8 with `unfold_sys_v3.C`); the expected output of step 8 is that result, not the published one.
The published result changes the unfolding stage and everything after it: `configs/unfolding_final_v2/` (per-pair efficiency, refitted
trends `trendcov_aajes127.txt`, sideband-range variations), `condor/analysis/final_v2_chain_v1.{sh,job}` for the nominal and the
variations (later runs `final_v2_chain_v7.sh`), the runs of the binning correction, toys, iterations, closure and B11, and the
post-processing v9 -> v14. The commands are in `docs/REPRODUCTION.md`, section "final_v2"; the stores in `docs/INPUTS.md`, section 6.
The data pass and the response trees (steps 1-3) are the same in both.

## What the chain does

| Item | Choice | Where it is set |
|---|---|---|
| Data | 127 runs; nine late runs with the centrality table of a neighboring run; main and +-5 ns bunches | `lists/data/aajes_chunks_v1/`, `configs/paths/data.env` |
| Jets | anti-kT R = 0.3, release ana.589, CDB calo004 (MDC2 for simulation), EM-fraction-dependent JES | `setup.sh`, `macros/fun4all` |
| Data jet pT | c(class, pT0, f_EM) x pT0, pT0 = calibrated pT / 0.9311 (in-situ factor; divided, never multiplied) | `macros/preprocessing/data/data_tree_v2.C`, `condor/data/aajes_chunk_v1.sh` |
| Residual Au+Au JES c | from the response maps of the unscaled-tower simulation; the same c on the simulation's reco pT | `macros/calibrations/aa_residual_jes/`, `output/calibrations/aa_residual_jes/` |
| Resolution | per-jet JER (D. Lis, `JERSmear_dlis_2026-12-09.root`) and a UE term that depends on the event's HIJING-only sum E_T | `macros/preprocessing/matching/sim_match_calib_v2.C`, `condor/sim/match_aajes_v1.sh` |
| Response | PYTHIA8 + HIJING embedding and MDC2 jet10/20/30 with unscaled HIJING towers, matched pairs; event weight = class cut x z-vertex x sum E_T reweighted to the signal-like dijets of the data | `condor/analysis/unfold_v3.sh`, `configs/paths/analysis.env` |
| Combinatoric subtraction | flow-modulated background, v22 and v33 from linear trends in pT,2 (`trendcov_data127cnn.txt`) | `configs/unfolding_aajes_is/binning_AA.config`, `macros/analysis/unfolding/makeUnfoldingHists.C` |
| Sub-leading jet efficiency | from the same data | `condor/data/aajes_merge_v1.sh` |
| Unfolding | 2D Bayes in (pT,1, pT,2), per-bin prior updated once, 2 iterations in every class, reco underflow 25-30 GeV, truth floor 8.4 GeV | `macros/analysis/run_one_update_v2.sh`, `configs/unfolding_aajes_is/binning_AA.config` |
| Statistical error | 100 response toys (+) 200 data toys, prior re-derived in every data toy (`unfoldDataStatPrior_AA.C`); p+p: prior fixed | `macros/analysis/unfolding/xjSystematics.C` |
| Systematics | JES +-2.6 % (+) JER up / down (+) combinatoric (largest of three sideband / normalization choices, level, v22 fit, v33 fit) (+) prior update (result without the update vs nominal); symmetric, quadrature, per x_J bin | `macros/analysis/unfolding/unfold_sys_v3.C` |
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
gh repo clone tmengel/PPG-14 && cd PPG-14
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
