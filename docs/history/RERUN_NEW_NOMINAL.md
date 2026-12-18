# Steps to re-run for the new nominal (in-situ and JER from files)

> **2026-12-17:** the nominal is now the A2W_JER_SUMW chain; its analysis stage (unfolding, systematics, response weight) is set in `condor/analysis/unfold.sh` and `configs/unfolding`, see `docs/NOMINAL_A2W_20261217.md`. What this file says about the analysis stage describes the archived A1_scaled stage (`../archive/full-analysis/analysis_stage_a1_20261216/`); the data stage is unchanged.

Written 2026-12-16 (cleanup worker; order of 12-16, Addendum 1 A). **Nothing here was run.** The stored tables
(`output/unfolding/cleanup_final_20261215`, reproduced by `DIJET_MODE=stored`) are the result with the in-situ constant
0.935 and the flat JER 6.0 +- 2.4 points. The defaults of `configs/analysis.config` are now `INSITU_SOURCE: file` and
`JER_SOURCE: file`; a result with them needs the steps below, each into a NEW output directory (the variables named in
the last column have to point to new directories before the step; the present ones hold the stored result and are not
overwritten).

| # | Step | Why it changes | Job file | Jobs, length, memory | Output variable (new directory) |
|---|---|---|---|---|---|
| 1 | Data pass per run, 118 runs | in-situ divisor per jet from `fJES_pa_R03` (0.9311 for 10.5-91 GeV) instead of 0.935 | `condor/data/perrun_main.job` | 45, about 22 min, 1 GB | `DATA_PERRUN_MAIN` |
| 2 | Data pass per run, nine runs | same | `condor/data/perrun_nine.job` | 7, 20-45 min, 1 GB | `DATA_PERRUN_NINE` |
| 3 | Merge to 127 runs, sub-leading efficiency | follows 1 and 2; the efficiency file is a calibration (`SUBLEADING_EFF_FILE`), a new one goes to `output/calibrations/efficiency/` under a new name | `condor/data/merge.job` | 1, about 10 min, 1 GB | `DATA_MERGED` |
| 4 | Combinatoric trend of the data | follows 3 | `macros/analysis/combinatoric/run_trend.sh` (by hand) | interactive | new directory in `output/calibrations/combinatoric/`, key `FLOW_TREND_FILE` |
| 5 | Matched response trees: nominal, JER up, JER down | JER smearing from the histograms of `JER_FILE` at the truth pT instead of flat 6.0 +- 2.4 | `condor/sim/match.job` | 15, 16-25 min, 600 MB | `RESPONSE_STORE` (then `UNFOLD_SIM_BASE`) |
| 6 | Combinatoric closure fills of the simulation and the simulation trend file | follows 5 (the stored fills are flat-JER) | `condor/analysis/comb_closure.job`, then `crosschecks/comb_closure_plots.C` | 13, length not measured after the cleanup, 2 GB | new directory below `$N`, new `output/calibrations/combinatoric/sim_*` |
| 7 | Unfolding and systematics | follows 3, 4, 5 | `condor/analysis/unfold.job` | 4, 55-65 min before the cleanup, 2 GB | run base `tb=` |
| 8 | Tables | follows 7 | `plotting/make_results.sh <tb>` | interactive, 1 min | `<tb>/sys/` |

Not re-run: the trees (`make_trees`, embedding and MDC2 trees; the in-situ factor and the JER smearing are applied
after them), the centrality tables, the rho and UE payloads, the UE term of the simulation (random cones of min-bias
data and embedding; neither the in-situ factor nor the JER enters).

Cross checks that need their own inputs redone after step 5: the inclusive pair trees (written by the same matching
jobs), the flavor split (`crosschecks/split_flavor_f84.C` on the new nominal set), the bunch trend files (step 4 per
selection).

Open before the re-run:
- `comb_nonclosure.txt` (keys `COMB_NC_*` of the variations `COMBPT2Up` / `COMBPT2Dn`) comes from the stored closure
  fills; with step 6 redone it has to be re-derived or kept as it is (decision).
- `SYS_INSITU` next to `SYS_JES` (flat 2.6 %): possible double counting, see `docs/SYSTEMATICS_OPTIONS.md`.
- The centrality-calibration tables used a jet-pT cap (`CENTCALIB_MAX_JET_PT`) derived with the 0.935 constant; not
  re-derived.
