# combinatoric: trends of the combinatoric harmonics, one file per sample

`<sample>/trend.config` (TEnv text) holds, per centrality class `c`, the linear trends of v22 (`FLOW_A2_TREND_C<c>`,
intercept:slope) and v33 (`FLOW_A3_TREND_C<c>`) against the sub-leading pT, the fit covariance (`_COV_`, used by the
comb-fit variations) and the pT above which trend and error are held constant (`_MAX_`). These keys were in
`configs/unfolding/binning_AA.config` until 2026-12-16; values unchanged.

| Directory | Sample | Use |
|---|---|---|
| `data_127cnn/` | data, 127 runs with the neighbour-table centrality | **nominal** (`FLOW_TREND_FILE`) |
| `sim_A1_closure_v8/` | simulation, 13 samples, nominal response; from the closure fills `${N}/comb_closure_v8_A1` (2026-12-16) | the simulation's own trend for the closure of the subtraction; not read by the data chain. `trend_sim.txt`, `groups_sim.txt`: the fit points behind it |

- **Key**: `FLOW_TREND_FILE` (path of one `trend.config`), read by `macros/analysis/unfolding/makeUnfoldingHists.C`,
  `macros/analysis/combinatoric/v22_trend.C`, `condor/analysis/unfold.sh` and the comb cross-check macros.
- **Producer**: `macros/analysis/combinatoric/run_trend.sh` (`a3_trend_allpt1.C`, `v22_trend.C`; delta-phi fits in
  `$COMB_DIR`) and `macros/analysis/crosschecks/comb_closure_plots.C`, which writes the `trendcov_<tag>.txt` these
  values are copied from (pol1 over the merged-pT2 points with N_eff >= 400, unscaled fit covariance).
- The simulation file is made by `comb_closure_plots.C` in mode `sim` on a directory of closure fills (55 s on an interactive
  node; command in the macro header). `run_trend.sh` needs a tree in the data-input format, which the simulation does not have
  (the matched tree with all reco jets stays in the scratch of `condor/analysis/comb_closure.sh`). The fills behind
  `sim_A1_closure_v8` are from the working-area chain of 2026-12-14 (flat JER 6.0 %); a refill with `condor/analysis/comb_closure.job`
  (13 jobs) is needed after the new nominal (in-situ and JER from file) is run.
