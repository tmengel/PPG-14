# configs/unfolding_bchecks_20261221

Check configuration for item B9 of J. Nagle's final review (`condor/analysis/nagle_bcheck_v1.sh`, check `trend`). Not a configuration
of the result.

| File | What |
|---|---|
| `trendcov_aajes127.txt` | v22 / v33 trend constants refit on the data stage of the final result (stored run `aajes_is_20261217`, `crosschecks/comb_closure_plots.C` in data mode, 2026-12-21). The nominal constants (`configs/unfolding_aajes_is/trendcov_data127cnn.txt`) are from the 12-15 data pass, before the residual Au+Au JES correction |
| `binning_AA.config` | `configs/unfolding_aajes_is/binning_AA.config` with the 24 `FLOW_A<n>_TREND*` keys replaced by those of `trendcov_aajes127.txt`; nothing else differs |
