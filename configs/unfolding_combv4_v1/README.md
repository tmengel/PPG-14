# unfolding_combv4_v1

Cross checks of the combinatoric shape with a fourth harmonic (J. Nagle, 2026-12-23, item 3), run with
`condor/analysis/final_v2_combv4_v1.{sh,job}` into `final_v2_20261221/combv4_v1/<name>`.

| Directory | Config |
|---|---|
| `V4TREND/` | nominal `unfolding_final_v2/binning_AA.config` plus `FLOW_FIT_V4: 1`: v22, v33 from the trends, v44 fitted per bin |
| `V4FREE/` | `unfolding_septladder_v1/S10_comb/binning_AA.config` (per-bin fits, no trend) plus `FLOW_FIT_V4: 1` |
