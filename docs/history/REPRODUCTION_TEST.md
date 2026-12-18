# Reproduction tests of `full-analysis/`

Record of the test of 2026-12-15, **before the cleanup of the same day**: file names, the install prefix (`../install/ana.589`)
and the mode `cand3` are those of that state (commit 1494530; rename map in `CLEANUP_PLAN.md`). The cleaned chain is compared
with that state record by record in `CLEANUP_REPORT.md`. The test of the 12-12 chain: `../../archive/full-analysis/REPRODUCTION_TEST_20261212.md`.

## Test of 2026-12-15: nominal chain (lead 29)

Question: do the files of this directory arrive at the nominal result of 12-15? Reference (working area): 0-10 %
`../output/unfolding/comb_trend2_cnn_it2222_20261215/sys/A1_scaled_perbin_w30_mean.txt`, 10-90 %
`../output/unfolding/comb_trend2_cnn_20261214/sys/A1_scaled_perbin_w30_mean.txt`: <x_J> 0.5920 +- 0.0073 +0.0336 -0.0343 /
0.6694 +- 0.0049 +0.0104 -0.0066 / 0.7000 +- 0.0064 +0.0067 -0.0050 / 0.7365 +- 0.0081 +0.0054 -0.0049. All tests with
`source full-analysis/setup.sh` (`DIJET_ANA` = this directory) and the existing build `../install/ana.589`.

| # | Step (`ANALYSIS_STEPS.md`) | What was run | Compared with | Outcome |
|---|---|---|---|---|
| N1 | 4 and 7, one class without variations | `NOMINAL_ONLY=1 TREND_BASE=output/unfolding/repro_local_20261215 condor/analysis/comb_trend_unfold_v12.sh A1_scaled 3 perbin` on sphnxuser02, 8 min, exit 0 | run directory `../output/unfolding/comb_trend2_cnn_20261214/A1_scaled/perbin/one_update_perbin`, class 3 | bin-for-bin identical (largest relative difference 0) in all histograms of `unfolding_hists_AA_cent_3_r03_nominal.root` (16), `background_hists` (904), `PRIMER2_nominal` (16), `uncertainties` (60) and `datastat` (60) |
| N2 | all four classes with all systematic variations: cluster 788782 (`condor/analysis/comb_trend_unfold_v12.job`, 4 jobs, `DIJET_ANA` = this directory, run base `repro_test_20261215`, submitted by the CEO 12-15 ~12:14), then `plotting/make_results.sh repro_test_20261215` | 4 / 4 exit 0 (2591 / 2132 / 2338 / 3228 s), every log ends with `OK comb_trend_unfold_v12`, no error lines | `../output/unfolding/comb_trend2_cnn_it2222_20261215/sys/A1_scaled_perbin_w30{_mean,}.txt` (all classes at 2 iterations); 10-90 % also `../output/unfolding/comb_trend2_cnn_20261214/sys/` | identical at the printed precision: `_mean.txt` rows of all four classes (<x_J> 0.5920 / 0.6694 / 0.7000 / 0.7365, stat, sys+, sys-, JES, JER, prior, comb, non-closure: every column equal) and the per-bin table `_w30.txt` (47 lines; only the two header lines with the run-directory path differ). Compared as text tables (4 decimals for <x_J>, 0.1 % for the per-bin uncertainties), not histogram by histogram |

The data and the response sets are read from the tg01 originals; the working-area runs read staged copies of the same files
(`output/stage_lead24_2026121{3,4}`), so N1 also tests that the originals and the staged copies agree for class 3.

Not tested from this directory on 12-15:

| Step | Why | Risk |
|---|---|---|
| 1, data trees of the nine added runs (`tree_v5_calo004_nine.job`) | production | the wrapper and the run table `runtable_v7_nine.txt` were brought over on 12-15 (`bash -n` only) |
| 3, per-run pass with the neighbour-table centrality, merge to `candidate_v002_127cnn` | production; writes merged inputs | job files are copies of the ones that ran; not run from here |
| 5, UE term from minimum bias | not rerun | the stored table `output/ue_smearing/ue_mb_lead24_20261213` is a copy (md5 in `MANIFEST.tsv`) |
| 6, matching and response sets `A1_scaled` (flat JER 6.0 %, variation sets) | 1-2 h of condor on the full simulation | the tests use the stored response sets on tg01 |
| 8, cross checks of 12-15 (inclusive, bunches, flavor, p+p, projection, iteration scan) | made in the working area by lead 26; not part of this directory's test | `BUNCH_SEL=main|sat` of the wrapper is not run from here |
| mode `cand3` of `plotting/make_results.sh` after the edit of 12-14 / 12-15 | not rerun | the 12-12 test below predates the edit |
| builds from `src/` | not built, by order | `OUTSTANDING.md`, section C |

Files of the test: `output/unfolding/repro_local_20261215/`, `output/unfolding/repro_test_20261215/` (not in git), logs
`condor/logs/analysis/repro_test_20261215/`.
