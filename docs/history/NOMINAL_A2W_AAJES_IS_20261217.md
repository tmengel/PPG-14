# Nominal A2W_AAJES_IS (Tanner 2026-12-17)

Replaces A2W_JER_SUMW (`NOMINAL_A2W_20261217.md`) as the nominal. Proposed by desk03 (`../../desks/work-sphnxuser03/`,
`HANDOVER_new_nominal_20261217.md`), ported here on 12-17 by ppg14 worker w1 as new versioned files; no file of the A2W_JER_SUMW
chain was changed (`unfold_v2.sh`, `unfold_task_v2.sh`, `xjSystematics_v3.C`, `make_results_v3.sh` untouched).
N = `/sphenix/tg/tg01/jets/tmengel/ppg14/remake_20261211_calo004`, O = `N/a2w_aajes_is_20261217`.

## What changed with respect to A2W_JER_SUMW

| Item | A2W_JER_SUMW | A2W_AAJES_IS |
|---|---|---|
| Data jet pT | EM-fraction-calibrated pT / in-situ per jet (`fJES_pa_R03`) | c(class, pT0, f_EM) x pT0, pT0 = calibrated pT / 0.9311 (in situ R = 0.3 of `jes_insitu_v3.root`) |
| Simulation reco pT | calibrated pT | c(class, pT, f_EM) x calibrated pT (same residual) |
| Residual JES c | none | `output/calibrations/aa_residual_jes/aa_residual_jes_v1.root` from A2w maps (`macros/calibrations/aa_residual_jes/`) |
| Response weight target | `data_targets_signal_v2.root` | `data_targets_signal_v1.root` (the desk's; candidate_v002_127cnn data) |
| Trend constants | `trendcov_newdata.txt` | `trendcov_data127cnn.txt` (`configs/unfolding_aajes_is`) |
| JES systematic | in-situ file error | +-2.6 % |
| Systematic recipe | `xjSystematics_v2.C` | `macros/analysis/unfolding/unfold_sys_v3.C` (below; `unfold_sys_v2.C` superseded) |

Unchanged: 127 runs of `candidate_v002_127cnn` and selections; A2w unscaled-tower PYTHIA8+HIJING embedding + MDC2 jet10/20/30; UE
term from the event's HIJING-only sum E_T; JER `JERSmear_dlis_2026-12-09` (nominal); weight class cut x z-vertex x in-class sum-E_T to
the signal-like dijets; matched-only response with the existing pair categories; trend2 subtraction; SLE from the same data; per-bin
(pT1, pT2) prior; Bayes 2 / 2 / 2 / 2; frozen binning, 25-30 GeV underflow, 8.4 GeV truth floor; window 30-43.2 GeV.

## Files

| Step | Files | State |
|---|---|---|
| Residual JES | `macros/calibrations/aa_residual_jes/{emf_response_maps_v1.C,aa_residual_jes_v1.C}`; `output/calibrations/aa_residual_jes/{emf_response_maps_merged_v1.root,aa_residual_jes_v1.{root,txt}}` | rerun from the merged maps: identical to the desk's (max diff 0) |
| Data | `macros/preprocessing/data/data_tree_v2.C`, `macros/preprocessing/efficiency/dijet_ntuple_v2.C`, `condor/data/aajes_{chunk,merge}_v1.{sh,job}`, `condor/lists/data/aajes_chunks_v1/` (358 chunks) | two chunks rerun, identical; full pass not rerun (reads desk03's `N/../desk03_aaJES_20261217/data_v2`) |
| Response | `macros/preprocessing/matching/{sim_match_calib_v2.C,dijet_pair_matching_v3.C,dijet_pair_matching_inclusive_v3.C}`, `condor/sim/match_aajes_{v1.sh,group_v1.sh,groups_v1.txt,v1.job}` | one file of jet50e and jet20 rerun, identical; full sets copied from the desk to `O/response_sets` (md5 checked) |
| Unfolding | `condor/analysis/unfold_v3.{sh,job}` (-> unchanged `unfold_task_v2.sh`), `list_aajes_is_{c0,c123,sys,priorjewd}.txt`, `configs/unfolding_aajes_is/`, `output/calibrations/response_weights/data_targets_signal_v1.root` | run: clusters 789177-789180 |
| Systematics and plots | nominal: `macros/analysis/unfolding/unfold_sys_v3.C`, `plotting/make_results_aajes_v2.sh`, `plotting/results/plot_final_aajes_v2.C` (w5, 12-17); superseded record: `unfold_sys_v2.C`, `make_results_aajes_v1.sh`, `plot_final_aajes_v1.C` (JEWEL / mirror, w1) | run |

## How to run (from `full-analysis/`, after `source setup.sh`)

```
cd condor/analysis; mkdir -p ../logs/analysis
condor_submit list=list_aajes_is_c0.txt   unfold_v3.job   # class 0 first: writes the static inputs (~12 min, < 1 GB)
condor_submit list=list_aajes_is_c123.txt unfold_v3.job   # after jer/jer_smear_functions.root, probability_hists and datastage_cent0.log exist
condor_submit list=list_aajes_is_sys.txt  unfold_v3.job   # 68 variations, after the nominal markers
cd ../..; plotting/make_results_aajes_v2.sh results <run base>   # tables and figures (unfold_sys_v3, plots/final_v2)
# superseded record only: make_results_aajes_v1.sh targets + list_aajes_is_priorjewd.txt + make_results_aajes_v1.sh results
# (JEWEL prior and mirrored response; not needed for the nominal)
```

`unfold_v3.sh` takes `RUN_NAME` (default `run_AAJES_IS`); `unfold_v3.job` sets `run_name = aajes_is_20261217`, the stored run, whose
existing outputs are skipped: for a remake add `run_name=<new name>` to the submit line. The stored run:
`output/unfolding/aajes_is_20261217` -> `O/runs/aajes_is_20261217`, run directory `A1_scaled/perbin/one_update_perbin` (directory
name only). The superseded recipe's mirrored-response term read desk03's class-0 runs `MIRROR_A2WN` and `A2W_V11_SUMW`, copied to
`O/mirror_inputs`; the nominal recipe does not use them.

## Systematic recipe (Tanner 12-17, final; `unfold_sys_v3.C`)

Tanner 12-17: "Make a result with the "with or without term" as the prior uncertainty (no JEWEL or mirror)", then "Great write
that down and we will do that". Symmetric, per bin, total in quadrature: JES +-2.6 % (mean of the per-side envelope), JER (Dan's
sysup / sysdown, mean of the envelope), comb = sqrt(max(|NSB|, |NR20|, |NR04|)^2 + level^2 + fit2^2 + fit3^2), prior update
|PRIMER2_nominal / nominal - 1| (the unfolding with the simulation-truth prior vs the one after the prior update; unit-area x_J over
0.28-1, truth pT1 30-43.2 GeV). <x_J> and stat from `xjSystematics.C` (6 arguments, truth window bins 8-10); the <x_J> systematic is
the per-bin recipe propagated to the mean. Not in the total: JEWEL prior, mirrored response, comb non-closure (COMBPT2Up/Dn),
iterations, UE, response model, projection, parton tag.

Caveat: the quenched-truth closure shows that the prior-update term is a lower bound of the 2+2 bias at the x_J extremes in 0-30 %:
the update closes only about 15-25 % of the distance to the quenched truth there.

Superseded record (w1, 12-17): `unfold_sys_v2.C` with JEWEL prior |PRIORJEWD / nominal - 1| and mirrored response
|MIRROR_A2WN / A2W_V11_SUMW - 1| in 0-10 % in place of the prior-update term; tables `sys/unfold_sys_v2*`, figures `plots/final/`,
published copy `../../archive/results/final_jewelmirror_20261217/`.

## Confirmation against desk03 (12-17)

| Check | Result |
|---|---|
| (a) residual JES from the merged maps | identical, max diff 0 |
| (b) data chunks main 54936_01, nine 54677_06 | 0 differing objects, all leaf sums equal |
| (c) matching, jet50e + jet20, one file each | exclusive 4229 + 896 entries x 63 leaves, inclusive 5493 + 977 x 62: 0 differing values |
| (d) nominal unfolding, 4 classes | `_nominal` and `_PRIMER2_nominal` 16 / 16 objects identical, max bin diff 0; static inputs identical |
| JEWDTGT targets | identical, 4 classes |
| final tables | `xjSystematics` `_mean.txt` and per-bin `.txt`, `unfold_sys_v2.txt`, `final_values.txt` identical apart from header paths |
| final recipe (w5) | `unfold_sys_v3.txt` per-bin table identical to desk03 `plots/aajes_is_pu/unfold_sys_v3.txt`; `final_values.txt` = desk03 `plots/final_v6`, `xj_vs_prelim.txt` = desk03 `plots/vs_prelim_pu` (apart from headers); central values and stat identical to `unfold_sys_v2.root` (max diff 0) |

## Stored result (`../results/final/`, `output/unfolding/aajes_is_20261217/sys/unfold_sys_v3_mean.txt`)

| Class | <x_J> | stat | sys | JES | JER | comb | prior update |
|---|---|---|---|---|---|---|---|
| 0-10 % | 0.5754 | 0.0071 | 0.0360 | 0.0029 | 0.0032 | 0.0054 | 0.0354 |
| 10-30 % | 0.6594 | 0.0054 | 0.0098 | 0.0043 | 0.0067 | 0.0057 | 0.0008 |
| 30-50 % | 0.7031 | 0.0059 | 0.0038 | 0.0011 | 0.0014 | 0.0019 | 0.0028 |
| 50-90 % | 0.7298 | 0.0081 | 0.0074 | 0.0023 | 0.0024 | 0.0004 | 0.0066 |

Systematic symmetric (up = down). Superseded JEWEL / mirror totals (`unfold_sys_v2_mean.txt`): 0.0362 / 0.0131 / 0.0116 / 0.0036.
In 0-10 % the prior-update term (|0.6109 - 0.5755|) equals the old JEWEL term to four digits by coincidence (PRIORJEWD mean 0.6110);
the per-bin shapes differ.

## Caveats

- Trend constants and the response-weight target come from the 127cnn data of 12-15, not from the residual-JES data (desk03 ran so).
- JES is +-2.6 %, not the in-situ file error (the desk's choice, per the recipe).
- The full data pass and the full response matching were not rerun in `full-analysis/`; spot checks only.
- Mirror inputs (superseded recipe only) are desk03's runs, copied, not remade here.
- The prior-update term is a lower bound of the prior bias at the x_J extremes in 0-30 % (see the recipe).
