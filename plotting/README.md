# plotting: result tables and figures

## Final result

| Driver | Does |
|---|---|
| `make_results_aajes_v2.sh results <run base>` | `<x_J>` and statistical errors (`xjSystematics.C`), systematics (`unfold_sys_v3.C`), result figures (`results/plot_final_aajes_v2.C`) into `<run base>/sys` and `<run base>/plots/final_v2`; never overwrites |
| `make_paper_figures.sh <run base> <p+p base> <outdir>` | p+p comparison, paper x_J figures, paper delta-phi figures into `<outdir>/{pp_cmp,pp_cmp_jes,pp,paper}` |
| `make_final_plots_aajes_v3.sh <run base> <outdir>` | result figures only, with `results/plot_final_aajes_v3.C` (= v2 numbers): `RESULT_LOOK=new` (default) renames the comparison legend and sets the ratio range of the comparison with the preliminary result to 0-2.8 with a taller comparison frame; `old` is pixel-identical to v2. Needs `<run base>/sys/unfold_sys_v3.root` |
| `make_note_figures_aajes.sh <run base> <outdir> [steps]` | note figures of worker 3 and the note worker (flow trend, subtraction examples, iteration scan, full closure, control, calibration); variables in its header |

Figure by figure: `docs/FIGURES.md`.

## Record (2026-12-16, earlier nominals)

The text below was written for the A1_scaled / A2W_JER_SUMW stages. `make_results.sh`, `make_results_v2.sh` and
`make_results_aajes_v1.sh` are not in this repository; `make_plots.sh`, `make_note_plots.sh`, `note/` and
`results/plot_xj_{result,sys}.C` were not rerun on the final result.

`source ../setup.sh` first. Every macro is copied to scratch and compiled there (no ACLiC products in the repository). PDFs go
to `output/plots/<topic>/` (not tracked). Label on every figure: `sPHENIX Internal`. Tested = run on 2026-12-16 on the
reproduced run `output/unfolding/repro_test_20261215` (stored result: in-situ 0.935, flat JER 6.0 %), output to scratch, PDFs
opened where stated.

## Drivers

| File | Does |
|---|---|
| `make_results_v2.sh <run base> [tag]` | tables of the A2W_JER_SUMW result (12-17): `../macros/analysis/unfolding/xjSystematics_v2.C` on `output/unfolding/<run base>`, window 30-43.2 GeV, no projection term; writes `<run base>/sys/<tag>_perbin_w30{.txt,_mean.txt,.root,.log}`, never overwrites. Same call as the stored tables |
| `make_results_aajes_v2.sh {targets,results} <run base>` | tables and figures of the nominal A2W_AAJES_IS with Tanner's final recipe (12-17): `xjSystematics.C` (<x_J>, stat; window bins 8-10), `../macros/analysis/unfolding/unfold_sys_v3.C` (JES +-2.6 %, JER up/down, comb, prior update PRIMER2_nominal vs nominal), `results/plot_final_aajes_v2.C` (x_J, relative uncertainties, five-result comparison, comparison with the preliminary) into `<run base>/plots/final_v2`. Checks the needed variations first, never overwrites. Run on `aajes_is_20261217` (w5) |
| `make_results_aajes_v1.sh <run base>` | superseded record (JEWEL / mirror recipe, w1, 12-17): `xjSystematics.C` (<x_J>, stat; window bins 8-10), `../macros/analysis/unfolding/unfold_sys_v2.C` (recipe: JES +-2.6 %, JER up/down, comb, JEWEL prior, mirror in 0-10 %), `results/plot_final_aajes_v1.C` (x_J, relative uncertainties, comparison). Never overwrites. Run on `aajes_is_20261217` |
| `make_results.sh [run base]` (A1_scaled stage, archived 12-17) | x_J per bin with statistical and systematic uncertainties and `<x_J>` of `output/unfolding/<run base>` (default `final_trend2_127cnn_it2222`), with `../macros/analysis/unfolding/xjSystematics.C` compiled in scratch; writes `<run base>/sys/<RESPONSE_SCHEME>_perbin_w30{.txt,_mean.txt,.root,.log}`. Skips a run base without results, never overwrites. About 1 minute |
| `make_plots.sh` | Result figures from that systematics file (`SYSFILE`, default `${UNFOLD_RUN_BASE}/sys/<RESPONSE_SCHEME>_perbin_w30.root`) with the two macros of `results/`. `MODEL=""` or `PP=""` switches an overlay off. Tested, about 40 s |
| `make_note_plots.sh` | Figures of the analysis note with the macros of `note/`; one topic directory per section, `ONLY="<topics>"` selects. A macro with an unset or missing input is skipped with a message. Variables in its header. Tested for the topics marked below, about 3 minutes |

The default `UNFOLD_RUN_BASE` (`output/unfolding/final_trend2_127cnn_it2222`) is the name `condor/analysis/unfold.sh` writes; it
does not exist here until the chain is run. For the stored result: `UNFOLD=$DIJET_ANA/output/unfolding/repro_test_20261215/A1_scaled/perbin/one_update_perbin`
and `SYSFILE=$DIJET_ANA/output/unfolding/repro_test_20261215/sys/A1_scaled_perbin_w30.root`.

Leading window 30-43.2 GeV in every class (key `RESULT_LEADING_BINS`); the number of iterations is the config key
`BAYES_ITERATIONS` (per class: `BAYES_ITERATIONS_C<class>`, optional). JES and JER: per-side envelope; prior: symmetric; total:
quadrature (header of `xjSystematics.C`).

## Final result (`results/`), systematic rule of `xjSystematics.C`

| Macro | Figure | Inputs | Output (`output/plots/results/`) | Tested |
|---|---|---|---|---|
| `plot_xj_result.C` | Unfolded (1/N_pair) dN/dx_J per class: bars statistical, boxes systematic (total without the non-closure term), `<x_J>` in the label; overlays: JEWEL truth and the p+p reference | `SYSFILE`; `output/unfolding/inputs/model_truth/jewel_recoil.root`; `output/unfolding/inputs/final_plots_pp_r03.root` (p+p of September 2026, 30.0-43.2 GeV); `configs/unfolding/binning_AA.config` | `xj_result_<tag>_cent<c>.pdf` | yes; 0-10 % opened |
| `plot_xj_sys.C` | Relative uncertainty per source and x_J bin: statistical band, total, JES, JER, prior, combinatoric; non-closure dashed (not in the total) | `SYSFILE` | `xj_sys_<tag>_cent<c>.pdf` | yes; 0-10 % and 50-90 % opened |

`plot_xj_result.C` prints "Error in <TFile::TFile>: file .../jer/jer_smear_functions.root does not exist": `read_binning` resolves
that name relative to the scratch directory; the file is not used by the plot.

## Note figures (`note/`)

`note_sys_variations.C` evaluates the systematics itself for the note figures: two-sided sources as the **mean** of |up| and
|down| (`twoside = "max"` as an option), which is not the per-side envelope of `xjSystematics.C`. The numbers of the result are
those of `make_results.sh`; `note_final_xj.C` and `note_prelim_comp.C` draw the boxes of `note_sys_variations.C`. Which rule the
note figures show is open (docs/history/OUTSTANDING.md).

| Macro | Topic | Figure | Inputs (driver variables) | Tested |
|---|---|---|---|---|
| `note_event_selection.C` | event_selection | sum E_T vs rho before / after the TDC veto, veto fraction | `$DATA/evtselhist_all.root` | skipped by the driver (no `evtselhist_all.root` in `DATA_MERGED`) |
| `note_sub_eff.C` | subeff | sub-leading jet efficiency per class | `$SUBEFF_FILE` (`output/calibrations/efficiency/...notube.root`) | yes |
| `note_comb_dphi.C` | combsub | delta-phi fits and combinatoric level | `$UNFOLD/unfolding_hists`, `$CONF`, `$COMB/dphi_constrained` | no: `COMB_DIR` does not exist here |
| `note_signal_2d.C` | data_comb_sub | subtracted (pT1, pT2) signal | `$UNFOLD/unfolding_hists` | yes |
| `note_flow_trend.C`, `note_flow_trend_4pad.C` | combsub | v22 and v33 trends in pT2 (one canvas per harmonic / four pads) | `$COMB/trend/...`, `$CONF/binning_AA.config` | no: as above; the 4-pad version is not in the driver |
| `note_comb_closure.C` | sim_closure | closure of the subtraction in simulation | `$COMB_CLOSURE/comb_closure.root` | no: needs `condor/analysis/comb_closure.sh` |
| `note_comb_data_sim.C` | combsub_sys | delta-phi, data and simulation | as the two rows above | no |
| `note_matching_eff.C` | matching | matching efficiency | `$MATCHED` (matched trees, `match.sh` with `MATCH_KEEP_ALL=1`) | no: the store keeps no matched trees |
| `note_jes_response.C` | jes | JES and JER vs truth pT | `$MATCHED` | no |
| `note_hijing_scale.C` | hijing_scale | sum E_T, data and scaled HIJING | `$SCALES_V4` (calibration project, read only) | no |
| `note_rho_weight.C` | rho | rho payload vs eta | `$RHO_V4`, `output/calibrations/sim/rho_v4_emb_scaled_20261211` | no |
| `note_rc_cones.C` | jer | random cones, data and simulation | `$UESMEAR/cones_{data,emb,mdc2}.root` | no: no default |
| `note_reweight_validation.C` | unfolding | vertex, sum E_T and centrality after reweighting | `$UNFOLD/unfolding_hists/reweight_validation_*` | yes |
| `note_iteration_tune.C` | unfolding | iteration scan | `$UNFOLD/priorscan/final_iteration_cent<c>.txt` | yes |
| `note_truth_unfold_compare.C` | unfolding | truth, unfolded and prior per class | `$UNFOLD/response_matrices`, `$CONF` | yes |
| `note_closure.C` | closure | full and half closure | `$UNFOLD/response_matrices/*_{FULL,HALF}_nominal.root` | no: the run has no FULL / HALF passes |
| `note_sys_variations.C` | systematics | x_J variation per source and total; writes `note_xj_result.root`, `note_sys_table.txt` | `$UNFOLD`, `$CONF` | yes; 0-10 % total opened |
| `note_final_xj.C` | results | x_J per class and all classes; p+p of sPH-CONF-JET-2025-05 | `note_xj_result.root`, `$PRELIM` | yes; all-class figure opened |
| `note_prelim_comp.C` | prelim_comp | comparison with sPH-CONF-JET-2025-05 and September 2026, x_J and systematics | `note_xj_result.root`, `$PRELIM`, `$SEPT` (`../results/`, outside `full-analysis/`) | yes; 0-10 % opened |

Not ported: the flavor figure (`../macros/analysis/crosschecks/xjFlavorCompare.C` on an `XCHECK=flavor` run) and theory curves
other than JEWEL.
