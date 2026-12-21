# Figures of the note and the paper

Labels: `sPHENIX Internal` everywhere, except the full closure (`sPHENIX Simulation` by default since 2026-12-18). Never
"Preliminary".

Abbreviations: `S` = the stored run `${N}/a2w_aajes_is_20261217/runs/aajes_is_20261217` (`configs/paths/store.env` defines `N`),
`W` = `${N}/w2_aajes_crosschecks_20261217` (the cross-check runs of 12-17), `W3` = `${N}/w3_notefigs_20261217`, SLE = the
sub-leading efficiency `probability_hists_AA_r03_rhonf_emf_div_notube.root` of the data pass (`docs/INPUTS.md`). Note paths are
relative to the note's `fig/`; `aajes/` stands for `fig/aajes_is_20261217/`.

Status: **reproduced here** = rerun from this repository on `S` on 2026-12-18 (into scratch) and compared with the note's PDF
(`gs -sDEVICE=txtwrite` for the text, `gs -sDEVICE=png16m -r70` for the pixels); **ported, not rerun** = the code is here but the
step needs a job or an input that was not rerun; **external** = made outside this analysis chain, source given.

## Drivers

Every driver sources `setup.sh`, compiles the macro in a scratch copy, reads its inputs read only and refuses an existing output
directory. `<run base>` is a name below `output/unfolding` or an absolute path (for the note: `S`).

| Driver | Makes |
|---|---|
| `plotting/make_results_aajes_v2.sh results <run base>` | `<run base>/sys/unfold_sys_v3{.txt,_mean.txt,.root}` (every number of the result tables) and `<run base>/plots/final_v2/` with `results/plot_final_aajes_v2.C` |
| `plotting/make_final_plots_aajes_v3.sh <run base> <outdir>` | the result figures only, with `results/plot_final_aajes_v3.C` (= v2 numbers; needs `<run base>/sys/unfold_sys_v3.root`). `RESULT_LOOK=new` (default): x_J comparison legend "this analysis", "unscaled towers, no residual JES correction", "2026-12-15 version", "September version", "preliminary (sPH-CONF-JET-2025-05)"; comparison with the preliminary result with ratio range 0-2.8 and a taller comparison frame (legend clear of the points). `RESULT_LOOK=old`: pixel-identical to v2 |
| `plotting/make_paper_figures.sh <run base> <p+p base> <outdir>` | paper figures and the p+p comparison (rows below) |
| `plotting/make_note_figures_aajes.sh <run base> <outdir> [steps]` | steps `flow example iterscan closure control calib` (header). `CLOSURE_LABEL=Simulation` (default) / `Internal` (as the note); `CONTROL_LEGEND=new` (default, sum-E_T weight legend clear of the curves) / `old` (as the note) |
| `macros/analysis/crosschecks/w2_xchk_run_v2.sh <run base> <outdir> [checks]` | `xchk_{projection,bunch,inclusive,flavor}_cent<c>.pdf` from the cross-check runs in `XCHK_STORE` (default `W`) |
| `macros/analysis/crosschecks/w2_xchk_var_v2.sh <run base> <outdir>` | `var_{jes,jer,comb,prior}_cent<c>.pdf` (`w2_xchk_xj_v2.C`). `W2_VN_LABEL=new` (default): comb legend `v_{2,2}`, `v_{3,3}`; `old`: as the note |
| `macros/analysis/crosschecks/w2_xchk_var_v3.sh <run base> <outdir>` | `var_priorupdate_cent<c>.pdf` (`w2_xchk_xj_v2.C`) |
| `macros/analysis/crosschecks/w2_xchk_var_v4.sh <run base> <outdir>` | `var_comb_cent<c>.pdf` with all six variations of the term (v2 lacks the `v_{3,3}` downward one); the note figure since 12-18 |
| `macros/analysis/crosschecks/closure_half_v2.sh <even> <odd> <SLE> <published sys> <outdir>` | `l22_mirror_closure_cent<c>.pdf` (= `closure_half_cent<c>.pdf`) and `l22_mirror_closure.txt` (`l22_mirror_closure_v3.C`: the half closure with the simulation truth only; v1 / `l22_mirror_closure_v2.C` also drew the quenched-truth test, removed from the note on 12-18) |
| `condor/sim/kappasim_A2wv16.{sh,job}` | the even / odd simulation halves for `closure_half_v2.sh` (`sim_match_calib_v2.C`, `comb_closure_fill_v11.C`); condor |
| `condor/analysis/closure_full_v1.sh <run base> <outdir> [classes]` | the FULL closure unfolding (`response_matrices/*_FULL_nominal.root`) read by the `closure` step |
| `macros/analysis/crosschecks/iterscan_npnf_run_all.sh <run base> <outdir>` | the iteration scan `np<n>/perbin/c<c>.txt` read by the `iterscan` step (`prior_scheme_scan_v6.C`, `../unfolding/priorPt2GivenPt1.h`) |
| `macros/analysis/crosschecks/refold_compare_v1.sh <run base> <outdir> [inclusive run]` | `refold_w30-36_excl_incl.pdf`, `refold_w36-43_excl_incl.pdf` (`fiveidx_unfold_compare_v4.C`; inclusive run default `W/refold/incl_as_nominal`). `REFOLD_LOOK=new` (default): x range from the first pT,2 bin, y range that holds every bar, labels clear of the data, acceptance text "z-dependent acceptance, \|eta^jet\| < 0.8 at z = 0"; `old`: as the note |
| `macros/analysis/crosschecks/xj_projection_run_v2.sh <run base> <outdir> [sys]` | `xj_projection_filled_truth_v3.{pdf,txt}` (`xj_projection_v3.C`). v1 / v2 (`xj_projection_run_v1.sh`) divided the direct truth x_J by the bin width once more than the projected one (the response code already divides twice); their 30-45 % difference was this error. Kept as records |
| `condor/analysis/proj_correction_v1.job` (`proj_correction_v1.sh <class> ["direct x2 x3"]`), then `macros/analysis/crosschecks/proj_correction_v1.C(<projdir>, <nominal run>, <sys/unfold_sys_v3.root>, <outdir>, 0.10, 0.6)` | Branch `projection-correction`, NOT part of the result: projection correction as in PPG-08 (data unfolded with direct x_J cells and with the truth grid x 2 and x 3; correction = mean of the three ratios to the nominal projection, uncertainty = RMS, low-x_J bins merged above an RMS of 0.10). `proj_correction_ratios.pdf`, `xj_before_after.pdf`, `proj_correction_v1.{txt,root}` (nominal before and after) |
| `condor/analysis/proj_correction_v2.job` (`proj_correction_v2.sh <class>`, 4 jobs) and `proj_correction_pp_v2.job` (`proj_correction_pp_v2.sh`, 1 job; `_pp_v1` fails on the x 3 grid, record), then `macros/analysis/crosschecks/proj_correction_v2.C(<projdir>, <sys/unfold_sys_v3.root>, <pp_final_hists_aajes.root>, <outdir>, 0.10, 0.6, 0.0007)` | Branch `projection-correction`, NOT part of the result: one projection correction per result (Au+Au nominal, the 13 systematic variations and the result without the prior update per class; the five p+p runs), each from its own data and response (`finebin_unfold_v2.C`, `direct_xj_unfold_v2.C`, p+p response `pp/createResponse_exclusive_v3e_AA.cxx` with `pp/histo_opps_v2.h`, i.e. `v3d` with the normalisation arrays of `normalize_histo` enlarged from 30 to 512 bins); systematics built again from the corrected results with the rules of `unfold_sys_v3.C` and `note_pp_compare_aajes_v2.C`. `corrections_per_result.pdf`, `xj_before_after.pdf`, `sys_before_after.pdf`, `mean_xj_before_after.pdf`, `xj_aa_vs_pp_before_after.pdf`, `proj_correction_v2.{txt,root}` |
| `macros/analysis/crosschecks/proj_correction_v3.C(<projdir>, <sys/unfold_sys_v3.root>, <pp_final_hists_aajes.root>, <outdir>)` on the outputs of the v2 jobs | The result with the binning correction applied: `unfold_sys_v3_projcorr.root`, `pp_final_hists_aajes_projcorr.root`, `proj_correction_v3.{txt,root}`, the five before / after plots. The result figures are then made with `plotting/results/plot_final_aajes_v2.C`, `macros/analysis/figures/paper_xj_aajes_v2.C` and `macros/analysis/figures/note_pp_compare_projcorr_v1.C` on these files |
| `condor/analysis/proj_correction_stat_v2.job` (wrapper `proj_correction_stat_v1.sh`, macro `macros/analysis/crosschecks/proj_correction_stat_v1.C`; env `PROJ_OUT`, `PROJ_NOM_RUN`, `PP_OUT`; 5 jobs, about 13 minutes, 8 GB requested, 1.7 GB used) | Statistical uncertainty of the corrected result: `<projdir>/stat_v1/proj_correction_stat_{c0,c1,c2,c3,pp}.root`. 200 data toys (each unfolded with the projection response and the three finer responses, prior per toy for Au+Au, fixed for p+p) and 100 response toys per method |
| `macros/analysis/crosschecks/proj_correction_v4.C(<projdir>, <sys/unfold_sys_v3.root>, <pp_final_hists_aajes.root>, <outdir>, <projdir>/stat_v1)` | As v3 (same central values and systematics) with the statistical uncertainties per bin and on `<x_J>` from the toy files. The result figures are then made with `plotting/results/plot_final_aajes_v4.C` (no September result), `macros/analysis/figures/paper_xj_aajes_v2.C` and `macros/analysis/figures/note_pp_compare_projcorr_v2.C` |
| `macros/analysis/crosschecks/w2_xchk_run_v3.sh <run base> <proj_correction_v3.root> <projdir>/stat_v1 <outdir>` (`w2_xchk_var_v5.sh`, `w2_xchk_xj_v3.C`) | The variation and cross-check figures of the note after the binning correction (36 PDFs, `var_means.txt`, `xchk_means.txt`). JES, JER, combinatoric and prior-update variations with their own correction; bunch, inclusive, flavor, JEWEL / half-strength prior and combinatoric non-closure with the nominal correction of the class |
| `macros/analysis/crosschecks/proj_correction_closure_v1.C` | Test of the binning correction on the simulation truth: `proj_correction_closure_{nominal,PRIMER2_nominal}.{pdf,txt}` |
| `macros/analysis/crosschecks/matching_efficiency_v1.C(<matched tree>, <outdir>, <tag>)` | `matching_efficiency_<tag>.{pdf,txt}`: fraction of truth jets with a reconstructed partner per class, for the present matcher (reco pT >= 5 GeV). Input: a matched tree of `condor/sim/match.sh nom Jet30` with `MATCH_KEEP_ALL=1` (60 files, 262,147 events for the note figure); stored output `output/crosschecks/matching_efficiency/` |
| `UNFOLD=<S>/A1_scaled/perbin/one_update_perbin SUBEFF_FILE=<SLE> ITERS=1111 ONLY="subeff unfolding" OUT=<dir> plotting/make_note_plots.sh` | `subeff/probabilities_AA_r03_eff.pdf` (= `subleading_eff_per_class.pdf`), `unfolding/iteration_tune_normalized_AA_cent_<c>_r03_nominal.pdf` (= `iteration_tune_cent<c>.pdf`) |
| `root -l -b -q 'macros/preprocessing/data/plot_centcalib_v2.C+("<derive>/centcalib_derive.root","<derive>/centcalib_scales.txt","<outdir>")'` | `cent_nine_methods.pdf`, `nlead_per_mb_event.pdf`; `<derive>` = `${N}/centcalib_lead24_20261213/derive`. 4th argument `old_ratio` (default false: ratio range extended to every bar, class labels below the frame; true: as the note) |
| `macros/analysis/crosschecks/overview_plots_lead26_v2.C` (interpreted, from a directory that holds `results/september/uncertainties`; arguments in its header) | `sys_source_cent<c>.pdf`; the note's `*_crop.pdf` are these after `gs -sDEVICE=eps2write` + `ps2pdf -dEPSCrop` |

## Note figures

| Note figure | Driver / macro | Status |
|---|---|---|
| `aajes/desk03_final_v6/xj_final_{all,cent<c>}` | `make_results_aajes_v2.sh` or `make_final_plots_aajes_v3.sh` | reproduced here: values and text identical; the note's PDFs were drawn by an earlier version of the macro from the same `unfold_sys_v3.root`, so not pixel-identical, same look |
| `aajes/desk03_final_v6/relunc_cent<c>` | same | reproduced here: values identical. The look differs from the note: this repository's macro uses a 3x maximum so the legend clears the curves, a violet comb line and the label "JES (+-2.6 %)" |
| `aajes/desk03_vs_prelim_pu/xj_vs_prelim_cent<c>` | same | reproduced here: values and text identical. v3 (the note figure since 12-18): ratio range 0-2.8 (the 30-50 % lowest box reaches 2.52) |
| `aajes/final_w5/xj_compare_cent<c>` | same | reproduced here: pixel-identical (v2, and v3 with the old look); v3 default (the note figure since 12-18) has the new legend names and a taller frame |
| `aajes/pp_compare_jes` | `make_paper_figures.sh` (`note_pp_compare_aajes_v2.C`) | ported 2026-12-17; not rerun on 12-18 |
| `aajes/legfix_v2/xchk_{projection,bunch,inclusive,flavor}_cent<c>` | `w2_xchk_run_v2.sh` | reproduced here: identical. Needs the cross-check runs in `W` (`docs/INPUTS.md`) |
| `aajes/legfix_v2/var_{jes,jer,comb,prior}_cent<c>` | `w2_xchk_var_v2.sh` (`w2_xchk_xj_v2.C`), not `note_var_xj_v2.C` | reproduced here: identical with `W2_VN_LABEL=old`; the default relabels the comb legend |
| `aajes/legfix_v2/var_comb_cent<c>` (since 12-18) | `w2_xchk_var_v4.sh` (`w2_xchk_xj_v2.C`) | remade here from the stored run: the six variations of `unfold_sys_v3.C` (level, `v_{2,2}`, `v_{3,3}`, up and down) |
| `aajes/priorupdate_v3/var_priorupdate_cent<c>` | `w2_xchk_var_v3.sh` (`w2_xchk_xj_v2.C`) | reproduced here: identical |
| `aajes/legfix_v3/closure_half_cent<c>` (since 12-18) | `closure_half_v2.sh` on the halves of `kappasim_A2wv16.sh` | analysis step reproduced here (identical) from the 12-17 halves; the halves are ported, not rerun (condor over the simulation trees; they used the reweights in `N/closure_half_A2wv16_20261217/reweight`, `docs/INPUTS.md`) |
| `aajes/noteworker_v1/var_comb_nc_cent<c>` | `make_note_figures_aajes.sh` step `control` (`w2_xchk_xj_v2.C`, `note_comb_nc_bins_aajes_v1.C`) | reproduced here: identical |
| `aajes/noteworker_v1/{control_leadpt,sumet_weight}` | step `control` (`note_control_figs_aajes_v2.C`) | reproduced here: identical with `CONTROL_LEGEND=old`; the default moves the sum-E_T legend |
| `aajes/noteworker_v1/{emf_jes_calib_r03,residual_jes_mu,residual_jes_corr,jer_smear_r03}` | step `calib` (`note_calib_figs_aajes_v1.C`) | reproduced here: identical (needs `EMF_FILE`, the CDB `JES_Calibration_EMfrac` payload) |
| `aajes/flow_trend_data127` | step `flow` (`comb_closure_v2_plots_v9.C`, `note_flow_trend_aajes_v1.C`) | reproduced here: identical |
| `aajes/comb_example_c{0,3}_lead8_sub3` | step `example` (`method_map_plots_v1.C`) | reproduced here: identical |
| `aajes/iterscan_npnf_cent<c>` | `iterscan_npnf_run_all.sh`, then step `iterscan` (`note_iter_npnf_v2.C`) | reproduced here: identical |
| `aajes/closure_FULL_cent<c>` | `closure_full_v1.sh` (condor), then step `closure` (`note_closure_full_aajes_v2.C`) | plot step reproduced here (identical with `CLOSURE_LABEL=Internal`) from `W3/closure_full`; the FULL unfolding is ported, not rerun |
| `aajes/subleading_eff_per_class`, `aajes/iteration_tune_cent<c>` | `make_note_plots.sh` (call above; `plotting/note/note_sub_eff.C`, `note_iteration_tune.C`) | reproduced here: identical. The `example` step's `subleading_eff_per_class.pdf` is a different figure |
| `aajes/refold_w30-36_excl_incl`, `aajes/refold_w36-43_excl_incl` | `refold_compare_v1.sh` | reproduced here: identical with `REFOLD_LOOK=old` |
| `aajes/xj_projection_filled_truth_v3` (since 12-18) | `xj_projection_run_v2.sh` | made here from the stored run |
| `truth_matching/matching_efficiency_jet30e_20261218` (since 12-18) | `matching_efficiency_v1.C` | made here (60 Jet30 files matched with `match.sh`); replaces the three September panels below in the note |
| `update_20261215/{cent_nine_methods,nlead_per_mb_event}` | `plot_centcalib_v2.C` (`plot_centcalib.C` = the note's version) | reproduced here: pixel-identical with `old_ratio = true`. 12-13 material |
| `prelimcomp_final_20261215/sys_source_cent<c>_crop` | `overview_plots_lead26_v2.C` + crop | reproduced here: pixel-identical to the uncropped original, text identical to the crop. 12-15 result (labelled so in the appendix). Needs the 12-15 table `output/comparisons/records/A1_scaled_perbin_w30.root`, the September per-source files `results/september/uncertainties/systematics_AA_cent_<c>_r03.root` (1.1 MB, not in this repository) and D. Lis's preliminary totals (`/sphenix/user/dlis/Projects/jet/ppg08-analysis/forJamie/uncertainties`, read in place) |
| `update_20261215/comb_persample_pt2_cent0-10` | `overview_extra_lead26_v1.C` (not in this repository) | external: the state of the macro that wrote the 3-panel PDF is lost (the current version writes `*_w<n>` only) |
| `jetreco_jstgtf03_20261215/rho_flowchart` | `jstgtf03/analysis/onemethod/code/flowchart_{standalone,body}.tex`, `make.sh flowchart` | external (jstgtf03 project, `/sphenix/user/tmengel/jstgtf03`) |
| `jetreco_jstgtf03_20261215/f_knee_fit` | `jstgtf03/analysis/rho/knee_fit_fig.C` (`make.sh`), inputs `analysis/inputs/rho_calibrations/campaign_v4/run2auau_v4/{knee_all.root,knee.txt}` | external |
| `jetreco_jstgtf03_20261215/affine_{bias,rms}_oh` | `jstgtf03/analysis/onemethod/code/fig_affine.C` (`make.sh affine`), about 400 files of `perf_final/ue/run2auau_final/ue2` in the jstgtf03 tg01 area | external |
| `jetreco_jstgtf03_20261215/f_{alpha,beta}_strip` | `jstgtf03/analysis/onemethod/code/payload_fig_strip.C` (`run_payload_fig.sh`), payload `rho_ue_payload_run2auau_mask_54532-54604.root` (12-07 set, not the v4 / calo004 payloads of this analysis) | external. The jet-reconstruction figures of this group are R = 0.4 / generic, not remade for R = 0.3 |
| `hijing_scale_v4_20261215/sumet_{cemc,ihcal,ohcal}_{mb,emb}` | `jstgtf03/calibrations/campaign_v4set/scales/scales_plot.C` (`scales/plots.sh`), fits `scales/fit/{mb_all,emb_all}` | external |
| `rho_subtraction/rho_debug_val_run54912_ev134` | copy in `jstgtf03/pending_removal/JetUESub-JSTG-TF03/macros/data/macros/rho_debug_plots/` (2026-08-19) | external, macro not identified |
| `rho_subtraction/{jes_across_R_r03,jes_across_R_r04,jes_across_R_r05,centrality_check_rho,centrality_check_nominal,fixed_seeding_check}` | images imported with the note (12-11) | external, source not found (JES of the rho subtraction for R = 0.3, 0.4, 0.5) |
| `hijing_afterburner/{flowAfterburner_v2,flucuation_validation,flucuation_validation_sigma,flucuation_validation_vn}` | images of the TF03 note (`jstgtf03/note/ananote/fig/afterburner/`, md5 identical) | external, no macro |
| `hijing_afterburner/{hijing_only_scaling_v1,hijing_only_scaling_v2,all_vn_hijing_afterburner,phenix_flowfluc_plot}` | images imported with the note (12-11); the last is a PHENIX figure | external, source not found |
| `truth_matching/matching_eff_{acceptance,rank,cent}_r03` | `plot_matching_efficiency.C` (not in this repository; crops of pages 1-3), September matched trees | external (September era); no longer in the note since 12-18 |
| `unfolding/response_diagram.png` | hand-made schematic | external |
| `detector_geom/*` | commented out in the note (not compiled) | not used |

## Paper figures

| Paper figure | Driver / macro | Status |
|---|---|---|
| `h_final_xj_unfolded_AA_cent_all_r03_range_1_aajes_pu_20261217`, `h_final_jewel_xj_unfolded_AA_cent_{0-3}_..._aajes_pu_20261217`, `h_final_hybrid_xj_unfolded_AA_cent_0_..._aajes_pu_20261217`, `paper_xj_values_aajes_pu_20261217.txt` | `make_paper_figures.sh` (`macros/analysis/figures/paper_xj_aajes_v2.C`) | reproduced (2026-12-17). The header correction of `paper_xj_aajes_v2.C` was made by another session |
| `dphi_COMB_modulation_AA_cent_{0-3}_r03_aajes_20261217` | same (`paper_comb_dphi_aajes_v1.C`) | reproduced (2026-12-17) |
| p+p points of the paper figures | same (`note_pp_compare_aajes_v2.C`, `crosschecks/fiveidx_unfold_compare_v3.C`) | reproduced (2026-12-17) |
| `response_matrix_AA_cent_0_r03_nominal`, `dphi_COMB_modulation_AA_cent_3_r03`, `h_xj_unfolded_AA_cent_0_r03_range_1` | earlier iterations kept in the draft | external (study code, not in this repository) |

## Not ported

- `plotting/note/` and the other topics of `plotting/make_note_plots.sh` are the versions of 2026-12-16 (A1_scaled stage); only
  `subeff` and the iteration scan of `unfolding` were rerun on the final result.
