# Figures of the note and the paper

Labels: `sPHENIX Internal` everywhere, except the full closure (`sPHENIX Simulation`). Never "Preliminary".

Stores (`STORE`, `N`, `S`) as in `docs/STORE.md`. Paper and result figures come from the post-processing driver; the note figures
of the method come from the drivers in the second table. Note paths are relative to the note's `fig/`.

## Result and paper figures (made by `macros/analysis/make_final_results.sh <new dir>`)

| Output | Macro | Content |
|---|---|---|
| `figures/xj_final_{all,cent<c>}`, `relunc_cent<c>`, `xj_vs_prelim_{all,cent<c>}`, `xj_compare_{all,cent<c>}`, `final_values.txt` | `plotting/results/plot_final.C` | unfolded x_J per class with statistical bars and systematic boxes; relative uncertainties per source; comparison with the preliminary result and earlier stages of this chain |
| `figures/corrections_per_result.pdf` | `macros/analysis/systematics/sys_binning_correction.C` | binning correction per result |
| `paper/paper_model_curves.root` | `macros/analysis/figures/make_paper_model_curves.C` | all model curves of the paper figures (Hybrid-C, X-SCAPE, JEWEL 2.6.0 band from the three recoil treatments in direct x_J) with labels, colors and styles |
| `paper/h_final_xj_unfolded_AA_cent_all_*`, `h_final_jewel_*_cent_<c>_*`, `h_final_hybrid_*_cent_0_*`, `paper_xj_values_*.txt` | `macros/analysis/figures/paper_xj.C` | x_J per class with p+p and the models |
| `paper/xj_aa_pp_four_panel.pdf`, `xj_models_ratio.pdf`, `mean_xj_delta_vs_cent.pdf`, `f123_values.txt` | `macros/analysis/figures/paper_model_comparison.C` | paper Figs. 2-4: Au+Au / p+p, ratio to p+p with the models, Delta<x_J> against centrality (JES / JER correlated between Au+Au and p+p) |
| `paper/dxj_vs_raa.pdf` | `macros/analysis/figures/paper_dxj_vs_raa.C` | paper Fig. 5: Delta<x_J> in 0-10 % against the charged-hadron R_AA; model points and the PHENIX R_AA digitized from the model authors' figure |
| `pp/pp_compare_projcorr.{pdf,txt}`, `pp_final_hists_aajes_projcorr.root` (with the MBD-efficiency correction) | `macros/analysis/figures/note_pp_compare.C` | p+p result against the preliminary one |

Paper Fig. 1 (delta phi with the combinatoric background, three stacked panels): `macros/analysis/figures/paper_comb_dphi_aajes_v8.C`,
run on `${STORE}/views/nominal/unfolding_hists` with `configs/unfolding_final_v2` (not part of the driver; v1-v7 are earlier looks).
The end-matter figures of the paper (`paper_endmatter_*`) are made by their own macros.

## Note figures of the method

`<run base>` is a name below `output/unfolding` or an absolute path. Every driver sources `setup.sh`, compiles the macro in a scratch
copy, reads its inputs read only and refuses an existing output directory.

| Note figure | Driver / macro |
|---|---|
| `aajes/legfix_v2/xchk_{projection,bunch,inclusive,flavor}_cent<c>` | `macros/analysis/crosschecks/w2_xchk_run_v3.sh` (after the binning correction; cross-check runs in `XCHK_STORE`) |
| `aajes/legfix_v2/var_{jes,jer,prior}_cent<c>`, `var_comb_cent<c>`, `aajes/priorupdate_v3/var_priorupdate_cent<c>` | `macros/analysis/crosschecks/w2_xchk_var_v{2,4,3}.sh <run base> <outdir>` (`w2_xchk_xj_v2.C`) |
| `aajes/legfix_v3/closure_half_cent<c>` | `macros/analysis/crosschecks/closure_half_v2.sh` on the even / odd simulation halves of `condor/sim/kappasim_A2wv16.{sh,job}` |
| `aajes/closure_FULL_cent<c>` | `condor/analysis/closure_full_v1.sh`, then `plotting/make_note_figures_aajes.sh <run base> <outdir> closure` |
| `aajes/iterscan_npnf_cent<c>` | `macros/analysis/crosschecks/iterscan_npnf_run_all_v2.sh`, then step `iterscan` |
| `aajes/noteworker_v1/var_comb_nc_cent<c>`, `{control_leadpt,sumet_weight}` | step `control` (`note_comb_nc_bins_aajes_v1.C`, `note_control_figs_aajes_v2.C`) |
| `aajes/noteworker_v1/{emf_jes_calib_r03,residual_jes_mu,residual_jes_corr,jer_smear_r03}` | step `calib` (`note_calib_figs_aajes_v1.C`; needs `EMF_FILE`, the CDB `JES_Calibration_EMfrac` payload) |
| `aajes/flow_trend_data127`, `aajes/comb_example_c{0,3}_lead8_sub3` | steps `flow`, `example` |
| `aajes/subleading_eff_per_class`, `aajes/iteration_tune_cent<c>` | `plotting/make_note_plots.sh` with `ONLY="subeff unfolding"` (`plotting/note/note_sub_eff.C`, `note_iteration_tune.C`) |
| `aajes/refold_w30-36_excl_incl`, `aajes/refold_w36-43_excl_incl` | `macros/analysis/crosschecks/refold_compare_v1.sh` |
| `aajes/xj_projection_filled_truth_v3` | `macros/analysis/crosschecks/xj_projection_run_v2.sh` (`xj_projection_v3.C`) |
| `truth_matching/matching_efficiency_jet30e_20261218` | `macros/analysis/crosschecks/matching_efficiency_v1.C` on a matched Jet30 tree (`condor/sim/match.sh nom Jet30`, `MATCH_KEEP_ALL=1`) |
| `update_20261215/{cent_nine_methods,nlead_per_mb_event}` | `macros/preprocessing/data/plot_centcalib_v2.C` on `${N}/centcalib_lead24_20261213/derive` |
| `prelimcomp_final_20261215/sys_source_cent<c>_crop` | `macros/analysis/crosschecks/overview_plots_lead26_v2.C` (needs the per-source files of the September result, not in this repository) |
| cross-check figures of the combinatoric subtraction, the response and the unfolding (note section on cross checks) | the `crosschecks/` macros named in each figure's caption source; embedded-data closure `overlay_closure_ana_v3.C`, efficiency `overlay_eff_ana_v2.C`, response diagnosis `response_diag_plots_v2.C`, MBD efficiency `systematics/pp_mbd_eff.C` and `crosschecks/mbd_eff_aa_plot_v1.C` |

## Not made here

- Jet-reconstruction and UE figures of the rho subtraction (`jetreco_jstgtf03_*`, `rho_subtraction/*`, `hijing_scale_v4_*`,
  `hijing_afterburner/*`): made in the jet-reconstruction project, R = 0.4 / generic.
- `update_20261215/comb_persample_pt2_cent0-10`: the macro state that wrote it is lost.
- `unfolding/response_diagram.png`: hand-made schematic.
- `plotting/note/` topics other than `subeff` and the iteration scan describe an earlier stage of the chain.
