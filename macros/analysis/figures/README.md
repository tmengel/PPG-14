# macros/analysis/figures

Figure macros of the final result; inputs, outputs and arguments are in each header. Run through `plotting/make_paper_figures.sh`
(first three), `plotting/make_note_figures_aajes.sh` (`note_*_aajes_*`, `note_iter_npnf_v2.C`) or by hand. Figure by figure:
`docs/FIGURES.md`.

| Macro | Makes |
|---|---|
| `note_pp_compare_aajes_v2.C` | p+p reference with JER (+) JES boxes: `pp_compare.pdf`, `pp_values.txt`, `pp_final_hists_aajes.root` |
| `paper_xj_aajes_v2.C` | paper x_J figures (all classes with p+p; JEWEL; Hybrid) from `sys/unfold_sys_v3.root` and the p+p file |
| `make_model_curves_nagle_v1.C` | model input `output/unfolding/inputs/model_truth/models_nagle_20261218.root`: Hybrid-C, X-SCAPE and JEWEL x_J (direct and projected) refilled from J. Nagle's pair-level outputs on tg01 on the result binning; not drawn by a figure macro yet |
| `paper_comb_dphi_aajes_v1.C` | paper delta-phi figure of the combinatoric subtraction, from the nominal run directory |
| `note_var_xj_v2.C` | x_J of the variations of one source against the nominal (not the note's `var_*` figures: those are `../crosschecks/w2_xchk_xj_v2.C`) |
| `note_flow_trend_aajes_v1.C` | `flow_trend_data127.pdf` (step `flow` of `plotting/make_note_figures_aajes.sh`) |
| `note_iter_npnf_v2.C` | `iterscan_npnf_cent<c>.pdf` (step `iterscan`) |
| `note_closure_full_aajes_v1.C`, `note_closure_full_aajes_v2.C` | `closure_FULL_cent<c>.pdf` (step `closure`); v2 = v1 with the label as an argument (default `sPHENIX Simulation`) |
| `note_control_figs_aajes_v1.C`, `note_control_figs_aajes_v2.C` | `control_leadpt.pdf`, `sumet_weight.pdf` (step `control`); v2 = v1 with the sum-E_T legend clear of the curves (option `old_layout`) |
| `note_comb_nc_bins_aajes_v1.C` | `comb_nc_bins.txt` (step `control`) |
| `note_calib_figs_aajes_v1.C` | `emf_jes_calib_r03.pdf`, `residual_jes_mu.pdf`, `residual_jes_corr.pdf`, `jer_smear_r03.pdf` (step `calib`) |
| `paper_f123_drafts_v1.C` | drafts of J. Nagle's F1-F3: `xj_aa_pp_four_panel.pdf`, `xj_models_ratio.pdf`, `mean_xj_delta_vs_cent.pdf`, `f123_values.txt` (candidate final_v2 and `models_nagle_20261218.root`) |
