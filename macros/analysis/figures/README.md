# macros/analysis/figures

Figure macros; inputs, outputs and arguments are in each header. The paper figures and the p+p comparison of the published result
are run by `macros/analysis/make_final_results.sh`; the note figures of the method by `plotting/make_note_figures_aajes.sh` or by hand.
Figure by figure: `docs/FIGURES.md`.

| Macro | Makes |
|---|---|
| `make_paper_model_curves.C` | `paper_model_curves.root`: every model curve of the paper figures (Hybrid-C, X-SCAPE, JEWEL 2.6.0 band of three recoil treatments in direct x_J) with labels, colors and styles |
| `paper_xj.C` | paper x_J figures (all classes with p+p; JEWEL; Hybrid-C) from `sys/unfold_sys_v3_projcorr.root` and the p+p file |
| `paper_model_comparison.C` | paper Figs. 2-4: `xj_aa_pp_four_panel.pdf`, `xj_models_ratio.pdf`, `mean_xj_delta_vs_cent.pdf`, `f123_values.txt` |
| `paper_dxj_vs_raa.C` | paper Fig. 5: `dxj_vs_raa.pdf` (Delta<x_J> in 0-10 % against the charged-hadron R_AA) |
| `note_pp_compare.C` | p+p result against the preliminary: `pp_compare_projcorr.{pdf,txt}` |
| `paper_comb_dphi_aajes_v8.C` | paper Fig. 1: delta phi with the combinatoric background, three stacked panels; v1-v7 are earlier looks |
| `paper_endmatter_*` | end-matter figures of the paper (own headers) |
| `note_pp_compare_aajes_v2.C` | p+p reference before the binning correction: `pp_compare.pdf`, `pp_values.txt`, `pp_final_hists_aajes.root` (the last is the input `output/systematics/inputs/pp_final_hists_aajes.root`) |
| `make_model_curves_nagle_v1.C` | model input `output/unfolding/inputs/model_truth/models_nagle_20261218.root`: Hybrid-C, X-SCAPE and JEWEL x_J (direct and projected) refilled from the model authors' pair-level outputs on tg01 on the result binning; input of `make_paper_model_curves.C` |
| `note_var_xj_v2.C` | x_J of the variations of one source against the nominal (not the note's `var_*` figures: those are `../crosschecks/w2_xchk_xj_v2.C`) |
| `note_flow_trend_aajes_v1.C` | `flow_trend_data127.pdf` (step `flow` of `plotting/make_note_figures_aajes.sh`) |
| `note_iter_npnf_v2.C` | `iterscan_npnf_cent<c>.pdf` (step `iterscan`) |
| `note_closure_full_aajes_v1.C`, `note_closure_full_aajes_v2.C` | `closure_FULL_cent<c>.pdf` (step `closure`); v2 = v1 with the label as an argument (default `sPHENIX Simulation`) |
| `note_control_figs_aajes_v1.C`, `note_control_figs_aajes_v2.C` | `control_leadpt.pdf`, `sumet_weight.pdf` (step `control`); v2 = v1 with the sum-E_T legend clear of the curves (option `old_layout`) |
| `note_comb_nc_bins_aajes_v1.C` | `comb_nc_bins.txt` (step `control`) |
| `note_calib_figs_aajes_v1.C` | `emf_jes_calib_r03.pdf`, `residual_jes_mu.pdf`, `residual_jes_corr.pdf`, `jer_smear_r03.pdf` (step `calib`) |
