# Figures of the note and the paper

Labels: `sPHENIX Internal` everywhere.

## Made by this repository

| Driver | Output | Used as |
|---|---|---|
| `plotting/make_results_aajes_v2.sh results <run base>` | `<run base>/sys/unfold_sys_v3{.txt,_mean.txt,.root}`: values and uncertainties per x_J bin | every number of the result tables |
| same (`plotting/results/plot_final_aajes_v2.C`) | `<run base>/plots/final_v2/xj_final_{all,cent0-3}.pdf`, `relunc_cent0-3.pdf`, `xj_vs_prelim_{all,cent0-3}.pdf`, `xj_compare_{all,cent0-3}.pdf`, `final_values.txt` | note: result, uncertainty breakdown, comparison with the preliminary result and with the earlier results. The note's copies (`fig/aajes_is_20261217/desk03_final_v6`, `desk03_vs_prelim_pu`, `final_w5`) were drawn by the development version of this macro from the same `unfold_sys_v3.root`; the values are identical, the styling of the PDFs may differ |
| `plotting/make_paper_figures.sh <run base> <p+p base> <outdir>` | `<outdir>/paper/h_final_xj_unfolded_AA_cent_all_r03_range_1_aajes_pu_20261217.pdf`, `h_final_jewel_xj_unfolded_AA_cent_{0-3}_..._aajes_pu_20261217.pdf`, `h_final_hybrid_xj_unfolded_AA_cent_0_..._aajes_pu_20261217.pdf`, `paper_xj_values_aajes_pu_20261217.txt` (`macros/analysis/figures/paper_xj_aajes_v2.C`) | paper: x_J in four classes with p+p, comparison with JEWEL and the Hybrid model |
| same | `<outdir>/paper/dphi_COMB_modulation_AA_cent_{0-3}_r03_aajes_20261217.pdf` (`paper_comb_dphi_aajes_v1.C`) | paper: combinatoric background in delta phi (classes 0-2) |
| same | `<outdir>/pp/pp_compare.pdf`, `pp_values.txt`, `pp_final_hists_aajes.root` (`note_pp_compare_aajes_v2.C`), `<outdir>/{pp_cmp,pp_cmp_jes}/` (`macros/analysis/crosschecks/fiveidx_unfold_compare_v3.C`: x_J, refolding, fake and miss fractions of the p+p variations) | note: p+p reference and its JER / JES boxes; the p+p points of the paper figures |
| `macros/analysis/figures/note_var_xj_v2.C` (by hand; header) | `xjvar_<source>_it2222_cent<c>.pdf` | note: x_J of each variation against the nominal (`var_{jes,jer,comb,prior}_cent*`) |

## Not made by this repository

These come from study code in the development repository `tmengel/ppg14` (paths there), which is not part of the final chain:

- Paper: `response_matrix_AA_cent_0_r03_nominal.pdf`, `dphi_COMB_modulation_AA_cent_3_r03.pdf`, `h_xj_unfolded_AA_cent_0_r03_range_1.pdf`
  (figures of earlier iterations kept in the draft).
- Note: the method, QA and cross-check figures (event selection, centrality, MBD timing, JES / JER, UE term, combinatoric examples and
  flow trend, closure tests, iteration scans, quenched-truth closure). Their macros: `macros/analysis/figures/note_*`,
  `macros/analysis/crosschecks/`, `plotting/note/` of `tmengel/ppg14`; some inputs are study outputs outside the stores listed in
  `docs/INPUTS.md`. `plotting/note/` and `plotting/make_note_plots.sh` here are the versions of 2026-12-16 (A1_scaled stage); they
  are a record and were not rerun on the final result.
