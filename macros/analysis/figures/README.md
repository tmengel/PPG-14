# macros/analysis/figures

Figure macros of the final result; inputs, outputs and arguments are in each header. Run through `plotting/make_paper_figures.sh`
(first three) or by hand.

| Macro | Makes |
|---|---|
| `note_pp_compare_aajes_v2.C` | p+p reference with JER (+) JES boxes: `pp_compare.pdf`, `pp_values.txt`, `pp_final_hists_aajes.root` |
| `paper_xj_aajes_v2.C` | paper x_J figures (all classes with p+p; JEWEL; Hybrid) from `sys/unfold_sys_v3.root` and the p+p file |
| `paper_comb_dphi_aajes_v1.C` | paper delta-phi figure of the combinatoric subtraction, from the nominal run directory |
| `note_var_xj_v2.C` | x_J of the variations of one source against the nominal |
