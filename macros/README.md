# macros

| Directory | Content |
|---|---|
| `fun4all/data` | `Fun4All_DijetTree_Data.C`: DST_CALOFITTING -> analysis tree |
| `fun4all/sim` | `Fun4All_DijetTree_Embed.C` (embedding), `Fun4All_DijetTree_MDC2.C` (MDC2 reconstruction) |
| `fun4all/common` | `HIJetReco.C` (the copy that goes with the rho candidate 6 build), `Calo_Calib.C`, `GlobalVariables.C` |
| `calibrations` | `rho_ue_calib_sim` (embedding UE payloads), `mdc2_ue_central` (MDC2 UE payload) |
| `preprocessing/data` | `data_tree.C` (tree -> unfolding input), `centcalib_{skim,derive,table}.C` and `plot_centcalib.C` (neighbor-table centrality of the nine late runs) |
| `preprocessing/efficiency` | `dijet_ntuple.C`, `subleading_eff.C` |
| `preprocessing/sim` | `embed_skim.C`, `mdc2_truth.C`, `retruth_skim.C`: sample skims and the repaired truth |
| `preprocessing/matching` | `sim_match_calib.C` (truth-reco matching, flat JER smearing, UE term), `dijet_pair_matching.C` (pair categories), `slim_matched_jets.C`, `filter_jet5_pairs.C` |
| `preprocessing/ue_smearing` | `rc_cones.C`, `ue_mb_terms.C`, `make_ue_applied.sh`: random cones in min bias and the per-class UE term |
| `analysis/combinatoric` | `v22_trend.C`, `a3_trend_allpt1.C`, `run_trend.sh`: flow trends in pT2 |
| `analysis/unfolding` | `getBackground.C` and `makeUnfoldingHists.C` (combinatoric subtraction, measured histograms), `createResponse_exclusive_AA.cxx` (response), `createResponse_inclusive_AA.cxx` (response of the inclusive selection, cross check `XCHECK=inclusive` of `condor/analysis/unfold.sh`), `unfoldData_noempty_AA.cxx` (unfolding), `unfoldDataStat*` / `unfoldDataUncertainties*` (toys), `xjSystematics.C` (tables), `make_rundir.sh` |
| `analysis/run_one_update.sh` | one class: primer pass, prior update, final pass |
| `analysis/prior` | `primer_iteration_sigma.C` |
| `analysis/crosschecks` | cross checks that are not part of the result: combinatoric closure, flavor split, reco control, per-bin JES diagnostic, refold against the measured leading-pT bins (`refold_lead.C`), binned projection of x_J (`xj_projection.C`). The last two and the flavor split are also the sources of the optional systematics `SYS_REFOLD`, `SYS_PROJECTION`, `SYS_FLAVOR` of the earlier chain (`configs/analysis.config`; off by default) |
| Final chain, versions of the macros above | `preprocessing/data/data_tree_v2.C` and `preprocessing/efficiency/dijet_ntuple_v2.C` (residual Au+Au JES on the in-situ-corrected pT), `preprocessing/matching/sim_match_calib_v2.C` (residual JES on reco, sum-E_T dependent UE term, per-jet JER), `preprocessing/matching/dijet_pair_matching{,_inclusive}_v3.C`, `calibrations/aa_residual_jes/` (residual JES), `analysis/unfolding/makeUnfoldingHists_v3.C` (per-pair efficiency, COMB_NC keys), `analysis/unfolding/unfold_sys_v3.C` (JES, JER, comb and prior-update tables of the projection), `analysis/unfolding/unfold_sys_v2.C` (record) |
| Residual JES at unity below 25 GeV | `preprocessing/data/data_tree_v3.C`, `preprocessing/efficiency/dijet_ntuple_v3.C`: v2 with the argument `aajes_low` (`frozen` = v2, `unity` = c = 1 below 25 GeV, `map` = stored map down to 10 GeV); `condor/data/aajes_chunk_v2.sh` |
| `analysis/systematics` | the post-processing of the result: `sys_binning_correction.C` (binning correction of the projection; JES, JER, comb, closure, iterations, method parts), `sys_inclusive_term.C`, `sys_unfolding_term.C` (unfolding part = max(prior update, closure, iterations)), `sys_comb_nonclosure.C`, `sys_efficiency_nonclosure.C` (mixed-scale comb non-closure and sub-leading efficiency part; the published totals), `sys_signed_cov.C` and `sys_corr_update.C` (JES / JER correlated in Delta<x_J>), `pp_mbd_eff.C` and `pp_mbd_apply.C` (p+p MBD efficiency), `pp_stat_prior_per_toy.C` (p+p statistical uncertainty from the toys with the prior re-derived in every data toy), `make_variation_configs.py` (configs of the embedded-data variations) |
| `analysis/make_final_results.sh <new dir>` | runs `analysis/systematics/` and the figure macros from the stored runs into a new directory (`../docs/REPRODUCTION.md`, stage 3) |
| `analysis/figures` | paper and note figure macros (`figures/README.md`, `../docs/FIGURES.md`) |
| `analysis/crosschecks` (note figures) | `w2_xchk_xj_v{2,3}.C` with `w2_xchk_run_v3.sh`, `w2_xchk_var_v{2,3,4}.sh` (cross checks and variations against the nominal); `l22_mirror_closure_v3.C` with `closure_half_v2.sh` and `comb_closure_fill_v11.C` (half closure); `comb_closure_v2_plots_v9.C`, `method_map_plots_v1.C` (flow points, subtraction examples); `prior_scheme_scan_v6.C` with `iterscan_npnf_run_all_v2.sh` (iteration scan); `fiveidx_unfold_compare_v4.C` with `refold_compare_v1.sh` (refold); `xj_projection_v3.C` with `xj_projection_run_v2.sh`; embedded-data closure and efficiency (`overlay_closure_{fill_v2,ana_v3}.C`, `overlay_eff_{fill_v2,ana_v2}.C`); response diagnosis, MBD efficiency in Au+Au, forward fold and the other studies of the note's cross-check section. Older `_vN` files in this directory are records |

Values of the pre-processing are in `../configs/analysis.config`, of the unfolding in `../configs/unfolding/binning_AA.config`,
resolution terms and paths in `../configs/paths/*.env`. Shared helpers are the installed headers `<dijetana/*.h>`
(`../src/dijetana`). The data, efficiency and matching macros are compiled (`macro.C+`, in scratch); the unfolding macros
run interpreted inside a run directory. The wrappers in `../condor` do both.
