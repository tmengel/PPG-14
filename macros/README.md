# macros

| Directory | Content |
|---|---|
| `fun4all/data` | `Fun4All_DijetTree_Data.C`: DST_CALOFITTING -> analysis tree |
| `fun4all/sim` | `Fun4All_DijetTree_Embed.C` (embedding), `Fun4All_DijetTree_MDC2.C` (MDC2 reconstruction) |
| `fun4all/common` | `HIJetReco.C` (the copy that goes with the rho candidate 6 build), `Calo_Calib.C`, `GlobalVariables.C` |
| `calibrations` | `rho_ue_calib_sim` (embedding UE payloads), `mdc2_ue_central` (MDC2 UE payload) |
| `preprocessing/data` | `data_tree.C` (tree -> unfolding input), `centcalib_{skim,derive,table}.C` and `plot_centcalib.C` (neighbour-table centrality of the nine late runs) |
| `preprocessing/efficiency` | `dijet_ntuple.C`, `subleading_eff.C` |
| `preprocessing/sim` | `embed_skim.C`, `mdc2_truth.C`, `retruth_skim.C`: sample skims and the repaired truth |
| `preprocessing/matching` | `sim_match_calib.C` (truth-reco matching, flat JER smearing, UE term), `dijet_pair_matching.C` (pair categories), `slim_matched_jets.C`, `filter_jet5_pairs.C` |
| `preprocessing/ue_smearing` | `rc_cones.C`, `ue_mb_terms.C`, `make_ue_applied.sh`: random cones in min bias and the per-class UE term |
| `analysis/combinatoric` | `v22_trend.C`, `a3_trend_allpt1.C`, `run_trend.sh`: flow trends in pT2 |
| `analysis/unfolding` | `getBackground.C` and `makeUnfoldingHists.C` (combinatoric subtraction, measured histograms), `createResponse_exclusive_AA.cxx` (response), `createResponse_inclusive_AA.cxx` (response of the inclusive selection, cross check `XCHECK=inclusive` of `condor/analysis/unfold.sh`), `unfoldData_noempty_AA.cxx` (unfolding), `unfoldDataStat*` / `unfoldDataUncertainties*` (toys), `xjSystematics.C` (tables), `make_rundir.sh` |
| `analysis/run_one_update.sh` | one class: primer pass, prior update, final pass |
| `analysis/prior` | `primer_iteration_sigma.C` |
| `analysis/crosschecks` | cross checks that are not part of the result: combinatoric closure, flavor split, reco control, per-bin JES diagnostic, refold against the measured leading-pT bins (`refold_lead.C`), binned projection of x_J (`xj_projection.C`). The last two and the flavor split are also the sources of the optional systematics `SYS_REFOLD`, `SYS_PROJECTION`, `SYS_FLAVOR` (`docs/SYSTEMATICS_OPTIONS.md`; off by default) |
| A2W_AAJES_IS (12-17), new versions | `preprocessing/data/data_tree_v2.C` and `preprocessing/efficiency/dijet_ntuple_v2.C` (residual JES on the in-situ-corrected pT), `preprocessing/matching/sim_match_calib_v2.C` (residual JES on reco, sum-E_T UE, per-jet JER), `preprocessing/matching/dijet_pair_matching{,_inclusive}_v3.C`, `calibrations/aa_residual_jes/` (residual JES), `analysis/unfolding/unfold_sys_v3.C` (systematics, final recipe: JES, JER, comb, prior update), `analysis/unfolding/unfold_sys_v2.C` (superseded JEWEL / mirror recipe, record) |
| Cross check B11 (12-21) | `preprocessing/data/data_tree_v3.C`, `preprocessing/efficiency/dijet_ntuple_v3.C`: v2 with the argument `aajes_low` (`frozen` = v2, `unity` = c = 1 below 25 GeV, `map` = stored map down to 10 GeV) | `condor/data/aajes_chunk_v2.sh` |
| Note figures (12-18 port, `../docs/FIGURES.md`) | `analysis/crosschecks/`: `w2_xchk_xj_v2.C` with `w2_xchk_run_v2.sh`, `w2_xchk_var_v2.sh`, `w2_xchk_var_v3.sh`, `w2_xchk_var_v4.sh` (cross checks and variations against the nominal); `l22_mirror_closure_v2.C` with `closure_half_v1.sh` and `comb_closure_fill_v11.C` (half closure); `comb_closure_v2_plots_v9.C`, `method_map_plots_v1.C` (flow points, subtraction examples); `prior_scheme_scan_v6.C` with `iterscan_npnf_run_all.sh` (iteration scan); `fiveidx_unfold_compare_v4.C` with `refold_compare_v1.sh` (refold, corrected look); `xj_projection_v2.C` with `xj_projection_run_v1.sh` (legend fix); `overview_plots_lead26_v2.C` (12-15 overview, `sys_source`). `analysis/unfolding/priorPt2GivenPt1.h`. `analysis/figures/note_*_aajes_*.C`, `note_iter_npnf_v2.C` (below `figures/README.md`). `preprocessing/data/plot_centcalib_v2.C` (ratio range fix) |
| Published result final_v2, recipe v14 (12-29) | `analysis/make_final_v2_v14.sh <new dir>`: post-processing from the stored runs to the published tables and figures (`proj_correction_v14.C`, `sys_corr_update_v1.C`, `pp_mbd_apply_v1.C`, figure macros); `analysis/crosschecks/{overlay_closure_fill_v2,overlay_closure_ana_v3,overlay_eff_ana_v2,pp_mbd_eff_v2}.C`, `make_ovl_configs_v1.py`. Commands: `../docs/REPRODUCTION.md`, section "final_v2" |

Values of the pre-processing are in `../configs/analysis.config`, of the unfolding in `../configs/unfolding/binning_AA.config`,
resolution terms and paths in `../configs/paths/*.env`. Shared helpers are the installed headers `<dijetana/*.h>`
(`../src/dijetana`). The data, efficiency and matching macros are compiled (`macro.C+`, in scratch); the unfolding macros
run interpreted inside a run directory. The wrappers in `../condor` do both.
