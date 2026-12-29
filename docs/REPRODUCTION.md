# Reproduction of the published result from this repository

State of 2026-12-17. "Published" = the numbers and figures of the note (`f3effa4`) and the paper draft (`3d26cd6`), made from the
stored products listed in `docs/INPUTS.md`, section 3. Comparisons with `scripts/compare_root.sh` (object by object) or `diff`.

## Done

| Stage | What was run from this repository | Compared with | Outcome |
|---|---|---|---|
| Data pass | one chunk (`aajes_chunk_v1.sh main 54936 01`) | the same chunk of the stored data pass | unfolding input and dijet ntuple identical |
| Residual JES | `aa_residual_jes_v1.C` from the response maps | `output/calibrations/aa_residual_jes/aa_residual_jes_v1.root` | identical |
| Matching | `match_aajes_v1.sh nom jet30` with `MATCH_MAXFILES=2` | - | runs; a two-file subset is not comparable with the full set |
| Unfolding, 0-10 % nominal | `unfold_v3.sh AAJES_IS 0 nominal` on the stored data and response trees | stored run directory | 15 files identical; the 4 `uncertainties/*.root` differ only in a stored `TEnv` (path strings), their 60 other objects identical |
| p+p | `pp_unfold.sh nominal`, 20,000 events | the development driver on the same events | unfolding histograms identical (3 of 3) |
| Tables | `make_results_aajes_v2.sh results` on a copy of the stored run | stored `sys/` and `plots/final_v2/` | `AAJES_IS_perbin_w30_mean.txt`, `final_values.txt` byte-identical; `AAJES_IS_perbin_w30.txt`, `unfold_sys_v3.txt`, `unfold_sys_v3_mean.txt` identical except the header line with the run path |
| Paper figures, p+p comparison | `make_paper_figures.sh` on that copy and the stored p+p runs | the files behind the paper figures | `pp_values.txt` byte-identical; `paper_xj_values_aajes_pu_20261217.txt` identical except the path header; all eleven paper PDFs made |

So: from the stored run directory, this repository gives the published tables and paper figures exactly; from the stored data and
response trees it gives the 0-10 % nominal unfolding exactly; and its data pass gives the stored data for the chunk tested.

## Not done

The chain has not been run end to end from the analysis trees. Not rerun from this repository: the full data pass (358 chunks)
and its merge, the 24 matching groups, the unfolding of 10-30, 30-50 and 50-90 %, the variations, and the full p+p job. These are
condor jobs (README, steps 1-7) into `FINAL_STORE`, which does not exist until they are submitted. When they have run, the
comparison is `scripts/compare_root.sh` of `$FINAL_STORE/{data,response_sets,runs/final}` against the stored products and `diff`
of the step 8 tables; add the outcome here.

Known differences to expect: `TEnv` path strings in `uncertainties/*.root`; header lines with the run path in the tables.
The response toys use fixed seeds (identical in the 0-10 % test).

Not part of the rerun at all: the Fun4All tree stage (`macros/fun4all`, `condor/{data/make_trees,sim/make_*_trees}.*`), the
HIJING-only sum-E_T friend trees (chain in `condor/sim/hijsumet_*`, `docs/INPUTS.md`), the centrality tables of the nine runs, the trend constants
`trendcov_data127cnn.txt` and the response-weight target (both from the 12-15 data pass, frozen inputs here).

## final_v2, recipe v14: post-processing (2026-12-29)

The published result (`ppg14/results/final`, `PUBLISHED.txt` there) is made in two parts: the unfolding runs on tg01 (`docs/INPUTS.md`,
section 6; condor, not rerun) and a post-processing chain of ROOT macros that reads them. Abbreviations: `S` = `/sphenix/tg/tg01/jets/tmengel/ppg14`,
`F2` = `S/final_v2_20261221`, `SL` = `/sphenix/user/tmengel/ppg14/slides/nagle_review_ceo_20261221/plots/final_v2`, `P` = this repository.
All macros in `macros/analysis/crosschecks/` unless stated; run from `F2/runs/nominal` (the macros resolve the run paths from there).

The chain (arguments as recorded in the headers of the stored outputs):

1. `proj_correction_v9.C(F2/proj_correction_v3, "", /sphenix/user/tmengel/ppg14/slides/pp_aajes_ceo_20261217/plots/jes_v2/pp_final_hists_aajes.root,
   SL/proj_correction_v9, F2/proj_correction_v3/stat_v1, 0.10, 0.6, 0.0007, F2/iterscan_npnf, F2/iterscan_npnf_pp, F2/closure_reweighted, "perbindata",
   F2/b11_jes_low_v1/unity/views/all/unfolding_hists)`: binning correction, JES / JER / comb / unfolding / method, p+p.
2. `proj_correction_v11.C(P/configs/unfolding_final_v2/binning_AA.config, F2/views/all/unfolding_hists, SL/proj_correction_v9,
   F2/noeff_v1/views/all/unfolding_hists, SL/proj_correction_v11)`: inclusive term limited by the efficiency correction (v10 is a superseded side branch).
3. `proj_correction_v12.C(SL/proj_correction_v11, SL/proj_correction_v12)`: unfolding part = max(prior update, closure, iterations).
4. `proj_correction_v13.C(<config>, F2/views/nominal/..., F2/ncorr_v1/OVLUP/runs/nominal/unfolding_hists, .../OVLDN/..., SL/proj_correction_v12,
   SL/proj_correction_v13)`: comb non-closure from the embedded-data closure (constant scale); also writes the p+p file of v13.
5. `proj_correction_v14.C(P/configs/unfolding_final_v2/binning_AA.config, F2/runs/nominal/unfolding_hists, F2/ncorr_v1/OVLMIXUP/runs/nominal/unfolding_hists,
   .../OVLMIXDN/..., .../EFFK/..., .../EFFKOWN/..., SL/proj_correction_v13, <out>/sys)`: swaps in the mixed-scale non-closure and the direct efficiency
   term, tot^2 - nc_v13^2 + nc_v14^2 - incl^2 + eff^2. Checks the nominal against the stored one (< 2e-3) and refuses an existing output.
6. `sys_corr_update_v1.C(SL/sys_signed_cov_v2/sys_signed_cov_v2.root, SL/proj_correction_v11/unfold_sys_v3_projcorr.root, <out>/sys/unfold_sys_v3_projcorr.root,
   <out>/sys)`: Delta<x_J> with JES / JER correlated between Au+Au and p+p.
7. `pp_mbd_apply_v1.C(SL/proj_correction_v13/pp_final_hists_aajes_projcorr.root, S/final_v2_ppmbdeff_v2_20261229/pp_mbd_eff_v2.root,
   <out>/pp/pp_final_hists_aajes_projcorr.root)`: p+p MBD efficiency.
8. Figures: `macros/analysis/figures/make_paper_model_curves_v2.C(P/output/unfolding/inputs/model_truth/models_nagle_20261218.root, .../XJ_YIELDS.root,
   <out>/paper/paper_model_curves_v2.root)`; `plotting/results/plot_final_aajes_v7.C+(<v14 sys file>, P/output/comparisons/records/A1_scaled_perbin_w30.root,
   .../NEWTREND_v2_projnone_perbin_w30.root, P/output/comparisons, <out>/figures, false)`; `paper_xj_aajes_v2.C+(<v14 sys>, <v14 pp>,
   .../model_truth/JEWEL_xj_centrality.root, .../XJ_YIELDS.root, <out>/paper, "_final_v2_v14_20261229")`; `paper_f123_drafts_v12.C+(<v14 sys dir>,
   <model curves>, <out>/paper, <corr file>)`; `paper_dxj_vs_raa_v6.C+(<out>, <model curves>, <out>/paper)`; `note_pp_compare_projcorr_v2.C(<v14 pp>,
   /sphenix/user/tmengel/ppg14/results, <out>/pp)`.

Steps 5-8 are one script: `macros/analysis/make_final_v2_v14.sh <new directory>` (inputs of steps 1-4 taken from `SL`, overridable with
`V13DIR`, `OLDSYS`, `CORRFILE`, `PPMBD`, `MODELS`, `PRELIM_BASE`; `FIGS=0` skips the figures; about 2.5 minutes). It refuses to write into
`ppg14/results`, into this repository or into an existing directory.

| What | Compared with `ppg14/results/final` | Outcome (2026-12-29) |
|---|---|---|
| `make_final_v2_v14.sh /tmp/...` | `sys/`, `pp/`, `figures/`, `paper/` | text tables byte-identical (`proj_correction_v14.txt`, `mean_xj.txt`, `sys_corr_update_v1.txt`, `pp_final_hists_aajes_projcorr_mbd.txt`, `pp_mbd_eff_v2.txt`, `compare_values.txt`), the others identical except the header line with the input path; ROOT files object by object 0 differences (`unfold_sys_v3_projcorr` 128, `proj_correction_v14` 306, `sys_corr_update_v1` 10, p+p 14, `paper_model_curves_v2` 120 objects); all 30 PDFs pixel-identical at 60 dpi. `corrections_per_result.pdf` is from the publication before and not remade |
| steps 5-7 by hand | same | identical (as above) |

Not rerun on 2026-12-29: steps 1-4 (their outputs read from `SL`), `sys_signed_cov_v2.C`, the unfolding runs (`F2/runs`, `F2/ncorr_v1/*`), the
embedded-data fills (closure and efficiency) and `pp_mbd_eff_v2.C`. Not reproducible from git alone: the outputs of steps 1-4 and the corr file
live in the analysis working directory, not here; the `EFFK` / `EFFKOWN` keys were written from `overlay_eff_ana_v2.txt` without a script.
