# Reproduction of the published result from this repository

"Published" = the tables, ROOT files and figures of the result (the note and the paper use them). The stores (`S`, `N`, `DSTAGE`,
`RESP`, `STORE`, `PPMBD`, `OVLMIX`, `OVLEFF`, `FINAL_STORE`) are defined in `docs/STORE.md`; the three stages in `README.md`, "How to rerun".
Comparisons are made with `scripts/compare_root.sh` (two ROOT files or directories, object by object) and `scripts/compare_results.sh`
(a result directory against the published one: numbers of the text tables, ROOT objects, PDF pages rendered at 60 dpi).

## Stage 1: data pass and response trees (rerun in full on condor)

| What | Rerun from this repository | Compared with | Outcome |
|---|---|---|---|
| Data pass and merge | `aajes_chunk_v1.job` (358 chunks), `aajes_merge_v1.job`, into `FINAL_STORE` | `DSTAGE` | unfolding input: 10,625,559 entries, 19 columns, 0 differing; sub-leading efficiency: 112 histograms, 0 differing |
| Response trees | `match_aajes_v1.job` (24 groups) | `RESP` | 78 trees (nominal, JER up, JER down; every sample), 0 differing leaves |
| Residual Au+Au JES | `aa_residual_jes_v1.C` from the response maps | `output/calibrations/aa_residual_jes/aa_residual_jes_v1.root` | identical |
| p+p | `pp_unfold.sh nominal` on 20,000 events | the development driver on the same events | unfolding histograms identical |

The comparison logs are in `FINAL_STORE/compare/`.

## Stage 2: unfolding runs (not rerun)

The unfolding runs of `STORE` were made by the job files of this repository (one per directory, `docs/STORE.md`); they were not rerun
from the reproduced stage-1 products (several hundred condor jobs). The configs of the comb non-closure and efficiency variations are
regenerated from the tables in `output/systematics/inputs/embedded_data/` by `macros/analysis/systematics/make_variation_configs.py`:

| Config | Regenerated against the stored config |
|---|---|
| `OVLUP`, `OVLDN`, `OVLMIXUP`, `OVLMIXDN`, `EFFK` | identical keys and values |
| `EFFKOWN` | identical except three sub-leading bins (10-30 % bin 6, 30-50 % bin 4, 50-90 % bin 3; keys `COMB_NC_C{1,2,3}_W*`), where the stored config has 0 and the generator 0.0099 (kappa just above 1). The stored runs used the stored config; the effect on the efficiency part (larger of `EFFK`, `EFFKOWN`) is negligible |

The embedded-data fills (`condor/sim/overlay_{closure,eff}_fill_v2.job`), the p+p MBD efficiency (`condor/analysis/pp_mbd_eff.job`)
and the p+p toys (`condor/analysis/pp_stat_prior_per_toy.job`) were not rerun; their outputs are in `OVLMIX`, `OVLEFF`, `PPMBD` and
`PPSTAT`. The p+p toys run the toy macro of the binning correction twice on the same toys (same seed): with the prior fixed, which
reproduces the stored p+p toys of `STORE/proj_correction_v3/stat_v1` exactly, and with the prior re-derived in every data toy.

## Stage 3: tables and figures (rerun, identical)

```
macros/analysis/make_final_results.sh <new directory>
scripts/compare_results.sh <new directory> <published result directory>
```

`make_final_results.sh` runs every step from the stored runs: `sys_binning_correction.C`, `sys_inclusive_term.C`, `sys_unfolding_term.C`,
`sys_comb_nonclosure.C`, `sys_efficiency_nonclosure.C`, `sys_signed_cov.C`, `sys_corr_update.C`, `pp_mbd_apply.C`,
`pp_stat_prior_per_toy.C` (`macros/analysis/systematics/`), then the figures (`docs/FIGURES.md`). It reads only the stores and files of this repository, compiles
the macros in a scratch copy, and writes `sys/`, `pp/`, `figures/`, `paper/`, `steps/` (the output of each systematic step) and `logs/`.
It refuses an existing output directory and any directory inside the repository.

Outcome of `compare_results.sh` against the published result: **48 the same, 0 different, 7 not made** (before the p+p statistical
step was added). With that step, tables only (`FIGS=0`): all 11 files of `sys/` and `pp/` that the driver makes are the same (p+p ROOT
file 19 objects, `pp_stat_prior_per_toy.txt`); the figures were not compared again. `PP_PRIOR_PER_TOY=0` gives the p+p file with the
prior fixed (record).

- Text tables: every number identical (the headers name the macros and inputs, which differ in wording only).
- ROOT files: every object identical (`unfold_sys_v3_projcorr` 128 objects, `proj_correction_v14` 302, `sys_corr_update_v1` 10, p+p 14 before the p+p statistical step);
  the model-curve file has 120 identical objects and one text object that names the macro.
- Figures: every PDF page pixel-identical.
- Not made by the driver: `PUBLISHED.txt` (md5 list of the publication), `figures/log.txt`, `paper/log.txt`, `paper/log_f123.txt`,
  `sys/forward_fold_chi2.txt`, `sys/sys_whatif.txt`, `sys/var_shift_sig.txt`. The last three are cross-check tables: forward fold
  (`macros/analysis/crosschecks/forward_fold_v1.C`), what-if totals (`sys_whatif_incl_flavor_v1.C`), significance of the variation shifts
  (`var_shift_sig_v1.C`).

The output file names (`proj_correction_v14.*`, `unfold_sys_v3_projcorr.root`, ...) are those of the published files, so that the two
directories compare file by file. The intermediate steps were also compared one by one with the stored intermediate files: binning
correction (8 + 238 + 88 objects), inclusive term (8 + 278 + 112), unfolding term (290 + 120), comb non-closure (8 + 290 + 120), signed
shifts (110): all identical.

## Not part of the rerun

The Fun4All tree stage (`macros/fun4all`, `condor/{data/make_trees,sim/make_*_trees}.*`), the HIJING-only sum-E_T friend trees
(`condor/sim/hijsumet_*`), the centrality table of the nine late runs, the response-weight target (`output/calibrations/response_weights/`)
and the embedded-data sample itself (PYTHIA jets embedded into minimum-bias Au+Au data, read only).
