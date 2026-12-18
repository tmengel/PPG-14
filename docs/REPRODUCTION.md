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
