# The stores on tg01

All large files of the analysis are on tg01 below one parent directory. This file introduces each store once; the other documents
refer to them by the variable names given here. Directory names are kept as they were created: configs, file lists, condor logs
and the stored run directories hold the absolute paths, so no store is moved, renamed, deleted or overwritten. A remake always goes
into a new directory.

| Variable | Path | Content |
|---|---|---|
| `S` | `/sphenix/tg/tg01/jets/tmengel/ppg14` | parent of all stores |
| `N` | `S/remake_20261211_calo004` | analysis trees, simulation trees, response trees and the records behind them (organized below) |
| `DSTAGE` | `S/desk03_aaJES_20261217/data_v2` | data stage of the result: unfolding input, dijet ntuple, sub-leading efficiency |
| `RESP` | `N/a2w_aajes_is_20261217/response_sets` | response trees `{nom,jerUp,jerDn}_emf_rhonf` |
| `STORE` | `S/final_v2_20261221` | unfolding runs of the result and every stored input of the post-processing (own `README.md`) |
| `PPMBD` | `S/final_v2_ppmbdeff_v2_20261229/pp_mbd_eff_v2.{root,txt}` | MBD efficiency of the triggered p+p dijets |
| `PPSTAT` | `S/final_v2_ppstat_20261229` | p+p toys of the binning-corrected result, 200 data + 100 response toys per method, seed 4357: `proj_correction_stat_pp_pertoy.{root,log}` (prior re-derived in every data toy, the quoted p+p statistical uncertainty) and `proj_correction_stat_pp_fixed.{root,log}` (prior fixed, identical to the p+p toys in `STORE/proj_correction_v3/stat_v1`); `condor/analysis/pp_stat_prior_per_toy.job` |
| `OVLMIX` | `S/final_v2_overlayclosure_mix_20261229` | PYTHIA jets embedded into minimum-bias Au+Au data: fill of the comb non-closure (two jet scales) |
| `OVLEFF` | `S/final_v2_overlayeff_20261229` | the same embedded-data sample, fill of the sub-leading efficiency |
| `FINAL_STORE` | `S/PPG-14_final_20261217` (default of `configs/paths/store.env`) | output of a full rerun from the trees; a new rerun sets its own |

`DSTAGE` and `RESP` are the inputs of the unfolding runs. `STORE` holds the runs; together with `PPMBD`, `PPSTAT` and the small inputs of this
repository it is everything `macros/analysis/make_final_results.sh` reads.

## STORE

| Directory | Content | Made by |
|---|---|---|
| `runs/<variation>/` | one run directory per variation, four centrality classes: nominal, JES, JER, comb (level, v22, v33, sideband range) | `condor/analysis/final_v2_chain_v1.job` |
| `views/{all,nominal}/unfolding_hists` | links to the run files, tag = variation name | the same |
| `proj_correction_v3/` (+ `stat_v1/`) | the three finer unfoldings of the binning correction and their toys | `condor/analysis/proj_correction_v3.job`, `proj_correction_stat_v3.job` |
| `iterscan_npnf/`, `iterscan_npnf_pp/` | iteration scans, Au+Au and p+p | `macros/analysis/crosschecks/iterscan_npnf_run_all_v2.sh` |
| `closure_reweighted/` | closure on a truth reweighted to the data | `macros/analysis/crosschecks/closure_reweighted_run_v1.sh` |
| `b11_jes_low_v1/unity/` | residual JES set to unity below 25 GeV | `condor/analysis/b11_unfold_v1.job` |
| `noeff_v1/` | run without the sub-leading efficiency correction | `condor/analysis/final_v2_noeff_v1.job` |
| `var_shift_stat_v1/` | toys on the variations (signed shifts and their statistics) | `condor/analysis/var_shift_stat_v1.job` (`var_shift_stat_v1.C`) |
| `ncorr_v1/{OVLUP,OVLDN,OVLMIXUP,OVLMIXDN,EFFK,EFFKOWN}/` | comb non-closure and efficiency variation runs (configs `configs/unfolding_ncorr_v1/`) | `condor/analysis/final_v2_ncorr_v{4,5,6,7}.job` |
| other directories | cross checks (forward fold, mirrored response, comb fits, reco cuts, weight caps, JES scan) | listed in `STORE/README.md` |

## N

Four view directories hold only symbolic links to the unchanged directories of `N`; every directory is in exactly one view.

| View | What it holds |
|---|---|
| `_final_inputs/` | inputs of the chain: analysis trees, simulation trees, centrality table of the nine late runs, sum-E_T friend trees |
| `_final_products/` | response trees (`RESP`), the p+p reference, the half-closure inputs, note figures that need a run |
| `_records/` | inputs and products of earlier nominal choices and the steps that made the inputs |
| `_studies/` | closed studies; not used by the result |

`_final_inputs`:

| Directory | Variable (`configs/paths/*.env`) | Content |
|---|---|---|
| `data_v002` | `DATA_TREES_MAIN` | analysis trees of 118 runs, 9,581 files |
| `data_v002_nine` | `DATA_TREES_NINE` | analysis trees of the nine late runs, 2,132 files |
| `centcalib_lead24_20261213` | `CENT_TABLE_NINE` | centrality table of the nine runs, with its skim and derivation |
| `embed_v002_unscaled` | `EMBED_DIR` | embedding trees, unscaled HIJING towers, 2,014 files |
| `embed_v002_hijsumet` | `HIJ_EMB` | friend trees: HIJING-only sum E_T, embedding |
| `mdc2_v003_unscaled` | `MDC2_DIR` | MDC2 jet10 / jet20 / jet30 trees, unscaled towers, 4,500 files |
| `mdc2_v003_unscaled_hijsumet` | `HIJ_MDC2` | friend trees: HIJING-only sum E_T, MDC2 |
| `candidate_v002_127cnn` | `PP_EFF_TEMPLATE` | data pass of the 127 runs; the chain reads only the efficiency template for p+p |
| `a2w_jer_sumw_v1` | `FSET` | parton-tagged response trees (cross check only) |

`_final_products`: `a2w_aajes_is_20261217` (`RESP`, the residual JES, the runs before the binning correction), `pp_aajes_20261217` and
`pp_aajes_runs_20261217` (p+p trees, response and unfolding runs, nominal and JER / JES variations), `closure_half_A2wv16_20261217`
(half closure), `w2_aajes_crosschecks_20261217` (bunch, parton tag, inclusive and projection cross checks), `w3_notefigs_20261217`
(iteration scan, full closure, flow points of the note).

The `_records` and `_studies` views list their directories themselves (`ls -l`); none of them is read by the result.

## Other directories below S

| Directory | Content |
|---|---|
| `sim_scaling/08_14_2026_v001` | MDC2 HIJING calorimeter trees (input of the tree stage) |
| `/sphenix/tg/tg01/jets/tmengel/hijing_emb/truth_regen` | repaired PYTHIA truth of the embedding |
| other `final_v2_*` | cross checks, not read by the result |
| `remake_20261206`, `mbskim_v001`, `rho_calib`, `data`, `organized`, `working` | earlier productions; not read by the chain |
