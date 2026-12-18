# Store layout on tg01: proposal (2026-12-16; nothing was moved)

Today: `N = /sphenix/tg/tg01/jets/tmengel/ppg14/remake_20261211_calo004` holds 72 top-level directories; 12 of them are
read by the nominal chain, the rest are variants, cross checks and closed studies. Proposal: one tree per purpose below
`P = /sphenix/tg/tg01/jets/tmengel/ppg14/final`, the nominal inputs under names that say what they are, everything else
left where it is (or moved later under `P/studies/` with the same directory name). A move changes only the defaults in
`configs/paths/{data,sim,analysis}.env`; no macro holds a store path. Before any move: no running job reads the store,
`MANIFEST.md5` of the moved directory before and after, the old path kept as a symbolic link for one release of the chain.

Sizes: the recursive scan of tg01 had not finished on 12-16 (GPFS metadata; over an hour for the first five directories);
"pending" = not measured, not estimated. Partial results: `condor/lists/skims_nominal.tsv`.

## Nominal chain

| Now (below N) | Proposed (below P) | Variable | Files | Size |
|---|---|---|---|---|
| `data_v002` | `data/trees_main` | `DATA_TREES_MAIN` | 9581 | pending |
| `data_v002_nine` | `data/trees_nine` | `DATA_TREES_NINE` | 2132 | pending |
| `candidate_v002/data` | `data/perrun_main` | `DATA_PERRUN_MAIN` | pending | pending |
| `candidate_v002_nine_cnn/data` | `data/perrun_nine` | `DATA_PERRUN_NINE` | pending | pending |
| `candidate_v002_127cnn/data` | `data/merged_127` | `DATA_MERGED`, `UNFOLD_EFF_FILE` | pending | > 6.3 GB (two nominal files 5.7 + 0.56 GB; the rho / sub1 / leg variants next to them not summed) |
| `centcalib_lead24_20261213/tables` | `data/centrality_nine` | `CENT_TABLE_NINE` | pending | 1.8 MB (the table read) |
| `embed_v002` | `sim/embed_scaled` | `EMBED_SKIMS` | 2014 | pending |
| `mdc2_v003` | `sim/mdc2_scaled` | `MDC2_SKIMS` | 4500 | pending |
| `fill_lead25_20261213/A1_scaled` | `sim/response/A1_scaled` | `RESPONSE_STORE` | pending | pending |
| `ue_mb_lead24_20261213` | `sim/ue_term_mb` | producer output of the UE term (the term itself is in `output/ue_smearing`) | pending | pending |

## Kept for the switchable options and the cross checks (addendum 1)

| Now (below N) | Proposed (below P) | For |
|---|---|---|
| `embed_v002_unscaled`, `mdc2_v003_unscaled` | `sim/embed_unscaled`, `sim/mdc2_unscaled` | `A1_unscaled`, `A2w_unscaled` responses |
| `fill_lead25_20261213/{A1_unscaled,A2w_unscaled,A2_scaled,A2_unscaled,B_scaled,B_unscaled}` | `sim/response/<scheme>` | response scheme key |
| `embed_v002_hijsumet*`, `mdc2_v003*_hijsumet`, `rc_etprime_v1`, `ue_sumet_lead24_20261212`, `uesumet_lead24_20261212` | `sim/sumet/<same name>` | UE term in HIJING reco sum E_T (and E_T' for A2w) |
| `bunch_lead26_20261212` (172 files, 6.1 GB), `bunch127_lead24_20261213` (6 files, 13 MB), `bunch_split_lead24_20261213` (562 files, 40 MB) | `crosschecks/bunch/<same name>` | main vs satellite bunches |
| `flavor_lead26_20261215` | `crosschecks/flavor` | qq vs qg+gg |
| `pp_lead26_20261215` | `crosschecks/pp` | p+p through this chain |
| `mdc2_mb_tree_v1_{scaled,unscaled}`, `mdc2_mb_truth_v{1,2}` | `sim/mdc2_mb/<same name>` | min-bias trees of the UE term and the E_T maps |

## Left in place (records; not read by `full-analysis/`)

`audit_lead25_20261213`, `bunch_hunt_lead24_20261213`, `candidate_v002_{127,127cnn_b19,b19,jer090,nine,six_lead26}`,
`centcalib_lead26_20261215`, `check_beta_scaling_20261211`, `comb_closure_v*` (10), `datalike_unfold_lead25_20261214`,
`data_v002_six`, `embed_v002_hijtruth{,_v2}`, `fill_datalike_lead25_20261214`, `fiveidx_*` (3), `floor7_lead25_20261213`,
`fo3_*` (2), `jet5_lead27_20261212`, `mdc2_jet_hijtruth{,_v2}`, `mdc2_partial_t1_k469`, `mdc2_ue_central_v00{2,3_unscaled}`,
`pairfold_lead25_20261214`, `scratch_saved_20261212`, `sepd_epcalib_20261215`, `trace_mb_v001_v002_20261211`,
`unscaled_class_lead24_20261212`, `zvertex_20261212`. Which of these may be removed is Tanner's decision; none is proposed
for removal here. Assignment of the last group to "record" is by name and by `grep` of `full-analysis/`; the working area
of the repository may still read some of them.
