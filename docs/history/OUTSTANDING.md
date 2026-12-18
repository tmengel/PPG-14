# What still has to be completed in the chain (2026-12-15)

Ordered by how much the result depends on it. "Decision" = Tanner's call; "Work" = something to run or write.
Details and numbers: `ANALYSIS_STEPS.md`, `../../STATUS.md`. The list of 12-12 with its numbering: `../../archive/full-analysis/OUTSTANDING_20261212.md`;
the old numbers are kept below.

## A. Blocks the result in 0-30 %
1. **0-10 % and 10-30 % are prior-driven, not a measurement yet.** With the 12-15 nominal the refolding still fails at leading
   36-43.2 GeV (refolded / measured about 2 in 0-10 %, 1.6 in 10-30 %); the iteration scan in 0-10 % has no plateau (<x_J> 0.59 -> 0.71
   for 1-6 iterations). Tried without closing it: response choice, three prior schemes, truth floor, pair definition, efficiency
   patch, combinatoric variants, the five-index response fill, label radius 0.30 (decks in `../../STATUS.md`). 30-50 % and 50-90 %
   close. Decision: how 0-30 % is presented.
2. **Simulated pairs against comb-subtracted data-like simulation.** The response does not equal comb-subtracted simulation x 1 / eff
   below pT2 14.5 GeV (excess 15-45 %): peaked pairs that are not the truth pair, HIJING dijets carried by the jet10 stitching
   weight. Work: wider label radius was tried (does not close); a cut or weight against HIJING dijets in the low-pT-hat samples is
   untested.
4. **Projection of the binned (pT1, pT2) result to x_J** (finite binning): +0.015 to +0.020 on <x_J> in every class by the fine-grid
   method; not applied. Decision: correction or uncertainty.

## B. Choices: closed since 12-12 (Tanner's words in `../../CLAUDE.md` and `../../archive/RESOLVED.md`)
3. Prior scheme: **per-bin (pT1, pT2)** (12-15). x_J-shape is a record.
5. Flat JER: **6.0 %, variation +-2.4 points** (12-13); UE term from min bias only, per class, negative values 0.
6. JES / JER combination: per-side signed envelope (12-12), `xjSystematics.C`. JES 2.6 %.
7. Combinatoric systematic: level (+) v22 (+) v33 (+) shape in quadrature on the trend2 subtraction (12-14); comb non-closure
   (COMBPT2Up / Dn) a cross check, not in the total.
8. Bunches: **main and +-5 ns together, no bunch systematic** (12-14). Main / satellite results are a cross check (`bunch=` of the job file).
9. Combinatoric subtraction: **sideband level and linear v22 / v33 trends ("trend2")** (12-14), closure quoted with the simulation's own flow trend. 50-90 %: flow nominal, flat a
   labelled variation.
10. Iterations: **2 / 2 / 2 / 2** (12-15, from the sigma_conv scan with primer = final).
12. Run list: **127 runs**, the nine late runs with the neighbour-table centrality (12-14).
- Response: **A1_scaled** (12-15). A2w_unscaled, A2, B_scaled / FULL are records.

## B'. Choices still open
11. JES and in-situ factor on calo004: re-derive or accept (derived on the old HCal scale).
13. MDC2 EMCal HIJING factor 0.99 against 1.00 / 1.03; embedding EMCal +4-7 % against central.
- Six more runs (R06): trees made (`N/data_v002_six`), centrality and QA not done, not merged. 19 runs 54424-54496 with their own
  centrality scale (R25): input built, unfoldings not evaluated.
- Statistical error in 0-10 % with the prior re-derived per toy (0.024 against 0.014 at 3 iterations): which one is quoted.

## C. Reproducibility gaps of this directory
14. **Builds.** Since the cleanup of 12-15 all packages are built from `src/` into `install/ana.589` (`./build.sh`) and the chain
    uses this prefix only. Compared with the build used before through the benchmark of the data tree, the simulation trees and
    all later artifacts (`CLEANUP_REPORT.md`); the stored productions themselves were made with `../install`.
15. **MDC2 UE payload** was made with `install/ana.589_rho4` (jetbase, jetbackground) plus `install/ana.589`
    (rhouecalib) of the parent directory; the setup here uses the rho6 code for all three. Not shown to give the same payload.
16. **RooUnfold:** the results use the release library (ROOT 6.32.06 in cvmfs). The local snapshot `src/RooUnfold` (gitlab master f9fd812c) was
    never built; moved to `archive/full-analysis/src/RooUnfold` on 2026-12-16 (Tanner: use the central version, no own build).
17. **UE terms of the JER:** the min-bias terms `output/ue_smearing/ue_mb_lead24_20261213`: the README there records the samples and macros; there is no wrapper or job file that
    remakes them in one step.
18. **Runs 54863 and 54867:** per-run files of the data pass made by hand, not by the batch.
19. **Not remade here, taken as inputs:** data rho payloads of the jet-UE task force (`runtable_v7.txt` points
    into `/sphenix/user/tmengel/jstgtf03`), the embedding DSTs
    (`/sphenix/tg/tg01/jets/tmengel/hijing_emb*`), MDC2 DSTs on lustre, the model truth for the priors
    (`output/unfolding/inputs`).
20. **Payload `.root` files** in `output/calibrations`, `output/ue_smearing` and `output/unfolding/inputs` are ignored by git
    (rule: no ROOT files in git). A clone of the repository does not contain them. Decision: archive on tg01 or track.
21. **Not tested from this directory:** see `REPRODUCTION_TEST.md`.
26. **Centrality tables of the nine runs:** `centcalib_skim.C`, `centcalib_derive.C`, `centcalib_table.C` were run by hand
    (12-13); no wrapper or job file. The table used is `N/centcalib_lead24_20261213/tables/centcalib_tables_nn_v1.root`.
27. **Data-pass job files of the nine runs and the merge** (`condor/data/perrun_nine.job`, `merge.job`) write store paths that
    exist and stop; a remake needs new directories (`env="DATA_PERRUN_NINE=..."`, `env="DATA_MERGED=..."`). Tested after the
    cleanup on single runs only (benchmark), not as a production.
29. **Cross checks of 12-15** (inclusive, p+p, fine-grid projection, iteration scan) and the record fillings exist only in the
    working area. The cross checks kept here (`macros/analysis/crosschecks`, `condor/analysis/comb_closure.job`) were renamed and
    re-pointed in the cleanup and not rerun.
31. **`condor/sim/match.sh` still writes the inclusive pair file** (`dijet_pair_matching_inclusive.C`); nothing here reads it **Closed 12-16 (Tanner): kept.** The inclusive pair file is the input of the inclusive vs exclusive cross check (`createResponse_inclusive_AA.cxx`, `XCHECK=inclusive` of `condor/analysis/unfold.sh`).
    since the inclusive response macro was removed. Decision: drop the step or keep the artifact.
32. **Note figures use another rule for two-sided sources.** `plotting/note/note_sys_variations.C` (and through it
    `note_final_xj.C`, `note_prelim_comp.C`) takes the mean of the absolute up and down shifts for JES and JER; the result tables
    (`xjSystematics.C`) use the per-side envelope. Totals of the note table on the stored run: 18.0 / 7.2 / 3.0 / 2.8 %. Which rule
    the note figures show is open; the macros were ported as they are.
33. **`SYS_FLAVOR_RULE`**: how the flavor difference is assigned to the sides of the JES entry (`docs/SYSTEMATICS_OPTIONS.md`,
    three coded options); and whether `SYS_INSITU` next to the flat 2.6 % counts the same uncertainty twice.

## D. Note and paper
23. Note: rewritten sections in the working tree of `../../note/` (`../../context/note_review_20261211/NOTE_REWRITE_20261214.md`); figures at
    2 / 2 / 2 / 2 in `note/fig/final_20261215/` (result, relative uncertainty, inclusive, two tables); the rest not remade, note not
    compiled, nothing pushed.
24. p+p reference, theory curves, September-only studies: keep, remake or drop.
25. `results/final` in the parent still holds the dropped five-update result.
