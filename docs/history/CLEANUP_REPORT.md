# Cleanup of `full-analysis/`: report (2026-12-15)

Order: `../../context/roles/BRIEF_cleanup_full_analysis_20261215.md`. Plan and rename map: `CLEANUP_PLAN.md`. Baseline: commit
`1494530`. File list with the state of every file against the baseline: `MANIFEST.tsv` (written by `scripts/make_manifest.sh`).
Nothing was committed or submitted by the cleanup worker. Physics choices were not changed.

## 1. What was done

| Item of the order | State |
|---|---|
| No `_vN` in file names | Done for macros, scripts, job files, configs and modules built here. Left: names of stored files and tree prefixes on tg01 (`mdc2_v4`, `embed_v3`, `anatree_v5`, payload `*_v4.root`), the class `AnaTreev3` (sPHENIX class versioning), the config key `FLOW_FIT_V4` |
| Deprecated options removed | 12-12 chain (`cand3`), `emf_mul`, `leg`, `test10`, staged-copy paths, `DIJET_REPRODUCE_V001`, dead keys (`COMB_RESID_F`, `FAKE_TRUTH_MODE`, `PRIOR_PERBIN_NORM`, `RESP_PPG22_*`, `COMB_EXTERNAL*`), `STATPRIOR_SKIP`, JER 10.7 % texts, inclusive response and model-prior configs, `AnaTreev2`, four unused `embedana` modules |
| Nominal = default | The wrapper needs no environment switch: `condor/analysis/unfold.{sh,job}` with `configs/unfolding/binning_AA.config` is the nominal chain (2 / 2 / 2 / 2, per-bin prior, `A1_scaled`, trend2) |
| Values in configs | `configs/analysis.config` (in-situ divisor 0.935, z-vertex cut, pT thresholds; strict reader in `<dijetana/DijetUtils.h>`, no defaults in code) and `configs/unfolding/binning_AA.config` (iterations, response weight, prior, comb constants, JES / JER variations) |
| Installed code | `./build.sh` builds jetbase, jetbackground, rhouecalib, myana, mbskim, rhocalsel, embedana and the header package `dijetana` into `install/ana.589`; `setup.sh` has no fallback to `../install` |
| Shared headers installed | `<dijetana/{DijetUtils,dlUtility,EmcalMask,histo_opps,PlotUtils,priorReweightQA,read_binning}.h>`; the copies next to the macros are gone |
| Drivers call compiled code; macros compile | Every macro below `macros/` compiles with ACLiC against the installed headers (section 4). The data, simulation and efficiency wrappers run compiled macros; the unfolding macros run interpreted as before (see "not done") |
| cppcheck, clang-tidy | Clean with the two commands of the order on `src/{myana,mbskim,rhocalsel,embedana}`; cppcheck-clean on all macros and `src/dijetana`; clang-tidy style findings on the macros not fixed (section 4) |
| Docs | `README.md` files, `ANALYSIS_STEPS.md`, `OUTSTANDING.md`, `REPRODUCTION_TEST.md` (record before the cleanup), `MANIFEST.tsv` |

## 2. Benchmark

Tools: `scripts/benchmark.sh <label> <stage...>`, `scripts/benchmark_compare.sh <a> <b>`, `scripts/root_digest.C` (digest of every
object of a ROOT file: histogram contents and errors, tree leaves). Records: `output/benchmark/<label>/<stage>/`. Short inputs
(10 events for the Fun4All stages, one file per sample for the passes); the unfolding is the 50-90 % nominal run locally
(`unfold_local`) and all four classes on condor (`unfold_full`).

Final comparison `scripts/benchmark_compare.sh baseline final` (baseline = commit `1494530`, final = the cleaned tree of 12-15
18:26, before the second clang-tidy pass; 115 artifacts). Every histogram, tree leaf and table row is identical. The 28 rows that
are not "yes", all text or removed outputs:

| Stage | Artifacts (baseline / final) | Identical | Not identical, and why |
|---|---|---|---|
| inputs | 1 | 0 | `md5.txt` is the list of config files: the configs were reduced and renamed on purpose (section 1) |
| data_tree | 4 | 0 | 2 tree digests: only the leaf `provenance:value` (macro name without `_v5`); 2 count files: the line `label DijetTree_Data_v5` -> `DijetTree_Data`. All physics leaves identical |
| embed_tree | 4 | 2 | 2 tree digests: only `provenance:value` |
| mdc2_tree | 3 | 2 | 1 tree digest: only `provenance:value` |
| data_pass | 16 / 4 | 4 | 12 only in the baseline: the `leg`, `rho`, `rhonf` and `sub1` passes were removed (deprecated options); the 4 nominal `emf_div` artifacts identical |
| efficiency | 4 | 4 | |
| centrality | 4 | 4 | |
| matching | 23 | 23 | |
| ue_term | 33 | 30 | `ue_mb_mb_{scaled,unscaled}.txt`: header line names the macro; `vs_stored.txt` repeats these two as DIFFERENT. Values identical |
| unfold_local (50-90 %, nominal, local) | 19 | 15 | 4 toy files `uncertainties/{datastat,uncertainties}_AA_cent_3_r03_{nominal,PRIMER2_nominal}`: only the stored `TEnv` (text of the config file, 5549 -> 5781 bytes); every histogram identical |
| tables | 4 | 3 | `A1_scaled_perbin_w30.txt`: the two header lines (macro name, wording of the rules); all rows and `_mean.txt` identical |
| unfold_full (four classes, condor) | 573 | all but 19 | Final code (both passes), cluster 788835, run `cleanup_final_20261215`, record `final_full`; four jobs exit 0 (33-54 min, 440-733 MB). Differ (17): the 16 toy files `uncertainties/{datastat,uncertainties}_AA_cent_{0..3}_r03_{nominal,PRIMER2_nominal}`, only the stored `TEnv` (config text); `sys/A1_scaled_perbin_w30.txt`, only the two header lines. Not produced (2): `datastatprior_AA_cent_{0,1}_r03_nominal_it3` (decision e). Every histogram, every table row and `_mean.txt` identical. First-pass run of classes 2, 3 (788801, `cleanup_check_20261215`, record `check_c23`): same result |

Race in the first four-class run (cluster 788801, first-pass code). Classes 0 and 1 stopped after 7 s with
`cp: cannot create regular file '.../jer/jer_smear_functions.root': File exists`: the four jobs start together and call
`make_rundir.sh` on one run directory. This was a regression of the cleanup: the baseline wrapper (`comb_trend_unfold_v12.sh`,
lines 151-156 at 1494530) copied the two static inputs itself to a private name and renamed with `mv -n`; `unfold.sh` dropped that
block and `make_rundir.sh` has only `[ -e ] || cp`. Fix, in `macros/analysis/unfolding/make_rundir.sh`: copy to
`<file>.tmp_<host>_<pid>`, `mv -n`, remove the temporary, `cmp` with the source (missing or different stops the job); an existing
file is never overwritten. Test: 5 fresh run directories x 4 simultaneous local calls, 20 of 20 exit 0, files identical to the
sources, no temporaries left. Not tested: four condor jobs on different nodes. `output/unfolding/cleanup_check_20261215` and
`condor/logs/analysis/cleanup_check_20261215` are kept as the record of the race.

Run times of the final benchmark on sphnxuser02: matching 305 s, ue_term 82 s, unfold_local 551 s, tables 29 s.


## 3. Decisions taken by the worker (to be overruled if wanted)

a. The table maker is `xjSystematics.C` (the `_v4` content); earlier versions removed.
b. `run_flavor.sh` removed; the flavor macros (`split_flavor_f84.C`, `xjFlavorCompare.C`, `scripts/make_flavor_split.sh`) kept as cross checks.
c. Inclusive response macro and the Inclusive / model-prior configs removed. `dijet_pair_matching_inclusive.C` is still run by
   `condor/sim/match.sh` (its output has no reader here); kept because removing it changes the set of stored artifacts.
d. `comb_closure.{sh,job}` and its macros kept as a cross check, pointed at the nominal inputs, not rerun.
e. The prior-toy file `_it3.root` is no longer produced (it belonged to the 3 / 2 / 2 / 2 primer).
f. Run-directory layout `A1_scaled/perbin/one_update_perbin` kept, so results stay comparable path by path.
g. clang-tidy: first pass by hand, second pass with `--fix` plus hand edits (section 4); float / double promotions kept as they were.
h. Sum-E_T event weight and x_J-shape prior stay available as config values (`RESP_EVENT_WEIGHT`, `PRIOR_SPACE`); they are not defaults.
i. `configs/analysis.config` with a strict reader: a missing key stops the macro.
j. Shared headers reduced to the functions the chain uses; `using namespace std` removed from `dlUtility.h`.
k. Remaining `gSystem->Getenv` uses are path variables of `configs/paths/*.env` and options of cross checks.
l. `scripts/make_flavor_split.sh` writes by default into `$UNFOLD_SIM_BASE` (tg01), as before.
m. `COMB_EXTERNAL*` (constrained comb fit from an external file) removed from `makeUnfoldingHists.C`: no config sets it. An inactive
   branch for it remains in `crosschecks/comb_closure_plots.C`.
n. The JER smear-function file is opened by `read_binning` but not applied (`JERSMEAR: 0`); left, since removing the open changes
   what a run directory must contain.

o. `makeModelTruth_AA.C` kept although no script or README calls it after the model-prior configs were removed (it made the
   files in `output/unfolding/inputs/model_truth/`).
p. `unfoldData_noempty_AA.cxx`: the class cut `!ispp && c < lo || c >= hi` got parentheses that keep its present meaning. For
   Au+Au nothing changes; for p+p the upper edge is still applied, which looks unintended. Not changed.

Reported, not changed (they would change numbers): truth floor gates only QA fills (review finding 3), error treatment (finding 7),
veto asymmetry (finding 8); see `../../provenance/validation/full_analysis_review_20261215.md`.

## 4. Static checks

Tools: cppcheck 2.20.0 and clang-tidy (LLVM 20.1.8) of the release, the two command lines of the order; `.clang-tidy` is the
file of sPHENIX coresoftware (copied to `full-analysis/.clang-tidy`).

| Code | cppcheck | clang-tidy | Compiles |
|---|---|---|---|
| `src/{myana,mbskim,rhocalsel,embedana}` | 0 | 0 (fixed by hand, one `NOLINT`) | built with `-Wall -Werror -Wextra -Wshadow` |
| `src/dijetana` (headers) | 0 | checked only through the macros that include them | through the macros |
| 47 macros below `macros/`, `scripts/*.C` | 0 (`--check-level=exhaustive`; four inline suppressions with their reason) | survey without `--fix`: 2289 findings, see below | all 47 with ACLiC; warnings not collected |
| `src/coresoftware_cand6`, `src/RooUnfold` | not run | not run | cand6 is built by `./build.sh`; RooUnfold is not built |

clang-tidy on the macros, by kind:
- Style, not fixed (about 2000): braces around statements 689, `Form` / `fprintf` varargs 535, one declaration per line 406,
  literal suffix 70, `nullptr` 65, bool literals 61, nested conditional 38, and smaller ones. Fixing them is the mechanical
  reformat of the collaborator-style macros, which the plan excluded ("match the file").
- Variable-length arrays (87, `createResponse_exclusive_AA.cxx` and others): not changed.
- Reserved identifier (43): the `_NAME_C_` include guards, which the code standard requires.
- Compiler-level, fixed: unused variables (17 of 20), one variable set but not used, unqualified `string`, a non-literal format
  string, `R__LOAD_LIBRARY` before any ROOT include (three macros). Left: three unused `TCanvas` pointers in
  `createResponse_exclusive_AA.cxx` (creating the canvas changes the current pad).
- About 110 "no member named ..." errors of the survey come from its include order (release headers before `install/`), not from
  the code: the Fun4All macros compile and run against the installed libraries (stages `data_tree`, `embed_tree`, `mdc2_tree`).
The survey was not repeated after the fixes; the fixed macros were recompiled.

Second pass on the macros (CEO order of 18:10). Made in scratch; the worker's permission check refused the write into the
tree, so the CEO applied the patch (45 files) and edited `.clang-tidy` on Tanner's word ("Yes fix it"). Checked afterwards: tree
byte-identical to the scratch state, `clang-tidy --verify-config` without errors.
- clang-tidy on the 47 macros and the `dijetana` headers they include: 2289 findings -> 0 (run on the tree, 2026-12-15 20:15).
- Deviations from the command line of the order (Tanner's to accept): three checks disabled in `full-analysis/.clang-tidy`:
  `hicpp-vararg` (565 findings; ROOT `Form()` idiom), `bugprone-reserved-identifier` (43; the `_NAME_C_` / `_NAME_H_` guards of
  the code standard), `performance-inefficient-string-concatenation` (32; worker's choice); and the option
  `misc-non-private-member-variables-in-classes.IgnoreClassesWithAllMemberVariablesBeingPublic: true` (8). Two `NOLINT`.
- Changes: braces, one declaration per line, literal suffixes, `nullptr`, bool literals (by `--fix`); 87 variable-length arrays ->
  `std::vector`; 55 unused variables removed; 6 never-printed canvases removed from four unfolding macros; nested conditionals ->
  if chains; `printf` -> `std::cout` (12; `fprintf` tables and `sscanf` unchanged); `inline` on 37 header functions. The layout is
  what `--fix` leaves; no clang-format was run.
- cppcheck on macros and headers: 0. ACLiC: 47 of 47 compile.
- Stage benchmarks (label `final2`): every stage identical to the first-pass record `final`, apart from the run-directory path
  in the two header lines of `tables/A1_scaled_perbin_w30.txt`. So the table in section 2 holds for the second pass.
- Four classes on condor: run `cleanup_final_20261215` (all code of both passes); result in section 2.
A per-check count after the first survey other than the totals above was not kept.

## 5. RooUnfold and fakes (nothing built, nothing switched)

Orders behind this section (Tanner through the CEO, 12-15 evening): "as long as we are handling them correctly the default
doesn't need to be changed"; "If it doesn't differ from the centraly installed version then no need to change anything".

**Recommendation: no own build. The chain stays on the release library.** Reason: the three sources that do the unfolding do
not differ between the release revision and the snapshot (below).

### 5.1 Library in use and the snapshot
- **Linked:** `gSystem->Load("libRooUnfold")` resolves to
  `/cvmfs/sphenix.sdcc.bnl.gov/alma9.2-gcc-14.2.0/opt/sphenix/core/root-6.32.06/lib/libRooUnfold.so` (8440392 bytes, dated
  2026-05-16). The library carries no version string.
- **`src/RooUnfold`:** gitlab.cern.ch/RooUnfold master, commit `f9fd812c` (2025-12-11), unmodified, CMake only.
- **Release revision, from the installed headers** (public history fetched read-only into scratch): all 18 `RooUnfold*.h` /
  `.tpp` files of the release include directory are byte-identical to commit `5fe97a3^` (the parent of "bugfix to number of
  bins in createGammas", 2025-11-11) and contain the licence headers of `d189291` (2025-10-09). The release is therefore a
  revision between 2025-10-09 and 2025-11-11.
- **Difference between that revision and the snapshot** (`git diff --stat 5fe97a3^ f9fd812 -- src`): three files only,
  `RooFitUnfold.cxx`, `RooUnfoldFitHelpers.cxx`, `RooUnfoldFitHelpers.h` (the `createGammas` signature, RooFit-based unfolding,
  not used by the chain). `RooUnfoldBayes.cxx`, `RooUnfoldResponse.cxx` and `RooUnfold.cxx` have no change; their last commit
  is `d189291`.
- **Not verified:** that the binary was compiled from exactly those sources (inferred from the headers installed with it; the
  string "An additional truth bin is added to handle" of the fake branch is present in the binary), and with which flags.
- **Switches in the snapshot that touch fakes:** none. `CMakeLists.txt` has no option for them (the only define it adds is
  `-DNO_WRAPPERPDF`); the preprocessor switches in the three sources are `NOROOFIT`, `NOTUNFOLD`, `OLDERRS`, `OLDERRS2`,
  `OLDMULT`, `HAVE_RooUnfoldFoldingFunction` and ROOT version tests. Fake handling is only the constructor argument
  `handleFakes` of `RooUnfoldBayes` (default false) or the setter `HandleFakes()`.
- **If an own build is wanted after all:** CMake build of the unmodified snapshot into `$INSTALLDIR` from `build.sh`
  (`cmake -S src/RooUnfold -B build/roounfold -DCMAKE_INSTALL_PREFIX=$INSTALLDIR -DCMAKE_CXX_FLAGS=-O2`, then
  `make -C build/roounfold -j4 install`), `$INSTALLDIR/lib` before the release in `LD_LIBRARY_PATH` and `$INSTALLDIR/include`
  in `ROOT_INCLUDE_PATH` (setup.sh does both for the other packages), check with `gSystem->Which` which file is loaded, then
  `scripts/benchmark.sh <label> unfold_local tables` and the four-class run against the baseline record.

### 5.2 Every unfolding object in `full-analysis/` (grep over `macros/`, `plotting/`, `scripts/`, `src/dijetana`)
Only `RooUnfoldBayes` is constructed; no other RooUnfold algorithm, no `RooUnfold::New`. Arguments are
`( response, measured, iterations, smoothit, handleFakes )`. Line numbers of the tree as of this report.

| Macro | Line | Call | handleFakes |
|---|---|---|---|
| `unfoldData_noempty_AA.cxx` | 594 | `RooUnfoldBayes unfold( rooResponse, h_flat_data_skim, iter + 1, false, true )` | true, explicit |
| `unfoldDataUncertainties_noempty_AA.cxx` | 318 | `RooUnfoldBayes unfold( &rooResponse, h_flat_data_skim, iter + 1, false, true )` | true, explicit |
| `unfoldDataStat_noempty_AA.cxx` | 329 | `RooUnfoldBayes unfold( &rooResponse, h_flat_data_toy, iter + 1, false, true )` | true, explicit |
| `unfoldDataStatPrior_AA.C` | 97 | `RooUnfoldBayes bay( &resp, data, nit, false, true )` | true, explicit |
| `createResponse_exclusive_AA.cxx` (closure) | 1684 | `RooUnfoldBayes unfold( &rooResponsehist, h_flat_reco_to_unfold_skim, iter + 1, false, true )` | true, explicit |

**No construction relies on the default.** `HandleFakes()` is never called.

### 5.3 Where the fakes come from in the response
| Response object | Built from | Fakes |
|---|---|---|
| `createResponse_exclusive_AA.cxx:1636` `rooResponsehist`, written as `response_noempty`; read by `unfoldData_noempty_AA.cxx:299` | three histograms (`h_flat_reco_skim`, `h_flat_truth_skim`, `h_flat_response_skim`) | computed by RooUnfold as measured minus the reco projection of the matrix (`subtractProjectX`). `h_flat_reco_skim` is the skim of `h_flat_reco_to_response_pt1pt2`, which gets the fake pairs (lines 1347-1348, in the same `use_for_response` block as the `Fake()` calls) and the matched pairs (1393-1394); the matrix gets only the matched pairs, so the difference is the fake pairs |
| `unfoldDataUncertainties_noempty_AA.cxx:315`, `unfoldDataStat_noempty_AA.cxx:326` | `h_flat_reco_skim`, `h_flat_truth_skim` and a clone of the matrix | same derivation |
| `unfoldDataStatPrior_AA.C:96` | reweighted matrix plus reweighted fake histogram added to the reco side | same derivation |
| `createResponse_exclusive_AA.cxx:651` `rooResponse` | `Fill()` 1399-1400, `Miss()` 1322-1323, `Fake()` 1353-1354, both orderings of (pT1, pT2) | **never written and never used** |

Findings for Tanner (behaviour left as it is):
1. The object that is filled with `Fake()` and `Miss()` (line 651) is dead code: it is not written to the file and no
   unfolding reads it. The fakes of the result come from the histogram difference above. The two are the same numbers as long as `h_flat_reco_to_response_pt1pt2` and the `Fake()` fills stay in the same block, which they do now (read from the code, not compared numerically). Removing the dead object would not
   change a number; it was not removed because the order asks that the responses "are filled with `Fake()` where they should be".
2. In the toys of `unfoldDataUncertainties_noempty_AA.cxx` the matrix is fluctuated bin by bin while the reco histogram is
   fixed. Since fakes = measured minus projection, each toy's fluctuation of a reco row goes with opposite sign into its fake
   content (which can become negative; RooUnfold does not clamp it). Not a cleanup item; reported.
3. `ApplyToTruth()` (the refold of the closure in `createResponse_exclusive_AA.cxx:1656, 1701`) multiplies by the response
   matrix only; it does not add the fakes back. A refold from it is below the measured spectrum by the fake content. Whether
   the refold comparisons of the working area add the fakes was not looked at (outside `full-analysis/`).
4. `HasFakes()`, `Vfakes()`, `Hfakes()`, `FakeEntries()` are not called by any macro.

## 6. Not done, and not verified

Not done:
- `dijetana/DijetPairing.h` and `dijetana/AnaCuts.h`: the exclusive and inclusive pair-matching macros and the helper lambdas of
  the pre-processing macros still hold the same code by copy.
- The unfolding macros compile but are run interpreted by `run_one_update.sh` and `unfold.sh`, as before.
- No systematic search for unused histograms or loops beyond the findings of cppcheck and clang-tidy; no memory-leak tool was
  run (the macros leave ROOT objects to the end of the process, as before).
- `src/coresoftware_cand6` was not linted or restyled; `src/RooUnfold` was not touched (section 5).
- `makeModelTruth_AA.C` and `dijet_pair_matching_inclusive.C` have no reader in the nominal chain and are still here (decisions c, o).

Not verified:
- `condor/data/perrun.sh`, `condor/data/merge.sh`, `condor/analysis/comb_closure.sh`, `condor/sim/match.sh` and the tree-making
  wrappers were not run end to end after the renames; their macros were run by the benchmark with the same arguments.
- The calibration productions (`macros/calibrations`) and full campaigns were not rerun.
- ACLiC warnings were not collected; the cross-check macros were compiled, not run.
