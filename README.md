# PPG-14: dijet momentum balance x_J in Au+Au at 200 GeV (sPHENIX Run 2024)

Code, job files, configurations, file lists and small inputs of the PPG14 result: x_J = pT,2 / pT,1 of anti-kT R = 0.3 calorimeter
dijets in 0-10, 10-30, 30-50 and 50-90 % Au+Au, unfolded to the truth-jet level, and the p+p reference in the same binning.
Private repository; sPHENIX internal. The large files (trees, response sets, unfolding runs) are on tg01. `docs/STORE.md` introduces
each store once and gives the variable names (`S`, `N`, `DSTAGE`, `RESP`, `STORE`, `PPMBD`, ...) that the other documents use.

| Document | Content |
|---|---|
| `docs/STORE.md` | the stores on tg01: what each directory holds and which job made it |
| `docs/INPUTS.md` | every input of the chain: stores, environment variables, small inputs kept in `output/` |
| `docs/REPRODUCTION.md` | what was rerun from this repository and how it compares with the published result |
| `docs/FIGURES.md` | which macro makes which figure of the note and the paper |

## Result

`<x_J>` over 0.28 < x_J < 1, truth leading jet 30-43.2 GeV, sub-leading jet above 10.1 GeV, +- stat +- sys:

| 0-10 % | 10-30 % | 30-50 % | 50-90 % | p+p |
|---|---|---|---|---|
| 0.5732 +- 0.0135 +- 0.0536 | 0.6713 +- 0.0098 +- 0.0454 | 0.7226 +- 0.0104 +- 0.0105 | 0.7476 +- 0.0145 +- 0.0108 | 0.7737 +- 0.0013 +0.0078 -0.0090 |

Parts of the Au+Au systematic uncertainty on `<x_J>` (added in quadrature per x_J bin):

| Class | JES | JER | comb | unfolding | binning method | efficiency |
|---|---|---|---|---|---|---|
| 0-10 % | 0.0228 | 0.0073 | 0.0219 | 0.0411 | 0.0020 | 0.0115 |
| 10-30 % | 0.0166 | 0.0134 | 0.0155 | 0.0363 | 0.0020 | 0.0063 |
| 30-50 % | 0.0076 | 0.0044 | 0.0036 | 0.0037 | 0.0020 | 0.0005 |
| 50-90 % | 0.0068 | 0.0049 | 0.0010 | 0.0064 | 0.0021 | 0 |

`<x_J>`(Au+Au) - `<x_J>`(p+p): -0.2004 / -0.1024 / -0.0510 / -0.0261, with JES and JER correlated between the two systems. The p+p
value includes the MBD efficiency of the triggered dijets (shift -0.0011 +- 0.0004).

Known limit of the central classes (cross checks, not in the uncertainty): the refolded result does not describe the reconstructed
data in 0-10 % and 10-30 % (chi2 / ndf 2508 / 41 and 665 / 43 with the data errors; 64 / 37 and 25 / 33 in 30-50 % and 50-90 %), and
in 0-10 % the result at two iterations depends strongly on the prior.

## What the chain does

| Item | Choice | Where it is set |
|---|---|---|
| Data | 127 runs; nine late runs with the centrality table of a neighboring run; main and +-5 ns bunches; MBD TDC-flag veto | `lists/data/aajes_chunks_v1/`, `configs/paths/data.env` |
| Jets | anti-kT R = 0.3, release ana.589, CDB calo004 (MDC2 for simulation), EM-fraction-dependent JES | `setup.sh`, `macros/fun4all` |
| Data jet pT | c(class, pT0, f_EM) x pT0, pT0 = calibrated pT / 0.9311 (in-situ factor; divided, never multiplied) | `macros/preprocessing/data/data_tree_v2.C`, `condor/data/aajes_chunk_v1.sh` |
| Residual Au+Au JES c | from the response maps of the unscaled-tower simulation; the same c on the reco pT of the simulation | `macros/calibrations/aa_residual_jes/`, `output/calibrations/aa_residual_jes/` |
| Resolution | per-jet JER (`JERSmear_dlis_2026-12-09.root`) and a UE term that depends on the HIJING-only sum E_T of the event | `macros/preprocessing/matching/sim_match_calib_v2.C`, `condor/sim/match_aajes_v1.sh` |
| Response | PYTHIA8 + HIJING embedding and MDC2 jet10 / 20 / 30 with unscaled HIJING towers, matched pairs; event weight = class cut x z-vertex x sum E_T, reweighted to the signal-like dijets of the data | `configs/paths/analysis.env`, `output/calibrations/response_weights/` |
| Combinatoric subtraction | flow-modulated background; level from the sideband 0.8-2.5, v22 and v33 from linear trends in pT,2 refit on the final data | `configs/unfolding_final_v2/{binning_AA.config,trendcov_aajes127.txt}`, `macros/analysis/unfolding/makeUnfoldingHists_v3.C` |
| Sub-leading jet efficiency | per pair, in 1 GeV bins, from the same data | `EFF_PER_PAIR` in `configs/unfolding_final_v2/binning_AA.config` |
| Unfolding | 2D Bayes in (pT,1, pT,2), per-bin prior updated once, 2 iterations in every class, reco underflow 25-30 GeV, truth floor 8.4 GeV | `condor/analysis/final_v2_chain_v7.sh`, `configs/unfolding_final_v2/binning_AA.config` |
| Binning correction | per x_J bin, mean of three finer unfoldings (truth grid x2, truth grid x3, direct x_J cells) over the projection of the (pT1, pT2) grid; one correction per result | `condor/analysis/proj_correction_v3.job`, `macros/analysis/systematics/sys_binning_correction.C` |
| Statistical uncertainty | toys that include the binning correction: 200 data toys with the prior re-derived in every toy, 100 response toys per method; Au+Au and p+p alike | `condor/analysis/proj_correction_stat_v3.job` (Au+Au), `condor/analysis/pp_stat_prior_per_toy.job` (p+p) |
| Systematics | per x_J bin, larger of up / down, in quadrature: JES (+-2.6 % (+) residual correction set to unity below 25 GeV) (+) JER (+) comb (level, v22, v33, sideband range (+) non-closure on PYTHIA jets embedded into minimum-bias data, matched jets at 1.37 and other jets at 1.55 times the raw pT) (+) unfolding = max(prior update, closure on a truth reweighted to the data, iterations +-1) (+) spread of the three binning methods (+) sub-leading efficiency (efficiency correction divided by kappa = true / Poisson efficiency, measured on the embedded-data sample). Every variation is the full chain with its own prior update | `macros/analysis/systematics/`, `configs/unfolding_final_v2/`, `configs/unfolding_ncorr_v1/` |
| p+p reference | p+p trees through the same unfolding code and binning; data pT / 0.9311; JER and JES +-2.6 % variations; MBD efficiency | `condor/analysis/pp_unfold_v2.job`, `macros/analysis/pp/`, `condor/analysis/pp_mbd_eff.job` |

## Layout

| Path | Content |
|---|---|
| `setup.sh`, `build.sh` | environment (ana.589, calo004, `install/ana.589`, `configs/paths/*.env`); build of the local packages |
| `src/` | local packages: jet / background code of the release with this analysis' changes, tree makers, `dijetana` (headers shared by the macros) |
| `macros/` | Fun4All macros (how the trees were made), calibrations, pre-processing (data, matching), analysis (unfolding, systematics, p+p, figures, cross checks) |
| `condor/` | one job file and one wrapper per step |
| `configs/` | `paths/*.env` (every path), `unfolding_final_v2/` (nominal and variations), `unfolding_ncorr_v1/` (comb non-closure and efficiency variations), `unfolding_pp_lead26_v1/` (p+p) |
| `lists/` | chunk lists of the data, sample lists of the simulation |
| `output/` | small inputs kept with the code (payloads, residual JES, JER, UE term, response-weight target, model curves, inputs of the systematics, earlier results for comparison) |
| `plotting/` | result and paper figure scripts |
| `scripts/` | `compare_root.sh` (object by object), `compare_results.sh` (a result directory against the published one) |

## How to rerun

On an SDCC sPHENIX node. No step writes into an existing directory; a remake goes to a new directory on tg01.

```
gh repo clone tmengel/PPG-14 && cd PPG-14
export FINAL_STORE=<new directory on tg01>     # always set it; the default of configs/paths/store.env is reserved
source setup.sh                                # release, CDB tag, paths; prints the configuration
./build.sh                                     # once: local packages into install/ana.589 (about 10 min)
mkdir -p condor/logs/{data,sim,analysis}
```

**Stage 1: data pass and response trees**, from the analysis trees in `N/_final_inputs`, into `$FINAL_STORE` (the stored products
are `DSTAGE` and `RESP`):

| Step | Command (after `source setup.sh`) | Jobs, time, memory | Output |
|---|---|---|---|
| Data pass | `cd condor/data && condor_submit aajes_chunk_v1.job` | 358, about 12 min, 1 GB | `$FINAL_STORE/data/{unfold_input,dijetnt}` |
| Merge, efficiency | `condor_submit aajes_merge_v1.job` (after the data pass) | 1, about 30 min, 2 GB | `$FINAL_STORE/data/unfold_input_rhonf_emf_div.root`, `efficiency/` |
| Data pass, residual JES at unity below 25 GeV | `condor_submit aajes_chunk_v2.job`, then `aajes_merge_v2.job` | 358 + 2 | input of the JES part below 25 GeV |
| Response trees | `cd condor/sim && condor_submit match_aajes_v1.job` | 24, 600 MB, 30 GB disk | `$FINAL_STORE/response_sets/{nom,jerUp,jerDn}_emf_rhonf` |
| p+p | `cd condor/analysis && condor_submit pp_unfold_v2.job` | 1, 4 cores, about 45 min, 2 GB | `$FINAL_STORE/pp` |

**Stage 2: unfolding runs**, into a new store with the layout of `STORE` (`docs/STORE.md` lists the job behind each of its
directories): nominal and variations `condor/analysis/final_v2_chain_v1.job`; the three finer unfoldings of the binning correction and
their toys `proj_correction_v3.job`, `proj_correction_stat_v3.job`; iteration scans `macros/analysis/crosschecks/iterscan_npnf_run_all_v2.sh`;
reweighted-truth closure `closure_reweighted_run_v1.sh`; residual JES at unity below 25 GeV `b11_unfold_v1.job`; run without the
efficiency correction `final_v2_noeff_v1.job`; toys on the variations `var_shift_stat_v1.job`; comb non-closure and efficiency variations
`final_v2_ncorr_v{4,5,6,7}.job` with the configs of `configs/unfolding_ncorr_v1/`. Those configs are written by
`macros/analysis/systematics/make_variation_configs.py` from the embedded-data tables in `output/systematics/inputs/embedded_data/`
(fills `condor/sim/overlay_{closure,eff}_fill_v2.job`). p+p MBD efficiency: `condor/analysis/pp_mbd_eff.job`. p+p statistical
uncertainty with the prior re-derived in every data toy: `condor/analysis/pp_stat_prior_per_toy.job` (store `PPSTAT`).

**Stage 3: tables and figures** from the stored runs, interactive, about 5 minutes:

```
macros/analysis/make_final_results.sh <new directory>                 # STORE=, PPMBD= select another store
scripts/compare_results.sh <new directory> <published result directory>
```

The driver reads only the stores and files of this repository. From the stored runs it reproduces the published result exactly:
48 files the same (every table and ROOT object; every figure pixel-identical), 0 different; 7 published files are records that the
driver does not make (`docs/REPRODUCTION.md`).

One job by hand, as a test (each wrapper's header gives its arguments): `condor/data/aajes_chunk_v1.sh`,
`condor/sim/match_aajes_v1.sh` (`MATCH_MAXFILES=2`), `condor/analysis/final_v2_chain_v7.sh <class> nominal`,
`PP_MAXEV=20000 PP_STORE=<scratch> PP_OUT=<scratch> condor/analysis/pp_unfold.sh nominal`.

## Rules

- Never write into an existing directory of a store; a remake is a new directory.
- The in-situ factor divides the calibrated pT of data only. No option multiplies by it.
- Condor: `Log` in `/tmp`; create `condor/logs/<step>` before submitting; inputs are staged to the scratch directory of the job.
- No plot from here carries "Preliminary"; the label is `sPHENIX Internal`.
