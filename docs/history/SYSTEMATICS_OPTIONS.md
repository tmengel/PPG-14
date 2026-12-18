# Systematic sources: switches, variations and open rules

Written 2026-12-16 (cleanup worker, order of 12-16 with Addendum 1 E). Every source of the list of 12-16 has a switch
`SYS_<SOURCE>: 0 | 1` in `configs/analysis.config`. The switch is read by `condor/analysis/unfold.sh` (which variations
are run) and by `macros/analysis/unfolding/xjSystematics.C` (which terms enter the total). A source that is on while
its outputs are missing stops `xjSystematics.C` with an error. `SYS_RUN_AS_CROSSCHECK` lists sources whose variations
are run without entering the total (default `COMB_NC,COMB_FLAT_PERIPHERAL`: what the stored result ran).

How the cross checks are run:

| Source | How |
|---|---|
| `COMB_NC`, `COMB_FLAT_PERIPHERAL`, `INSITU`, `INCLUSIVE` | listed in `SYS_RUN_AS_CROSSCHECK`: variations of the normal `unfold.sh` run (`INCLUSIVE` in `<run base>/A1_scaled/perbin/inclusive_perbin`) |
| `BUNCH` | `BUNCH_SEL=main` and `BUNCH_SEL=sat` of `unfold.sh`, each with its own `TREND_BASE` and trend file |
| `FLAVOR` | `XCHECK=flavor` of `unfold.sh` with its own `TREND_BASE`: nominal chain on the nine tagged samples of `UNFOLD_FLAVOR_SIM_BASE`, then `QQ`, `QGGG`, `MIX38` (`FLAVOR_MIX_QQ_FRACTION`); comparison `crosschecks/xjFlavorCompare.C` |
| `ITERATIONS`, `RESPONSE_NONCLOSURE`, `PROJECTION` | macros on a finished run directory (table below); nothing in `unfold.sh` |

The stored tables (`output/unfolding/cleanup_final_20261215`, mode `DIJET_MODE=stored`) are the result with the
defaults of the first table and the in-situ constant 0.935 and flat JER 6.0 %.

## Sources with a decided rule (in `xjSystematics.C`)

| Switch | Default | Variations (names in the run directory) | Rule |
|---|---|---|---|
| `SYS_JES` | 1 | `posJES`, `negJES`: reco jet pT of the response x (1 +- 0.026) | per-side envelope |
| `SYS_JER` | 1 | `posJER`, `negJER`: response sets `jerUp` / `jerDn` (stored: 6.0 +- 2.4 points; file mode: `sysup` / `sysdown` histograms) | per-side envelope |
| `SYS_PRIOR` | 1 | `PRIOR`: prior reweighting at `PRIOR_SYS_FRACTION` (0.5) | symmetric, absolute difference |
| `SYS_COMB_LEVEL` | 1 | `COMBLVLUp`, `COMBLVLDown` | half sum of the absolute differences |
| `SYS_COMB_V22` | 1 | `COMBFIT2Up`, `COMBFIT2Dn` | half sum |
| `SYS_COMB_V33` | 1 | `COMBFIT3Up`, `COMBFIT3Dn` | half sum |
| `SYS_COMB_SHAPE` | 1 | `COMBNSB`, `COMBNR20`, `COMBNR04` | largest absolute difference |
| `SYS_COMB_NC` | 0 | `COMBPT2Up`, `COMBPT2Dn` (run directory `ncdir`) | half sum; on = added in quadrature to the total, off = shown in its column only (today's tables) |
| `SYS_COMB_FLAT_PERIPHERAL` | 0 | `COMBFLAT3` (50-90 % only) | none: labelled variation; on is refused by `xjSystematics.C` until a rule exists |
| `SYS_INSITU` | 0 | `posINSITU`, `negINSITU`: reco jet pT of the response x (1 +- g(pT) / 100), g = `gJES_err_up_R03` / `gJES_err_down_R03` of `INSITU_FILE` at the jet pT (clamped to the range of the graphs, 10.5-91 GeV) | per-side envelope; added in quadrature, per side and per bin (and for <x_J>), **to the JES up / down entry** (one JES column and curve) |

The four combinatoric terms are combined in quadrature.

**One JES entry (Tanner, 2026-12-16):** "if the in-situ (or the gg/gq vs qq parton fractions) systematics are enabled, they need
to be added in quadrature to the existing JES up and down uncertainties. Not there own curve." In `xjSystematics.C` the JES up
and JES down entries are sqrt( scale^2 + in-situ^2 + flavor^2 ) per side, per bin and for <x_J>, each term from its own
re-unfolding; tables, total and `h_rel_jes_{up,dn}` hold the combined entry, and the first line of the table says which
components it contains. With a component on, the components are printed per class in the table file and written as
`h_rel_jes{scale,insitu,flavor}_{up,dn}_cent<c>` (checks only; no plot draws them). Both switches off (default): output
identical to the stored tables (benchmark `a6_stored` against `final`, 12-16).

**Flavor in the JES entry: assignment to the sides (not decided; key `SYS_FLAVOR_RULE: none`).** The flavor run gives two
results, QQ and QGGG, against the nominal of that run (nine tagged samples); the shifts are d_qq and d_gg, relative per bin and
absolute for <x_J>. There is no up / down. Coded options, none chosen; `SYS_FLAVOR: 1` with `none` is refused:

| `SYS_FLAVOR_RULE` | up | down | Remark |
|---|---|---|---|
| `signed` | max( 0, d_qq, d_gg ) | max( 0, -d_qq, -d_gg ) | same rule as the scale term; sides follow the sign of the pure-sample shifts |
| `symmetric` | max( abs d_qq, abs d_gg ) | same | larger pure-sample shift on both sides |
| `half` | abs( d_qq - d_gg ) / 2 | same | half the span between the pure samples |

Not coded: a shift for a varied qq fraction (`MIXnn` against the nominal mix), which needs the range of the fraction. All
three coded rules use the pure samples, i.e. the extreme case. Size on <x_J> from the working-area run
`flavor_lead26_20261215` with the stored result (scratch test 12-16, flavor up / down): signed +0.031 -0.033 / +0.000 -0.005 /
+0.025 -0.018 / +0.018 -0.010; symmetric 0.033 / 0.005 / 0.025 / 0.018; half 0.032 / 0.001 / 0.021 / 0.014. The flavor run
directory is the seventh argument of `xjSystematics.C` (`FLAVOR_DIR` of `plotting/make_results.sh`). Open point of `SYS_INSITU` (Tanner): the flat 2.6 % of `SYS_JES`
and the in-situ uncertainty of the file (2.0-3.3 %) may count the same uncertainty twice; they are separate switches and
are not merged. Assumption of the in-situ variation to confirm: "up" raises the reco jet pT of the simulation by the up
graph, "down" lowers it by the down graph (the same convention as `posJES` / `negJES`).

## Sources without a decided rule (cross checks; the switch runs the variation, `xjSystematics.C` refuses on = 1 in the total)

For these, `SYS_<SOURCE>: 1` is accepted by `unfold.sh` only through `SYS_RUN_AS_CROSSCHECK`; a rule has to be chosen
by Tanner before the term can enter the total. The options listed are possibilities, none is chosen.

| Switch | Variation as coded | Inputs | Exist? | Options for difference -> uncertainty |
|---|---|---|---|---|
| `SYS_BUNCH` | `BUNCH_SEL=main` and `sat` of `unfold.sh`: data of the main bunch or of the +-5 ns bunches, each with its own combinatoric trend file and data stage | unfolding input with the bunch flag (nominal file); a trend file per selection (`macros/analysis/combinatoric/run_trend.sh` with the selection) | data yes; trend files of the working area `output/unfolding/comb_trend2_cnn_bunch_20261215` (not copied) | (a) none, cross check (decision of 12-15: no bunch systematic); (b) half of main - sat; (c) main - sat only where it exceeds its statistical error (needs the random-split test, not done) |
| `SYS_INCLUSIVE` | `INCLUSIVE`: response from the inclusive pair trees (`createResponse_inclusive_AA.cxx`, own primer chain), data side nominal | `<set>/inclusive/<sample>_scaled.root` of `dijet_pair_matching_inclusive.C` | yes, 10 samples in `nom_emf_rhonf/inclusive` (and `jerUp`, `jerDn`) | (a) cross check only; (b) full difference, symmetric; (c) half difference |
| `SYS_FLAVOR` | `QQ` (FLAVOR 1), `QGGG` (FLAVOR 2), `MIXnn` (FLAVOR 3 with `FLAVOR_QQ_FRAC`): response from the flavor-split pair trees, reference = nominal with the nine tagged samples only | `<sample>_scaled_{qq,qg_gg}.root` of `crosschecks/split_flavor_f84.C` | yes on tg01: `flavor_lead26_20261215/A1_scaled/response_sets` (nine tagged samples; jet5, jet10n, jet15n have no tag) | not a term of its own: when on it enters the JES entry (section "One JES entry"); assignment to the sides = `SYS_FLAVOR_RULE`, not decided |
| `SYS_ITERATIONS` | none to run: the nominal result file holds iterations 1-10 (`h_flat_unfold_pt1pt2_<i>`); with the prior chain the consistent variation is primer = final = N +- 1 (a re-run of the chain per N) | nominal run; for primer = final a run per N | nominal yes; N = 3, 4 of the working area `output/unfolding/iterscan_npnf_lead26_20261215` (not copied) | (a) none (the scan chose N); (b) N - 1 and N + 1 at fixed primer, per-side; (c) primer = final N +- 1, per-side (0-10 %: no plateau, 0.59 -> 0.71 for 1-6) |
| `SYS_RESPONSE_NONCLOSURE` | refold: unfolded result folded with the response against the measured reco distribution, per reco leading bin; closure: `createResponse_exclusive_AA.cxx` with `full_or_half` 1 / 2 | nominal run directory (response matrices and unfolded histograms) | yes; macro `crosschecks/refold_lead.C` | (a) none, stated as open (0-30 % does not close); (b) refold / measured - 1 propagated as a reweighting of the response reco side and re-unfolded; (c) half-closure non-closure per x_J bin, symmetric |
| `SYS_PROJECTION` | truth x_J filled directly against the projection of the binned (pT1, pT2) truth (`h_truth_xj` vs `h_xj_truth` of the response file) | nominal run directory | yes; macro `crosschecks/xj_projection.C` | (a) cross check only; (b) apply projected / direct as a correction and take a fraction of it as uncertainty; (c) full difference, symmetric (+0.017 on <x_J>) |
| JES additional gg / qq term | not coded as a JES term; the flavor dependence is `SYS_FLAVOR` (response) | as `SYS_FLAVOR` | as `SYS_FLAVOR` | a JES response difference between quark and gluon jets would need the jet-level flavor response (not in the chain) |

## Not verified
- `posINSITU` / `negINSITU`: run once by hand for 50-90 % in scratch (12-16, on the nominal run of the benchmark, macros
  called as `unfold.sh` calls them; not kept). Both ran; change of the unfolded (pT1, pT2) yield at 2 iterations,
  sum |diff| / sum: 0.149 (pos), 0.166 (neg), against 0.195 for `posJES` (2.6 %; the same number as the stored `posJES`).
  No <x_J> table was made and the other classes were not run.
- The gating of the variations in `unfold.sh` by the `SYS_*` keys was checked by syntax and by listing what the default
  keys select (today's list); the wrapper was run end to end only with `NOMINAL_ONLY=1` (benchmark, stored mode:
  identical). The mode `XCHECK=flavor` and the inclusive chain were not run.
- `createResponse_inclusive_AA.cxx` is the working-area macro with the environment switches moved to the configuration;
  it was loaded by ROOT without error and not run.
- The bunch, flavor, iteration, refold and projection outputs named above are those of lead 26 in the working area;
  none was reproduced from `full-analysis/`.
