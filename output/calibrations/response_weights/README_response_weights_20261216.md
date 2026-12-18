# response_weights_20261216 (desk work-sphnxuser03)

UE terms and in-response event weights for A1_scaled and A2w_unscaled (Tanner 12-16: "get me the UE terms and in response event weighting
files for both cases"). Agreed scheme (12-16):

- class cut on the simulation's centrality (the measurement class is an MBD selection);
- z-vertex weight as now;
- inside the class one weight, in sum E_T (the variable that sets the UE under the jets), to the **signal-like dijets** of the data (window minus
  flow, kappa = 1), not to every event with a leading jet (the chain's present target, dominated by combinatoric pairs) and not to minimum bias;
- UE term as a function of sum E_T (random-cone width difference at FIXED sum E_T, min-bias data vs min-bias HIJING, lead 24); the dijet
  population enters only through the weight. This replaces the class terms, whose size came from the within-class population mismatch.

## Data targets: `data_targets_signal_v1.root` (`../local_tests/l21_response_targets_v1.C`, log `data_targets_signal_v1.txt`)

Data `candidate_v002_127cnn/data/unfold_input_rhonf_emf_div.root`; pairs: reco leading 25.01-74.5 GeV, sub-leading >= 8.40 GeV, data jet selection;
signal-like weight +1 (dphi > 7pi/8), -r (0.8-2.5 rad), r from v2 / v3 fitted per 5 % bin and pT2 bin on the |deta| > 0.8 pairs (class trend
where a cell has fewer than 50 pairs: 193 of 252 cells, mostly pT2 > 20 GeV and 30-90 %). Histograms on the chain's axes:

| histogram | content | use |
|---|---|---|
| `h_sumeT_signal_c<c>` | event sum E_T of signal-like dijets (jets included), 200 bins 0-2000 GeV | target for pair trees whose `sumeT` includes the jet deposit: **A1_scaled** (sim_match_calib_v3), v7 trees |
| `h_sumeTue_signal_c<c>` | sum E_T minus the raw E_T (unsubtracted E / cosh eta) of the two leading jets | target for pair trees with a HIJING-only `sumeT`: **A2w_unscaled** (sim_match_calib_v10 friend) |
| `h_centrality_signal_c<c>`, alias `h_cent_signal_c<c>` | centrality of signal-like dijets, 20 bins of 5 % (negative bins set to 0 in the alias) | check of the sum-E_T weight; or a centrality target (CENT_SIGNAL_FILE) |
| `*_chain_c<c>` | the chain's present target (every event with a leading jet >= 25.01 GeV and >= 2 jets) | comparison |

| class | 5 % fractions, signal / chain | mean sum E_T signal / chain [GeV] | jets removed [GeV] |
|---|---|---|---|
| 0-10 % | 0.50 0.50 / 0.55 0.45 | 1184 / 1280 | 1107 / 1200 |
| 10-30 % | 0.43 0.29 0.18 0.10 / 0.53 0.28 0.13 0.06 | 815 / 877 | 754 / 815 |
| 30-50 % | 0.41 0.26 0.19 0.13 / 0.60 0.25 0.10 0.05 | 387 / 432 | 343 / 390 |
| 50-90 % | as chain within 0.05 | 146 / 152 | 110 / 117 |

Simulation, same variables (jet30e, 0-10 %, Fill rows): A1_scaled `sumeT` 1152 GeV (total), A2w_unscaled `sumeT` 1086 GeV (HIJING-only E'_T).

## How the chain uses them (desk copy `../fa_copy`, hooks added 12-16)

- data stage (`makeUnfoldingHists.C`): `SUMET_SIGNAL_FILE=<this dir>/data_targets_signal_v1.root`, `SUMET_SIGNAL_HIST=h_sumeT_signal_c%d` (A1) or
  `h_sumeTue_signal_c%d` (A2w): the written data `h_sumeT` becomes the target; `getCentralityReweighting.C` then forms
  `h_sumeT_reweight` = target / simulation (simulation = the first pass's Fill rows of the class), as it does now for the centrality.
- response (`createResponse_exclusive_AA.cxx`): `DESK_RESP_WEIGHT=classsumet` = class cut, z-vertex x sum-E_T weight, no centrality weight.
  For A2w also drop the min-bias PPG22 weight (`DESK_PPG22_WEIGHT_FILE` unset): the dijet-target sum-E_T weight replaces it.
- the centrality target alias (`CENT_SIGNAL_FILE`) is for the check (or a centrality-only variant), not to be combined with the sum-E_T weight.

## UE terms

| response | term | files | matching |
|---|---|---|---|
| **A1_scaled** | **0 at every sum E_T**: the scaled HIJING cones are WIDER than data everywhere (d = -0.30 GeV^2 at 250 GeV ... -1.90 at 2000 GeV); applied (clamped) term 0, i.e. flat JER 6.0 % only | `A1_scaled/ueterm/ueterm_{emb,mdc2}_nom.txt` (class format, all 0, for cand_match_v10.sh / sim_match_calib_v3.C); signed and applied sum-E_T tables alongside | as now with these ueterm files |
| **A2w_unscaled** | **sum-E_T dependent**, s(x) = 0 up to 200 GeV, 0.16 at 250, 0.53 at 500, 0.98 at 1000, 1.35 at 1500, 1.70 GeV at 2000 GeV (x = HIJING-only E'_T = 0.99 cemc + 1.29 ihcal + 1.34 ohcal) | `A2w_unscaled/ueterm/ue_mb_mb_unscaled_uesumet_core_applied.txt` (+ signed) | see below |

The old class terms for comparison: A1_scaled 0 / 0.923 / 0.558 / 0 GeV, A2 0.844 / 0.780 / 0.281 / 0 GeV.

A2w matching with a sum-E_T term: the existing macro is `macros/preprocessing/matching/sim_match_calib_v7.C` (unscaled towers, the per-jet
sigma^2 = (c pT)^2 + d(x) kcal^2 at the event's x; its x is an approximation, E' - k_sub truth_et, and its header quotes the 12-10 layer scales
1.00 / 1.29 / 1.32, not the 0.99 / 1.29 / 1.34 the tables use). The A2w pair trees already carry the exact HIJING-only E'_T from the
sim_match_calib_v10 friend; the clean version is v10 with the table looked up at that value: `macros/sim_match_calib_v11desk.C` (12-16),
last argument = the applied table, class terms ignored; e.g. ("files.list","matched.root","rhonf","emf",-1,0.060,1,0,0,0,0,"hij.list",
"sumeT_hij_dat",1,"A2w_unscaled/ueterm/ue_mb_mb_unscaled_uesumet_core_applied.txt"). Tested on two Jet20 files against v10 with the A2 class
terms: same 9049 events; leading-jet pT difference mean <= 0.07 GeV, rms 0.3 GeV; s at the mean E'_T 1.06 / 0.61 / 0.12 GeV (0-10 / 10-30 / 30-50 %).

## Not done / caveats

- No response has been rebuilt with these yet; the weight itself (target / simulation) is formed by the chain's first pass.
- A1_scaled: the scaled simulation is wider than data at fixed sum E_T and smearing cannot narrow it; with the signed table (sim_match_calib_v6)
  the per-jet sigma^2 = (0.06 pT)^2 + d goes negative for jets below about 25 GeV in central events (kcal about 1.3) and is clamped to 0. Treat the excess width as a
  systematic of A1_scaled.
- The signal-like targets use kappa = 1; the route-A centrality file (`../routeA_inputs/cent_signal_nom_v2.root`) includes kappa.
- 50-90 %: 964 signal-like pairs: the target is statistics-limited.
