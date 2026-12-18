# ue_term: underlying-event resolution term of the simulation, per response scheme

Width [GeV] of the Gaussian added to the calibrated pT of every simulated reco jet (times the JES factor of the jet):
the fluctuations of the underlying event that the embedding sample lacks with respect to data. From min-bias random
cones (R = 0.3, `rhonf`), sigma_data^2 - sigma_sim^2, core width, negative values set to 0 (Tanner, 2026-12-13).

| Directory | Scheme | Simulation towers | Sum E_T of mode `sumet` |
|---|---|---|---|
| `A1_scaled/` | **nominal** response `A1_scaled` | scaled | reco sum E_T (scales 1, 1, 1) |
| `A1_unscaled/` | record | unscaled | rescaled E'_T (as `A2w_unscaled/`) |
| `A2w_unscaled/` | record (`A2w`) | unscaled | rescaled E'_T = 0.99 E_T(CEMC) + 1.29 E_T(IHCal) + 1.34 E_T(OHCal) |

Each directory: `ue_term.config` (TEnv text; class values, class edges, name and scales of the sum-E_T table),
`ue_term_sumet.txt` (x [GeV], s [GeV]; knots every 25 GeV, linear interpolation, x clamped to the table), `MANIFEST.md5`.

- **Keys** (`configs/analysis.config`): `UE_TERM_FILE` = path of one `ue_term.config`; `UE_TERM_MODE` = `class` (one
  value per centrality class of the simulated event; nominal) or `sumet` (value at the event's reco sum E_T).
- **Readers**: `macros/preprocessing/matching/sim_match_calib.C` through `condor/sim/match.sh`, and
  `condor/analysis/comb_closure.sh`.
- **Source tables**: `output/ue_smearing/ue_mb_lead24_20261213/` (README there): class values from
  `ue_mb_mb_<towers>_class_applied.txt`, sum-E_T tables = columns 1, 2 of `ue_mb_mb_<towers>_uesumet_core_applied.txt`.
- **Producers** (kept): `macros/preprocessing/ue_smearing/rc_cones.C` (cones), `ue_mb_terms.C` (terms),
  `make_ue_applied.sh` (negative values to 0). A new term is a new directory here and a changed key; do not overwrite.
- The stored response trees were made with the class values of `A1_scaled/` given as numbers; mode `class` with this
  file is the same input.
- Note (2026-12-16): the sum-E_T table of `A1_scaled/` is 0 at every knot (all points of the source table are
  negative before the clamp), while its class values are 0.923 (10-30 %) and 0.558 GeV (30-50 %): mode `sumet` with
  the scaled towers adds no term at all.
