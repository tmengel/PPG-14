# unfolding_ncorr_v1 (2026-12-28)

Cross check: the non-closure of the combinatoric subtraction in simulation applied as a correction of the subtracted data yield (Tanner, 12-28),
through the existing COMB_NC keys of `makeUnfoldingHists_v3.C` (signal x (1 + delta)). `NC25` = closure with the nominal outlier cut,
`NC21` = closure with the tighter cut (`comb_closure_sim_v1/maxratio21`). `factors.txt` lists S / MM and the factor per bin. Run with
`condor/analysis/final_v2_ncorr_v1.{sh,job}` into `final_v2_20261221/ncorr_v1/<name>`.

`MASKK` (12-28, diagnostic, 0-10 % only): the ratio kappa = true / Poisson masking efficiency of the simulation (`mask_eff_v1`) taken out of the
corrected data yield (COMB_NC_SIGN -1, delta = 1 - 1 / kappa). `MASKK_NOUF`: the same without the 25-30 GeV reco leading row. Run with
`condor/analysis/final_v2_ncorr_v2.job` / `_v3.job` (classes 0 and 1; class 1 has no factors).

`OVLUP`, `OVLDN` (12-29): closure on PYTHIA jets embedded into minimum-bias data (`overlay_closure_ana_v3.C`) as an up / down variation of the subtracted
yield, two groups of sub-leading bins; job file `condor/analysis/final_v2_ncorr_v4.job` (four classes).

`EFFK` (12-29): kappa of the sub-leading efficiency measured with PYTHIA dijets embedded into minimum-bias data (`overlay_eff_v1`) taken out of the
corrected yield, all classes; job file `condor/analysis/final_v2_ncorr_v5.job`.

`OVLMIXUP`, `OVLMIXDN` (12-29): as OVLUP / OVLDN with the closure remade with separate jet scales (1.37 for PYTHIA-matched jets, 1.55 for the
background jets; `overlay_closure_fill_v2.C`), made by `macros/analysis/crosschecks/make_ovl_configs_v1.py` (it reproduces the OVLUP / OVLDN keys from
the v3 table); job file `condor/analysis/final_v2_ncorr_v7.job`. `EFFKOWN`: EFFK with the own-background Poisson ratios (`final_v2_ncorr_v6.job`).

**In the published result (recipe v14, 2026-12-29 evening):** `OVLMIXUP` / `OVLMIXDN` (comb non-closure, larger of the two sides) and `EFFK` /
`EFFKOWN` (sub-leading efficiency, larger of the two), through `macros/analysis/crosschecks/proj_correction_v14.C`. `OVLUP` / `OVLDN` were the
non-closure of recipe v13 (record). `NC21`, `NC25`, `MASKK`, `MASKK_NOUF` are cross checks. The `EFFK` / `EFFKOWN` keys are the values
delta = 1 - 1 / kappa of `slides/nagle_review_ceo_20261221/plots/final_v2/overlay_eff_v1/s155_w2/overlay_eff_ana_v2.txt` (analysis working
directory; checked bin by bin 2026-12-29); unlike OVLMIX there is no script in this repository that writes them.
