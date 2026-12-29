# uevar_v1: variations of the underlying-event resolution term (2026-12-23)

Tables for the cross check of the second smearing term (J. Nagle, 12-23, item 9), in the format of
`../A2w_unscaled_sumet/ue_mb_mb_unscaled_uesumet_core_applied.txt` (the nominal). Used by `condor/sim/match_uevar_v1.sh`.

| File | Term |
|---|---|
| `ue_term_UEOFF.txt` | zero at every sum E_T: the response without the term (the full size of its effect) |
| `ue_term_UEUP.txt`, `ue_term_UEDN.txt` | d = sigma_data^2 - sigma_sim^2 shifted by its fit error up / down, s = sqrt(max(0, d)) |

The plain-width table of the source study differs from the core-width nominal by 1 % at 1000 GeV and was not run.
| `ue_term_UEINSITU.txt` | added 2026-12-28: d = (sigma_data / 0.9311)^2 - sigma_sim^2, the data cone width taken at the scale of the data jets (in-situ factor); scratch macro `/tmp/v9edit/ue_insitu.C` (data width^2 = pol2 fit of the core width^2 against sum E_T) |
