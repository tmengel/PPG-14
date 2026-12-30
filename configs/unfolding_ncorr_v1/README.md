# unfolding_ncorr_v1

Variations of the final chain that change the subtracted data yield per (pT1, pT2) bin through the COMB_NC keys of
`macros/analysis/unfolding/makeUnfoldingHists_v3.C` (signal x (1 + delta), or x (1 - delta) with `COMB_NC_SIGN -1`). Each directory holds
one `binning_AA.config`; the run goes into `${STORE}/ncorr_v1/<name>` (`docs/STORE.md`).

| Name | delta | Job file | Use |
|---|---|---|---|
| `OVLMIXUP`, `OVLMIXDN` | non-closure of the combinatoric subtraction on PYTHIA dijets embedded into minimum-bias Au+Au data, separate jet scales (1.37 for PYTHIA-matched jets, 1.55 for the other jets), grouped sub-leading bins, up / down | `condor/analysis/final_v2_ncorr_v7.job` | **result**: comb non-closure, larger of the two sides |
| `EFFK` | 1 - 1 / kappa, kappa = true / Poisson sub-leading efficiency on the embedded-data sample, all classes (`COMB_NC_SIGN -1`) | `condor/analysis/final_v2_ncorr_v5.job` | **result**: efficiency part, larger of `EFFK` and `EFFKOWN` |
| `EFFKOWN` | as `EFFK`, with the Poisson ratio taken from the sample's own background | `condor/analysis/final_v2_ncorr_v6.job` | **result** (with `EFFK`) |
| `EFFKOWNGEN` | as `EFFKOWN`, config written by `make_variation_configs.py` (three more entries of 0.0099 than the hand-made `EFFKOWN`) | `condor/analysis/final_v2_ncorr_v8.job` | reproduction chain: `EFF_OWN_RUN=EFFKOWNGEN macros/analysis/make_final_results.sh <dir>`; no total changes, the published tables use `EFFKOWN` |
| `OVLUP`, `OVLDN` | as `OVLMIX*` with one jet scale | `condor/analysis/final_v2_ncorr_v4.job` | cross check |
| `NC25`, `NC21` | closure in HIJING with the nominal / tighter outlier cut (`factors.txt`: S / MM and the factor per bin) | `condor/analysis/final_v2_ncorr_v1.job` | cross check |
| `MASKK`, `MASKK_NOUF` | kappa of the HIJING masking efficiency, 0-10 % only; `_NOUF` without the 25-30 GeV reco leading row | `condor/analysis/final_v2_ncorr_v2.job`, `_v3.job` | cross check |

The keys of `OVLUP`, `OVLDN`, `OVLMIXUP`, `OVLMIXDN`, `EFFK` and `EFFKOWN` are written by
`macros/analysis/systematics/make_variation_configs.py` from the tables in `output/systematics/inputs/embedded_data/` (made by
`macros/analysis/crosschecks/overlay_closure_ana_v3.C` and `overlay_eff_ana_v2.C`; `closure_grouped_lead0.txt`, all leading jets, is a record):

```
d=output/systematics/inputs/embedded_data
python3 macros/analysis/systematics/make_variation_configs.py closure    ${d}/closure_grouped_lead1.txt OVL    --outdir <dir>   # OVLUP, OVLDN
python3 macros/analysis/systematics/make_variation_configs.py closure    ${d}/closure_mixed_scale.txt   OVLMIX --outdir <dir>   # OVLMIXUP, OVLMIXDN
python3 macros/analysis/systematics/make_variation_configs.py efficiency ${d}/subleading_efficiency.txt        --outdir <dir>   # EFFK, EFFKOWN
```

The script refuses to overwrite; without `--outdir` it writes here. All agree with the stored configs except three bins of `EFFKOWN` where the stored key is 0 and the table gives 0.0099 (the stored
configs are the ones the published result was run with; `docs/REPRODUCTION.md`).
