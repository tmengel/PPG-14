# configs/unfolding_final_v2

Configuration of the chain "final_v2" (2026-12-21, decisions on J. Nagle's final review). Run by `condor/analysis/final_v2_chain_v1.sh`
with the data-stage macro `macros/analysis/unfolding/makeUnfoldingHists_v3.C`. `unfolding_aajes_is/` stays the configuration of the
result published on 12-21.

| File | What |
|---|---|
| `binning_AA.config` | Nominal. Against `unfolding_aajes_is/binning_AA.config`: `EFF_PER_PAIR: 1` (sub-leading efficiency per pair in 1 GeV bins) and the v22 / v33 trend constants refit on the final data (`trendcov_aajes127.txt`) |
| `make_variations.sh` | Writes every `binning_<name>_AA.config` from the nominal. Variation files are never edited by hand |
| `check_variations.sh` | Prints the keys in which each variation differs from the nominal |
| `trendcov_aajes127.txt` | Refit trend constants and their uncertainties (source of the COMBFIT2 / COMBFIT3 shifts) |
| `comb_nonclosure.txt` | Closure residuals of the combinatoric subtraction (COMBPT2Up / Dn) |

Variations. Every one runs the whole chain with its own prior update.

| Name | Change | Use |
|---|---|---|
| posJES, negJES | data pT x (1 +- 0.026) | total |
| posJER, negJER | response sets jerUp / jerDn | total |
| COMBLVLUp / Down | sideband level +- its statistical uncertainty | total (comb) |
| COMBFIT2Up / Dn, COMBFIT3Up / Dn | v22, v33 trend +- fit uncertainty | total (comb) |
| COMBSB20, COMBSB22 | level sideband 0.8 - 2.0 / 0.8 - 2.2 instead of 0.8 - 2.5 (`FLOW_SB_HIGH`); replace COMBNSB / COMBNR04 / COMBNR20 | total (comb) |
| COMBPT2Up / Dn | comb closure residual | cross check, not in the total |
| INCLUSIVE | inclusive sub-leading selection (response `inclusive/`) | cross check |
| FLAVNOM, QQMIX38 | nine parton-tagged samples; quark-quark fraction 0.3845 (file tag `MIX38`) | cross check |
| priorjewd | JEWEL-shaped prior (needs the `JEWDTGT` target made on the nominal run) | cross check |
