# configs/unfolding

Configuration of the unfolding and of its systematic variations (ROOT `TEnv` files, read through
`<dijetana/read_binning.h>`).

| File | What |
|---|---|
| `binning_AA.config` | The nominal: binning, regions, event selection, simulation samples, combinatoric trends. Edit only this file. |
| `binning_<name>_AA.config` | The nominal with the overrides of one variation. Written by `make_variations.sh`; not edited by hand. |
| `make_variations.sh` | Writes all variation files from the nominal; holds the table of overrides. Run after every change of the nominal. |
| `check_variations.sh` | Prints each variation as a key diff against the nominal. |
| `comb_nonclosure.txt` | Non-closure table of the combinatoric subtraction, appended to `COMBPT2Up` / `COMBPT2Dn`. |
| `trendcov_data127cnn.txt` | Source of the `FLOW_A2/A3_TREND*` keys: trend fits on the 127-run data (`crosschecks/comb_closure_plots.C`). |

Variations: `posJES`, `negJES` (+-2.6 %), `posJER`, `negJER` (+-2.4 points; the response set is chosen by the wrapper),
`prior` (half-strength reweighting), `COMBLVLUp/Down` (level +-1 sigma), `COMBFIT2Up/Dn`, `COMBFIT3Up/Dn` (v22, v33 fit
errors), `COMBNR04`, `COMBNR20`, `COMBNSB` (fit range and source), `COMBFLAT3` (50-90 % flat background, labelled
variation), `COMBPT2Up/Dn` (non-closure in pT2; cross check, not in the total).
