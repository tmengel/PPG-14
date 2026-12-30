# configs/unfolding_aajes_is

Configuration of the earlier nominal (before the per-variation prior update; the result uses `configs/unfolding_final_v2/`) and of its variations: the configuration its stored run used, copied unchanged. Read by
`condor/analysis/unfold_v3.sh` (DIJET_CONFIG_PATH).

Difference from `configs/unfolding` (an older configuration): only the combinatoric trend constants. Here they are those of
`trendcov_data127cnn.txt` (trend fits on the 127-run data, e.g. `FLOW_A2_TREND_MAX_C1 23.38`); `configs/unfolding` has
`trendcov_newdata.txt` (27.56). The trend constants were NOT rederived on the residual-JES data (`DSTAGE` of `docs/STORE.md`); the stored run used these.

Files kept: the nominal, the twelve `COMB*` variations, `posJES` / `negJES` (JES +-0.026, i.e. +-2.6 %), `posJER` / `negJER` (the response
set jerUp / jerDn is chosen by the task), `prior` (half-strength reweighting, record), `priorjewd` (PRIOR_MODE 4, PRIOR_SOURCE JEWDTGT: the
JEWEL-shaped prior, check only). Not copied: the UE, jewel-reco, vacuum and q-prior study files.

Description of the files (header of the original README):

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
