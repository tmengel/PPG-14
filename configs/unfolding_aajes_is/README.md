# configs/unfolding_aajes_is

Configuration of the A2W_AAJES_IS nominal (Tanner 2026-12-17) and of its variations. Copied unchanged (2026-12-17, ppg14 worker w1)
from `desks/work-sphnxuser03/fa_copy/configs/unfolding`, the configuration desk03's A2W_AAJES_IS run used. Read by
`condor/analysis/unfold_v3.sh` (DIJET_CONFIG_PATH).

Difference from `configs/unfolding` (the A2W_JER_SUMW configuration): only the combinatoric trend constants. Here they are those of
`trendcov_data127cnn.txt` (trend fits on the 127-run data of 12-15, e.g. `FLOW_A2_TREND_MAX_C1 23.38`); `configs/unfolding` has
`trendcov_newdata.txt` (27.56). The trend constants were NOT rederived on the residual-JES data (desk03 data_v2); desk03 ran with these.

Files kept: the nominal, the twelve `COMB*` variations, `posJES` / `negJES` (JES +-0.026, i.e. +-2.6 %), `posJER` / `negJER` (the response
set jerUp / jerDn is chosen by the task), `prior` (half-strength reweighting, record), `priorjewd` (PRIOR_MODE 4, PRIOR_SOURCE JEWDTGT: the
JEWEL prior of the systematic recipe). Not copied: the desk's UE, jewel-reco, vacuum and q-prior files (not in the recipe).

Header of the desk README follows.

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
