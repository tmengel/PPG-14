# output

Small inputs kept with the code (tracked, including about 50 small `.root` files), and the place where local runs write (not tracked).
What each input is and how it was made: `../docs/INPUTS.md`, section 2.

| Path | Content |
|---|---|
| `calibrations/data/rho_v4_cand6_20261211`, `calibrations/data/t0_fallback` | rho / UE payloads and run table of the data trees |
| `calibrations/sim/` | rho / UE payloads, centrality and JES inputs of the simulation |
| `calibrations/insitu`, `calibrations/jer`, `calibrations/jes` | in-situ JES file, per-jet JER smearing file, record of the JES payload |
| `calibrations/aa_residual_jes` | residual Au+Au JES and the merged f_EM response maps it is made from |
| `calibrations/response_weights` | sum-E_T targets of the response event weight |
| `calibrations/ue_term` | UE term of the response (sum-E_T dependent `A2w_unscaled_sumet` is the nominal; `uevar_v1` the cross-check variations; others records) |
| `calibrations/efficiency`, `calibrations/combinatoric` | sub-leading efficiency and flow-trend inputs |
| `ue_smearing/ue_mb_lead24_20261213` | UE terms from minimum bias per class (negative values set to 0) |
| `ue_smearing/ueterm_v4_calo004_20261211` | UE terms of an earlier stage (record) |
| `unfolding/inputs` | model truth (`model_truth/`) and other static inputs of the unfolding and the paper figures |
| `systematics/inputs/pp_final_hists_aajes.root` | p+p result before the binning correction (`macros/analysis/figures/note_pp_compare_aajes_v2.C`); input of `make_final_results.sh` |
| `systematics/inputs/mean_xj_parts.txt` | per-source parts of the published <x_J> uncertainty read by `sys_signed_cov.C` |
| `systematics/inputs/embedded_data/` | tables of the embedded-data closure and sub-leading efficiency, read by `macros/analysis/systematics/make_variation_configs.py` |
| `comparisons/{preliminary,september,records}` | the preliminary and September results and earlier stages of this chain, for the comparison figures |
| `crosschecks/matching_efficiency` | matching efficiency of the note figure |
| `combinatoric/`, other directories of `unfolding/`, `plots/` | written by local runs; not tracked |
