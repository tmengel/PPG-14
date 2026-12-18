# output

Small inputs kept with the code, and the place where the chain writes.

| Path | Content |
|---|---|
| `calibrations/data/rho_v4_cand6_20261211` | rho / UE payloads and run table of the data trees |
| `calibrations/sim/rho_v4_emb_scaled_20261211`, `rho_v4_mdc2_central_20261211` and the knee / s-map inputs | payloads of the simulation |
| `ue_smearing/ue_mb_lead24_20261213` | **UE terms of the JER of the nominal (12-15):** from min bias only, per class, negative values 0 |
| `ue_smearing/ueterm_v4_calo004_20261211/{chain45,chain45_mdc2}` | UE terms of the 12-12 chain |
| `unfolding/inputs` | model truth and other static inputs of the unfolding |
| `calibrations/insitu`, `calibrations/jer`, `calibrations/jes` | in-situ JES file, JER smearing file, record of the JES payload (`docs/CALIBRATIONS.md`) |
| `nominal_inputs/` | symbolic links to the artifacts of the stored nominal result (own README) |
| `unfolding/cleanup_final_20261215` | **reference run of the stored nominal result** (benchmark reference; read only) |
| `calibrations/aa_residual_jes` | residual JES of A2W_AAJES_IS and the merged f_EM response maps it is made from |
| `calibrations/response_weights/data_targets_signal_v1.root` | sum-E_T targets of the response event weight (signal-like dijets, desk03) |
| `unfolding/aajes_is_20261217` | **run of the nominal A2W_AAJES_IS (12-17)**: link to `$DIJET_STORE/.../a2w_aajes_is_20261217/runs/aajes_is_20261217`; tables in its `sys/` |
| `combinatoric/`, other directories of `unfolding/` (`repro_*`, `bench_*`, `cleanup_check_*`, `candidate_v003*`), `benchmark/`, `plots/` | written by the chain and by `scripts/benchmark.sh`; ignored by git |

The `.root` files here are ignored by git (repository rule) and exist only in this checkout.
