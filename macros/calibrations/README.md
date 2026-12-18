# macros/calibrations: rho / UE calibration of the simulation

The payloads the chain uses are stored in `../../output/calibrations/sim` and are not remade in the nominal chain.
This is the code that made the MDC2 one.

| File | Does |
|---|---|
| `mdc2_ue_central/Fun4All_RhoUECalib_MDC2Central.C` | one block of central MDC2 DSTs: tower shape map (step `smap`) or UE calibration (step `ue2`) with the whole-tower HIJING scales 0.99 / 1.29 / 1.34 |
| `mdc2_ue_central/make_todo_files.sh` | job lists: blocks of the master list of central DSTs |
| `mdc2_ue_central/merge.sh` | merge of the job outputs of one step and its payload |
| `rho_ue_calib_sim/make_tower_shape_payload.C` | tower shape map payload (`DetermineTowerRho::set_tower_shape_path`) |
| `rho_ue_calib_sim/make_rho_ue_payload.C` | rho UE payload (`TowerRhoToBackground::set_eta_calib_path`) |
| `aa_residual_jes/emf_response_maps_v1.C` | reco/truth response maps in (class, pT, f_EM) from the A2w embedding (batch not ported; merged maps in `output/calibrations/aa_residual_jes/emf_response_maps_merged_v1.root`) |
| `aa_residual_jes/aa_residual_jes_v1.C` | residual JES c(class, pT, f_EM) from those maps -> `output/calibrations/aa_residual_jes/aa_residual_jes_v1.{root,txt}` (reproduces the file of the published run, max difference 0) |

Batch: `../../condor/sim/mdc2_ue_central.job` (300 jobs; header), then `../../condor/sim/mdc2_ue_payload.sh`.
The knee and the s-map of 2026-12-09 are reused for the `ue2` step: neither depends on the scales.
