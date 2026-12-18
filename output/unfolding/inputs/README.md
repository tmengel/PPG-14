# Static inputs of the unfolding

| File | Origin | Used by |
|---|---|---|
| `probability_hists_AA_r03.root` | sub-leading jet efficiency from the minimum-bias events of the analysis trees: rho method, calibrated + in-situ scale, all bunches, events with an untimed MBD tube removed (made by the sub-leading efficiency study of the data preprocessing) | `makeUnfoldingHists.C`, `unfoldData_noempty_AA.cxx` |
| `probability_hists_AA_r03_main.root` | the same for the main bunch only | `crosschecks/run_bunch.sh main` |
| `jer_smear_functions.root` | smearing functions of the September analysis; opened by `read_binning.h`, not applied (`JERSMEAR: 0`: the extra resolution is applied when the simulation pair trees are made) | every macro that reads a config |
| `final_plots_pp_r03.root` | p+p x_J reference drawn on the result figure (from the September unfolding repository) | `figures/xjResultPretty_working.C` |
| `model_truth/JEWEL_xj_centrality.root` | JEWEL x_J: `h1_vacuum`, `h1_medium_<lo>_<hi>` per centrality class (from the September unfolding repository; renamed) | `makeModelTruth_AA.C`, `figures/xjModels_working.C`, `xjModelFigs_working.C`, `xjJewelAll_working.C` |
| `model_truth/XJ_YIELDS.root` | Hybrid model x_J for 0-10 %: `vacuum_pp`, `with/no_elastic_with/no_wake` | the same |
| `model_truth/jewel_recoil.root` | truth x_J of the JEWEL 2.6 samples vacuum / medium / medium with recoils, and their detector response (`macros/preprocessing/quenching/jewel_recoil`) | `makeModelTruth_AA.C` (`JEWELREC`) |

Locations are set in `configs/paths/analysis.env` (`UNFOLD_EFF_FILE`, `UNFOLD_JER_FILE`, `MODEL_TRUTH_DIR`).
