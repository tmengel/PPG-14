# configs

Every value and option of the analysis is here; the code has no second set of defaults for them.

| Path | Content |
|---|---|
| `analysis.config` | pre-processing: in-situ correction (data only; `INSITU_SOURCE: file` or the constant 0.935 of the stored result), response scheme and tower suffix, result window and <x_J> range, `SYS_<SOURCE>` switches, z-vertex cut, jet pT thresholds of the unfolding input, the efficiency ntuple and the centrality skim. Read through `DijetUtils::AnalysisConfig` (`<dijetana/DijetUtils.h>`); a missing key stops the macro |
| `stored_result.config` | regression mode `DIJET_MODE=stored`: the keys that reproduce the stored result tables (in-situ constant 0.935, flat JER 6.0 %, UE term and combinatoric trends from the values of the stored run); read on top of `analysis.config`. The nominal defaults of `analysis.config` (in-situ and JER from file) have not been run |
| `unfolding/binning_AA.config` | the unfolding: binning, regions, event selection, samples, combinatoric trends, Bayes iterations, prior, response weight |
| `unfolding/binning_<name>_AA.config` | one systematic variation each, written by `unfolding/make_variations.sh`; `unfolding/README.md` |
| `paths/data.env`, `paths/sim.env`, `paths/analysis.env` | stores on tg01, lists, payload directories, JER (flat 6.0 %, step 2.4 points), response sets; sourced by `../setup.sh`. `paths/README.md` |
| `unfolding_aajes_is/` | unfolding configs of the earlier nominal (before the per-variation prior update): the set of its stored run (`trendcov_data127cnn.txt`, JES +-2.6 %, JEWEL prior `PRIOR_MODE 4`); own README |
| `unfolding_bchecks_20261221/` | check config: the earlier nominal config with the trend constants refit on the final data (`trendcov_aajes127.txt`); not a configuration of the result; own README |
| `unfolding_final_v2/` | **configs of the result** (the directory name is kept because the runs refer to it): per-pair efficiency in 1 GeV bins (`EFF_PER_PAIR: 1`), refit trend constants, sideband-range variations COMBSB20 / COMBSB22; every variation runs with its own prior update; own README |
