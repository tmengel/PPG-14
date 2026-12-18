# lists

Input lists of the nominal chain (`full-analysis/lists` is a link to this directory). State of 2026-12-16.
`N` = `/sphenix/tg/tg01/jets/tmengel/ppg14/remake_20261211_calo004`. Every command is given after `source setup.sh`;
the variables are those of `configs/paths/{data,sim}.env`.

## Data: the 127 runs

| File | Content |
|---|---|
| `data/runs_nominal_127.txt` | **the 127 runs of the nominal data set**: run, group (`main` = 118 runs, `nine` = the nine late runs), number of DST_CALOFITTING segments (11713 in total). Equal to `$DATA_MERGED/runs_merged.txt` and to the runs of the two run tables (checked 12-16) |
| `data/remake_20261206/jobs_1seg_v4.txt` | job list of the 118 runs: `run chunk DST`, 9581 lines (`DATA_JOBS_MAIN`) |
| `data/remake_20261212/jobs_1seg_nine.txt` | job list of the nine late runs, 2132 lines (`DATA_JOBS_NINE`) |
| `data/remake_20261206/cand_run_groups.txt` | runs per job of the per-run pass, 45 lines (`DATA_RUN_GROUPS_MAIN`) |
| `data/remake_20261212/cand_run_groups_nine.txt` | the same for the nine runs, 7 lines (`DATA_RUN_GROUPS_NINE`) |

Arguments that run the 127 runs (log directories first: `mkdir -p condor/logs/data/{trees_main,trees_nine,perrun_main,perrun_nine,merge}`):

| Step | Command | Jobs | Reads | Writes |
|---|---|---|---|---|
| trees, 118 runs | `condor_submit group=main njobs=9581 condor/data/make_trees.job` | 9581 | `DATA_JOBS_MAIN`, `DATA_RUNTABLE_MAIN`, `DATA_KNEE_TABLE` | `$DATA_TREES_MAIN` = `N/data_v002` |
| trees, nine runs | `condor_submit group=nine njobs=2132 condor/data/make_trees.job` | 2132 | `DATA_JOBS_NINE`, `DATA_RUNTABLE_NINE`, `DATA_KNEE_TABLE` | `$DATA_TREES_NINE` = `N/data_v002_nine` |
| per run, 118 runs | `condor_submit condor/data/perrun_main.job` (`perrun_group.sh main <run>[,<run>...]`) | 45 | trees, `DATA_RUN_GROUPS_MAIN` | `$DATA_PERRUN_MAIN` = `N/candidate_v002/data` |
| per run, nine runs | `condor_submit condor/data/perrun_nine.job` (`perrun_group.sh nine ...`) | 7 | trees, `DATA_RUN_GROUPS_NINE`, `CENT_TABLE_NINE` | `$DATA_PERRUN_NINE` = `N/candidate_v002_nine_cnn/data` |
| merge and efficiency | `condor_submit condor/data/merge.job` | 1 | both per-run directories, `DATA_NRUNS=127` | `$DATA_MERGED` = `N/candidate_v002_127cnn/data` |

The wrappers do not overwrite: a re-make needs the output variable pointed at a new directory
(`env="DATA_TREES_MAIN=<new directory>"` on the `condor_submit` line).

## Simulation

| File | Content |
|---|---|
| `sim/sim_inputs.tsv` | **one row per sample and tower scheme (scaled = nominal, unscaled = record):** job list, jobs, input DSTs, truth, payload directory, HIJING scale, skim directory and number of skim files |
| `sim/remake_20261206/jobs_embed.txt` | embedding job list `sample block`, 2014 lines (10 samples) |
| `sim/remake_20261206/jobs_mdc2.txt` | MDC2 job list `sample first n`, 4500 lines (jet10, jet20, jet30: 1500 each, 10 segments per job) |
| `sim/embed_dsts/<Sample>.txt` | DSTs of an embedding sample: `DST segment half block chunk`; read by `condor/sim/make_embed_trees.sh` |
| `sim/embed_dsts/blocks_<Sample>.txt` | block names per sample; read by no code (`docs/UNUSED.md`) |

Arguments (log directory `condor/logs/sim/<name>` and the output directory first):

| Step | Command | Jobs |
|---|---|---|
| embedding trees and skims | `condor_submit name=<name> joblist=$DIJET_ANA/lists/sim/remake_20261206/jobs_embed.txt outdir=<new directory on tg01> njobs=2014 condor/sim/make_embed_trees.job` | 2014 |
| MDC2 trees and skims | `condor_submit name=<name> joblist=$DIJET_ANA/lists/sim/remake_20261206/jobs_mdc2.txt outdir=<new directory on tg01> njobs=4500 condor/sim/make_mdc2_trees.job` | 4500 |
| matching and response trees | `condor_submit env="RESPONSE_STORE=<new directory on tg01>" condor/sim/match.job` (sets nom, jerUp, jerDn x groups of `condor/sim/match_groups.txt`) | 15 |

Unscaled towers: the same job lists with `EMBED_CALIB`, `EMBED_HIJ_SCALE="1.00, 1.00, 1.00"`, `MDC2_CALIB`,
`MDC2_HIJ_SCALE` set through `env=`; the payload directories of the unscaled samples exist only in the working area of
the repository (`docs/CALIBRATIONS.md`). The stored unscaled skims are `N/embed_v002_unscaled` and `N/mdc2_v003_unscaled`.

## Skimmed trees the nominal chain reads

`skims_nominal.tsv`: path, number of files, size, and the step that reads it.
