# September ladder

Question: the unfolded 30-50 % top x_J bin (0.834-1.0, unit area over 0.28-1, no binning correction) is 1.08 in the September
result and 1.73 in the sub1 nominal (2.10 with the binning correction). The data, the sub1 collection and every September switch
of the unfolding are ruled out (`docs/SUB1_CROSSCHECK.md`, `output/nagle_bchecks_20261221/sept_quick_tests/`). This ladder moves
the sub1 chain toward the September response and setup one element at a time and reads the top bin after each step.

Stores: sub1 inputs `FINAL_STORE=/sphenix/tg/tg01/jets/tmengel/ppg14/final_v2_sub1_20261222` (read only);
ladder outputs `SEPTLADDER_STORE=/sphenix/tg/tg01/jets/tmengel/ppg14/final_v2_sub1_septladder_20261222` (new; created by the first job).
Unfolding base of a step: `${SEPTLADDER_STORE}/<step>` (run directory `<step>/runs/nominal`). Every wrapper refuses an existing output,
the published stores and `SEPTLADDER_STORE == FINAL_STORE`.

## Elements

| | September element | How it is switched in the sub1 chain | Where |
|---|---|---|---|
| E1 | MDC2 jet10 / jet20 / jet30 only | `SAMPLES: jet10,jet20,jet30`, `SAMPLE_MAX_*` removed (stitching windows of the config kept); E1b `L5b_stitch` also drops `SAMPLE_LO_*` / `SAMPLE_TURNON` (read_binning defaults 13.99 / 19.99 / 29.99, snapped) | config |
| E2 | truth leading floor 14.5 GeV | `truth_leading_goal: 13.99` (edge 14.49), reco / measure buffers 3 / 4 | config |
| E3 | no UE term in the response | `sim_match_calib_v3.C` with empty UE table (set token `noue`) | matching |
| E4 | no JER smearing | empty JER file (token `nojer`) | matching |
| E5 | no residual Au+Au JES, no in-situ | simulation: empty aajes file (token `noaajes`); data: `aajes_chunk_septladder_v1.sh` (empty aajes file, `analysis_noinsitu.config`: in-situ constant 1.0), then the merge and the efficiency | matching + data chunks |
| E6 | raw instead of calibrated pT | simulation: `sim_match_calib_v3.C` `raw_pt = 1` (reco pT = `sub1_jet_pT`, calibration off; needs `noaajes`); data: `septladder_rawpt_v1.C` sets `jet_pT := jet_raw_pT` in the sub1 unfolding input | matching + one data job |
| E7 | unrepaired truth | NOT possible: no unrepaired-truth branch in the sub1 trees (see Limitations) | - |
| E8 | HIJING x1.11 | NOT possible without a new production (see Limitations) | - |
| E9 | JETVETO on, TDC (untimed) flag off | `JETVETO: 1`, `UNTIMEDVETO: 0` | config |
| E10 | per-bin comb fits | `FLOW_A2_TREND*`, `FLOW_A3_TREND*`, `COMB_EXTERNAL`, `FLOW_NORM_MODE` removed (chain log `trends 0`) | config |
| E11 | older efficiency | E11a `EFF_PER_PAIR: 0` (per pT2 bin, same file); E11b the September file `dijet-ana-auau/macros/unfolding/starting_v005/probability_hists_AA_r03.root` (holds only `h_pt2_bin_log_correction_0-3`, so only with E11a) | config + staged file |

Configs: `configs/unfolding_septladder_v1/<step>/binning_AA.config`, made by `make_septladder_configs_v1.sh` from
`configs/unfolding_final_v2/binning_AA.config` (the header line names the systematic configuration it belongs to). Step table (config, data, efficiency, response):
`configs/unfolding_septladder_v1/steps_v1.txt`.

## Ladder (cumulative; cheapest and most suspicious first)

| Step | Adds | Config | Data | Efficiency | Response set | Needs |
|---|---|---|---|---|---|---|
| L0 | sub1 nominal (existing run `${FINAL_STORE}/unfold`) | - | - | - | - | - |
| L1_veto | E9 | L1_veto | sub1 | sub1 | `nom_emf_sub1` | - |
| L2_comb | + E10 | L2_comb | sub1 | sub1 | `nom_emf_sub1` | - |
| L3_eff0 | + E11a | L3_eff0 | sub1 | sub1 | `nom_emf_sub1` | - |
| L4_floor | + E2 | L4_floor | sub1 | sub1 | `nom_emf_sub1` | - |
| L5_samples | + E1 | L5_samples | sub1 | sub1 | `nom_emf_sub1` | - |
| L5b_stitch | + E1b (side branch of L5) | L5b_stitch | sub1 | sub1 | `nom_emf_sub1` | - |
| L6_noue | + E3 | L5_samples | sub1 | sub1 | `noue` | matching |
| L7_nojer | + E4 | L5_samples | sub1 | sub1 | `noue_nojer` | matching |
| L8_noaajes | + E5 | L5_samples | `data_noaajes` | `data_noaajes` | `noue_nojer_noaajes` | matching, chunks, merge |
| L9_raw | + E6 | L5_samples | `data_raw` | `data_noaajes` | `noue_nojer_noaajes_raw` | matching, rawpt |
| L10_septeff | + E11b | L5_samples | `data_raw` | September file | `noue_nojer_noaajes_raw` | rawpt, staging |

Single elements on top of L0: `S10_comb` (E10), `S11a_eff0` (E11a), `S2_floor` (E2), `S1_floorsamples` (E1 with E2; E1 alone is not
run, see Limitations); optional `S3_noue`, `S4_nojer` (config L0, all 13 samples, need the optional matching sets).

## Submission (in order)

```
cd /sphenix/user/tmengel/PPG-14
export FINAL_STORE=/sphenix/tg/tg01/jets/tmengel/ppg14/final_v2_sub1_20261222
export SEPTLADDER_STORE=/sphenix/tg/tg01/jets/tmengel/ppg14/final_v2_sub1_septladder_20261222
source setup.sh
mkdir -p condor/logs/{analysis,data,sim}
condor/analysis/septladder_unfold_v1.sh <step> print     # inputs complete or the list of what is missing

# A. unfolding-only steps, independent of each other (per step: prepare, then 4 jobs)
for s in L1_veto L2_comb L3_eff0 L4_floor L5_samples L5b_stitch S10_comb S11a_eff0 S2_floor S1_floorsamples
do
    condor/analysis/septladder_unfold_v1.sh ${s} prepare
    (cd condor/analysis && condor_submit -append "step = ${s}" septladder_unfold_v1.job)
done

# B. inputs, independent of A and of each other
(cd condor/sim  && condor_submit match_septladder_v1.job)            # 12 response sets x samples
(cd condor/data && condor_submit aajes_chunk_septladder_v1.job)      # 358 chunks
(cd condor/data && condor_submit septladder_rawpt_v1.job)            # 1 job
mkdir -p ${SEPTLADDER_STORE}/data_septeff && cp /sphenix/user/tmengel/dijet-ana-auau/macros/unfolding/starting_v005/probability_hists_AA_r03.root ${SEPTLADDER_STORE}/data_septeff/
# optional, for S3 / S4:
(cd condor/sim  && condor_submit -append "groups = match_septladder_opt_groups_v1.txt" match_septladder_v1.job)

# C. after all 358 chunks:
(cd condor/data && condor_submit aajes_merge_septladder_v1.job)

# D. dependent unfoldings (prepare + submit as in A):
#    L6_noue, L7_nojer          after the matching (sets noue, noue_nojer)
#    L8_noaajes                 after the matching (noue_nojer_noaajes) and the merge
#    L9_raw                     after the matching (noue_nojer_noaajes_raw), the merge (efficiency) and rawpt
#    L10_septeff                after rawpt, the matching and the staging
#    S3_noue, S4_nojer          after the optional matching
```

| Batch | Jobs | Time per job | Memory | Disk |
|---|---|---|---|---|
| unfolding step (`septladder_unfold_v1.job`) | 4 per step (classes 0-3) | about 5 min (L2_comb class 2 measured: 300 s, 1.16 GB peak) | 3 GB | default |
| A: 10 steps | 40 | about 5 min | 3 GB | |
| matching (`match_septladder_v1.job`) | 12 | 17-21 min (sub1 nomF/G/H) | 600 MB | 30 GB |
| matching, optional | 13 | 6-21 min | 600 MB | 30 GB |
| data chunks (`aajes_chunk_septladder_v1.job`) | 358 | 2-3 min (sub1); fewer events kept without the corrections | 1 GB | 4 GB |
| merge + efficiency (`aajes_merge_septladder_v1.job`) | 1 | about 30 min | 2 GB | 20 GB |
| rawpt (`septladder_rawpt_v1.job`) | 1 | about 10 min (17.9 s per 300k of 10.9M entries) | 2 GB | 14 GB |
| D: 5 steps (+2 optional) | 20 (+8) | about 5 min | 3 GB | |

The 358 chunk jobs are short (2-3 min); grouping them would need a new wrapper.

## Read-out

```
cd /tmp && cp $DIJET_ANA/macros/analysis/crosschecks/sept_ladder_readout_v1.C .
L=${SEPTLADDER_STORE}; C=$DIJET_ANA/configs/unfolding_septladder_v1; H=runs/nominal/unfolding_hists/unfolding_hists_AA_cent_%d_r03_nominal.root
root -l -b -q "sept_ladder_readout_v1.C+(\"L0=${FINAL_STORE}/unfold/${H};L1=${L}/L1_veto/${H}@${C}/L1_veto/binning_AA.config;L6=${L}/L6_noue/${H}@${C}/L5_samples/binning_AA.config\")"
```

Each entry `label=pattern@config` must name the config the step ran with (the step's config dir from `steps_v1.txt`), since it sets
the iteration index and the bins. Exit code 1 if any file is missing. The "file .../jer_smear_functions.root does not exist" line
outside a run directory is harmless.

## Limitations

- E7 (unrepaired truth): no unrepaired truth in the sub1 matched trees. The x111 rho-only skims carry `truth_jet_pT_dst`; on jet30 the
  mean dst / repaired truth ratio is 0.985 / 0.973 / 0.963 / 0.960 / 0.960 / 0.961 in 15-20 / 20-25 / 25-30 / 30-36 / 36-43 / 43-60 GeV.
  Only an approximate per-bin rescaling would be possible; not done. Whether the September jet10 truth was unrepaired is not known.
- E8 (HIJING x1.11): no sub1 trees with scaled HIJING. The per-layer scaled sub1 trees are a different scaling and would need the
  scaled UE table and calibration; not used.
- E1 without E2: with jet10 / 20 / 30 only and the 8.4 GeV truth floor the truth bins below 10 GeV have no sample; E1 is run only with E2.
- E5 on the data side: the data-tree preselection (leading jet >= 20 GeV, jets >= 5 GeV) acts on the uncorrected pT, so the event and
  jet lists differ from sub1 (test chunk: 1434 against 2349 events); intended, it is what the uncorrected chain does.
- E6: the data swap reuses the sub1 file (preselection on the corrected pT, which lies above the raw pT, so no raw-selected event is
  missing). The efficiency of L9 is the noaajes one on the calibrated pT2 scale, not on the raw scale (inconsistent; L10 replaces it).
  The jet veto uses `jet_unsub_pT - jet_pT`; after the swap `jet_pT` is raw while `jet_unsub_pT` is unchanged, so the veto quantity
  changes (inference from the branch content, not verified against September).
- E11b: the pT2 scale of the September efficiency file is not verified (probably raw pT2).
- `binning_prior_AA.config` (edited by the earlier `run_septvariant.sh`) does not exist in this chain; nothing corresponds to it.
- The earlier emulations (`run_septvariant.sh`, other chain) are a guide only: none, comb, veto, floor, samples, all: 30-50 % not run
  there; 10-30 % top bin 2.05 / 1.75 / 1.75 / 1.88 / 1.76 / 1.60 against the September 1.14.

## Files

`configs/unfolding_septladder_v1/{make_septladder_configs_v1.sh,steps_v1.txt,analysis_noinsitu.config,<step>/binning_AA.config}`;
`condor/analysis/{final_v2_chain_v7.sh,septladder_unfold_v1.sh,septladder_unfold_v1.job}`;
`condor/sim/{match_septladder_v1.sh,match_septladder_group_v1.sh,match_septladder_v1.job,match_septladder_groups_v1.txt,match_septladder_opt_groups_v1.txt}`;
`condor/data/{aajes_chunk_septladder_v1.sh,aajes_chunk_septladder_v1.job,aajes_merge_septladder_v1.sh,aajes_merge_septladder_v1.job,septladder_rawpt_v1.sh,septladder_rawpt_v1.job}`;
`macros/preprocessing/matching/sim_match_calib_v3.C`; `macros/preprocessing/data/septladder_rawpt_v1.C`;
`macros/analysis/crosschecks/sept_ladder_readout_v1.C`.
