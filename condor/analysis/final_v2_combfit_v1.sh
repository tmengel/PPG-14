#!/usr/bin/env bash
# final_v2_combfit_v1.sh (2026-12-23): cross check COMBFIT of the chain "final_v2" on the published (rhonf) inputs: the nominal chain
# with the combinatoric shape from per-bin fits instead of the trend in the sub-leading pT (config
# configs/unfolding_septladder_v1/S10_comb = binning_AA.config without the trend, COMB_EXTERNAL and FLOW_NORM_MODE keys), the four
# classes in sequence (about 20 min). Own base directory, as final_v2_noeff_v1.sh.
# Usage: final_v2_combfit_v1.sh [classes, default "0 1 2 3"]
set -euo pipefail
: "${DIJET_ANA:?DIJET_ANA not set}"
export FINAL_V2_BASE="${COMBFIT_BASE:-/sphenix/tg/tg01/jets/tmengel/ppg14/final_v2_20261221/combfit_v1}"
export FINAL_V2_CFGDIR="${DIJET_ANA}/configs/unfolding_septladder_v1/S10_comb"
unset FINAL_V2_DATA FINAL_V2_EFF FINAL_V2_SIM FINAL_V2_NOMSET
for C in ${1:-0 1 2 3}
do
    "${DIJET_ANA}/condor/analysis/final_v2_chain_v7.sh" "${C}" nominal || { echo "ERROR: final_v2_combfit_v1 class ${C}"; exit 1; }
done
echo "$(date '+%F %T') final_v2_combfit: done"
