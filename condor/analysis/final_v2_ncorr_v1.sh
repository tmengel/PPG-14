#!/usr/bin/env bash
# final_v2_ncorr_v1.sh (2026-12-28): cross check of the chain "final_v2" with the simulation non-closure of the combinatoric subtraction applied
# as a correction of the subtracted data yield (configs/unfolding_ncorr_v1/<name>: NC25, NC21), on the published inputs, the four classes in
# sequence (about 30 min). Own base directory per name.
# Usage: final_v2_ncorr_v1.sh <NC25|NC21> [classes, default "0 1 2 3"]
set -euo pipefail
: "${DIJET_ANA:?DIJET_ANA not set}"
NAME=${1:?Usage: final_v2_ncorr_v1.sh <NC25|NC21> [classes]}
export FINAL_V2_CFGDIR="${DIJET_ANA}/configs/unfolding_ncorr_v1/${NAME}"
[ -s "${FINAL_V2_CFGDIR}/binning_AA.config" ] || { echo "ERROR: final_v2_ncorr_v1 no config for ${NAME}"; exit 1; }
export FINAL_V2_BASE="${NCORR_BASE:-/sphenix/tg/tg01/jets/tmengel/ppg14/final_v2_20261221/ncorr_v1}/${NAME}"
unset FINAL_V2_DATA FINAL_V2_EFF FINAL_V2_SIM FINAL_V2_NOMSET
for C in ${2:-0 1 2 3}
do
    "${DIJET_ANA}/condor/analysis/final_v2_chain_v7.sh" "${C}" nominal || { echo "ERROR: final_v2_ncorr_v1 ${NAME} class ${C}"; exit 1; }
done
echo "$(date '+%F %T') final_v2_ncorr ${NAME}: done"
