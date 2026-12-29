#!/usr/bin/env bash
# final_v2_jesscan_v1.sh (2026-12-28): the posJES and negJES variations of the chain "final_v2" with a larger shift of the simulated reco jet pT
# (configs/unfolding_jesscan_v1/<name>: JES05 = +-5 %, JES08 = +-8 %), classes 0 and 1 by default (about 30 min). Own base directory per name.
# Usage: final_v2_jesscan_v1.sh <JES05|JES08> [classes, default "0 1"]
set -euo pipefail
: "${DIJET_ANA:?DIJET_ANA not set}"
NAME=${1:?Usage: final_v2_jesscan_v1.sh <JES05|JES08> [classes]}
export FINAL_V2_CFGDIR="${DIJET_ANA}/configs/unfolding_jesscan_v1/${NAME}"
[ -s "${FINAL_V2_CFGDIR}/binning_posJES_AA.config" ] || { echo "ERROR: final_v2_jesscan_v1 no config for ${NAME}"; exit 1; }
export FINAL_V2_BASE="${JESSCAN_BASE:-/sphenix/tg/tg01/jets/tmengel/ppg14/final_v2_20261221/jesscan_v1}/${NAME}"
unset FINAL_V2_DATA FINAL_V2_EFF FINAL_V2_SIM FINAL_V2_NOMSET
for C in ${2:-0 1}
do
    "${DIJET_ANA}/condor/analysis/final_v2_chain_v7.sh" "${C}" "posJES+negJES" || { echo "ERROR: final_v2_jesscan_v1 ${NAME} class ${C}"; exit 1; }
done
echo "$(date '+%F %T') final_v2_jesscan ${NAME}: done"
