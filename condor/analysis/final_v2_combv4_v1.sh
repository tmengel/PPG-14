#!/usr/bin/env bash
# final_v2_combv4_v1.sh (2026-12-23): cross checks of the chain "final_v2" with a fourth harmonic in the combinatoric shape
# (configs/unfolding_combv4_v1/<name>: V4TREND = trend v22, v33 and fitted v44; V4FREE = v22, v33, v44 fitted per bin), on the
# published (rhonf) inputs, the four classes in sequence (about 30 min). Own base directory per name, as final_v2_combfit_v1.sh.
# Usage: final_v2_combv4_v1.sh <V4TREND|V4FREE> [classes, default "0 1 2 3"]
set -euo pipefail
: "${DIJET_ANA:?DIJET_ANA not set}"
NAME=${1:?Usage: final_v2_combv4_v1.sh <V4TREND|V4FREE> [classes]}
export FINAL_V2_CFGDIR="${DIJET_ANA}/configs/unfolding_combv4_v1/${NAME}"
[ -s "${FINAL_V2_CFGDIR}/binning_AA.config" ] || { echo "ERROR: final_v2_combv4_v1 no config for ${NAME}"; exit 1; }
export FINAL_V2_BASE="${COMBV4_BASE:-/sphenix/tg/tg01/jets/tmengel/ppg14/final_v2_20261221/combv4_v1}/${NAME}"
unset FINAL_V2_DATA FINAL_V2_EFF FINAL_V2_SIM FINAL_V2_NOMSET
for C in ${2:-0 1 2 3}
do
    "${DIJET_ANA}/condor/analysis/final_v2_chain_v7.sh" "${C}" nominal || { echo "ERROR: final_v2_combv4_v1 ${NAME} class ${C}"; exit 1; }
done
echo "$(date '+%F %T') final_v2_combv4 ${NAME}: done"
