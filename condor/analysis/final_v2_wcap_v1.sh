#!/usr/bin/env bash
# final_v2_wcap_v1.sh (2026-12-24): cross check of the chain "final_v2" with the z-vertex and sum-E_T event weights of the response
# capped at <wmax> (final_v2_chain_v8.sh, FINAL_V2_WCAP), the four classes in sequence (about 30 min). Own base directory per cap.
# Usage: final_v2_wcap_v1.sh <wmax, e.g. 3> [classes, default "0 1 2 3"]
set -euo pipefail
: "${DIJET_ANA:?DIJET_ANA not set}"
export FINAL_V2_WCAP=${1:?Usage: final_v2_wcap_v1.sh <wmax> [classes]}
export FINAL_V2_BASE="${WCAP_BASE:-/sphenix/tg/tg01/jets/tmengel/ppg14/final_v2_20261221/wcap_v1}/WCAP${FINAL_V2_WCAP}"
unset FINAL_V2_DATA FINAL_V2_EFF FINAL_V2_SIM FINAL_V2_NOMSET FINAL_V2_CFGDIR
for C in ${2:-0 1 2 3}
do
    "${DIJET_ANA}/condor/analysis/final_v2_chain_v8.sh" "${C}" nominal || { echo "ERROR: final_v2_wcap_v1 class ${C}"; exit 1; }
done
grep -h "^WCAP" "${FINAL_V2_BASE}"/runs/nominal/logs/chain/pass1_cent*.log || { echo "ERROR: final_v2_wcap_v1 no cap applied"; exit 1; }
echo "$(date '+%F %T') final_v2_wcap ${FINAL_V2_WCAP}: done"
