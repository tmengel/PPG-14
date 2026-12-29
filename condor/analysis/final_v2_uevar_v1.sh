#!/usr/bin/env bash
# final_v2_uevar_v1.sh (2026-12-23): the nominal chain "final_v2" with the response of a varied underlying-event term
# (condor/sim/match_uevar_v1.sh: UEOFF, UEUP, UEDN), the four classes in sequence (about 30 min). Data, efficiency and config as the
# published result; response sets ${UEVAR_STORE}/<variant>/response_sets; output ${UEVAR_STORE}/<variant>/unfold.
# Usage: final_v2_uevar_v1.sh <UEOFF|UEUP|UEDN> [classes, default "0 1 2 3"]
set -euo pipefail
: "${DIJET_ANA:?DIJET_ANA not set}"
VAR=${1:?Usage: final_v2_uevar_v1.sh <UEOFF|UEUP|UEDN> [classes]}
ST="${UEVAR_STORE:-/sphenix/tg/tg01/jets/tmengel/ppg14/final_v2_uevar_20261223}/${VAR}"
export FINAL_V2_SIM="${ST}/response_sets" FINAL_V2_BASE="${ST}/unfold"
[ "$(wc -l < "${FINAL_V2_SIM}/nom_emf_rhonf/nevents.txt")" = 13 ] || { echo "ERROR: final_v2_uevar_v1 ${VAR}: response set incomplete"; exit 1; }
unset FINAL_V2_DATA FINAL_V2_EFF FINAL_V2_NOMSET FINAL_V2_CFGDIR
for C in ${2:-0 1 2 3}
do
    "${DIJET_ANA}/condor/analysis/final_v2_chain_v7.sh" "${C}" nominal || { echo "ERROR: final_v2_uevar_v1 ${VAR} class ${C}"; exit 1; }
done
echo "$(date '+%F %T') final_v2_uevar ${VAR}: done"
