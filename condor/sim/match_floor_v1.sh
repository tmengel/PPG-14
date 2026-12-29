#!/usr/bin/env bash
# match_floor_v1.sh (2026-12-29): nominal matching (match_aajes_group_v2.sh, set nom) with the truth floor of the pair matching set
# (MATCH_UE_FLOOR, default 7 GeV), into a store of its own:
#   ${FLOOR_STORE:-/sphenix/tg/tg01/jets/tmengel/ppg14/final_v2_truthfloor_20261229}/FLOOR<floor>/response_sets/nom_emf_rhonf/
# Cross check of the response: reco jets matched to a truth jet below the floor are treated as underlying-event jets.
#   match_floor_v1.sh <Sample1+Sample2+...>      test: MATCH_MAXFILES=<n>, FLOOR_STORE=<scratch>
set -euo pipefail
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
LIST=${1:?Usage: match_floor_v1.sh <samples>}
export MATCH_UE_FLOOR=${MATCH_UE_FLOOR:-7.0}
export RESP_STORE="${FLOOR_STORE:-/sphenix/tg/tg01/jets/tmengel/ppg14/final_v2_truthfloor_20261229}/FLOOR${MATCH_UE_FLOOR%.*}"
case ${RESP_STORE} in */PPG-14_final_20261217*|*/final_v2_20261221*|*/a2w_aajes_is_20261217*) echo "ERROR: match_floor_v1 ${RESP_STORE} is a published store"; exit 1 ;; esac
unset FINAL_STORE UNFOLD_SIM_BASE
echo "match_floor_v1: ue_truth_floor ${MATCH_UE_FLOOR}, store ${RESP_STORE}"
exec bash "${script_dir}/match_aajes_group_v2.sh" nom "${LIST}"
