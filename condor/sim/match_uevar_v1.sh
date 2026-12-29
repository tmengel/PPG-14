#!/usr/bin/env bash
# match_uevar_v1.sh (2026-12-23): matched response trees of the final chain (match_aajes_group_v1.sh, set "nom") with a varied
# underlying-event term (output/calibrations/ue_term/uevar_v1/ue_term_<variant>.txt), into a store of its own:
#   ${UEVAR_STORE:-/sphenix/tg/tg01/jets/tmengel/ppg14/final_v2_uevar_20261223}/<variant>/response_sets/nom_emf_rhonf/
# Everything else as the published response. Nothing is overwritten (match_aajes_v1.sh refuses an existing output).
#   match_uevar_v1.sh <UEOFF|UEUP|UEDN> <Sample1+Sample2+...>      test: MATCH_MAXFILES=<n>, UEVAR_STORE=<scratch>
set -euo pipefail
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
VAR=${1:?Usage: match_uevar_v1.sh <UEOFF|UEUP|UEDN> <samples>}; LIST=${2:?samples}
DA="$(cd "${script_dir}/../.." && pwd)"
export UE_TABLE="${DA}/output/calibrations/ue_term/uevar_v1/ue_term_${VAR}.txt"
[ -s "${UE_TABLE}" ] || { echo "ERROR: match_uevar_v1 no table ${UE_TABLE}"; exit 1; }
export RESP_STORE="${UEVAR_STORE:-/sphenix/tg/tg01/jets/tmengel/ppg14/final_v2_uevar_20261223}/${VAR}"
case ${RESP_STORE} in */PPG-14_final_20261217*|*/final_v2_20261221*|*/a2w_aajes_is_20261217*) echo "ERROR: match_uevar_v1 ${RESP_STORE} is a published store"; exit 1 ;; esac
unset FINAL_STORE UNFOLD_SIM_BASE
echo "match_uevar_v1 ${VAR}: UE table ${UE_TABLE}, store ${RESP_STORE}"
exec bash "${script_dir}/match_aajes_group_v1.sh" nom "${LIST}"
