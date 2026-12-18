#!/usr/bin/env bash
# unfold_v3.sh: one unfolding task of the final result (A2W_AAJES_IS: data jet pT = c(class, pT0, f_EM) x pT0 with pT0 = calibrated pT /
# in-situ 0.9311; the same residual c on the simulation). Sets the inputs and calls unfold_task_v2.sh.
#
# Usage: unfold_v3.sh <profile> <class 0-3> <task: nominal | variation | task1+task2+...>
#   profile  AAJES_IS   the nominal and its variations (tasks: unfold_task_v2.sh; a variation needs the finished nominal of its class)
# Run base: output/unfolding/<RUN_NAME> (default final), a link to ${FINAL_STORE}/runs/<RUN_NAME> made here if missing.
# Nothing is rerun or overwritten (unfold_task_v2.sh skips existing outputs).
#
# Inputs (fixed here; stores in configs/paths/store.env):
#   data      ${FINAL_STORE}/data: unfolding input of the 127 runs and the sub-leading jet efficiency from the same data
#             (condor/data/aajes_chunk_v1.sh, aajes_merge_v1.sh)
#   response  ${FINAL_STORE}/response_sets: nom / jerUp / jerDn (condor/sim/match_aajes_v1.sh: unscaled HIJING towers, residual JES,
#             per-jet JER, sum-E_T dependent UE term)
#   weight    DESK_RESP_WEIGHT=classsumet: class cut x z-vertex x in-class sum-E_T weight to h_sumeTue_signal_c<c> of
#             output/calibrations/response_weights/data_targets_signal_v1.root
#   config    configs/unfolding_aajes_is (trend constants trendcov_data127cnn.txt; JES +-2.6 %)
# Run directory <run base>/A1_scaled/perbin/one_update_perbin ("A1_scaled" is only the directory name the macros expect).
set -euo pipefail
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROFILE=${1:?Usage: unfold_v3.sh <AAJES_IS> <class> <task>}; C=${2:?class}; TASK=${3:?task}
log() { echo "$(date '+%Y-%m-%d %H:%M:%S') ${PROFILE} c${C} ${TASK}: $*"; }
export DIJET_ANA="$(cd "${script_dir}/../.." && pwd)"
source "${DIJET_ANA}/configs/paths/store.env"
unset DESK_PPG22_WEIGHT_FILE DESK_SUMET_WMAX DESK_ALLJET_RFILE CENT_SIGNAL_FILE COMB_KAPPA_C0 COMB_KAPPA_C1 COMB_KAPPA_C2 COMB_KAPPA_C3 BUNCH_SEL DESK_EMF_WEIGHT_FILE
case "${PROFILE}" in
    AAJES_IS) ;;
    *) echo "ERROR: unknown profile ${PROFILE}"; exit 1 ;;
esac
# every input is fixed here (nothing is taken from the shell): the defaults of configs/paths/{data,analysis}.env, written out
AAJES_OUT=${FINAL_STORE}/data
export UNFOLD_SIM_BASE=${FINAL_STORE}/response_sets
export DESK_RESP_WEIGHT=classsumet SUMET_SIGNAL_HIST='h_sumeTue_signal_c%d'
export SUMET_SIGNAL_FILE=${DIJET_ANA}/output/calibrations/response_weights/data_targets_signal_v1.root
export AUAU_DATA_FILE=${AAJES_OUT}/unfold_input_rhonf_emf_div.root
export UNFOLD_EFF_FILE=${AAJES_OUT}/efficiency/probability_hists_AA_r03_rhonf_emf_div_notube.root
export DIJET_CONFIG_PATH=${DIJET_ANA}/configs/unfolding_aajes_is AUAU_CONFIG=${DIJET_ANA}/configs/unfolding_aajes_is/binning_AA.config
export RUN_NAME=${RUN_NAME:-final}
export TREND_BASE=${DIJET_ANA}/output/unfolding/${RUN_NAME} UNFOLD_RUN_BASE=${DIJET_ANA}/output/unfolding/${RUN_NAME}
if [ ! -e "${TREND_BASE}" ]; then
    mkdir -p "${FINAL_STORE}/runs/${RUN_NAME}"
    ln -s "${FINAL_STORE}/runs/${RUN_NAME}" "${TREND_BASE}" 2> /dev/null || [ -e "${TREND_BASE}" ]
fi
for f in "${AUAU_DATA_FILE}" "${UNFOLD_EFF_FILE}" "${SUMET_SIGNAL_FILE}" "${AUAU_CONFIG}" "${UNFOLD_SIM_BASE}/nom_emf_rhonf/nevents.txt"; do [ -s "${f}" ] || { echo "ERROR: missing ${f}"; exit 1; }; done
log "start on $(hostname); data ${AUAU_DATA_FILE}; SLE ${UNFOLD_EFF_FILE}; response ${UNFOLD_SIM_BASE}; target ${SUMET_SIGNAL_FILE}; run base ${TREND_BASE}"
set +u
for t in ${TASK//+/ }
do
    bash "${DIJET_ANA}/condor/analysis/unfold_task_v2.sh" "${C}" "${t}" || { echo "ERROR: unfold_task_v2.sh ${C} ${t}"; exit 1; }
done
log "done"
