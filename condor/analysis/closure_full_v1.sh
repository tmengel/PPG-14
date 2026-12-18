#!/usr/bin/env bash
# closure_full_v1.sh (PPG-14, 2026-12-17): full closure of the nominal A2W_AAJES_IS response (note figures closure_FULL_cent<c>, drawn by
# plotting/make_note_figures_aajes.sh closure): createResponse_exclusive_AA.cxx in mode 2 (per-bin prior, primer 2 iterations), the
# simulation unfolded with its own response, with the class weights and the nominal prior (CLOSURE_WEIGHTS 1, CLOSURE_PRIOR 1,
# CLOSURE_SEED 12345). Port of condor/analysis/closure_aajes_w3_v1.sh of tmengel/ppg14 (worker 3, 12-17); only the paths changed:
# the stored run and the output directory are arguments, the inputs come from setup.sh unless overridden below.
#   condor/analysis/closure_full_v1.sh <run base> <outdir> [class 0-3 | all]     (a few minutes per class; reads the response trees)
#     <run base>  name below output/unfolding, or an absolute path (the stored run ${N}/a2w_aajes_is_20261217/runs/aajes_is_20261217);
#                 its nominal and PRIMER class files are COPIED into <outdir>/cent<c>; nothing is written into the run
#     <outdir>    output; <outdir>/cent<c>/response_matrices/response_matrix_AA_cent_<c>_r03_FULL_nominal.root
# Inputs of the note run (12-17, ${N}/w3_notefigs_20261217/closure_full), set these to reproduce it exactly:
#   CLOSURE_SIM_BASE  ${N}/a2w_aajes_is_20261217/response_sets       (setup.sh default: ${FINAL_STORE}/response_sets)
#   CLOSURE_DATA_DIR  /sphenix/tg/tg01/jets/tmengel/ppg14/desk03_aaJES_20261217/data_v2 (setup.sh default: ${FINAL_STORE}/data)
set -o pipefail   # no -u or -e: sphenix_setup.sh uses unset variables
log() { echo "[$(date '+%F %T')] $*"; }
die() { echo "ERROR: $*"; exit 1; }
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
RB=${1:?Usage: closure_full_v1.sh <run base> <outdir> [class 0-3 | all]}
OUT=${2:?Usage: closure_full_v1.sh <run base> <outdir> [class 0-3 | all]}
WHICH="${3:-all}"; [ "${WHICH}" = all ] && WHICH="0 1 2 3"
export DIJET_SETUP_QUIET=1
unset DESK_PPG22_WEIGHT_FILE DESK_SUMET_WMAX DESK_ALLJET_RFILE CENT_SIGNAL_FILE COMB_KAPPA_C0 COMB_KAPPA_C1 COMB_KAPPA_C2 COMB_KAPPA_C3 BUNCH_SEL DESK_EMF_WEIGHT_FILE
source "${script_dir}/../../setup.sh" < /dev/null > /dev/null || die "setup.sh failed"
export UNFOLD_SIM_BASE=${CLOSURE_SIM_BASE:-${UNFOLD_SIM_BASE}}
export DESK_RESP_WEIGHT=classsumet SUMET_SIGNAL_HIST='h_sumeTue_signal_c%d'
export SUMET_SIGNAL_FILE=${DIJET_ANA}/output/calibrations/response_weights/data_targets_signal_v1.root
if [ -n "${CLOSURE_DATA_DIR:-}" ]; then
    export DATA_MERGED=${CLOSURE_DATA_DIR}
    export AUAU_DATA_FILE=${DATA_MERGED}/unfold_input_rhonf_emf_div.root
    export UNFOLD_EFF_FILE=${DATA_MERGED}/efficiency/probability_hists_AA_r03_rhonf_emf_div_notube.root
fi
export DIJET_CONFIG_PATH=${DIJET_ANA}/configs/unfolding_aajes_is AUAU_CONFIG=${DIJET_ANA}/configs/unfolding_aajes_is/binning_AA.config
[ -s "${AUAU_CONFIG}" ] || die "missing ${AUAU_CONFIG}"
U="${DIJET_ANA}/macros/analysis/unfolding"; DIR="${UNFOLD_SIM_BASE}/${NOMINAL_SET:-nom_emf_rhonf}/exclusive"
[ -d "${DIR}" ] || die "missing ${DIR}"
export ROOT_INCLUDE_PATH="${U}:${OFFLINE_MAIN}/rootmacros:${OFFLINE_MAIN}/include:${ROOT_INCLUDE_PATH}"
case ${RB} in /*) B=${RB} ;; *) B=${DIJET_ANA}/output/unfolding/${RB} ;; esac
SRC="${B}/A1_scaled/perbin/one_update_perbin"
mkdir -p "${OUT}" || die "mkdir ${OUT}"; OUT=$(readlink -f "${OUT}")
log "sim ${UNFOLD_SIM_BASE}, data ${AUAU_DATA_FILE}, efficiency ${UNFOLD_EFF_FILE}, run ${SRC}"
for c in ${WHICH}; do
    [[ "${c}" =~ ^[0-3]$ ]] || die "class 0-3"
    [ -s "${SRC}/response_matrices/response_matrix_AA_cent_${c}_r03_nominal.root" ] || die "no nominal chain of class ${c} in ${SRC}"
    RUN="${OUT}/cent${c}"; [ -e "${RUN}/closure.done" ] && { log "class ${c}: done already"; continue; }
    mkdir -p "${RUN}/configs" "${RUN}/logs/sys" || die "mkdir ${RUN}"
    # copy (not link) the nominal and PRIMER class files; symbolic links of the source are followed
    ( cd "${SRC}" && find -L . -type f -name "*cent_${c}_r03_*nominal*" ! -path "./logs/*" ! -path "./unfolding_plots/*" -print0 | while IFS= read -r -d '' f; do mkdir -p "${RUN}/$(dirname "${f}")"; [ -e "${RUN}/${f}" ] || cp -L "${f}" "${RUN}/${f}"; done ) || die "copy class ${c}"
    cd "${RUN}" || die "no ${RUN}"
    cfg="${PWD}/configs/binning_CLOSURE_AA.config"; { cat "${AUAU_CONFIG}"; echo; echo "CLOSURE_WEIGHTS: 1"; echo "CLOSURE_PRIOR: 1"; echo "CLOSURE_SEED: 12345"; } > "${cfg}"
    log "class ${c} FULL closure"
    root -l -q -b "${U}/createResponse_exclusive_AA.cxx(\"${cfg}\", 2, 10, 3, ${c}, 0, \"${DIR}\")" > "logs/sys/closure_FULL_cent${c}.log" 2>&1 || die "createResponse FULL class ${c} (${RUN}/logs/sys/closure_FULL_cent${c}.log)"
    [ -s "response_matrices/response_matrix_AA_cent_${c}_r03_FULL_nominal.root" ] || die "no FULL output for class ${c}"
    grep -q "RESP_EVENT_WEIGHT: cent" "logs/sys/closure_FULL_cent${c}.log" || die "class ${c}: response without the event weight"
    touch closure.done; log "class ${c} done"
done
log "closure_full_v1 finished"
