#!/usr/bin/env bash
# xchk_redo_20261229.sh (2026-12-29): three cross checks of the note redone on the final chain "final_v2" (recipe v14 publication),
# one study per call (one condor job each, xchk_redo_20261229.job). Outputs only below ${XCHK_STORE}/<study>.
#   bunch_main    data of the main bunch crossings only (BUNCH: 0, configs/unfolding_xchk_bunch_main), sub-leading efficiency of
#                 the main bunch (desk03 data_v2 efficiency/*_main_notube.root); chain final_v2_chain_v7.sh "nominal"
#   bunch_sat     data of the +-5 ns satellite crossings only (BUNCH: 1, configs/unfolding_xchk_bunch_sat), all-bunch efficiency
#                 (no satellite-only efficiency exists; as the 12-19 run AAJES_IS_SAT); chain final_v2_chain_v7.sh "nominal"
#   jetv2         response (passes 1, 2, 0) weighted with an injected jet v2 = 0.03 per leg (configs/unfolding_xchk_jetv2,
#                 binning_JETV2_AA.config), data stage nominal; chain xchk_chain_jetv2_v1.sh "JETV2"
#   half_closure  createResponse_exclusive_AA.cxx in mode 1 (response from a random half of the simulation, pseudo-data = the
#                 other half) with the class weights and the nominal prior update (CLOSURE_WEIGHTS 1, CLOSURE_PRIOR 1), on the
#                 nominal final_v2 run (its class files are COPIED, nothing is written into the published store), for the seeds
#                 ${XCHK_SEEDS} (default 12345 23456 34567 45678 56789 67890 78901 89012 90123 11111)
# Usage: xchk_redo_20261229.sh <bunch_main | bunch_sat | jetv2 | half_closure> [classes, default "0 1 2 3"]
# The run directories of the chain studies must exist (make_rundir.sh, done before submitting; the chain checks it).
set -euo pipefail
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
STUDY=${1:?Usage: xchk_redo_20261229.sh <bunch_main | bunch_sat | jetv2 | half_closure> [classes]}
CLASSES=${2:-0 1 2 3}
log() { echo "$(date '+%Y-%m-%d %H:%M:%S') xchk_redo ${STUDY}: $*"; }
die() { echo "ERROR: $*"; exit 1; }

DA="$(cd "${script_dir}/../.." && pwd)"
S=/sphenix/tg/tg01/jets/tmengel/ppg14
XCHK_STORE=${XCHK_STORE:-${S}/final_v2_xchk_20261229}
EFF_ALL=${S}/desk03_aaJES_20261217/data_v2/efficiency/probability_hists_AA_r03_rhonf_emf_div_notube.root
EFF_MAIN=${S}/desk03_aaJES_20261217/data_v2/efficiency/probability_hists_AA_r03_rhonf_emf_div_main_notube.root
NOMRUN=${S}/final_v2_20261221/runs/nominal
unset FINAL_V2_DATA FINAL_V2_SIM FINAL_V2_NOMSET
log "start on $(hostname), classes ${CLASSES}"

case "${STUDY}" in
    bunch_main|bunch_sat)
        export FINAL_V2_CFGDIR=${DA}/configs/unfolding_xchk_${STUDY}
        export FINAL_V2_BASE=${XCHK_STORE}/bunch/${STUDY#bunch_}
        if [ "${STUDY}" = bunch_main ]; then export FINAL_V2_EFF=${EFF_MAIN}; else export FINAL_V2_EFF=${EFF_ALL}; fi
        want=$([ "${STUDY}" = bunch_main ] && echo 0 || echo 1)
        for c in ${CLASSES}
        do
            "${script_dir}/final_v2_chain_v7.sh" "${c}" nominal || die "chain class ${c}"
            grep -q "bunch selection ${want}\$" "${FINAL_V2_BASE}/runs/nominal/logs/chain/datastage_cent${c}.log" || die "class ${c}: data stage without bunch selection ${want}"
        done
        ;;
    jetv2)
        export FINAL_V2_CFGDIR=${DA}/configs/unfolding_xchk_jetv2
        export FINAL_V2_BASE=${XCHK_STORE}/jetv2
        export FINAL_V2_EFF=${EFF_ALL}
        for c in ${CLASSES}
        do
            "${script_dir}/xchk_chain_jetv2_v1.sh" "${c}" JETV2 || die "chain class ${c}"
            L=${FINAL_V2_BASE}/runs/JETV2/logs/chain/pass0_cent${c}.log
            grep -q "JetV2 cross-check ACTIVE" "${L}" || die "class ${c}: jet-v2 weight not active"
            grep "JetV2 closure --" "${L}" | tail -1
        done
        ;;
    half_closure)
        export DIJET_ANA=${DA} DIJET_SETUP_QUIET=1
        set +u; source "${DA}/setup.sh" > /dev/null || die "setup.sh failed"; set -u
        unset DESK_PPG22_WEIGHT_FILE DESK_SUMET_WMAX DESK_ALLJET_RFILE CENT_SIGNAL_FILE COMB_KAPPA_C0 COMB_KAPPA_C1 COMB_KAPPA_C2 COMB_KAPPA_C3 BUNCH_SEL DESK_EMF_WEIGHT_FILE
        CFGDIR=${DA}/configs/unfolding_final_v2
        SB=${S}/remake_20261211_calo004/a2w_aajes_is_20261217/response_sets
        export NOMINAL_SET=nom_emf_rhonf UNFOLD_SIM_BASE=${SB} UNFOLD_EFF_FILE=${EFF_ALL}
        export DESK_RESP_WEIGHT=classsumet SUMET_SIGNAL_HIST='h_sumeTue_signal_c%d'
        export SUMET_SIGNAL_FILE=${DA}/output/calibrations/response_weights/data_targets_signal_v1.root
        export DIJET_CONFIG_PATH=${CFGDIR}
        SIM=${SB}/${NOMINAL_SET}/exclusive
        for f in "${CFGDIR}/binning_AA.config" "${SUMET_SIGNAL_FILE}" "${SB}/${NOMINAL_SET}/nevents.txt" "${EFF_ALL}"; do [ -s "${f}" ] || die "missing ${f}"; done
        W=${_CONDOR_SCRATCH_DIR:-$(mktemp -d /tmp/xchk_half.XXXXXX)}
        A=${W}/macros; mkdir -p "${A}"
        cp "${DA}"/macros/analysis/unfolding/*.{C,cxx,h} "${A}/" 2> /dev/null || true
        [ -s "${A}/createResponse_exclusive_AA.cxx" ] || die "macros not staged"
        export ROOT_INCLUDE_PATH="${A}:${DA}/macros/analysis/unfolding:${OFFLINE_MAIN}/rootmacros:${OFFLINE_MAIN}/include:${ROOT_INCLUDE_PATH:-}"
        for seed in ${XCHK_SEEDS:-12345 23456 34567 45678 56789 67890 78901 89012 90123 11111}
        do
            for c in ${CLASSES}
            do
                RUN=${XCHK_STORE}/half_closure/seed${seed}/cent${c}
                out=${RUN}/response_matrices/response_matrix_AA_cent_${c}_r03_HALF_nominal.root
                [ -s "${out}" ] && [ -e "${RUN}/closure.done" ] && { log "seed ${seed} class ${c}: done already"; continue; }
                mkdir -p "${RUN}"/{configs,logs,unfolding_hists,response_matrices,centrality,vertex,sumeT,jer,unfolding_plots,uncertainties}
                # copy (not link) the nominal and PRIMER class files of the published nominal run and its two static inputs
                ( cd "${NOMRUN}" && find -L unfolding_hists response_matrices centrality vertex sumeT -type f -name "*cent_${c}_r03_*nominal*" -print0 | while IFS= read -r -d '' f; do [ -e "${RUN}/${f}" ] || cp -L "${f}" "${RUN}/${f}"; done ) || die "copy class ${c}"
                for f in unfolding_hists/probability_hists_AA_r03.root jer/jer_smear_functions.root; do [ -e "${RUN}/${f}" ] || cp -L "${NOMRUN}/${f}" "${RUN}/${f}"; done
                cmp -s "${EFF_ALL}" "${RUN}/unfolding_hists/probability_hists_AA_r03.root" || die "efficiency of the nominal run is not ${EFF_ALL}"
                cd "${RUN}"
                cfg=${RUN}/configs/binning_CLOSURE_AA.config
                { cat "${CFGDIR}/binning_AA.config"; echo; echo "CLOSURE_WEIGHTS: 1"; echo "CLOSURE_PRIOR: 1"; echo "CLOSURE_SEED: ${seed}"; } > "${cfg}"
                export AUAU_CONFIG=${cfg}
                log "seed ${seed} class ${c}: HALF closure"
                root -l -q -b "${A}/createResponse_exclusive_AA.cxx(\"${cfg}\", 1, 10, 3, ${c}, 0, \"${SIM}\")" > "logs/closure_HALF_cent${c}.log" 2>&1 || die "createResponse HALF seed ${seed} class ${c} (${RUN}/logs/closure_HALF_cent${c}.log)"
                [ -s "${out}" ] || die "no HALF output, seed ${seed} class ${c}"
                grep -q "^DESK_RESP_WEIGHT classsumet" "logs/closure_HALF_cent${c}.log" || die "seed ${seed} class ${c}: response without the class x sum-E_T weight"
                grep -q "RESP_EVENT_WEIGHT: cent" "logs/closure_HALF_cent${c}.log" || die "seed ${seed} class ${c}: response without the centrality weight"
                grep -q "closure options: weights 1, prior 1, seed ${seed}" "logs/closure_HALF_cent${c}.log" || die "seed ${seed} class ${c}: closure options not applied"
                touch closure.done
                log "seed ${seed} class ${c}: done"
            done
        done
        [ -n "${_CONDOR_SCRATCH_DIR:-}" ] || rm -rf "${W}"
        ;;
    *) die "unknown study ${STUDY}" ;;
esac
log "finished"
