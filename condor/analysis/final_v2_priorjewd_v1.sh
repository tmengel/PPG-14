#!/usr/bin/env bash
# final_v2_priorjewd_v1.sh: cross check PRIORJEWD of the chain "final_v2" (review item D6; not in the systematic total), the four
# classes in one job. The prior is the JEWEL medium x_J shape on the leading-jet spectrum of the data's unweighted-prior result
# (makeModelTruth_v2desk.C, base "data", target JEWDTGT), not a prior update: only the final pass is run, in the nominal run
# directory, with the nominal's reweighting files and unweighted-prior response linked under the name PRIORJEWD (as in
# unfold_task_v2.sh). Environment as in final_v2_chain_v1.sh. Adds files named *_JEWDTGT.root / *_PRIORJEWD.root to
# ${FINAL_V2_BASE}/runs/nominal and links the result into views/all; nothing existing is changed.
#
# Usage: final_v2_priorjewd_v1.sh [classes, default "0 1 2 3"]      (about 3 min per class)
set -euo pipefail
: "${DIJET_ANA:?DIJET_ANA not set}"
CLASSES="${1:-0 1 2 3}"
log() { echo "$(date '+%F %T') final_v2_priorjewd: $*"; }
die() { echo "ERROR: $*"; exit 1; }
export DIJET_SETUP_QUIET=1
set +u; source "${DIJET_ANA}/setup.sh" > /dev/null || die "setup.sh failed"; set -u
unset DESK_PPG22_WEIGHT_FILE DESK_SUMET_WMAX DESK_ALLJET_RFILE CENT_SIGNAL_FILE COMB_KAPPA_C0 COMB_KAPPA_C1 COMB_KAPPA_C2 COMB_KAPPA_C3 BUNCH_SEL DESK_EMF_WEIGHT_FILE

S=/sphenix/tg/tg01/jets/tmengel/ppg14
DATA=${S}/desk03_aaJES_20261217/data_v2/unfold_input_rhonf_emf_div.root
EFF_SRC=${S}/desk03_aaJES_20261217/data_v2/efficiency/probability_hists_AA_r03_rhonf_emf_div_notube.root
SIM=${S}/remake_20261211_calo004/a2w_aajes_is_20261217/response_sets/nom_emf_rhonf/exclusive
BASE=${FINAL_V2_BASE:-${S}/final_v2_20261221}
CFGDIR=${DIJET_ANA}/configs/unfolding_final_v2
CFG=${CFGDIR}/binning_priorjewd_AA.config
MODEL=${DIJET_ANA}/output/unfolding/inputs/model_truth/JEWEL_xj_centrality.root
RUN=${BASE}/runs/nominal
export NOMINAL_SET=nom_emf_rhonf
export DESK_RESP_WEIGHT=classsumet SUMET_SIGNAL_HIST='h_sumeTue_signal_c%d'
export SUMET_SIGNAL_FILE=${DIJET_ANA}/output/calibrations/response_weights/data_targets_signal_v1.root
export UNFOLD_EFF_FILE=${EFF_SRC}
export DIJET_CONFIG_PATH="${CFGDIR}" AUAU_CONFIG="${CFG}" UNFOLD_SIM_BASE="${S}/remake_20261211_calo004/a2w_aajes_is_20261217/response_sets"
for f in "${DATA}" "${EFF_SRC}" "${SUMET_SIGNAL_FILE}" "${CFG}" "${MODEL}"; do [ -s "${f}" ] || die "missing ${f}"; done
grep -q "^PRIOR_MODE: 4" "${CFG}" || die "${CFG} does not set PRIOR_MODE: 4"
[ -d "${SIM}" ] || die "missing ${SIM}"

W=${_CONDOR_SCRATCH_DIR:-$(mktemp -d /tmp/final_v2_priorjewd.XXXXXX)}
A=${W}/macros; mkdir -p "${A}"
cp "${DIJET_ANA}"/macros/analysis/unfolding/*.{C,cxx,h} "${A}/" 2> /dev/null || true
[ -s "${A}/makeModelTruth_v2desk.C" ] || die "macros not staged"
export ROOT_INCLUDE_PATH="${A}:${DIJET_ANA}/macros/analysis/unfolding:${OFFLINE_MAIN}/rootmacros:${OFFLINE_MAIN}/include:${ROOT_INCLUDE_PATH:-}"

MH=( h1_medium_0_10 h1_medium_10_30 h1_medium_30_50 h1_medium_50_90 )
v=PRIORJEWD
cd "${RUN}"; mkdir -p logs/sys
for C in ${CLASSES}
do
    sys="AA_cent_${C}_r03"
    [ -e "logs/chain/cent${C}.done" ] || die "nominal of class ${C} not done"
    out=unfolding_hists/unfolding_hists_${sys}_${v}.root
    if [ -s "${out}" ] && [ -e "logs/sys/${v}_cent${C}.done" ]; then log "class ${C}: done already, skipped"
    else
        [ -e "unfolding_hists/unfolding_hists_${sys}_JEWDTGT.root" ] || \
            root -l -q -b "${A}/makeModelTruth_v2desk.C+(\"${CFG}\", ${C}, \"${MODEL}\", \"${MH[${C}]}\", \"JEWDTGT\", \"data\")" > "logs/sys/JEWDTGT_cent${C}.log" 2>&1 || die "class ${C}: model target"
        [ -s "unfolding_hists/unfolding_hists_${sys}_JEWDTGT.root" ] || die "class ${C}: no JEWDTGT target"
        for f in centrality/centrality_reweight vertex/vertex_reweight sumeT/sumeT_reweight
        do
            [ -e "${f}_${sys}_nominal.root" ] || die "missing ${f}_${sys}_nominal.root"
            ln -sfn "$(basename "${f}")_${sys}_nominal.root" "${f}_${sys}_${v}.root"
        done
        for f in unfolding_hists/unfolding_hists response_matrices/response_matrix
        do
            [ -e "${f}_${sys}_PRIMER2_nominal.root" ] || die "missing ${f}_${sys}_PRIMER2_nominal.root"
            ln -sfn "$(basename "${f}")_${sys}_PRIMER2_nominal.root" "${f}_${sys}_PRIMER2_${v}.root"
        done
        ( root -l -q -b "${A}/createResponse_exclusive_AA.cxx(\"${CFG}\", 0, 10, 3, ${C}, 0, \"${SIM}\")" \
              && root -l -q -b "${A}/unfoldData_noempty_AA.cxx(\"${CFG}\", 10, 3, ${C}, 0, \"${DATA}\", false)" ) > "logs/sys/${v}_cent${C}.log" 2>&1 || die "class ${C}: final pass"
        grep -q "prior target: 2 Bayes iterations" "logs/sys/${v}_cent${C}.log" || die "class ${C}: no prior target"
        grep -q "RESP_EVENT_WEIGHT: cent" "logs/sys/${v}_cent${C}.log" || die "class ${C}: response without the centrality weight"
        grep -q "^DESK_RESP_WEIGHT classsumet" "logs/sys/${v}_cent${C}.log" || die "class ${C}: response without the class x sum-E_T weight"
        grep -q "Prior blend space: perbin" "logs/sys/${v}_cent${C}.log" || die "class ${C}: not the per-bin prior"
        [ -s "${out}" ] || die "class ${C}: no result"
        touch "logs/sys/${v}_cent${C}.done"
    fi
    ln -sfn "${RUN}/${out}" "${BASE}/views/all/unfolding_hists/unfolding_hists_${sys}_${v}.root"
    log "class ${C}: done, ${RUN}/${out}"
done
log "done"
