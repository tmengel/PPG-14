#!/usr/bin/env bash
# final_v2_chain_v8.sh (2026-12-24): final_v2_chain_v7.sh with one option, FINAL_V2_WCAP=<wmax>: after the event weights are derived in
# pass 1 the z-vertex and sum-E_T weight histograms of the run directory are capped at <wmax> (cap_event_weights_v1.C). Unset: v7 exactly.
# final_v2_chain_v7.sh (2026-12-22): v6 with the run-marker checks taken from the config instead of fixed, for the September ladder
# (docs/SEPT_LADDER.md), whose configs drop the v22 / v33 trends and the per-pair efficiency:
#   - the config gate "EFF_PER_PAIR: 1" is replaced by: EFF_PER_PAIR of the config (default 0) must be what the data stage prints;
#   - "trend plateau:" is required in the data-stage log only if the config has FLOW_A[23]_TREND_MAX keys.
# Everything else is v6. With the final_v2 configs it runs the same checks as v6.
# --- header of v6 follows ---
# final_v2_chain_v6.sh (2026-12-22): v5 with three more inputs from the environment, for chains on another jet collection (sub1 cross
# check, docs/SUB1_CROSSCHECK.md): FINAL_V2_SIM (simulation base, default the published response sets), FINAL_V2_NOMSET (nominal set,
# default nom_emf_rhonf; POSJER_SET / NEGJER_SET come from the environment as before) and FINAL_V2_CFGDIR (default configs/unfolding_final_v2).
# The run marker check "EFF_PER_PAIR: 1" stays. With none of the three set it is identical to v5.
# --- header of v5 follows ---
# final_v2_chain_v5.sh (2026-12-22): v4 with the file tag "nominal" for TDCOFF and SEPTSEL (the macros name their files after the
# systematic switches of the config, and these two have none; v4 looked for the tag of the variation and stopped after pass 1).
# --- header of v4 follows ---
# final_v2_chain_v4.sh (2026-12-22): final_v2_chain_v3.sh plus the event-selection cross checks TDCOFF (no MBD TDC-flag veto) and SEPTSEL
# (no TDC-flag veto, per-jet <pT,sub> veto on), which change the data stage only (config of the variation for data and response);
# everything else identical to v3. --- header of v3 / v2 / v1 follows ---
# final_v2_chain_v2.sh: the unfolding chain "final_v2" (2026-12-21, Tanner's decisions on J. Nagle's final review), one centrality
# class per call. Against the published chain (unfold_v3.sh / unfold_task_v2.sh):
#   - nominal: sub-leading efficiency per pair in 1 GeV bins and trend constants refit on the final data (configs/unfolding_final_v2,
#     makeUnfoldingHists_v3.C)                                                                                       [review B6, B9]
#   - EVERY variation runs the whole chain in a run directory of its own: data stage, unweighted-prior passes 1 and 2, centrality
#     reweighting, final pass 0 with ITS OWN prior update (the published variations reuse the nominal's prior)        [review B4]
#   - sideband-range variations COMBSB20 / COMBSB22 instead of COMBNSB / COMBNR04 / COMBNR20                        [review B1, B10]
# No toys here: the statistical uncertainty comes from proj_correction_stat_v1.sh on the nominal run.
# Usage: final_v2_chain_v6.sh <class 0-3> <variations, "+"-separated>
#   for the total : nominal posJES negJES posJER negJER COMBLVLUp COMBLVLDown COMBFIT2Up COMBFIT2Dn COMBFIT3Up COMBFIT3Dn COMBSB20 COMBSB22
#   cross checks  : COMBPT2Up COMBPT2Dn INCLUSIVE FLAVNOM QQMIX38   (FLAVNOM = nominal on the nine parton-tagged samples, the
#                   reference of QQMIX38)
# Inputs: the stored inputs of the published result (read only, tg01). Output: ${FINAL_V2_BASE}/runs/<variation> (default
# /sphenix/tg/tg01/jets/tmengel/ppg14/final_v2_20261221; the jobs of the four classes share a run directory) and link views:
#   ${FINAL_V2_BASE}/views/<variation>  the files of the variation under the tag "nominal", so that macros written for a nominal
#                                       run (projection correction) take the variation with its own prior and reweighting
#   ${FINAL_V2_BASE}/views/all          final and unweighted-prior (PRIMER2_) results of all variations as
#                                       unfolding_hists/unfolding_hists_<sys>_[PRIMER2_]<variation>.root
# A variation whose result exists is skipped.
set -euo pipefail
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
C=${1:?Usage: final_v2_chain_v8.sh <class 0-3> <variations>}
VARS=${2:?Usage: final_v2_chain_v8.sh <class 0-3> <variations>}
log() { echo "$(date '+%Y-%m-%d %H:%M:%S') final_v2 c${C}: $*"; }
die() { echo "ERROR: $*"; exit 1; }
[[ "${C}" =~ ^[0-3]$ ]] || die "class 0-3"

export DIJET_ANA="$(cd "${script_dir}/../.." && pwd)"
export DIJET_SETUP_QUIET=1
set +u; source "${DIJET_ANA}/setup.sh" > /dev/null || die "setup.sh failed"; set -u
unset DESK_PPG22_WEIGHT_FILE DESK_SUMET_WMAX DESK_ALLJET_RFILE CENT_SIGNAL_FILE COMB_KAPPA_C0 COMB_KAPPA_C1 COMB_KAPPA_C2 COMB_KAPPA_C3 BUNCH_SEL DESK_EMF_WEIGHT_FILE

S=/sphenix/tg/tg01/jets/tmengel/ppg14
DATA=${FINAL_V2_DATA:-${S}/desk03_aaJES_20261217/data_v2/unfold_input_rhonf_emf_div.root}
EFF_SRC=${FINAL_V2_EFF:-${S}/desk03_aaJES_20261217/data_v2/efficiency/probability_hists_AA_r03_rhonf_emf_div_notube.root}
SIM_SRC=${FINAL_V2_SIM:-${S}/remake_20261211_calo004/a2w_aajes_is_20261217/response_sets}
FLAV_SRC=${S}/remake_20261211_calo004/w2_aajes_crosschecks_20261217/flavor_sets
BASE=${FINAL_V2_BASE:-${S}/final_v2_20261221}
CFGDIR=${FINAL_V2_CFGDIR:-${DIJET_ANA}/configs/unfolding_final_v2}
export NOMINAL_SET=${FINAL_V2_NOMSET:-nom_emf_rhonf}
export DESK_RESP_WEIGHT=classsumet SUMET_SIGNAL_HIST='h_sumeTue_signal_c%d'
export SUMET_SIGNAL_FILE=${DIJET_ANA}/output/calibrations/response_weights/data_targets_signal_v1.root
export UNFOLD_EFF_FILE=${EFF_SRC}
for f in "${DATA}" "${EFF_SRC}" "${SUMET_SIGNAL_FILE}" "${SIM_SRC}/${NOMINAL_SET}/nevents.txt" "${UNFOLD_JER_FILE}" "${CFGDIR}/binning_AA.config"; do [ -s "${f}" ] || die "missing ${f}"; done
EPP=$(awk '/^EFF_PER_PAIR:/{print $2}' "${CFGDIR}/binning_AA.config"); EPP=${EPP:-0}
[[ "${EPP}" =~ ^[01]$ ]] || die "EFF_PER_PAIR of ${CFGDIR}/binning_AA.config is ${EPP}"
log "config ${CFGDIR}/binning_AA.config: EFF_PER_PAIR ${EPP}, trends $(grep -c '^FLOW_A[23]_TREND_C' "${CFGDIR}/binning_AA.config" || true)"

# data and response are read from tg01 directly; only the macros are copied to scratch
W=${_CONDOR_SCRATCH_DIR:-$(mktemp -d /tmp/final_v2_c${C}.XXXXXX)}
mkdir -p "${W}/macros"
log "start on $(hostname), scratch ${W}"
A=${W}/macros
cp "${DIJET_ANA}"/macros/analysis/unfolding/*.{C,cxx,h} "${A}/" 2> /dev/null || true
[ -s "${A}/makeUnfoldingHists_v3.C" ] || die "macros not staged"
export ROOT_INCLUDE_PATH="${A}:${DIJET_ANA}/macros/analysis/unfolding:${OFFLINE_MAIN}/rootmacros:${OFFLINE_MAIN}/include:${ROOT_INCLUDE_PATH:-}"

sys="AA_cent_${C}_r03"
for v in ${VARS//+/ }
do
    # data-stage config, response / unfolding config, tag the macros give the files, simulation base and directory
    DCFG=${CFGDIR}/binning_AA.config; PCFG=${CFGDIR}/binning_${v}_AA.config; tag=${v}; SB=${SIM_SRC}; SET=${NOMINAL_SET}; KIND=exclusive
    case "${v}" in
        nominal) PCFG=${DCFG} ;;
        posJES|negJES) ;;
        posJER) SET=${POSJER_SET} ;;
        negJER) SET=${NEGJER_SET} ;;
        COMBLVLUp|COMBLVLDown|COMBFIT2Up|COMBFIT2Dn|COMBFIT3Up|COMBFIT3Dn|COMBSB20|COMBSB22|COMBPT2Up|COMBPT2Dn) DCFG=${PCFG} ;;
        INCLUSIVE) KIND=inclusive ;;
        FLAVNOM) tag=nominal; SB=${FLAV_SRC} ;;
        QQMIX38) tag=MIX38; SB=${FLAV_SRC} ;;
        FLAVQQ) tag=QQ; SB=${FLAV_SRC} ;;
        FLAVQGGG) tag=QGGG; SB=${FLAV_SRC} ;;
        TDCOFF|SEPTSEL) DCFG=${PCFG}; tag=nominal ;;
        *) die "unknown variation ${v}" ;;
    esac
    SIM=${SB}/${SET}/${KIND}
    [ -s "${PCFG}" ] && [ -s "${DCFG}" ] || die "missing config of ${v}"
    [ -d "${SIM}" ] && [ -s "${SB}/${SET}/nevents.txt" ] || die "missing ${SIM}"
    RUN=${BASE}/runs/${v}
    [ -s "${RUN}/unfolding_hists/probability_hists_AA_r03.root" ] || die "${RUN} not prepared (make_rundir.sh before submitting)"
    cmp -s "${EFF_SRC}" "${RUN}/unfolding_hists/probability_hists_AA_r03.root" || die "${RUN}: efficiency file differs from ${EFF_SRC}"
    out=${RUN}/unfolding_hists/unfolding_hists_${sys}_${tag}.root
    if [ -s "${out}" ] && [ -e "${RUN}/logs/chain/cent${C}.done" ]; then log "${v}: done already, skipped"
    else
        export DIJET_CONFIG_PATH="${CFGDIR}" AUAU_CONFIG="${PCFG}" UNFOLD_SIM_BASE="${SB}"
        cd "${RUN}"; mkdir -p logs/chain; L=logs/chain
        log "${v}: data stage (config ${DCFG})"
        root -l -q -b "${A}/makeUnfoldingHists_v3.C(3, ${C}, \"${DCFG}\", \"${DATA}\")" > "${L}/datastage_cent${C}.log" 2>&1 || die "${v}: data stage"
        root -l -q -b "${A}/getBackground_v2.C(3, ${C}, \"${DCFG}\", \"${DATA}\")" > "${L}/background_cent${C}.log" 2>&1 || die "${v}: background"
        if grep -q "^FLOW_A[23]_TREND_MAX" "${DCFG}"; then grep -q "^trend plateau:" "${L}/datastage_cent${C}.log" || die "${v}: data stage without the trend plateau"
        else grep -q "^trend plateau:" "${L}/datastage_cent${C}.log" && die "${v}: trend plateau printed but the config has no trends"; fi
        grep -q "^EFF_PER_PAIR: ${EPP}" "${L}/datastage_cent${C}.log" || die "${v}: data stage does not print EFF_PER_PAIR: ${EPP}"
        case "${v}" in
            COMBSB20) grep -q "^FLOW_SB_HIGH: level sideband 0.8 - 2\$" "${L}/datastage_cent${C}.log" || die "${v}: sideband not 0.8 - 2.0" ;;
            COMBSB22) grep -q "^FLOW_SB_HIGH: level sideband 0.8 - 2.2\$" "${L}/datastage_cent${C}.log" || die "${v}: sideband not 0.8 - 2.2" ;;
            COMBPT2Up) grep -q "COMB_NC: sign 1," "${L}/datastage_cent${C}.log" || die "${v}: non-closure variation not active" ;;
            COMBPT2Dn) grep -q "COMB_NC: sign -1," "${L}/datastage_cent${C}.log" || die "${v}: non-closure variation not active" ;;
        esac
        # getCentralityReweighting.C reads the event distributions of the data from the preload file with the tag "nominal"; a
        # combinatoric variation writes its preload under its own tag (same event distributions): linked under that name
        PRE=unfolding_hists/unfolding_hists_preload_${sys}
        [ -e "${PRE}_nominal.root" ] || { [ -s "${PRE}_${v}.root" ] && ln -s "unfolding_hists_preload_${sys}_${v}.root" "${PRE}_nominal.root"; } || die "${v}: no preload file"
        log "${v}: passes 1, 2, 0 (config ${PCFG}, simulation ${SIM})"
        for p in 1 2 0
        do
            {
                root -l -q -b "${A}/createResponse_exclusive_AA.cxx(\"${PCFG}\", 0, 10, 3, ${C}, ${p}, \"${SIM}\")" || die "${v}: response pass ${p}"
                if [ "${p}" = 0 ]; then root -l -q -b "${A}/validateReweighting_AA.C(3, ${C}, \"${PCFG}\")" || die "${v}: validateReweighting"; fi
                root -l -q -b "${A}/unfoldData_noempty_AA.cxx(\"${PCFG}\", 10, 3, ${C}, ${p}, \"${DATA}\", false)" || die "${v}: unfolding pass ${p}"
                if [ "${p}" = 1 ]; then root -l -q -b "${A}/getCentralityReweighting.C(3, ${C}, \"${PCFG}\")" || die "${v}: centrality reweighting"; fi
                if [ "${p}" = 1 ] && [ -n "${FINAL_V2_WCAP:-}" ]; then for hw in vertex/vertex:h_mbd_reweight sumeT/sumeT:h_sumeT_reweight; do root -l -q -b "${A}/cap_event_weights_v1.C(\"${hw%%:*}_reweight_${sys}_${tag}.root\", \"${hw##*:}\", ${FINAL_V2_WCAP})" || die "${v}: weight cap"; done; fi
            } > "${L}/pass${p}_cent${C}.log" 2>&1
            if [ "${p}" = 1 ]; then for r in centrality/centrality vertex/vertex sumeT/sumeT; do [ -s "${r}_reweight_${sys}_${tag}.root" ] || die "${v}: no ${r} reweighting"; done; fi
            log "${v}: pass ${p} done"
        done
        grep -q "^DESK_RESP_WEIGHT classsumet" "${L}/pass0_cent${C}.log" || die "${v}: response without the class x sum-E_T weight"
        grep -q "RESP_EVENT_WEIGHT: cent" "${L}/pass0_cent${C}.log" || die "${v}: response without the centrality weight"
        grep -q "Prior blend space: perbin" "${L}/pass0_cent${C}.log" || die "${v}: not the per-bin prior"
        grep -q "prior target: 2 Bayes iterations of the unweighted-prior result" "${L}/pass0_cent${C}.log" || die "${v}: final pass did not take iteration 2"
        for q in "" PRIMER1_ PRIMER2_; do [ -s "${RUN}/unfolding_hists/unfolding_hists_${sys}_${q}${tag}.root" ] || die "${v}: no result ${q}${tag}"; done
        touch "${L}/cent${C}.done"
        # marker the wrappers written for the published layout look for
        if [ "${v}" = nominal ]; then mkdir -p logs/sys; touch "logs/sys/one_update_cent${C}.done"; fi
    fi

    # link views
    VW=${BASE}/views/${v}; VA=${BASE}/views/all
    mkdir -p "${VW}"/{unfolding_hists,response_matrices,centrality,vertex,sumeT,jer} "${VA}/unfolding_hists"
    for f in unfolding_hists/unfolding_hists response_matrices/response_matrix centrality/centrality_reweight vertex/vertex_reweight sumeT/sumeT_reweight
    do
        for q in "" PRIMER1_ PRIMER2_
        do
            [ -e "${RUN}/${f}_${sys}_${q}${tag}.root" ] && ln -sfn "${RUN}/${f}_${sys}_${q}${tag}.root" "${VW}/${f}_${sys}_${q}nominal.root"
        done
    done
    for f in "unfolding_hists/unfolding_hists_preload_${sys}_nominal.root" "unfolding_hists/background_hists_${sys}.root" unfolding_hists/probability_hists_AA_r03.root jer/jer_smear_functions.root
    do
        [ -e "${RUN}/${f}" ] && ln -sfn "${RUN}/${f}" "${VW}/${f}"
    done
    [ -e "${VW}/unfolding_hists/unfolding_hists_${sys}_nominal.root" ] && [ -e "${VW}/response_matrices/response_matrix_${sys}_PRIMER2_nominal.root" ] || die "${v}: view incomplete"
    for q in "" PRIMER2_; do ln -sfn "${RUN}/unfolding_hists/unfolding_hists_${sys}_${q}${tag}.root" "${VA}/unfolding_hists/unfolding_hists_${sys}_${q}${v}.root"; done
    log "${v}: done, ${out}"
done
[ -n "${_CONDOR_SCRATCH_DIR:-}" ] || rm -rf "${W}"
log "done"
