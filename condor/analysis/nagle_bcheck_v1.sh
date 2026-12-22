#!/usr/bin/env bash
# nagle_bcheck_v1.sh: cross checks for group B of J. Nagle's final review (2026-12-21), one centrality class per call. Each check is
# the nominal chain without toys (data stage, unweighted-prior passes 1 and 2, centrality reweighting, final pass 0 with the prior
# update) in a run directory of its own, with one change:
#   ref      nothing changed (makeUnfoldingHists_v2.C without hooks): must reproduce the stored nominal
#   jesup    JES +2.6 % with ITS OWN prior update (the stored variation reuses the nominal's unweighted-prior result)   [B4]
#   jesdn    JES -2.6 %, same                                                                                          [B4]
#   sb20     level sideband 0.8 - 2.0 instead of 0.8 - 2.5 (BCHECK_ZYAM_HIGH)                                           [B10]
#   sb22     level sideband 0.8 - 2.2                                                                                   [B10]
#   trend    v22 / v33 trend constants refit on the final data (configs/unfolding_bchecks_20261221)                     [B9]
#   efffine  sub-leading efficiency per pair in 1 GeV bins (BCHECK_EFF_FINE)                                            [B6]
# Usage: nagle_bcheck_v1.sh <class 0-3> [checks, default all, "+"-separated]
# Inputs: the stored inputs of the published result (read only), staged to the job scratch. Output: ${BCHECK_BASE}/runs/<check>
# (default /sphenix/tg/tg01/jets/tmengel/ppg14/nagle_bchecks_20261221; the run directories are made with make_rundir.sh before
# submitting, the jobs of the four classes share them). A check whose result exists is skipped.
set -euo pipefail
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
C=${1:?Usage: nagle_bcheck_v1.sh <class 0-3> [checks]}
CHECKS=${2:-ref+jesup+jesdn+sb20+sb22+trend+efffine}
log() { echo "$(date '+%Y-%m-%d %H:%M:%S') bcheck c${C}: $*"; }
die() { echo "ERROR: $*"; exit 1; }
[[ "${C}" =~ ^[0-3]$ ]] || die "class 0-3"

export DIJET_ANA="$(cd "${script_dir}/../.." && pwd)"
export DIJET_SETUP_QUIET=1
set +u; source "${DIJET_ANA}/setup.sh" > /dev/null || die "setup.sh failed"; set -u
unset DESK_PPG22_WEIGHT_FILE DESK_SUMET_WMAX DESK_ALLJET_RFILE CENT_SIGNAL_FILE COMB_KAPPA_C0 COMB_KAPPA_C1 COMB_KAPPA_C2 COMB_KAPPA_C3 BUNCH_SEL DESK_EMF_WEIGHT_FILE BCHECK_ZYAM_HIGH BCHECK_EFF_FINE

S=/sphenix/tg/tg01/jets/tmengel/ppg14
DATA_SRC=${S}/desk03_aaJES_20261217/data_v2/unfold_input_rhonf_emf_div.root
EFF_SRC=${S}/desk03_aaJES_20261217/data_v2/efficiency/probability_hists_AA_r03_rhonf_emf_div_notube.root
SIM_SRC=${S}/remake_20261211_calo004/a2w_aajes_is_20261217/response_sets
BASE=${BCHECK_BASE:-${S}/nagle_bchecks_20261221}
NOMCFG=${DIJET_ANA}/configs/unfolding_aajes_is
export NOMINAL_SET=nom_emf_rhonf
export DESK_RESP_WEIGHT=classsumet SUMET_SIGNAL_HIST='h_sumeTue_signal_c%d'
export SUMET_SIGNAL_FILE=${DIJET_ANA}/output/calibrations/response_weights/data_targets_signal_v1.root
export UNFOLD_EFF_FILE=${EFF_SRC}
for f in "${DATA_SRC}" "${EFF_SRC}" "${SUMET_SIGNAL_FILE}" "${SIM_SRC}/${NOMINAL_SET}/nevents.txt" "${UNFOLD_JER_FILE}"; do [ -s "${f}" ] || die "missing ${f}"; done

# stage the data file and the nominal response set
W=${_CONDOR_SCRATCH_DIR:-$(mktemp -d /tmp/bcheck_c${C}.XXXXXX)}
mkdir -p "${W}/sim" "${W}/macros"
log "start on $(hostname), scratch ${W}"
cp "${DATA_SRC}" "${W}/data.root" || die "stage data"
cp -rL "${SIM_SRC}/${NOMINAL_SET}" "${W}/sim/" || die "stage response set"
export UNFOLD_SIM_BASE=${W}/sim
DATA=${W}/data.root
SIM=${W}/sim/${NOMINAL_SET}/exclusive
A=${W}/macros
cp "${DIJET_ANA}"/macros/analysis/unfolding/*.{C,cxx,h} "${A}/" 2> /dev/null || true
[ -s "${A}/makeUnfoldingHists_v2.C" ] || die "macros not staged"
export ROOT_INCLUDE_PATH="${A}:${DIJET_ANA}/macros/analysis/unfolding:${OFFLINE_MAIN}/rootmacros:${OFFLINE_MAIN}/include:${ROOT_INCLUDE_PATH:-}"
log "staged $(du -sh "${W}" | cut -f1)"

sys="AA_cent_${C}_r03"
for k in ${CHECKS//+/ }
do
    DCFG=${NOMCFG}/binning_AA.config; PCFG=${DCFG}; tag=nominal
    unset BCHECK_ZYAM_HIGH BCHECK_EFF_FINE
    case "${k}" in
        ref) ;;
        jesup) PCFG=${NOMCFG}/binning_posJES_AA.config; tag=posJES ;;
        jesdn) PCFG=${NOMCFG}/binning_negJES_AA.config; tag=negJES ;;
        sb20) export BCHECK_ZYAM_HIGH=2.0 ;;
        sb22) export BCHECK_ZYAM_HIGH=2.2 ;;
        trend) DCFG=${DIJET_ANA}/configs/unfolding_bchecks_20261221/binning_AA.config; PCFG=${DCFG} ;;
        efffine) export BCHECK_EFF_FINE=1 ;;
        *) die "unknown check ${k}" ;;
    esac
    RUN=${BASE}/runs/${k}
    [ -s "${RUN}/unfolding_hists/probability_hists_AA_r03.root" ] || die "${RUN} not prepared (make_rundir.sh before submitting)"
    out=${RUN}/unfolding_hists/unfolding_hists_${sys}_${tag}.root
    if [ -s "${out}" ]; then log "${k}: ${out} exists, skipped"; continue; fi
    export DIJET_CONFIG_PATH="$(dirname "${PCFG}")" AUAU_CONFIG="${PCFG}"
    cd "${RUN}"; mkdir -p logs/bcheck; L=logs/bcheck
    log "${k}: data stage (config ${DCFG})"
    root -l -q -b "${A}/makeUnfoldingHists_v2.C(3, ${C}, \"${DCFG}\", \"${DATA}\")" > "${L}/datastage_cent${C}.log" 2>&1 || die "${k}: data stage"
    root -l -q -b "${A}/getBackground_v2.C(3, ${C}, \"${DCFG}\", \"${DATA}\")" > "${L}/background_cent${C}.log" 2>&1 || die "${k}: background"
    log "${k}: unweighted-prior passes (config ${PCFG})"
    for p in 1 2 0
    do
        {
            root -l -q -b "${A}/createResponse_exclusive_AA.cxx(\"${PCFG}\", 0, 10, 3, ${C}, ${p}, \"${SIM}\")" || die "${k}: response pass ${p}"
            if [ "${p}" = 0 ]; then root -l -q -b "${A}/validateReweighting_AA.C(3, ${C}, \"${PCFG}\")" || die "${k}: validateReweighting"; fi
            root -l -q -b "${A}/unfoldData_noempty_AA.cxx(\"${PCFG}\", 10, 3, ${C}, ${p}, \"${DATA}\", false)" || die "${k}: unfolding pass ${p}"
            if [ "${p}" = 1 ]; then root -l -q -b "${A}/getCentralityReweighting.C(3, ${C}, \"${PCFG}\")" || die "${k}: centrality reweighting"; fi
        } > "${L}/pass${p}_cent${C}.log" 2>&1
        log "${k}: pass ${p} done"
    done
    grep -q "^DESK_RESP_WEIGHT classsumet" "${L}/pass0_cent${C}.log" || die "${k}: response without the class x sum-E_T weight"
    grep -q "prior target: 2 Bayes iterations of the unweighted-prior result" "${L}/pass0_cent${C}.log" || die "${k}: final pass did not take iteration 2"
    [ -s "${out}" ] || die "${k}: no ${out}"
    log "${k}: done, ${out}"
done
[ -n "${_CONDOR_SCRATCH_DIR:-}" ] || rm -rf "${W}"
log "done"
