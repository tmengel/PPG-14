#!/usr/bin/env bash
# feedup_lead20_v1.sh (2026-12-28): data stage of the chain "final_v2" (makeUnfoldingHists_v3.C, same input, efficiency and
# environment as final_v2_chain_v7.sh) with the reco leading region from 20.85 GeV (configs/unfolding_feedup_v1/LEAD20), so that the
# preload file also holds the signal of the leading row 20.85-25 GeV. Feed-up study (cross check only); no response, no unfolding.
# Writes <base>/unfolding_hists/unfolding_hists_preload_AA_cent_<c>_r03_nominal.root, base = FEEDUP_BASE (new directory on tg01).
# Usage: feedup_lead20_v1.sh [classes, default "0 1 2 3"] [data file, default the final_v2 input]
set -euo pipefail
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
log() { echo "$(date '+%F %T') feedup_lead20: $*"; }
die() { echo "ERROR: feedup_lead20_v1 $*"; exit 1; }
export DIJET_ANA="$(cd "${script_dir}/../.." && pwd)"
export DIJET_SETUP_QUIET=1
unset DESK_PPG22_WEIGHT_FILE DESK_SUMET_WMAX DESK_ALLJET_RFILE CENT_SIGNAL_FILE COMB_KAPPA_C0 COMB_KAPPA_C1 COMB_KAPPA_C2 COMB_KAPPA_C3 BUNCH_SEL DESK_EMF_WEIGHT_FILE
set +u; source "${DIJET_ANA}/setup.sh" > /dev/null || die "setup.sh failed"; set -u
S=/sphenix/tg/tg01/jets/tmengel/ppg14
CLASSES=${1:-0 1 2 3}
DATA=${2:-${S}/desk03_aaJES_20261217/data_v2/unfold_input_rhonf_emf_div.root}
BASE=${FEEDUP_BASE:-${S}/final_v2_feedup_20261228/lead20}
EFF_SRC=${S}/desk03_aaJES_20261217/data_v2/efficiency/probability_hists_AA_r03_rhonf_emf_div_notube.root
CFG=${DIJET_ANA}/configs/unfolding_feedup_v1/LEAD20/binning_AA.config
export SUMET_SIGNAL_HIST='h_sumeTue_signal_c%d'
export SUMET_SIGNAL_FILE=${DIJET_ANA}/output/calibrations/response_weights/data_targets_signal_v1.root
export UNFOLD_EFF_FILE=${EFF_SRC}
export DIJET_CONFIG_PATH="$(dirname "${CFG}")" AUAU_CONFIG="${CFG}"
for f in "${DATA}" "${EFF_SRC}" "${SUMET_SIGNAL_FILE}" "${CFG}"; do [ -s "${f}" ] || die "missing ${f}"; done
grep -q "^reco_leading_bin_buffer: 5" "${CFG}" || die "${CFG} is not the LEAD20 config"
[ -e "${BASE}" ] && [ ! -d "${BASE}" ] && die "${BASE} exists and is not a directory"
mkdir -p "${BASE}/unfolding_hists" "${BASE}/logs"
[ -s "${BASE}/unfolding_hists/probability_hists_AA_r03.root" ] || cp "${EFF_SRC}" "${BASE}/unfolding_hists/probability_hists_AA_r03.root"
cmp -s "${EFF_SRC}" "${BASE}/unfolding_hists/probability_hists_AA_r03.root" || die "efficiency file differs"
W=${_CONDOR_SCRATCH_DIR:-$(mktemp -d /tmp/feedup_lead20.XXXXXX)}
A=${W}/macros; mkdir -p "${A}"
cp "${DIJET_ANA}"/macros/analysis/unfolding/*.{C,cxx,h} "${A}/" 2> /dev/null || true
[ -s "${A}/makeUnfoldingHists_v3.C" ] || die "macros not staged"
export ROOT_INCLUDE_PATH="${A}:${DIJET_ANA}/macros/analysis/unfolding:${OFFLINE_MAIN}/rootmacros:${OFFLINE_MAIN}/include:${ROOT_INCLUDE_PATH:-}"
cd "${BASE}"
for C in ${CLASSES}
do
    log "class ${C}: data stage on ${DATA}"
    root -l -q -b "${A}/makeUnfoldingHists_v3.C(3, ${C}, \"${CFG}\", \"${DATA}\")" > "logs/datastage_cent${C}.log" 2>&1 || die "class ${C}: data stage"
    grep -q "^EFF_PER_PAIR: 1" "logs/datastage_cent${C}.log" || die "class ${C}: no per-pair efficiency"
    grep -q "^Reco 1: 20.85" "logs/datastage_cent${C}.log" || die "class ${C}: reco leading cut is not 20.85 GeV"
    [ -s "unfolding_hists/unfolding_hists_preload_AA_cent_${C}_r03_nominal.root" ] || die "class ${C}: no preload file"
done
log "done"
