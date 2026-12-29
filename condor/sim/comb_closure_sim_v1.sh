#!/usr/bin/env bash
# comb_closure_sim_v1.sh (PPG-14, 2026-12-23): reco-level closure of the combinatoric subtraction in simulation on the response of the
# final chain (final_v2), all entries (no even / odd split). Copy of condor/sim/kappasim_A2wv16.sh with three changes:
#   - one fill on all entries (CC_PARITY unset) instead of the two halves;
#   - configuration configs/unfolding_final_v2/binning_AA.config (bins, cuts, samples, cross sections of the final result);
#   - event counts of the stored nominal response sets (a2w_aajes_is_20261217/response_sets/nom_emf_rhonf/nevents.txt).
# Per sample: macros/preprocessing/matching/sim_match_calib_v2.C with the arguments of condor/sim/match_aajes_v1.sh (set nom:
# calibrated pT x residual Au+Au JES of AAJES_FILE, JER h_jer_smear_r03_EMfracJES_nominal of JER_FILE, UE term of UE_TABLE at the
# HIJING-only sum E_T), the matched tree keeps all reco jets; then macros/analysis/crosschecks/comb_closure_fill_v11.C with
# CC_CENTMODE 3 (class cut x z-vertex x sum-E_T reweight of CC_RWDIR) and scale 0 (no injected flow).
#   comb_closure_sim_v1.sh "<Sample>[+<Sample>...]"   (Jet5 Jet10 Jet10n Jet10m Jet15 Jet15n Jet20 Jet30 Jet40 Jet50 jet10 jet20 jet30)
# Required: CC_STORE (writes ${CC_STORE}/fill/<name>.root; nothing is overwritten), CC_RWDIR (run directory with centrality/ vertex/ sumeT/).
# Optional: CC_CONFIG, CC_NEVENTS, CC_MAXFILES (first n files, for a test), CC_MAXRATIO (spike cut, default 2.5 as the halves).
set -euo pipefail
log() { echo "[$(date '+%F %T')] $*"; }
fail() { echo "ERROR: comb_closure_sim_v1 $*"; exit 1; }
stage() { local list=$1 dir=$2 f; mkdir -p "${dir}"; : > "${list}.local"; while read -r f; do cp "${f}" "${dir}/" || fail "stage-in ${f}"; echo "${PWD}/${dir}/$(basename "${f}")" >> "${list}.local"; done < "${list}"; mv "${list}.local" "${list}"; }
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export DIJET_ANA="$(cd "${script_dir}/../.." && pwd)" DIJET_SETUP_QUIET=1
SAMPLES=${1:?Usage: comb_closure_sim_v1.sh "<Sample>[+<Sample>...]"}; SAMPLES=${SAMPLES//[+,]/ }
set +u; source "${DIJET_ANA}/setup.sh" < /dev/null > /dev/null 2>&1 || fail "setup.sh failed"; set -u
CC_STORE=${CC_STORE:?set CC_STORE (output directory)}
RWDIR=${CC_RWDIR:?set CC_RWDIR (run directory with the centrality / vertex / sumeT reweights)}
export CC_MAXRATIO=${CC_MAXRATIO:-2.5}
export CC_CENTMODE=3
unset CC_PARITY
CONFIG=${CC_CONFIG:-${DIJET_ANA}/configs/unfolding_final_v2/binning_AA.config}
NEVENTS=${CC_NEVENTS:-/sphenix/tg/tg01/jets/tmengel/ppg14/remake_20261211_calo004/a2w_aajes_is_20261217/response_sets/nom_emf_rhonf/nevents.txt}
JER_HIST=h_jer_smear_r03_EMfracJES_nominal
export ROOT_INCLUDE_PATH=${DIJET_ANA}/macros/analysis/pp:${ROOT_INCLUDE_PATH:-}
for f in "${AAJES_FILE}" "${UE_TABLE}" "${JER_FILE}" "${CONFIG}" "${NEVENTS}"; do [ -s "${f}" ] || fail "no ${f}"; done
one_sample()
{
    case ${SAMPLE} in Jet5) NM=jet5 ;; Jet10) NM=jet10e ;; Jet10n) NM=jet10n ;; Jet10m) NM=jet10m ;; Jet15) NM=jet15e ;; Jet15n) NM=jet15n ;;
                      Jet20) NM=jet20e ;; Jet30) NM=jet30e ;; Jet40) NM=jet40e ;; Jet50) NM=jet50e ;; jet10|jet20|jet30) NM=${SAMPLE} ;; *) fail "unknown sample ${SAMPLE}" ;; esac
    case ${SAMPLE} in jet*) INDIR=${MDC2_DIR}; PFX=mdc2_v4; HIJ=${HIJ_MDC2} ;; *) INDIR=${EMBED_DIR}; PFX=embed_v3; HIJ=${HIJ_EMB} ;; esac
    local TAG=${CC_TAG:-}
    OUTF=${CC_STORE}/fill/${NM}${TAG}.root
    mkdir -p "${CC_STORE}/fill" || fail "cannot create ${CC_STORE}/fill"
    [ -e "${OUTF}" ] && { log "${OUTF} exists, not overwritten, skipped"; return 0; }
    SCR=${_CONDOR_SCRATCH_DIR:-$(mktemp -d)}/${SAMPLE}; mkdir -p "${SCR}"; cd "${SCR}" || fail "no scratch"
    ls "${INDIR}"/${PFX}_${SAMPLE}_*.root 2> /dev/null | sort > files.all; [ -s files.all ] || fail "no files of ${SAMPLE} in ${INDIR}"
    if [ -n "${CC_MAXFILES:-}" ]; then head -n "${CC_MAXFILES}" files.all > files.list; else cp files.all files.list; fi
    while read -r f; do b=$(basename "${f}"); h=${HIJ}/hijsumet_${b#${PFX}_}; [ -s "${h}" ] || fail "no friend ${h}"; echo "${h}"; done < files.list > hij.list || exit 1
    log "${SAMPLE} (${NM}): $(wc -l < files.list) files, JER ${JER_HIST}, UE term ${UE_TABLE}, residual ${AAJES_FILE}; $(hostname -s)"
    stage files.list in; stage hij.list inh; log "staged $(du -sh in | cut -f1) + $(du -sh inh | cut -f1)"
    cp "${DIJET_ANA}/macros/preprocessing/matching/sim_match_calib_v2.C" "${DIJET_ANA}/macros/analysis/crosschecks/comb_closure_fill_v11.C" . || fail "cannot copy the macros"
    root -l -b -q "sim_match_calib_v2.C+(\"files.list\",\"matched.root\",\"rhonf\",\"emf\",-1,0,1,0,0,0,0,\"hij.list\",\"sumeT_hij_dat\",1,\"${UE_TABLE}\",\"${JER_FILE}\",\"${JER_HIST}\",\"${AAJES_FILE}\")" > match.log 2>&1 || { tail -5 match.log; fail "match of ${SAMPLE}"; }
    [ -s matched.root ] && ! grep -q "^ERROR" match.log || { tail -5 match.log; fail "match of ${SAMPLE}"; }
    tail -1 match.log
    rm -rf in inh
    root -l -b -q "comb_closure_fill_v11.C+(\"matched.root\",\"${NM}\",\"${CONFIG}\",\"${NEVENTS}\",\"${RWDIR}\",\"fill.root\",-1,\"0\")" > fill.log 2>&1 || { tail -5 fill.log; fail "fill of ${SAMPLE}"; }
    grep -q "^ERROR" fill.log && { grep "^ERROR" fill.log; fail "fill of ${SAMPLE}"; }
    grep -q "^CC_PARITY -1" fill.log || fail "fill: parity split active"
    grep -q "^CC_CENTMODE 3" fill.log || fail "fill: class-cut weighting not active"
    grep -E "^sample|^events read|^spike" fill.log
    cp fill.root "${OUTF}.tmp" && mv "${OUTF}.tmp" "${OUTF}" || fail "cannot write ${OUTF}"
    log "wrote ${OUTF}"
    rm -f matched.root
}
for SAMPLE in ${SAMPLES}; do ( one_sample ) || exit 1; done
log "all done: ${SAMPLES}"
