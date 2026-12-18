#!/usr/bin/env bash
# Cross check, not part of the result chain: reco-level closure of the combinatoric subtraction, one simulation sample per job.
#   1. macros/preprocessing/matching/sim_match_calib.C with the settings of the nominal response (condor/sim/match.sh, set nom:
#      rhonf, EM-fraction JES, flat JER ${JER_FLAT}, seed 1, UE term of ${UE_TERM_DIR}) on the embedding / MDC2 skims.
#      The matched tree keeps ALL reco jets (the response pair trees keep matched jets only, so they have no combinatoric pairs).
#   2. macros/analysis/crosschecks/comb_closure_fill.C: data selection, sample weights, delta phi per class, reco bin and pair category.
# Writes only ${CC_STORE}/<name>.root (small histogram file); the matched tree stays in the job scratch.
# The fill macro weights the events with the vertex and sum-E_T reweights of the run directory CC_RWDIR, not with the
# z-vertex x centrality weight of the nominal response. Not rerun after the cleanup of 2026-12-15.
#   comb_closure.sh <Sample>    (Jet5 Jet10 Jet10n Jet10m Jet15 Jet15n Jet20 Jet30 Jet40 Jet50 jet10 jet20 jet30)
# Overrides: CC_STORE, CC_CONFIG, CC_NEVENTS, CC_RWDIR, CC_MAXFILES (first n files, for a test).
set -euo pipefail
log() { echo "[$(date '+%F %T')] $*"; }
fail() { echo "ERROR: comb_closure $*"; exit 1; }
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export DIJET_ANA="${DIJET_ANA:-$(cd "${script_dir}/../.." && pwd)}"
SAMPLE=${1:?Usage: comb_closure.sh <Sample>}
export DIJET_SETUP_QUIET=1
set +u; source "${DIJET_ANA}/setup.sh" > /dev/null 2>&1 || fail "setup.sh failed"; set -u
CC_STORE=${CC_STORE:-${N}/comb_closure}
CONFIG=${CC_CONFIG:-${AUAU_CONFIG}}
NEVENTS=${CC_NEVENTS:-${UNFOLD_SIM_BASE}/${NOMINAL_SET}/nevents.txt}
RWDIR=${CC_RWDIR:-${UNFOLD_RUN_BASE}/A1_scaled/perbin/one_update_perbin}
case ${SAMPLE} in
    Jet5) NM=jet5 ;; Jet10) NM=jet10e ;; Jet10n) NM=jet10n ;; Jet10m) NM=jet10m ;; Jet15) NM=jet15e ;; Jet15n) NM=jet15n ;;
    Jet20) NM=jet20e ;; Jet30) NM=jet30e ;; Jet40) NM=jet40e ;; Jet50) NM=jet50e ;; jet10|jet20|jet30) NM=${SAMPLE} ;;
    *) fail "unknown sample ${SAMPLE}" ;;
esac
case ${SAMPLE} in
    jet*) CHAIN=mdc2; INDIR=${MDC2_SKIMS};  PFX=mdc2_v4 ;;
    *)    CHAIN=emb;  INDIR=${EMBED_SKIMS}; PFX=embed_v3 ;;
esac
UEFILE=${UE_TERM_DIR}/ueterm_${CHAIN}_nom.txt
UE=$(sed -n 's/.*UE term //p' "${UEFILE}" | head -1)
[ -n "${UE}" ] || fail "no UE term in ${UEFILE}"
[ -s "${NEVENTS}" ] || fail "no ${NEVENTS}"
mkdir -p "${CC_STORE}" || fail "cannot create ${CC_STORE}"
OUTF=${CC_STORE}/${NM}.root
[ -e "${OUTF}" ] && fail "${OUTF} exists, not overwritten"
SCR=${_CONDOR_SCRATCH_DIR:-$(mktemp -d)}
cd "${SCR}" || fail "no scratch"
ls "${INDIR}"/${PFX}_${SAMPLE}_*.root 2> /dev/null | sort > files.all
[ -s files.all ] || fail "no files of ${SAMPLE} in ${INDIR}"
if [ -n "${CC_MAXFILES:-}" ]; then head -n "${CC_MAXFILES}" files.all > files.list; else cp files.all files.list; fi
log "${SAMPLE} (${NM}): $(wc -l < files.list) files, sigma ${JER_FLAT}, UE term ${UE}; $(hostname -s)"
cp "${DIJET_ANA}/macros/preprocessing/matching/sim_match_calib.C" "${DIJET_ANA}/macros/analysis/crosschecks/comb_closure_fill.C" . || fail "cannot copy the macros"
root -l -b -q "sim_match_calib.C+(\"files.list\",\"matched.root\",\"rhonf\",-1,${JER_FLAT},1,${UE})" > match.log 2>&1 || { tail -5 match.log; fail "match of ${SAMPLE}"; }
[ -s matched.root ] && ! grep -q "^ERROR" match.log || { tail -5 match.log; fail "match of ${SAMPLE}"; }
tail -1 match.log
root -l -b -q "comb_closure_fill.C+(\"matched.root\",\"${NM}\",\"${CONFIG}\",\"${NEVENTS}\",\"${RWDIR}\",\"fill.root\")" > fill.log 2>&1 || { tail -5 fill.log; fail "fill of ${SAMPLE}"; }
grep -q "^ERROR" fill.log && { grep "^ERROR" fill.log; fail "fill of ${SAMPLE}"; }
grep -E "^sample|^events read" fill.log
cp fill.root "${OUTF}.tmp" && mv "${OUTF}.tmp" "${OUTF}" || fail "cannot write ${OUTF}"
log "wrote ${OUTF}"
