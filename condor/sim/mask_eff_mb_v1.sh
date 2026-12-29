#!/usr/bin/env bash
# mask_eff_mb_v1.sh (PPG-14, 2026-12-28): Poisson sub-leading efficiency of the SIMULATION from its own minimum-bias HIJING jets,
# derived exactly as the data efficiency (macros/preprocessing/efficiency/subleading_eff.C on the h_caljets / h_calevt
# histograms). The histograms come from macros/analysis/crosschecks/mask_eff_mb_sim_v1.C on the 100 MDC2 minimum-bias trees
# (mdc2_mb_tree_v1_unscaled), in four smearing variants of the unmatched-jet rule of the response (nosmear, jer, ue, smear).
#   mask_eff_mb_v1.sh
# Required: CC_STORE (writes ${CC_STORE}/mb/; stops if it exists). Optional: CC_MAXFILES (first n trees, for a test).
set -euo pipefail
log() { echo "[$(date '+%F %T')] $*"; }
fail() { echo "ERROR: mask_eff_mb_v1 $*"; exit 1; }
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export DIJET_ANA="$(cd "${script_dir}/../.." && pwd)" DIJET_SETUP_QUIET=1
set +u; source "${DIJET_ANA}/setup.sh" < /dev/null > /dev/null 2>&1 || fail "setup.sh failed"; set -u
CC_STORE=${CC_STORE:?set CC_STORE (output directory)}
MBDIR=/sphenix/tg/tg01/jets/tmengel/ppg14/remake_20261211_calo004/mdc2_mb_tree_v1_unscaled
JER_HIST=h_jer_smear_r03_EMfracJES_nominal
export ROOT_INCLUDE_PATH=${OFFLINE_MAIN}/rootmacros:${DIJET_ANA}/src/dijetana:${DIJET_ANA}/macros/analysis/crosschecks:${DIJET_ANA}/macros/analysis/unfolding:${ROOT_INCLUDE_PATH:-}
for f in "${AAJES_FILE}" "${UE_TABLE}" "${JER_FILE}"; do [ -s "${f}" ] || fail "no ${f}"; done
OUTD=${CC_STORE}/mb
[ -e "${OUTD}" ] && fail "${OUTD} exists, not overwritten"
SCR=${_CONDOR_SCRATCH_DIR:-$(mktemp -d)}/mb; mkdir -p "${SCR}/in"; cd "${SCR}" || fail "no scratch"
ls "${MBDIR}"/mbtree_v1_*.root | sort > files.all; [ -s files.all ] || fail "no trees in ${MBDIR}"
if [ -n "${CC_MAXFILES:-}" ]; then head -n "${CC_MAXFILES}" files.all > files.src; else cp files.all files.src; fi
: > files.list; while read -r f; do cp "${f}" in/ || fail "stage-in ${f}"; echo "${PWD}/in/$(basename "${f}")" >> files.list; done < files.src
log "$(wc -l < files.list) trees staged ($(du -sh in | cut -f1)); $(hostname -s)"
cp "${DIJET_ANA}/macros/analysis/crosschecks/mask_eff_mb_sim_v1.C" "${DIJET_ANA}/macros/preprocessing/efficiency/subleading_eff.C" . || fail "cannot copy the macros"
mkdir -p out
root -l -b -q "mask_eff_mb_sim_v1.C+(\"files.list\",\"out/mbsim\",\"${AAJES_FILE}\",\"${UE_TABLE}\",\"${JER_FILE}\",\"${JER_HIST}\",-1)" > mb.log 2>&1 || { tail -5 mb.log; fail "mask_eff_mb_sim_v1"; }
grep -q "^ERROR" mb.log && { grep "^ERROR" mb.log; fail "mask_eff_mb_sim_v1"; }
tail -3 mb.log
for v in nosmear jer ue smear; do
    [ -s "out/mbsim_${v}.root" ] || fail "no out/mbsim_${v}.root"
    root -l -b -q "subleading_eff.C+(\"out/mbsim_${v}.root\",\"out\",\"rhonf\",\"sim_${v}\")" > eff_${v}.log 2>&1 || { tail -5 eff_${v}.log; fail "subleading_eff ${v}"; }
done
cp mb.log eff_*.log out/
mkdir -p "${OUTD}.tmp" && cp out/* "${OUTD}.tmp/" && mv "${OUTD}.tmp" "${OUTD}" || fail "cannot write ${OUTD}"
log "wrote ${OUTD}"
