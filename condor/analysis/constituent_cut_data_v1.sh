#!/usr/bin/env bash
# constituent_cut_data_v1.sh (PPG-14, 2026-12-29): data and minimum-bias HIJING fills of the constituent-cut feasibility look
# (macro macros/analysis/crosschecks/constituent_cut_tree_v1.C): jet-level variables of minimum-bias jets and of the sub-leading jets of
# analysis pairs (signal window, sideband), jet rates above threshold under the cuts.
#   constituent_cut_data_v1.sh data <job> <njobs> <stride>   data trees anatree_v5: every <stride>-th file of the sorted list, job <job> of <njobs>
#   constituent_cut_data_v1.sh mb   <job> <njobs>            minimum-bias HIJING trees mbtree_v1 (unscaled towers), job <job> of <njobs>
# Required: CC_STORE (writes ${CC_STORE}/<mode>/<mode>_<job>.root; nothing is overwritten). Optional: CC_CONFIG, CC_MAXFILES, CC_MAXEV.
# Files are copied to scratch first (direct tg01 reads are slow, see the brain's computing notes).
set -euo pipefail
log() { echo "[$(date '+%F %T')] $*"; }
fail() { echo "ERROR: constituent_cut_data_v1 $*"; exit 1; }
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export DIJET_ANA="$(cd "${script_dir}/../.." && pwd)" DIJET_SETUP_QUIET=1
MODE=${1:?Usage: constituent_cut_data_v1.sh data|mb <job> <njobs> [stride]}
JOB=${2:?job index}; NJOBS=${3:?number of jobs}; STRIDE=${4:-1}
set +u; source "${DIJET_ANA}/setup.sh" < /dev/null > /dev/null 2>&1 || fail "setup.sh failed"; set -u
CC_STORE=${CC_STORE:?set CC_STORE (output directory)}
CONFIG=${CC_CONFIG:-${DIJET_ANA}/configs/unfolding_final_v2/binning_AA.config}
MAXEV=${CC_MAXEV:--1}
export ROOT_INCLUDE_PATH=${OFFLINE_MAIN}/rootmacros:${DIJET_ANA}/src:${DIJET_ANA}/src/dijetana:${ROOT_INCLUDE_PATH:-}
for f in "${AAJES_FILE}" "${CONFIG}"; do [ -s "${f}" ] || fail "no ${f}"; done
case ${MODE} in
    data) INDIR=/sphenix/tg/tg01/jets/tmengel/ppg14/remake_20261211_calo004/data_v002; PAT='anatree_v5_*.root'; ISDATA=1 ;;
    mb)   INDIR=/sphenix/tg/tg01/jets/tmengel/ppg14/remake_20261211_calo004/mdc2_mb_tree_v1_unscaled; PAT='mbtree_v1_*.root'; ISDATA=0 ;;
    *)    fail "unknown mode ${MODE}" ;;
esac
OUTF=${CC_STORE}/${MODE}/${MODE}_$(printf %03d "${JOB}").root
mkdir -p "${CC_STORE}/${MODE}" || fail "cannot create ${CC_STORE}/${MODE}"
[ -e "${OUTF}" ] && { log "${OUTF} exists, not overwritten"; exit 0; }
SCR=${_CONDOR_SCRATCH_DIR:-$(mktemp -d)}/cc_${MODE}_${JOB}; mkdir -p "${SCR}/in"; cd "${SCR}" || fail "no scratch"
ls "${INDIR}"/${PAT} | sort | awk -v s="${STRIDE}" 'NR % s == 1 || s == 1' | awk -v j="${JOB}" -v n="${NJOBS}" '(NR - 1) % n == j' > files.all
[ -s files.all ] || fail "no files"
if [ -n "${CC_MAXFILES:-}" ]; then head -n "${CC_MAXFILES}" files.all > files.sel; else cp files.all files.sel; fi
: > files.list
while read -r f; do cp "${f}" in/ || fail "stage-in ${f}"; echo "${PWD}/in/$(basename "${f}")" >> files.list; done < files.sel
log "${MODE} job ${JOB}/${NJOBS}: $(wc -l < files.list) files, $(du -sh in | cut -f1) staged; $(hostname -s)"
cp "${DIJET_ANA}/macros/analysis/crosschecks/constituent_cut_tree_v1.C" . || fail "cannot copy the macro"
root -l -b -q "constituent_cut_tree_v1.C+(\"files.list\",\"out.root\",${ISDATA},\"${AAJES_FILE}\",\"${CONFIG}\",${MAXEV})" > tree.log 2>&1 || { tail -5 tree.log; fail "fill"; }
grep -q "^ERROR" tree.log && { grep "^ERROR" tree.log; fail "fill"; }
grep -E "^events read|in-situ divisor at" tree.log
cp out.root "${OUTF}.tmp" && mv "${OUTF}.tmp" "${OUTF}" || fail "cannot write ${OUTF}"
rm -rf in
log "wrote ${OUTF}"
