#!/usr/bin/env bash
# septladder_rawpt_v1.sh (2026-12-22): September ladder (docs/SEPT_LADDER.md), element E6 on the data side. Rewrites the sub1 unfolding
# input with jet_pT := jet_raw_pT (macros/preprocessing/data/septladder_rawpt_v1.C); every other branch and h_mb_cent unchanged.
# Input ${FINAL_STORE}/data/unfold_input_sub1_emf_div.root (read only). The event preselection of that file acted on the corrected pT,
# which is above the raw pT, so no event with a raw leading jet above 25 GeV is missing.
# Output ${SEPTLADDER_STORE}/data_raw/unfold_input_sub1_rawpt.root (written in scratch, then copied). Nothing is overwritten.
# Usage: septladder_rawpt_v1.sh [maxev]   (maxev for tests only)
set -o pipefail   # no -u: sphenix_setup.sh uses unset variables
fail() { echo "ERROR: septladder_rawpt_v1 $*"; exit 1; }
log() { echo "$(date '+%F %T') $*"; }
MAXEV=${1:--1}
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export DIJET_ANA="$(cd "${script_dir}/../.." && pwd)" DIJET_SETUP_QUIET=1
[ -n "${FINAL_STORE:-}" ] && [ -n "${SEPTLADDER_STORE:-}" ] || fail "FINAL_STORE and SEPTLADDER_STORE must be set"
for s in "${FINAL_STORE}" "${SEPTLADDER_STORE}"; do case ${s} in */PPG-14_final_20261217|*/final_v2_20261221) fail "${s} is a published store" ;; esac; done
[ "${SEPTLADDER_STORE}" != "${FINAL_STORE}" ] || fail "SEPTLADDER_STORE must not be the sub1 store"
source "${DIJET_ANA}/setup.sh" < /dev/null > /dev/null 2>&1 || fail "setup.sh"
IN=${FINAL_STORE}/data/unfold_input_sub1_emf_div.root; [ -s "${IN}" ] || fail "no ${IN}"
OUT=${SEPTLADDER_STORE}/data_raw/unfold_input_sub1_rawpt.root; [ -e "${OUT}" ] && fail "${OUT} exists"
mkdir -p "$(dirname "${OUT}")" || fail "mkdir"
SCR=${_CONDOR_SCRATCH_DIR:-$(mktemp -d)}; cd "${SCR}" || fail "no scratch"
cp "${DIJET_ANA}/macros/preprocessing/data/septladder_rawpt_v1.C" . || fail "copy macro"
log "$(hostname -s): ${IN} -> ${OUT} (maxev ${MAXEV})"
root -l -b -q "septladder_rawpt_v1.C+(\"${IN}\", \"${SCR}/rawpt.root\", ${MAXEV})" > rawpt.log 2>&1; RC=$?
tail -5 rawpt.log
[ ${RC} -eq 0 ] && [ -s rawpt.root ] || fail "septladder_rawpt_v1.C (exit ${RC})"
cp rawpt.root "${OUT}.tmp" && mv "${OUT}.tmp" "${OUT}" || fail "write ${OUT}"
rm -f rawpt.root; log "OK ${OUT}"
