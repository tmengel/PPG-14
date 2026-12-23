#!/usr/bin/env bash
# aajes_fit_sub1_v1.sh (2026-12-22): hadd of the 18 map parts of emfmap_sub1_v1.job, then the residual Au+Au JES fit
# macros/calibrations/aa_residual_jes/aa_residual_jes_v1.C (collection independent; it made the stored rhonf aa_residual_jes_v1.root
# from the hadd of the desk03 parts). Short (minutes): run locally or as aajes_fit_sub1_v1.job.
# Environment: JET_COLL (default sub1), FINAL_STORE (required), EMFMAP_NPARTS (default 18). Output in
# ${FINAL_STORE}/calibrations/aa_residual_jes/: emf_response_maps_merged_${JET_COLL}.root, aa_residual_jes_${JET_COLL}_v1.{root,txt}
# (the AAJES_FILE of the data and matching stages of this collection). Nothing is overwritten.
set -o pipefail
fail() { echo "ERROR: aajes_fit_sub1_v1 $*"; exit 1; }
COLL=${JET_COLL:-sub1}; NPARTS=${EMFMAP_NPARTS:-18}
[ -n "${FINAL_STORE:-}" ] || fail "FINAL_STORE not set"
case ${FINAL_STORE} in */PPG-14_final_20261217|*/final_v2_20261221) fail "FINAL_STORE ${FINAL_STORE} is a published store" ;; esac
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export DIJET_ANA="$(cd "${script_dir}/../.." && pwd)" DIJET_SETUP_QUIET=1
source "${DIJET_ANA}/setup.sh" < /dev/null > /dev/null 2>&1 || fail "setup.sh"
O=${FINAL_STORE}/calibrations/aa_residual_jes; MAPS=${O}/emf_response_maps_merged_${COLL}.root; OUT=${O}/aa_residual_jes_${COLL}_v1
for f in "${MAPS}" "${OUT}.root" "${OUT}.txt"; do [ -e "${f}" ] && fail "${f} exists"; done
SCR=${_CONDOR_SCRATCH_DIR:-$(mktemp -d)}; cd "${SCR}" || fail "scratch"
ls ${O}/emfmap_${COLL}/emfmap_*.root > parts.list 2>/dev/null; n=$(wc -l < parts.list); [ "${n}" -eq "${NPARTS}" ] || fail "${n} map parts, expected ${NPARTS}"
hadd -f maps.root @parts.list > hadd.log 2>&1 || { tail -3 hadd.log; fail "hadd"; }
cp "${DIJET_ANA}/macros/calibrations/aa_residual_jes/aa_residual_jes_v1.C" . || fail "copy"
root -l -b -q "aa_residual_jes_v1.C+(\"maps.root\",\"jes.root\",\"jes.txt\")" > fit.log 2>&1 || { tail -5 fit.log; fail "fit"; }
[ -s jes.root ] && [ -s jes.txt ] || { tail -5 fit.log; fail "no fit output"; }
cp maps.root "${MAPS}.tmp" && mv "${MAPS}.tmp" "${MAPS}" && cp jes.root "${OUT}.root.tmp" && mv "${OUT}.root.tmp" "${OUT}.root" && cp jes.txt "${OUT}.txt" && cp fit.log "${OUT}_fit.log" || fail "write"
echo "$(date '+%F %T') OK ${OUT}.root (${n} parts, collection ${COLL})"
