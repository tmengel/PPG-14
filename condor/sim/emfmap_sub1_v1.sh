#!/usr/bin/env bash
# emfmap_sub1_v1.sh (2026-12-22): response maps for the residual Au+Au JES of a jet collection other than rhonf (sub1 cross check of
# final_v2, docs/SUB1_CROSSCHECK.md). Port of desks/work-sphnxuser03/condor_prior/emfmap_job.sh (made the stored rhonf maps
# output/calibrations/aa_residual_jes/emf_response_maps_merged_v1.root) with macros/calibrations/aa_residual_jes/emf_response_maps_v2.C
# (collection argument) instead of l28_emf_maps_v1.C; file selection, staging and pT ranges as there.
# Usage: emfmap_sub1_v1.sh <dir below N> <prefix> <Sample> <ptlo> <pthi> <part> <nparts>
# Environment: JET_COLL (default sub1), FINAL_STORE (required, not the published store). Output
# ${FINAL_STORE}/calibrations/aa_residual_jes/emfmap_${JET_COLL}/emfmap_<Sample>_<part>.root; nothing is overwritten.
set -o pipefail   # no -u: sphenix_setup.sh uses unset variables
fail() { echo "ERROR: emfmap_sub1_v1 $*"; exit 1; }
DIR=${1:?Usage: emfmap_sub1_v1.sh <dir> <prefix> <Sample> <ptlo> <pthi> <part> <nparts>}; PFX=${2:?}; S=${3:?}; LO=${4:?}; HI=${5:?}; PART=${6:?}; NPART=${7:?}
COLL=${JET_COLL:-sub1}
[ -n "${FINAL_STORE:-}" ] || fail "FINAL_STORE not set"
case ${FINAL_STORE} in */PPG-14_final_20261217|*/final_v2_20261221) fail "FINAL_STORE ${FINAL_STORE} is a published store" ;; esac
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export DIJET_ANA="$(cd "${script_dir}/../.." && pwd)" DIJET_SETUP_QUIET=1
source "${DIJET_ANA}/setup.sh" < /dev/null > /dev/null 2>&1 || fail "setup.sh"
OD=${FINAL_STORE}/calibrations/aa_residual_jes/emfmap_${COLL}; OUTF=${OD}/emfmap_${S}_${PART}.root
mkdir -p "${OD}" || fail "mkdir ${OD}"; [ -e "${OUTF}" ] && fail "${OUTF} exists"
SCR=${_CONDOR_SCRATCH_DIR:-$(mktemp -d)}; cd "${SCR}" || fail "no scratch"; mkdir -p in
ls ${N}/${DIR}/${PFX}_${S}_*.root | awk -v p=${PART} -v n=${NPART} '(NR-1)%n==p' > src.list; [ -s src.list ] || fail "no files"
[ -n "${EMFMAP_MAXFILES:-}" ] && { head -n "${EMFMAP_MAXFILES}" src.list > src.tmp; mv src.tmp src.list; }
while read -r f; do cp "${f}" in/ || fail "stage-in ${f}"; done < src.list; ls ${PWD}/in/*.root > files.list
echo "$(date '+%F %T') $(hostname -s) ${COLL} ${S} part ${PART}/${NPART}: staged $(du -sh in | cut -f1), $(wc -l < files.list) files"
cp "${DIJET_ANA}/macros/calibrations/aa_residual_jes/emf_response_maps_v2.C" . || fail "copy"
root -l -b -q "emf_response_maps_v2.C+(\"files.list\",\"out.root\",${LO},${HI},\"${COLL}\")" > run.log 2>&1 || { tail -5 run.log; fail "run"; }
grep -q "^emf_response_maps_v2: collection ${COLL}," run.log && [ -s out.root ] || { tail -5 run.log; fail "no output"; }
grep '^emf_response_maps_v2' run.log; cp out.root "${OUTF}.tmp" && mv "${OUTF}.tmp" "${OUTF}" || fail "write ${OUTF}"
rm -rf in; echo "$(date '+%F %T') OK ${OUTF}"
