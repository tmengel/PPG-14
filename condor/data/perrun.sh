#!/usr/bin/env bash
# Per-run data pass: unfolding input tree and dijet ntuple of one run from its analysis trees, all segments in one job.
#   perrun.sh <main|nine> <run>
#     data_tree.C    -> <per-run directory>/unfold_input/unfold_input_<run>_rhonf_emf_div.root
#     dijet_ntuple.C -> <per-run directory>/dijetnt/dijetnt_<run>_rhonf_emf_div.root
# main = the 118 runs (centrality of the CDB), nine = the nine late runs (centrality class from the calibration of the
# nearest neighbour run, table $CENT_TABLE_NINE; the job fails if no event was re-assigned).
# Job list, tree directory and per-run directory of the group: configs/paths/data.env. The job fails if a segment tree of
# the run is missing or empty. Outputs are written as .tmp and moved; an existing file is not overwritten.
set -o pipefail
fail() { echo "ERROR: perrun $*"; exit 1; }
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export DIJET_ANA="${DIJET_ANA:-$(cd "${script_dir}/../.." && pwd)}"
GROUP=${1:?Usage: perrun.sh <main|nine> <run>}
RUN=$((10#${2:?Usage: perrun.sh <main|nine> <run>}))
export DIJET_SETUP_QUIET=1
source "${DIJET_ANA}/setup.sh" || fail "setup.sh failed"
case "${GROUP}" in
    main) JOBS=${DATA_JOBS_MAIN}; TREES=${DATA_TREES_MAIN}; OUT=${DATA_PERRUN_MAIN}; CENT_TABLE="" ;;
    nine) JOBS=${DATA_JOBS_NINE}; TREES=${DATA_TREES_NINE}; OUT=${DATA_PERRUN_NINE}; CENT_TABLE=${CENT_TABLE_NINE} ;;
    *) fail "group ${GROUP} is not main or nine" ;;
esac
[ -s "${JOBS}" ] || fail "no job list ${JOBS}"
[ -z "${CENT_TABLE}" ] || [ -s "${CENT_TABLE}" ] || fail "no centrality table ${CENT_TABLE}"
echo "$(date '+%F %T') $(hostname -s) run ${RUN}, release $(basename "${OFFLINE_MAIN}"), local libraries ${INSTALLDIR}"
SCR=${_CONDOR_SCRATCH_DIR:-$(mktemp -d)}; cd "${SCR}" || fail "no scratch"

# segment trees of the run
NEXP=0; NHAVE=0; : > segments.list
while read -r r seg rest; do
    [ "$((10#${r}))" = "${RUN}" ] || continue
    NEXP=$((NEXP + 1)); f=${TREES}/${DATA_TREE_PREFIX}_${r}_${seg}.root
    if [ -s "${f}" ]; then NHAVE=$((NHAVE + 1)); echo "${f}" >> segments.list; else echo "missing ${f}"; fi
done < "${JOBS}"
[ "${NEXP}" -gt 0 ] || fail "run ${RUN} is not in ${JOBS}"
[ "${NHAVE}" -eq "${NEXP}" ] || fail "run ${RUN}: ${NHAVE} trees of ${NEXP} segments"

UI=${OUT}/unfold_input/unfold_input_${RUN}_rhonf_emf_div.root
DN=${OUT}/dijetnt/dijetnt_${RUN}_rhonf_emf_div.root
for f in "${UI}" "${DN}"; do [ -e "${f}" ] && fail "${f} exists, not overwritten"; done
mkdir -p "${OUT}/unfold_input" "${OUT}/dijetnt" || fail "cannot create the output directories"
cp "${DIJET_ANA}/macros/preprocessing/data/data_tree.C" "${DIJET_ANA}/macros/preprocessing/efficiency/dijet_ntuple.C" . || fail "cannot copy the macros"
echo "job list ${JOBS}, trees ${TREES}/${DATA_TREE_PREFIX}_*, output ${OUT}, centrality table ${CENT_TABLE:-none}"

root -l -b -q "data_tree.C+(\"segments.list\", \"dt\", \"rhonf\", \"${CENT_TABLE}\")" > data_tree.log 2>&1; RC=$?
grep -q "^done: ${NEXP} files" data_tree.log && [ ${RC} -eq 0 ] || { tail -5 data_tree.log; fail "data_tree of run ${RUN} (exit ${RC})"; }
grep "^done" data_tree.log
root -l -b -q "dijet_ntuple.C+(\"segments.list\", \"nt\", \"rhonf\", \"${CENT_TABLE}\")" > ntuple.log 2>&1; RC=$?
grep -q "files, .* minimum-bias events" ntuple.log && [ ${RC} -eq 0 ] || { tail -5 ntuple.log; fail "dijet_ntuple of run ${RUN} (exit ${RC})"; }
grep "minimum-bias" ntuple.log
if [ -n "${CENT_TABLE}" ]; then
    grep -q "^centrality of run ${RUN} from" data_tree.log && grep -q "^centrality re-assigned for [1-9]" data_tree.log || fail "run ${RUN}: no centrality re-assigned (not in ${CENT_TABLE}?)"
    grep -q "^centrality re-assigned for [1-9]" ntuple.log || fail "run ${RUN}: no centrality re-assigned in the ntuple"
    grep "^centrality" data_tree.log
fi
[ -s dt_rhonf_emf_div.root ] || fail "no dt_rhonf_emf_div.root"
[ -s nt_emf_div.root ] || fail "no nt_emf_div.root"
cp dt_rhonf_emf_div.root "${UI}.tmp" && mv "${UI}.tmp" "${UI}" || fail "cannot write ${UI}"
cp nt_emf_div.root "${DN}.tmp" && mv "${DN}.tmp" "${DN}" || fail "cannot write ${DN}"
echo "$(date '+%F %T') OK run ${RUN}, ${NEXP} segments"
