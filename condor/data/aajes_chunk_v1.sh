#!/usr/bin/env bash
# aajes_chunk_v1.sh (full-analysis, 2026-12-17, ppg14 worker w1): data stage of the A2W_AAJES_IS nominal for one chunk (<= 40 analysis-tree
# segments of one run). Port of desks/work-sphnxuser03/condor_aajes/aajes_data_job_v2.sh, the script that made desk03_aaJES_20261217/data_v2
# (cluster 1216869): segments staged to scratch, then macros/preprocessing/data/data_tree_v2.C (unfolding input) and
# macros/preprocessing/efficiency/dijet_ntuple_v2.C (dijet ntuple for the SLE), both with jet pT = c(class, pT0, f_EM) x pT0, pT0 = calib / in-situ
# (file, 0.9311). The nine late runs use the neighbour centrality table (CENT_TABLE_NINE), as perrun.sh.
# Usage: aajes_chunk_v1.sh <main|nine> <run> <chunk>; chunk files condor/lists/data/aajes_chunks_v1/chunks/<grp>_<run>_<chunk>.txt ("run seg").
# Environment: AAJES_FILE (default output/calibrations/aa_residual_jes/aa_residual_jes_v1.root), AAJES_OUT (default
# ${FINAL_STORE}/data). Outputs AAJES_OUT/{unfold_input,dijetnt}/<k>_<run>_<chunk>_rhonf_emf_div.root; nothing is overwritten.
set -o pipefail   # no -u: sphenix_setup.sh uses unset variables
fail() { echo "ERROR: aajes_chunk_v1 $*"; exit 1; }
G=${1:?Usage: aajes_chunk_v1.sh <main|nine> <run> <chunk>}; RUN=${2:?run}; CH=${3:?chunk}
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export DIJET_ANA="$(cd "${script_dir}/../.." && pwd)" DIJET_SETUP_QUIET=1
source "${DIJET_ANA}/setup.sh" < /dev/null > /dev/null 2>&1 || fail "setup.sh"
# AAJES_FILE and AAJES_OUT: configs/paths/data.env
[ -s "${AAJES_FILE}" ] || fail "no ${AAJES_FILE}"
case ${G} in main) CT="" ;; nine) CT=${CENT_TABLE_NINE}; [ -s "${CT}" ] || fail "no ${CT}" ;; *) fail "group ${G}" ;; esac
LIST=${DIJET_ANA}/condor/lists/data/aajes_chunks_v1/chunks/${G}_${RUN}_${CH}.txt; [ -s "${LIST}" ] || fail "no ${LIST}"
OUTF=${AAJES_OUT}/unfold_input/unfold_input_${RUN}_${CH}_rhonf_emf_div.root; [ -e "${OUTF}" ] && fail "${OUTF} exists"
OUTN=${AAJES_OUT}/dijetnt/dijetnt_${RUN}_${CH}_rhonf_emf_div.root; [ -e "${OUTN}" ] && fail "${OUTN} exists"
mkdir -p "${AAJES_OUT}/unfold_input" "${AAJES_OUT}/dijetnt" || fail "mkdir"
SCR=${_CONDOR_SCRATCH_DIR:-$(mktemp -d)}; cd "${SCR}" || fail "no scratch"; mkdir -p in; : > segments.list
echo "$(date '+%F %T') $(hostname -s) ${G} run ${RUN} chunk ${CH}: $(wc -l < "${LIST}") segments"
while read -r r seg
do
    f=${DATA_TREES_MAIN}/${DATA_TREE_PREFIX}_${r}_${seg}.root; [ ${G} = nine ] && f=${DATA_TREES_NINE}/${DATA_TREE_PREFIX}_${r}_${seg}.root
    [ -s "${f}" ] || fail "missing ${f}"; cp "${f}" in/ || fail "stage-in ${f}"; echo "${PWD}/in/$(basename "${f}")" >> segments.list
done < "${LIST}"
NEXP=$(wc -l < segments.list); echo "$(date '+%T') staged ${NEXP}"
cp "${DIJET_ANA}/macros/preprocessing/data/data_tree_v2.C" "${DIJET_ANA}/macros/preprocessing/efficiency/dijet_ntuple_v2.C" . || fail "copy macro"
root -l -b -q "data_tree_v2.C+(\"segments.list\", \"dt\", \"rhonf\", \"${CT}\", \"${AAJES_FILE}\")" > data_tree.log 2>&1; RC=$?
grep -q "^done: ${NEXP} files" data_tree.log && [ ${RC} -eq 0 ] || { tail -5 data_tree.log; fail "data_tree_v2 (exit ${RC})"; }
grep "^done\|^centrality\|residual\|in-situ" data_tree.log
root -l -b -q "dijet_ntuple_v2.C+(\"segments.list\", \"nt\", \"rhonf\", \"${CT}\", \"${AAJES_FILE}\")" > ntuple.log 2>&1; RC=$?
grep -q "files, .* minimum-bias events" ntuple.log && [ ${RC} -eq 0 ] || { tail -5 ntuple.log; fail "dijet_ntuple_v2 (exit ${RC})"; }
grep "minimum-bias" ntuple.log; [ -s nt_emf_div.root ] || fail "no nt_emf_div.root"; [ -s dt_rhonf_emf_div.root ] || fail "no output"
cp dt_rhonf_emf_div.root "${OUTF}.tmp" && mv "${OUTF}.tmp" "${OUTF}" || fail "write ${OUTF}"
cp nt_emf_div.root "${OUTN}.tmp" && mv "${OUTN}.tmp" "${OUTN}" || fail "write ${OUTN}"
rm -rf in; echo "$(date '+%F %T') OK ${OUTF}"
