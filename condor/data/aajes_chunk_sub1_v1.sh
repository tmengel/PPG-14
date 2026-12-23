#!/usr/bin/env bash
# aajes_chunk_sub1_v1.sh (2026-12-22): aajes_chunk_v1.sh with the jet collection from JET_COLL (default sub1) instead of the hard-coded
# rhonf, for the sub1 cross check of final_v2 (docs/SUB1_CROSSCHECK.md). Same macros (data_tree_v2.C, dijet_ntuple_v2.C take the collection),
# chunks, centrality tables and checks. Differences from v1: (1) collection; (2) AAJES_FILE defaults to the residual JES of the collection,
# ${FINAL_STORE}/calibrations/aa_residual_jes/aa_residual_jes_${JET_COLL}_v1.root (AAJES_COLL_FILE overrides it); (3) FINAL_STORE must be
# set and must not be a published store; (4) output names carry the collection: AAJES_OUT/{unfold_input,dijetnt}/<k>_<run>_<chunk>_${JET_COLL}_emf_div.root.
# The in-situ factor (configs/analysis.config, 0.9311) is the rhonf one and is NOT re-derived.
# Usage: aajes_chunk_sub1_v1.sh <main|nine> <run> <chunk>
# --- header of v1 follows ---
# aajes_chunk_v1.sh (2026-12-17): data stage of the A2W_AAJES_IS nominal for one chunk (<= 40 analysis-tree
# segments of one run). Port of condor_aajes/aajes_data_job_v2.sh, the script that made desk03_aaJES_20261217/data_v2
# (cluster 1216869): segments staged to scratch, then macros/preprocessing/data/data_tree_v2.C (unfolding input) and
# macros/preprocessing/efficiency/dijet_ntuple_v2.C (dijet ntuple for the SLE), both with jet pT = c(class, pT0, f_EM) x pT0, pT0 = calib / in-situ
# (file, 0.9311). The nine late runs use the neighbour centrality table (CENT_TABLE_NINE), as perrun.sh.
# Usage: aajes_chunk_v1.sh <main|nine> <run> <chunk>; chunk files condor/lists/data/aajes_chunks_v1/chunks/<grp>_<run>_<chunk>.txt ("run seg").
# Environment: AAJES_FILE (default output/calibrations/aa_residual_jes/aa_residual_jes_v1.root), AAJES_OUT (default
# ${FINAL_STORE}/data). Outputs AAJES_OUT/{unfold_input,dijetnt}/<k>_<run>_<chunk>_rhonf_emf_div.root; nothing is overwritten.
set -o pipefail   # no -u: sphenix_setup.sh uses unset variables
fail() { echo "ERROR: aajes_chunk_sub1_v1 $*"; exit 1; }
G=${1:?Usage: aajes_chunk_sub1_v1.sh <main|nine> <run> <chunk>}; RUN=${2:?run}; CH=${3:?chunk}
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export DIJET_ANA="$(cd "${script_dir}/../.." && pwd)" DIJET_SETUP_QUIET=1
COLL=${JET_COLL:-sub1}
[ -n "${FINAL_STORE:-}" ] || fail "FINAL_STORE not set"
case ${FINAL_STORE} in */PPG-14_final_20261217|*/final_v2_20261221) fail "FINAL_STORE ${FINAL_STORE} is a published store" ;; esac
source "${DIJET_ANA}/setup.sh" < /dev/null > /dev/null 2>&1 || fail "setup.sh"
# AAJES_OUT: configs/paths/data.env (${FINAL_STORE}/data). AAJES_FILE: the residual JES of this collection (not the default of data.env)
AAJES_FILE=${AAJES_COLL_FILE:-${FINAL_STORE}/calibrations/aa_residual_jes/aa_residual_jes_${COLL}_v1.root}
echo "collection ${COLL}, residual JES ${AAJES_FILE}, output ${AAJES_OUT}"
[ -s "${AAJES_FILE}" ] || fail "no ${AAJES_FILE}"
case ${G} in main) CT="" ;; nine) CT=${CENT_TABLE_NINE}; [ -s "${CT}" ] || fail "no ${CT}" ;; *) fail "group ${G}" ;; esac
LIST=${DIJET_ANA}/condor/lists/data/aajes_chunks_v1/chunks/${G}_${RUN}_${CH}.txt; [ -s "${LIST}" ] || fail "no ${LIST}"
OUTF=${AAJES_OUT}/unfold_input/unfold_input_${RUN}_${CH}_${COLL}_emf_div.root; [ -e "${OUTF}" ] && fail "${OUTF} exists"
OUTN=${AAJES_OUT}/dijetnt/dijetnt_${RUN}_${CH}_${COLL}_emf_div.root; [ -e "${OUTN}" ] && fail "${OUTN} exists"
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
root -l -b -q "data_tree_v2.C+(\"segments.list\", \"dt\", \"${COLL}\", \"${CT}\", \"${AAJES_FILE}\")" > data_tree.log 2>&1; RC=$?
grep -q "^done: ${NEXP} files" data_tree.log && [ ${RC} -eq 0 ] || { tail -5 data_tree.log; fail "data_tree_v2 (exit ${RC})"; }
grep "^done\|^centrality\|residual\|in-situ" data_tree.log
root -l -b -q "dijet_ntuple_v2.C+(\"segments.list\", \"nt\", \"${COLL}\", \"${CT}\", \"${AAJES_FILE}\")" > ntuple.log 2>&1; RC=$?
grep -q "files, .* minimum-bias events" ntuple.log && [ ${RC} -eq 0 ] || { tail -5 ntuple.log; fail "dijet_ntuple_v2 (exit ${RC})"; }
grep "minimum-bias" ntuple.log; [ -s nt_emf_div.root ] || fail "no nt_emf_div.root"; [ -s dt_${COLL}_emf_div.root ] || fail "no output"
cp dt_${COLL}_emf_div.root "${OUTF}.tmp" && mv "${OUTF}.tmp" "${OUTF}" || fail "write ${OUTF}"
cp nt_emf_div.root "${OUTN}.tmp" && mv "${OUTN}.tmp" "${OUTN}" || fail "write ${OUTN}"
rm -rf in; echo "$(date '+%F %T') OK ${OUTF}"
