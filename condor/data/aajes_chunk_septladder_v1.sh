#!/usr/bin/env bash
# aajes_chunk_septladder_v1.sh (2026-12-22): September ladder (docs/SEPT_LADDER.md), element E5 on the data side: aajes_chunk_sub1_v1.sh
# (collection sub1, same chunks, macros, centrality tables and checks) WITHOUT the residual Au+Au JES (aajes_file empty) and WITHOUT the
# in-situ correction (ANALYSIS_CONFIG_OVERRIDE = configs/unfolding_septladder_v1/analysis_noinsitu.config: INSITU_SOURCE constant,
# INSITU_DIVISOR 1.0, set after setup.sh, which unsets it). Jet pT = EM-fraction-calibrated pT as stored in the analysis trees.
# Usage: aajes_chunk_septladder_v1.sh <main|nine> <run> <chunk>
# Environment: FINAL_STORE (paths of setup.sh; read only), SEPTLADDER_STORE. Output ${SEPTLADDER_STORE}/data_noaajes/{unfold_input,dijetnt}/
# <k>_<run>_<chunk>_sub1_emf_div.root ("emf_div" kept so that the merge and the unfolding find the usual names). Nothing is overwritten.
set -o pipefail   # no -u: sphenix_setup.sh uses unset variables
fail() { echo "ERROR: aajes_chunk_septladder_v1 $*"; exit 1; }
G=${1:?Usage: aajes_chunk_septladder_v1.sh <main|nine> <run> <chunk>}; RUN=${2:?run}; CH=${3:?chunk}
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export DIJET_ANA="$(cd "${script_dir}/../.." && pwd)" DIJET_SETUP_QUIET=1
COLL=sub1
[ -n "${FINAL_STORE:-}" ] && [ -n "${SEPTLADDER_STORE:-}" ] || fail "FINAL_STORE and SEPTLADDER_STORE must be set"
for s in "${FINAL_STORE}" "${SEPTLADDER_STORE}"; do case ${s} in */PPG-14_final_20261217|*/final_v2_20261221) fail "${s} is a published store" ;; esac; done
[ "${SEPTLADDER_STORE}" != "${FINAL_STORE}" ] || fail "SEPTLADDER_STORE must not be the sub1 store"
source "${DIJET_ANA}/setup.sh" < /dev/null > /dev/null 2>&1 || fail "setup.sh"
export ANALYSIS_CONFIG_OVERRIDE=${DIJET_ANA}/configs/unfolding_septladder_v1/analysis_noinsitu.config
[ -s "${ANALYSIS_CONFIG_OVERRIDE}" ] || fail "no ${ANALYSIS_CONFIG_OVERRIDE}"
AAJES_OUT=${SEPTLADDER_STORE}/data_noaajes
echo "collection ${COLL}, no residual JES, in-situ override ${ANALYSIS_CONFIG_OVERRIDE}, output ${AAJES_OUT}"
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
root -l -b -q "data_tree_v2.C+(\"segments.list\", \"dt\", \"${COLL}\", \"${CT}\", \"\")" > data_tree.log 2>&1; RC=$?
grep -q "^done: ${NEXP} files" data_tree.log && [ ${RC} -eq 0 ] || { tail -5 data_tree.log; fail "data_tree_v2 (exit ${RC})"; }
root -l -b -q "dijet_ntuple_v2.C+(\"segments.list\", \"nt\", \"${COLL}\", \"${CT}\", \"\")" > ntuple.log 2>&1; RC=$?
grep -q "files, .* minimum-bias events" ntuple.log && [ ${RC} -eq 0 ] || { tail -5 ntuple.log; fail "dijet_ntuple_v2 (exit ${RC})"; }
# the switches must be visible in both logs: override read, no in-situ function, no residual JES
for l in data_tree.log ntuple.log
do
    grep -q "^analysis config override ${ANALYSIS_CONFIG_OVERRIDE}" ${l} || fail "${l}: override not read"
    grep -q "in-situ divisor\|^in-situ correction:" ${l} && fail "${l}: in-situ function used"
    grep -q "Au+Au residual JES from" ${l} && fail "${l}: residual JES used"
done
grep "^done\|^centrality\|override" data_tree.log; grep "minimum-bias" ntuple.log
[ -s nt_emf_div.root ] || fail "no nt_emf_div.root"; [ -s dt_${COLL}_emf_div.root ] || fail "no output"
cp dt_${COLL}_emf_div.root "${OUTF}.tmp" && mv "${OUTF}.tmp" "${OUTF}" || fail "write ${OUTF}"
cp nt_emf_div.root "${OUTN}.tmp" && mv "${OUTN}.tmp" "${OUTN}" || fail "write ${OUTN}"
rm -rf in; echo "$(date '+%F %T') OK ${OUTF}"
