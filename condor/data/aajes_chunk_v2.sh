#!/usr/bin/env bash
# aajes_chunk_v2.sh (2026-12-21): aajes_chunk_v1.sh for the cross check of the residual Au+Au JES below 25 GeV (review item B11).
# One chunk (<= 40 analysis-tree segments of one run) is staged once and processed for each treatment in B11_LOW (default
# "unity map") with macros/preprocessing/data/data_tree_v3.C and macros/preprocessing/efficiency/dijet_ntuple_v3.C (argument aajes_low).
# "unity": c = 1 below 25 GeV; "map": the stored map down to 10 GeV. Data only; the simulation is untouched.
# Usage: aajes_chunk_v2.sh <main|nine> <run> <chunk>. Environment: B11_OUT (required, a new directory on tg01), AAJES_FILE.
# Outputs B11_OUT/<low>/{unfold_input,dijetnt}/<k>_<run>_<chunk>_rhonf_emf_div.root; existing outputs are skipped, nothing is overwritten.
set -o pipefail   # no -u: sphenix_setup.sh uses unset variables
fail() { echo "ERROR: aajes_chunk_v2 $*"; exit 1; }
G=${1:?Usage: aajes_chunk_v2.sh <main|nine> <run> <chunk>}; RUN=${2:?run}; CH=${3:?chunk}
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export DIJET_ANA="$(cd "${script_dir}/../.." && pwd)" DIJET_SETUP_QUIET=1
source "${DIJET_ANA}/setup.sh" < /dev/null > /dev/null 2>&1 || fail "setup.sh"
O=${B11_OUT:?B11_OUT}; LOWS=${B11_LOW:-unity map}
[ -s "${AAJES_FILE}" ] || fail "no ${AAJES_FILE}"
case ${G} in main) CT="" ;; nine) CT=${CENT_TABLE_NINE}; [ -s "${CT}" ] || fail "no ${CT}" ;; *) fail "group ${G}" ;; esac
LIST=${DIJET_ANA}/condor/lists/data/aajes_chunks_v1/chunks/${G}_${RUN}_${CH}.txt; [ -s "${LIST}" ] || fail "no ${LIST}"
TODO=""
for L in ${LOWS}
do
    [ -e "${O}/${L}/unfold_input/unfold_input_${RUN}_${CH}_rhonf_emf_div.root" ] && [ -e "${O}/${L}/dijetnt/dijetnt_${RUN}_${CH}_rhonf_emf_div.root" ] || TODO="${TODO} ${L}"
done
[ -n "${TODO}" ] || { echo "all outputs exist, nothing to do"; exit 0; }
SCR=${_CONDOR_SCRATCH_DIR:-$(mktemp -d)}; cd "${SCR}" || fail "no scratch"; mkdir -p in; : > segments.list
echo "$(date '+%F %T') $(hostname -s) ${G} run ${RUN} chunk ${CH}: $(wc -l < "${LIST}") segments, treatments:${TODO}"
while read -r r seg
do
    f=${DATA_TREES_MAIN}/${DATA_TREE_PREFIX}_${r}_${seg}.root; [ ${G} = nine ] && f=${DATA_TREES_NINE}/${DATA_TREE_PREFIX}_${r}_${seg}.root
    [ -s "${f}" ] || fail "missing ${f}"; cp "${f}" in/ || fail "stage-in ${f}"; echo "${PWD}/in/$(basename "${f}")" >> segments.list
done < "${LIST}"
NEXP=$(wc -l < segments.list); echo "$(date '+%T') staged ${NEXP}"
cp "${DIJET_ANA}/macros/preprocessing/data/data_tree_v3.C" "${DIJET_ANA}/macros/preprocessing/efficiency/dijet_ntuple_v3.C" . || fail "copy macro"
for L in ${TODO}
do
    OUTF=${O}/${L}/unfold_input/unfold_input_${RUN}_${CH}_rhonf_emf_div.root; OUTN=${O}/${L}/dijetnt/dijetnt_${RUN}_${CH}_rhonf_emf_div.root
    mkdir -p "${O}/${L}/unfold_input" "${O}/${L}/dijetnt" || fail "mkdir"
    root -l -b -q "data_tree_v3.C+(\"segments.list\", \"dt_${L}\", \"rhonf\", \"${CT}\", \"${AAJES_FILE}\", \"${L}\")" > data_tree_${L}.log 2>&1; RC=$?
    grep -q "^done: ${NEXP} files" data_tree_${L}.log && [ ${RC} -eq 0 ] || { tail -5 data_tree_${L}.log; fail "data_tree_v3 ${L} (exit ${RC})"; }
    grep "^done\|^centrality\|residual\|in-situ" data_tree_${L}.log
    root -l -b -q "dijet_ntuple_v3.C+(\"segments.list\", \"nt_${L}\", \"rhonf\", \"${CT}\", \"${AAJES_FILE}\", \"${L}\")" > ntuple_${L}.log 2>&1; RC=$?
    grep -q "files, .* minimum-bias events" ntuple_${L}.log && [ ${RC} -eq 0 ] || { tail -5 ntuple_${L}.log; fail "dijet_ntuple_v3 ${L} (exit ${RC})"; }
    grep "minimum-bias\|residual" ntuple_${L}.log; [ -s nt_${L}_emf_div.root ] || fail "no nt_${L}_emf_div.root"; [ -s dt_${L}_rhonf_emf_div.root ] || fail "no dt output"
    [ -e "${OUTF}" ] || { cp dt_${L}_rhonf_emf_div.root "${OUTF}.tmp" && mv "${OUTF}.tmp" "${OUTF}" || fail "write ${OUTF}"; }
    [ -e "${OUTN}" ] || { cp nt_${L}_emf_div.root "${OUTN}.tmp" && mv "${OUTN}.tmp" "${OUTN}" || fail "write ${OUTN}"; }
    echo "$(date '+%F %T') OK ${OUTF}"
done
rm -rf in
