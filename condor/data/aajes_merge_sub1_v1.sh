#!/usr/bin/env bash
# aajes_merge_sub1_v1.sh (2026-12-22): aajes_merge_v1.sh for the chunks of aajes_chunk_sub1_v1.sh: collection from JET_COLL (default sub1)
# in the file names and passed to subleading_eff.C (v1 runs it with its default, rhonf). FINAL_STORE must be set and not a published store.
# Output AAJES_OUT/{unfold_input,dijetnt}_${JET_COLL}_emf_div.root and AAJES_OUT/efficiency/probability_hists_AA_r03_${JET_COLL}_emf_div_notube.root.
# NCHUNKS (default 358) is the expected file count. --- header of v1 follows ---
# aajes_merge_v1.sh (2026-12-17): merge of the 358 chunks of aajes_chunk_v1.sh (unfold input and dijet
# ntuple), then the sub-leading jet efficiency (macros/preprocessing/efficiency/subleading_eff.C) into AAJES_OUT/efficiency. Port of
# condor_aajes/aajes_merge_v2.sh (cluster 1216870, made data_v2). Nothing is overwritten.
set -o pipefail
fail() { echo "ERROR: aajes_merge_sub1_v1 $*"; exit 1; }
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export DIJET_ANA="$(cd "${script_dir}/../.." && pwd)" DIJET_SETUP_QUIET=1
COLL=${JET_COLL:-sub1}; NCH=${NCHUNKS:-358}
[ -n "${FINAL_STORE:-}" ] || fail "FINAL_STORE not set"
case ${FINAL_STORE} in */PPG-14_final_20261217|*/final_v2_20261221) fail "FINAL_STORE ${FINAL_STORE} is a published store" ;; esac
source "${DIJET_ANA}/setup.sh" < /dev/null > /dev/null 2>&1 || fail "setup.sh"
O=${AAJES_OUT:?AAJES_OUT (configs/paths/data.env)}
for f in ${O}/unfold_input_${COLL}_emf_div.root ${O}/dijetnt_${COLL}_emf_div.root ${O}/efficiency; do [ -e "${f}" ] && fail "${f} exists"; done
SCR=${_CONDOR_SCRATCH_DIR:-$(mktemp -d)}; cd "${SCR}" || fail "scratch"
for k in unfold_input dijetnt
do
    ls ${O}/${k}/${k}_*_${COLL}_emf_div.root > ${k}.list; n=$(wc -l < ${k}.list); [ "${n}" -eq ${NCH} ] || fail "${k}: ${n} files"
    hadd -f -k ${k}.root @${k}.list > hadd_${k}.log 2>&1 || { tail -3 hadd_${k}.log; fail "hadd ${k}"; }
    cp ${k}.root "${O}/${k}_${COLL}_emf_div.root.tmp" && mv "${O}/${k}_${COLL}_emf_div.root.tmp" "${O}/${k}_${COLL}_emf_div.root" || fail "write ${k}"
    echo "$(date '+%T') merged ${k} (${n} files)"
done
cp "${DIJET_ANA}/macros/preprocessing/efficiency/subleading_eff.C" . || fail "copy subleading_eff.C"; mkdir -p eff
root -l -b -q "subleading_eff.C+(\"${O}/dijetnt_${COLL}_emf_div.root\", \"eff\", \"${COLL}\")" > eff.log 2>&1 || { tail -3 eff.log; fail "efficiency"; }
mkdir -p ${O}/efficiency; cp eff/* ${O}/efficiency/ || fail "write efficiency"; ls ${O}/efficiency; echo "$(date '+%F %T') OK"
