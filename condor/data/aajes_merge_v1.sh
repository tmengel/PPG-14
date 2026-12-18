#!/usr/bin/env bash
# aajes_merge_v1.sh (full-analysis, 2026-12-17, ppg14 worker w1): merge of the 358 chunks of aajes_chunk_v1.sh (unfold input and dijet
# ntuple), then the sub-leading jet efficiency (macros/preprocessing/efficiency/subleading_eff.C) into AAJES_OUT/efficiency. Port of
# desks/work-sphnxuser03/condor_aajes/aajes_merge_v2.sh (cluster 1216870, made data_v2). Nothing is overwritten.
set -o pipefail
fail() { echo "ERROR: aajes_merge_v1 $*"; exit 1; }
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export DIJET_ANA="$(cd "${script_dir}/../.." && pwd)" DIJET_SETUP_QUIET=1
source "${DIJET_ANA}/setup.sh" < /dev/null > /dev/null 2>&1 || fail "setup.sh"
O=${AAJES_OUT:?AAJES_OUT (configs/paths/data.env)}
for f in ${O}/unfold_input_rhonf_emf_div.root ${O}/dijetnt_rhonf_emf_div.root ${O}/efficiency; do [ -e "${f}" ] && fail "${f} exists"; done
SCR=${_CONDOR_SCRATCH_DIR:-$(mktemp -d)}; cd "${SCR}" || fail "scratch"
for k in unfold_input dijetnt
do
    ls ${O}/${k}/${k}_*_rhonf_emf_div.root > ${k}.list; n=$(wc -l < ${k}.list); [ "${n}" -eq 358 ] || fail "${k}: ${n} files"
    hadd -f -k ${k}.root @${k}.list > hadd_${k}.log 2>&1 || { tail -3 hadd_${k}.log; fail "hadd ${k}"; }
    cp ${k}.root "${O}/${k}_rhonf_emf_div.root.tmp" && mv "${O}/${k}_rhonf_emf_div.root.tmp" "${O}/${k}_rhonf_emf_div.root" || fail "write ${k}"
    echo "$(date '+%T') merged ${k} (${n} files)"
done
cp "${DIJET_ANA}/macros/preprocessing/efficiency/subleading_eff.C" . || fail "copy subleading_eff.C"; mkdir -p eff
root -l -b -q "subleading_eff.C+(\"${O}/dijetnt_rhonf_emf_div.root\", \"eff\")" > eff.log 2>&1 || { tail -3 eff.log; fail "efficiency"; }
mkdir -p ${O}/efficiency; cp eff/* ${O}/efficiency/ || fail "write efficiency"; ls ${O}/efficiency; echo "$(date '+%F %T') OK"
