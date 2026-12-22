#!/usr/bin/env bash
# aajes_merge_v2.sh (2026-12-21): aajes_merge_v1.sh for one treatment of the B11 cross check: merge of the 358 chunks of
# aajes_chunk_v2.sh in B11_OUT/<low>, then the sub-leading jet efficiency (subleading_eff.C) into B11_OUT/<low>/efficiency.
# Usage: aajes_merge_v2.sh <unity|map>. Nothing is overwritten.
set -o pipefail
fail() { echo "ERROR: aajes_merge_v2 $*"; exit 1; }
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export DIJET_ANA="$(cd "${script_dir}/../.." && pwd)" DIJET_SETUP_QUIET=1
source "${DIJET_ANA}/setup.sh" < /dev/null > /dev/null 2>&1 || fail "setup.sh"
L=${1:?Usage: aajes_merge_v2.sh <unity|map>}; O=${B11_OUT:?B11_OUT}/${L}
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
