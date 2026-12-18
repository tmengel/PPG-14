#!/usr/bin/env bash
# Merge of the per-run files of the 127 runs and the sub-leading jet efficiency.
#   merge.sh
# Reads the per-run unfolding inputs and dijet ntuples (rhonf, emf_div) of every run of the two job lists from
# $DATA_PERRUN_MAIN and $DATA_PERRUN_NINE; every per-run file must exist in exactly one of them and the number of runs
# must be $DATA_NRUNS. Writes below $DATA_MERGED (configs/paths/data.env):
#   unfold_input_rhonf_emf_div.root, dijetnt_rhonf_emf_div.root   (hadd -f -k)
#   efficiency/                                                  (subleading_eff.C on the merged ntuple)
#   runs_merged.txt
# Written as .tmp, then moved; an existing file is not overwritten.
set -o pipefail
fail() { echo "ERROR: merge $*"; exit 1; }
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export DIJET_ANA="${DIJET_ANA:-$(cd "${script_dir}/../.." && pwd)}"
export DIJET_SETUP_QUIET=1
source "${DIJET_ANA}/setup.sh" || fail "setup.sh failed"
D=${DATA_MERGED}
SCR=${_CONDOR_SCRATCH_DIR:-$(mktemp -d)}; cd "${SCR}" || fail "no scratch"
for j in "${DATA_JOBS_MAIN}" "${DATA_JOBS_NINE}"; do [ -s "${j}" ] || fail "no job list ${j}"; awk '{print $1+0}' "${j}"; done | sort -u > runs.list
NRUNS=$(wc -l < runs.list); [ "${NRUNS}" -eq "${DATA_NRUNS}" ] || fail "job lists have ${NRUNS} runs, expected ${DATA_NRUNS}"
echo "$(date '+%F %T') $(hostname -s) merge of ${NRUNS} runs from ${DATA_PERRUN_MAIN} and ${DATA_PERRUN_NINE} into ${D}"

# locate every per-run file: exactly one source directory must have it
find_one()  # <subdirectory> <file name> -> path
{
    local hits=() s
    for s in "${DATA_PERRUN_MAIN}" "${DATA_PERRUN_NINE}"; do [ -s "${s}/$1/$2" ] && hits+=( "${s}/$1/$2" ); done
    [ ${#hits[@]} -eq 1 ] && { echo "${hits[0]}"; return 0; }
    echo "ERROR: $2 found ${#hits[@]} times" >&2; return 1
}
nbad=0; : > unfold_input.list; : > dijetnt.list
while read -r run; do
    find_one unfold_input "unfold_input_${run}_rhonf_emf_div.root" >> unfold_input.list || nbad=$((nbad + 1))
    find_one dijetnt "dijetnt_${run}_rhonf_emf_div.root" >> dijetnt.list || nbad=$((nbad + 1))
done < runs.list
[ "${nbad}" -eq 0 ] || fail "${nbad} per-run files missing or duplicated, nothing merged"

EFF=${D}/efficiency
for f in "${D}/unfold_input_rhonf_emf_div.root" "${D}/dijetnt_rhonf_emf_div.root" "${EFF}"/probability_hists_AA_r03_rhonf_emf_div_{notube,main_notube}.root; do
    [ -e "${f}" ] && fail "${f} exists, not overwritten"
done
mkdir -p "${EFF}" || fail "cannot create ${EFF}"
merge_one()  # <list> <output>
{
    hadd -f -k merged.root @"$1" > hadd.log 2>&1 || { tail -3 hadd.log; echo "ERROR: hadd failed for $2"; return 1; }
    cp merged.root "$2.tmp" && mv "$2.tmp" "$2" && echo "-> $2 ($(wc -l < "$1") files)"; rm -f merged.root
}
merge_one unfold_input.list "${D}/unfold_input_rhonf_emf_div.root" || fail "merge of the unfolding input"
merge_one dijetnt.list "${D}/dijetnt_rhonf_emf_div.root" || fail "merge of the dijet ntuple"
[ -e "${D}/runs_merged.txt" ] || cp runs.list "${D}/runs_merged.txt"

cp "${DIJET_ANA}/macros/preprocessing/efficiency/subleading_eff.C" . || fail "cannot copy subleading_eff.C"
mkdir -p eff
root -l -b -q "subleading_eff.C+(\"${D}/dijetnt_rhonf_emf_div.root\", \"eff\")" > eff.log 2>&1 || { tail -3 eff.log; fail "efficiency"; }
for f in eff/*; do cp "${f}" "${EFF}/$(basename "${f}").tmp" && mv "${EFF}/$(basename "${f}").tmp" "${EFF}/$(basename "${f}")" || fail "cannot write ${f}"; done
echo "$(date '+%F %T') OK merged ${NRUNS} runs into ${D}"
