#!/usr/bin/env bash
# HIJING-only sum E_T friends of embed_v002 / embed_v002_unscaled (step 4a of 12-13, ppg14 lead 25): macros/preprocessing/sim/hijsumet_merge_v2.C
# on one group of the 2014 embedding blocks (block k of lists/sim/hijsumet_v1/jobs_all.txt, in order, goes to group k mod NGROUPS).
# Reco parts: embed_v002_hijsumet_parts, except the 129 Jet10m (block, part) of lists/sim/hijsumet_v1/jobs_jet10m_fix.txt, which are taken
# from embed_v002_hijsumet_parts_fix (the copies in the main directory have the octal bug: bad_parts_jet10m_octal.txt). The parts of
# the group are linked into one scratch directory (every expected part must exist, else the job stops before merging).
# Truth: all 46 truth_v2_*.root of embed_v002_hijtruth_v2 (the job stops if any is missing); join (HIJING segment = segment / 2, evtseq).
#   hijsumet_merge_v2.sh <group> <ngroups> <output directory>
# Output <output directory>/hijsumet_<block>.root (tree hij, entry order of T); an existing output is an error of the macro (not overwritten).
set -eo pipefail   # no -u: the sPHENIX setup scripts use unset variables
G=${1:?Usage: hijsumet_merge_v2.sh <group> <ngroups> <output directory>}
NG=${2:?ngroups}
OUTDIR=${3:?output directory}
: "${DIJET_ANA:?set by the job file}"
source "${DIJET_ANA}/configs/paths/store.env"   # N
# inputs, each can be set in the environment (a remake: the new directories of hijsumet_v1.sh / hijsumet_truth_v2.sh; HIJ_PARTS_FIX empty = no fix directory)
PARTS=${HIJ_PARTS:-${N}/embed_v002_hijsumet_parts}
PARTS_FIX=${HIJ_PARTS_FIX-${N}/embed_v002_hijsumet_parts_fix}
TRUTH=${HIJ_TRUTH_EMB:-${N}/embed_v002_hijtruth_v2}
L=${DIJET_ANA}/lists/sim/hijsumet_v1
source /opt/sphenix/core/bin/sphenix_setup.sh -n ana.589 > /dev/null 2>&1
log() { echo "$(date '+%F %T') $*"; }
cd "${_CONDOR_SCRATCH_DIR:-$(mktemp -d)}"
ntruth=$(ls "${TRUTH}"/truth_v2_??.root 2> /dev/null | wc -l)
[ "${ntruth}" -eq 46 ] || { echo "ERROR: ${ntruth} of 46 truth files in ${TRUTH}"; exit 1; }
ls "${TRUTH}"/truth_v2_??.root > truth.list
# blocks of this group and their parts
awk '!seen[$2]++ {print $2}' "${L}/jobs_all.txt" | awk -v g="${G}" -v n="${NG}" '(NR - 1) % n == g' > blocks.txt
[ -s blocks.txt ] || { echo "ERROR: no blocks for group ${G} of ${NG}"; exit 1; }
mkdir parts
missing=0
while read -r block; do
    while read -r _ b p _; do
        f=hij_${b}_p${p}.root
        if [ -n "${PARTS_FIX}" ] && grep -q "^Jet10m ${b} ${p} " "${L}/jobs_jet10m_fix.txt"; then src=${PARTS_FIX}/${f}; else src=${PARTS}/${f}; fi
        if [ -s "${src}" ]; then ln -s "${src}" "parts/${f}"; else echo "missing ${src}"; missing=$((missing + 1)); fi
    done < <(awk -v b="${block}" '$2 == b' "${L}/jobs_all.txt")
done < blocks.txt
[ "${missing}" -eq 0 ] || { echo "ERROR: ${missing} reco parts missing for group ${G}"; exit 1; }
log "$(hostname -s) group ${G}/${NG}: $(wc -l < blocks.txt) blocks, $(ls parts | wc -l) parts ($(ls -l parts | grep -c _fix/) from the fix directory), ${ntruth} truth files"
mkdir -p "${OUTDIR}"
cp "${DIJET_ANA}/macros/preprocessing/sim/hijsumet_merge_v2.C" .
rc=0
root -l -b -q "hijsumet_merge_v2.C+(\"blocks.txt\", \"${N}/embed_v002\", \"${N}/embed_v002_unscaled\", \"parts\", \"truth.list\", \"${OUTDIR}\")" > job.log 2>&1 || rc=$?
grep -E '^(truth|MERGE|ERROR)' job.log | head -20
if [ "${rc}" -ne 0 ] || ! grep -q "^MERGE .* 0 failed, .* events, 0 without truth" job.log; then echo "ERROR: merge exit ${rc}"; tail -20 job.log; exit 1; fi
log "OK group ${G}/${NG}"
