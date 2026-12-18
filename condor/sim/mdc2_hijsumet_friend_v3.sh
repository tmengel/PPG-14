#!/usr/bin/env bash
# HIJING-only sum E_T friends of the MDC2 jet10 / jet20 / jet30 trees, one tower set (step 4b of the 12-13 order, ppg14 lead 25).
# macros/preprocessing/sim/mdc2_hijsumet_friend_v3.C: truth HIJING E_T (key (MDC2 segment / 2, evtseq), vertex cross-check per event)
# mapped to reco with lead 24's maps v3 (map_nom = map_mb_unscaled_vtx_v3.txt -> sumeT_hij_dat; map_alt = map_mb_scaled_vtx_v3.txt ->
# sumeT_hij_dat_alt). Filling B reads sumeT_hij_dat (unscaled) / sumeT_hij_dat_alt (scaled), condor/sim/cand_match_v9_fillB.job.
#   mdc2_hijsumet_friend_v3.sh <scaled|unscaled> <job from 0> [files per job, default 300]
# Input : $N/mdc2_v003[_unscaled]/mdc2_v4_jet{10,20,30}_*.root (sorted, 4500 per set), lines NPER x job + 1 ... of that list;
#         truth = the 46 files $N/embed_v002_hijtruth_v2/truth_v2_NN.root + $N/mdc2_jet_hijtruth_v2/truth_v2_00.root (the 186 MDC2-only
#         HIJING segments); all 47 must exist.
# Output: $N/mdc2_v003[_unscaled]_hijsumet/hijsumet_jetNN_SSSSS.root (tree hij, T's entry order). An existing output is an error.
set -eo pipefail   # no -u: the sPHENIX setup scripts use unset variables
TSET=${1:?Usage: mdc2_hijsumet_friend_v3.sh <scaled|unscaled> <job> [files per job]}
JOB=${2:?job}
NPER=${3:-300}
source "${DIJET_ANA:?set by the job file}/configs/paths/store.env"   # N
log() { echo "$(date '+%F %T') $*"; }
case ${TSET} in scaled) IN=${N}/mdc2_v003 ;; unscaled) IN=${N}/mdc2_v003_unscaled ;; *) echo "ERROR: unknown tower set ${TSET}"; exit 1 ;; esac
OUTDIR=${HIJ_OUT:-${IN}_hijsumet}   # a remake sets HIJ_OUT to a new directory; an existing output file is an error
TRUTH_EMB=${HIJ_TRUTH_EMB:-${N}/embed_v002_hijtruth_v2}; TRUTH_MDC2=${HIJ_TRUTH_MDC2:-${N}/mdc2_jet_hijtruth_v2}
UE=${DIJET_ANA:?set by the job file}/output/ue_smearing/ue_mb_lead24_20261213
source /opt/sphenix/core/bin/sphenix_setup.sh -n ana.589 > /dev/null 2>&1
cd "${_CONDOR_SCRATCH_DIR:-$(mktemp -d)}"
ls "${IN}"/mdc2_v4_jet{10,20,30}_*.root | sort | sed -n "$((NPER * JOB + 1)),$((NPER * JOB + NPER))p" > mdc2.list
[ -s mdc2.list ] || { echo "ERROR: no input files for job ${JOB}"; exit 1; }
while read -r f; do b=$(basename "${f}"); o=${OUTDIR}/hijsumet_${b#mdc2_v4_}; [ -e "${o}" ] && { echo "ERROR: ${o} exists, not overwritten"; exit 1; }; done < mdc2.list
{ ls "${TRUTH_EMB}"/truth_v2_??.root; ls "${TRUTH_MDC2}"/truth_v2_00.root; } > truth.list 2> /dev/null || true
[ "$(wc -l < truth.list)" -eq 47 ] || { echo "ERROR: $(wc -l < truth.list) of 47 truth files"; exit 1; }
mkdir -p "${OUTDIR}"
cp "${DIJET_ANA}/macros/preprocessing/sim/mdc2_hijsumet_friend_v3.C" .
log "$(hostname -s) ${TSET} job ${JOB}: $(wc -l < mdc2.list) files from $(basename "$(head -1 mdc2.list)") to $(basename "$(tail -1 mdc2.list)")"
rc=0
root -l -b -q "mdc2_hijsumet_friend_v3.C+(\"mdc2.list\",\"truth.list\",\"${UE}/map_mb_unscaled_vtx_v3.txt\",\"${UE}/map_mb_scaled_vtx_v3.txt\",\"${OUTDIR}\")" > friend.log 2>&1 || rc=$?
grep -v TStreamerInfo friend.log | tail -3
if [ "${rc}" -ne 0 ] || ! grep -q "^FRIEND $(wc -l < mdc2.list) files, 0 failed" friend.log; then
    echo "ERROR: friend exit ${rc}"; grep ERROR friend.log | head; exit 1
fi
log "OK ${TSET} job ${JOB}"
