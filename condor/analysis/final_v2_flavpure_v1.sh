#!/usr/bin/env bash
# final_v2_flavpure_v1.sh (2026-12-22): pure parton-tag cross checks of the chain "final_v2", one variation per call, the four
# classes in sequence: FLAVQQ (response from the qq-tagged pairs) or FLAVQGGG (qg + gg tagged pairs), each with its own prior
# update, as QQMIX38 (final_v2_qqmix_v1.sh). Reference of both: FLAVNOM.
#
# createResponse_exclusive_AA.cxx takes the prior target of a flavor variation from unfolding_hists_<class>_PRIMER2_nominal.root;
# in the chain "final_v2" every variation is updated with its own unweighted-prior result [review B4], so that name is linked,
# inside the run directory of the variation only, to the variation's own PRIMER2 result (written by pass 2 of the same run).
# Then final_v2_chain_v3.sh is called per class (data stage, passes 1, 2, 0; about 7 min per class).
#
# Usage: final_v2_flavpure_v1.sh <FLAVQQ|FLAVQGGG> [classes, default "0 1 2 3"]
# Environment: DIJET_ANA (required), FINAL_V2_BASE (default the store of 2026-12-21).
set -euo pipefail
: "${DIJET_ANA:?DIJET_ANA not set}"
script_dir="${DIJET_ANA}/condor/analysis"
V="${1:?Usage: final_v2_flavpure_v1.sh <FLAVQQ|FLAVQGGG> [classes]}"
CLASSES="${2:-0 1 2 3}"
case "${V}" in FLAVQQ) TAG=QQ ;; FLAVQGGG) TAG=QGGG ;; *) echo "ERROR: unknown variation ${V}"; exit 1 ;; esac
BASE="${FINAL_V2_BASE:-/sphenix/tg/tg01/jets/tmengel/ppg14/final_v2_20261221}"
RUN="${BASE}/runs/${V}"
log() { echo "$(date '+%F %T') final_v2_flavpure ${V}: $*"; }
die() { echo "ERROR: $*"; exit 1; }
[ -d "${RUN}/unfolding_hists" ] || die "${RUN} not prepared"
for C in ${CLASSES}
do
    N="unfolding_hists_AA_cent_${C}_r03_PRIMER2"
    [ -e "${RUN}/unfolding_hists/${N}_nominal.root" ] || [ -L "${RUN}/unfolding_hists/${N}_nominal.root" ] || ln -s "${N}_${TAG}.root" "${RUN}/unfolding_hists/${N}_nominal.root"
    [ "$(readlink "${RUN}/unfolding_hists/${N}_nominal.root")" = "${N}_${TAG}.root" ] || die "class ${C}: ${N}_nominal.root is not the link to the ${TAG} result"
    log "class ${C}: prior target linked to ${N}_${TAG}.root"
    "${script_dir}/final_v2_chain_v3.sh" "${C}" "${V}" || die "class ${C}: chain"
    grep -q "prior target: 2 Bayes iterations of the unweighted-prior result" "${RUN}/logs/chain/pass0_cent${C}.log" || die "class ${C}: prior target"
    [ "${RUN}/unfolding_hists/${N}_${TAG}.root" -ot "${RUN}/logs/chain/pass0_cent${C}.log" ] || die "class ${C}: PRIMER2 result newer than the final pass"
done
log "done"
