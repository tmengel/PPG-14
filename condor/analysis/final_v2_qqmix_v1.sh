#!/usr/bin/env bash
# final_v2_qqmix_v1.sh: QQMIX38 of the chain "final_v2" with its own prior update, the four classes in one job.
#
# createResponse_exclusive_AA.cxx takes the prior target of a flavor variation from unfolding_hists_<class>_PRIMER2_nominal.root
# (line 717: the published flavor check shared the nominal's prior). In the chain "final_v2" every variation is updated with its
# own unweighted-prior result [review B4], so the name the macro asks for is linked, inside the QQMIX38 run directory only, to
# that variation's own PRIMER2 result (PRIMER2_MIX38, written by pass 2 of the same run). Then final_v2_chain_v1.sh is called
# per class; it redoes the data stage and the passes 1, 2, 0 of QQMIX38 (about 7 min per class).
#
# Usage: final_v2_qqmix_v1.sh [classes, default "0 1 2 3"]
# Environment: DIJET_ANA (required), FINAL_V2_BASE (default the store of 2026-12-21).
set -euo pipefail
: "${DIJET_ANA:?DIJET_ANA not set}"
script_dir="${DIJET_ANA}/condor/analysis"
CLASSES="${1:-0 1 2 3}"
BASE="${FINAL_V2_BASE:-/sphenix/tg/tg01/jets/tmengel/ppg14/final_v2_20261221}"
RUN="${BASE}/runs/QQMIX38"
log() { echo "$(date '+%F %T') final_v2_qqmix: $*"; }
die() { echo "ERROR: $*"; exit 1; }
[ -d "${RUN}/unfolding_hists" ] || die "${RUN} not prepared"
for C in ${CLASSES}
do
    N="unfolding_hists_AA_cent_${C}_r03_PRIMER2"
    [ -e "${RUN}/unfolding_hists/${N}_nominal.root" ] || ln -s "${N}_MIX38.root" "${RUN}/unfolding_hists/${N}_nominal.root"
    [ "$(readlink "${RUN}/unfolding_hists/${N}_nominal.root")" = "${N}_MIX38.root" ] || die "class ${C}: ${N}_nominal.root is not the link to the MIX38 result"
    log "class ${C}: prior target linked to ${N}_MIX38.root"
    "${script_dir}/final_v2_chain_v1.sh" "${C}" QQMIX38 || die "class ${C}: chain"
    grep -q "prior target: 2 Bayes iterations of the unweighted-prior result" "${RUN}/logs/chain/pass0_cent${C}.log" || die "class ${C}: prior target"
    [ "${RUN}/unfolding_hists/${N}_MIX38.root" -ot "${RUN}/logs/chain/pass0_cent${C}.log" ] || die "class ${C}: PRIMER2 result newer than the final pass"
done
log "done"
