#!/usr/bin/env bash
# var_shift_stat_v1.sh (2026-12-22): toys of the projection x_J result of one run of the chain "final_v2" (the nominal or one
# systematic variation), macros/analysis/crosschecks/var_shift_stat_v1.C, prior re-derived per data toy, the given classes in
# sequence. With the same seed (4357) data toy t is the same fluctuation in every run, so the shift variation - nominal can be
# taken toy by toy. About 10 s per class for 200 / 100 toys; 0.7 GB.
# Reads the link view ${VSS_VIEWS}/<variation> (files of the variation under the tag "nominal"); writes only into
# ${VSS_OUT}/<variation>.
#
# Usage: var_shift_stat_v1.sh <variation> [classes, default "0 1 2 3"] [data toys, 200] [response toys, 100]
# Environment: VSS_VIEWS (default /sphenix/tg/tg01/jets/tmengel/ppg14/final_v2_20261221/views),
#   VSS_OUT (default /sphenix/tg/tg01/jets/tmengel/ppg14/final_v2_20261221/var_shift_stat_v1).
# Output: ${VSS_OUT}/<variation>/var_shift_stat_c<c>.root (+ .log). Existing outputs are skipped.
set -o pipefail   # no -u or -e: sphenix_setup.sh uses unset variables
export DIJET_SETUP_QUIET=1
VAR="${1:?Usage: var_shift_stat_v1.sh <variation> [classes] [data toys] [response toys]}"; CLASSES="${2:-0 1 2 3}"; NDATA="${3:-200}"; NRESP="${4:-100}"
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
log() { echo "[$(date '+%F %T')] $*"; }
die() { echo "ERROR: $*"; exit 1; }
export DIJET_ANA="$(cd "${script_dir}/../.." && pwd)"
source "${DIJET_ANA}/setup.sh" > /dev/null || die "setup.sh failed"
X="${DIJET_ANA}/macros/analysis/crosschecks"
B="/sphenix/tg/tg01/jets/tmengel/ppg14/final_v2_20261221"
RUN="${VSS_VIEWS:-${B}/views}/${VAR}"; [ -d "${RUN}" ] || die "no run directory ${RUN}"
OUT="${VSS_OUT:-${B}/var_shift_stat_v1}/${VAR}"; mkdir -p "${OUT}" || die "mkdir ${OUT}"
WORK="${_CONDOR_SCRATCH_DIR:-/tmp/${USER}_vss_$$}"; mkdir -p "${WORK}" && cp "${X}/var_shift_stat_v1.C" "${X}/histo_opps.h" "${WORK}/" || die "copy to ${WORK}"
export ROOT_INCLUDE_PATH="${WORK}:${OFFLINE_MAIN}/rootmacros:${OFFLINE_MAIN}/include:${ROOT_INCLUDE_PATH}"
log "variation ${VAR}, classes ${CLASSES}, toys ${NDATA} data / ${NRESP} response; run ${RUN}; out ${OUT}; $(hostname)"
cd "${WORK}" || die "cd ${WORK}"
for C in ${CLASSES}
do
    O="${OUT}/var_shift_stat_c${C}.root"
    if [ -s "${O}" ]; then log "skip c${C}: ${O} exists"; continue; fi
    T="${O%.root}.tmp_$(hostname)_$$.root"
    log "start c${C}"
    root -l -b -q "var_shift_stat_v1.C(\"${RUN}\",${C},true,${NDATA},${NRESP},4357,\"${T}\")" > "${O%.root}.log" 2>&1
    rc=$?
    if [ ${rc} -ne 0 ] || ! grep -q "^Wrote " "${O%.root}.log"; then rm -f "${T}"; grep -E "ERROR|CHECK" "${O%.root}.log"; die "c${C} failed (root exit ${rc})"; fi
    mv -n "${T}" "${O}" || die "mv ${O}"
    grep -E "CHECK|SUMMARY" "${O%.root}.log"
    log "done c${C}"
done
log "all done"
