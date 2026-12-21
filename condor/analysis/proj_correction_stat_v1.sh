#!/usr/bin/env bash
# proj_correction_stat_v1.sh (2026-12-19): statistical uncertainty of the binning-corrected result, toys of
# macros/analysis/crosschecks/proj_correction_stat_v1.C for the nominal of the four Au+Au classes (prior re-derived per data toy)
# and of p+p (prior fixed), 200 data toys and 100 response toys each as the stored result. About 5 min per system; one job.
# Reads the stored nominal runs and the projection-correction run directories; writes only into ${PROJ_OUT}/stat_v1.
#
# Usage: proj_correction_stat_v1.sh [systems, default "0 1 2 3 pp"] [data toys, 200] [response toys, 100]
# Environment: PROJ_NOM_RUN (Au+Au nominal run directory), PROJ_OUT (output base of proj_correction_v2.sh), PP_OUT (p+p run
#   directories, <variant>/perbin/one_update_perbin).
# Output: ${PROJ_OUT}/stat_v1/proj_correction_stat_<c0|c1|c2|c3|pp>.root (+ .log). Existing outputs are skipped.
set -o pipefail   # no -u or -e: sphenix_setup.sh uses unset variables
export DIJET_SETUP_QUIET=1
SYSTEMS="${1:-0 1 2 3 pp}"; NDATA="${2:-200}"; NRESP="${3:-100}"
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
log() { echo "[$(date '+%F %T')] $*"; }
die() { echo "ERROR: $*"; exit 1; }
export DIJET_ANA="$(cd "${script_dir}/../.." && pwd)"
source "${DIJET_ANA}/setup.sh" > /dev/null || die "setup.sh failed"
source "${DIJET_ANA}/configs/paths/pp.env" || die "pp.env"
X="${DIJET_ANA}/macros/analysis/crosschecks"
export ROOT_INCLUDE_PATH="${X}:${OFFLINE_MAIN}/rootmacros:${OFFLINE_MAIN}/include:${ROOT_INCLUDE_PATH}"
RUN="${PROJ_NOM_RUN:-${UNFOLD_RUN_BASE}/A1_scaled/perbin/one_update_perbin}"
BASE="${PROJ_OUT:-${FINAL_STORE}/runs/proj_correction_v2}"
OUT="${BASE}/stat_v1"; mkdir -p "${OUT}" || die "mkdir ${OUT}"
WORK="${_CONDOR_SCRATCH_DIR:-/tmp/${USER}_pcstat_$$}"; mkdir -p "${WORK}" && cp "${X}/proj_correction_stat_v1.C" "${X}/histo_opps.h" "${WORK}/" || die "copy to ${WORK}"
log "systems ${SYSTEMS}, toys ${NDATA} data / ${NRESP} response; Au+Au run ${RUN}; p+p runs ${PP_OUT}; base ${BASE}; $(hostname)"
cd "${WORK}" || die "cd ${WORK}"
for S in ${SYSTEMS}
do
    if [ "${S}" = "pp" ]; then B="${BASE}/pp"; TAG="run_nominal"; NR="${PP_OUT}/nominal/perbin/one_update_perbin"; C=0; RD=false; NAME="pp"
    else B="${BASE}"; TAG="run_c${S}"; NR="${RUN}"; C="${S}"; RD=true; NAME="c${S}"; fi
    O="${OUT}/proj_correction_stat_${NAME}.root"
    if [ -s "${O}" ]; then log "skip ${NAME}: ${O} exists"; continue; fi
    T="${O%.root}.tmp_$(hostname)_$$.root"
    log "start ${NAME}"
    root -l -b -q "proj_correction_stat_v1.C(\"${B}\",\"${TAG}\",\"${NR}\",${C},${RD},${NDATA},${NRESP},4357,\"${T}\")" > "${O%.root}.log" 2>&1
    rc=$?
    if [ ${rc} -ne 0 ] || ! grep -q "^Wrote " "${O%.root}.log"; then rm -f "${T}"; grep -E "ERROR|CHECK" "${O%.root}.log"; die "${NAME} failed (root exit ${rc})"; fi
    mv -n "${T}" "${O}" || die "mv ${O}"
    grep -E "CHECK|SUMMARY" "${O%.root}.log"
    log "done ${NAME}"
done
log "all done"
