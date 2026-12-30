#!/usr/bin/env bash
# pp_stat_prior_per_toy.sh (2026-12-29): statistical uncertainty of the binning-corrected p+p reference with the prior re-derived in
# every data toy, made exactly like the Au+Au one (macros/analysis/crosschecks/proj_correction_stat_v1.C with rederive = true:
# primer pass with the PRIMER2 response per toy, per-bin (pT1, pT2) weights = unfolded / truth, applied to all four responses).
# The published p+p toys (stat_v1/proj_correction_stat_pp.root of 12-19) are the same macro with rederive = false. Both modes are run
# here with the published seed (4357) and toy counts (200 data, 100 response), so the fixed-prior pass must reproduce the published
# file and the two passes see the same data and response toys (the prior chain draws no random numbers).
# Reads the stored p+p nominal run and the p+p projection-correction run directories; writes only into ${OUT_DIR}.
#
# Usage: pp_stat_prior_per_toy.sh [data toys, default 200] [response toys, default 100] [modes, default "fixed pertoy"]
# Environment (all required, no defaults into other areas):
#   PP_NOM_RUN  p+p nominal run, <...>/pp_aajes_runs_20261217/nominal/perbin/one_update_perbin
#   PP_PROJ     p+p projection-correction base, <...>/proj_correction_20261218/pp (x2, x3, direct with run_nominal and vars)
#   OUT_DIR     output directory (new)
# Output: ${OUT_DIR}/proj_correction_stat_pp_{fixed,pertoy}.root (+ .log). Existing outputs are skipped.
set -euo pipefail
NDATA="${1:-200}"; NRESP="${2:-100}"; MODES="${3:-fixed pertoy}"; SEED=4357
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
log() { echo "[$(date '+%F %T')] $*"; }
die() { echo "ERROR: $*"; exit 1; }
: "${PP_NOM_RUN:?set PP_NOM_RUN}" "${PP_PROJ:?set PP_PROJ}" "${OUT_DIR:?set OUT_DIR}"
export DIJET_ANA="$(cd "${script_dir}/../.." && pwd)"
export DIJET_SETUP_QUIET=1
set +u   # sphenix_setup.sh uses unset variables
source "${DIJET_ANA}/setup.sh" > /dev/null || die "setup.sh failed"
set -u
X="${DIJET_ANA}/macros/analysis/crosschecks"
export ROOT_INCLUDE_PATH="${X}:${OFFLINE_MAIN}/rootmacros:${OFFLINE_MAIN}/include:${ROOT_INCLUDE_PATH:-}"
mkdir -p "${OUT_DIR}" || die "mkdir ${OUT_DIR}"
WORK="${_CONDOR_SCRATCH_DIR:-/tmp/${USER}_ppstat_$$}"; mkdir -p "${WORK}"
cp "${X}/proj_correction_stat_v1.C" "${X}/histo_opps.h" "${WORK}/" || die "copy to ${WORK}"
log "toys ${NDATA} data / ${NRESP} response, seed ${SEED}, modes ${MODES}; run ${PP_NOM_RUN}; proj ${PP_PROJ}; out ${OUT_DIR}; $(hostname)"
cd "${WORK}"
for MODE in ${MODES}
do
    case "${MODE}" in fixed) RD=false ;; pertoy) RD=true ;; *) die "mode fixed or pertoy" ;; esac
    O="${OUT_DIR}/proj_correction_stat_pp_${MODE}.root"
    if [ -s "${O}" ]; then log "skip ${MODE}: ${O} exists"; continue; fi
    T="${O%.root}.tmp_$(hostname)_$$.root"
    log "start ${MODE}"
    rc=0
    root -l -b -q "proj_correction_stat_v1.C(\"${PP_PROJ}\",\"run_nominal\",\"${PP_NOM_RUN}\",0,${RD},${NDATA},${NRESP},${SEED},\"${T}\")" > "${O%.root}.log" 2>&1 || rc=$?
    if [ ${rc} -ne 0 ] || ! grep -q "^Wrote " "${O%.root}.log"; then rm -f "${T}"; grep -E "ERROR|CHECK" "${O%.root}.log" || true; die "${MODE} failed (root exit ${rc})"; fi
    mv -n "${T}" "${O}" || die "mv ${O}"
    grep -E "CHECK|SUMMARY" "${O%.root}.log" || true
    log "done ${MODE}"
done
log "all done"
