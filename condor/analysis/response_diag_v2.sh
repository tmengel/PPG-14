#!/usr/bin/env bash
# response_diag_v2.sh (2026-12-23): response_diag_v2.C (exact refold of the stored result with the stored final response, and
# simulation-statistics errors of the refold from toys of the final response: forward and full definitions) for the runs nominal,
# INCLUSIVE, MIRROR and NOEFF of the chain "final_v2". About 8 min per run at 1000 toys; all in one job.
# Usage: response_diag_v2.sh [ntoy, default 1000] [runs, default "nominal INCLUSIVE MIRROR NOEFF"]
# Output: ${RD_OUT:-/sphenix/tg/tg01/jets/tmengel/ppg14/final_v2_respdiag_20261223}/<run>{.txt,_c<c>.root,.log}; existing outputs are skipped.
set -o pipefail
NTOY=${1:-1000}; RUNS=${2:-nominal INCLUSIVE MIRROR NOEFF}
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export DIJET_ANA="$(cd "${script_dir}/../.." && pwd)" DIJET_SETUP_QUIET=1
source "${DIJET_ANA}/setup.sh" > /dev/null || { echo "ERROR: setup.sh"; exit 1; }
log() { echo "$(date '+%F %T') $*"; }
B=/sphenix/tg/tg01/jets/tmengel/ppg14/final_v2_20261221
OUT=${RD_OUT:-/sphenix/tg/tg01/jets/tmengel/ppg14/final_v2_respdiag_20261223}
X=${DIJET_ANA}/macros/analysis
export ROOT_INCLUDE_PATH="${OFFLINE_MAIN}/rootmacros:${DIJET_ANA}/src/dijetana:${X}/crosschecks:${X}/unfolding:${ROOT_INCLUDE_PATH}"   # the order of the working interactive runs
W=${_CONDOR_SCRATCH_DIR:-$(mktemp -d /tmp/rdv2.XXXXXX)}; cp "${X}/crosschecks/response_diag_v2.C" "${W}/" || exit 1
mkdir -p "${OUT}"
for R in ${RUNS}
do
    case ${R} in
        nominal)   RUN=${B}/views/nominal ;;
        INCLUSIVE) RUN=${B}/views/INCLUSIVE ;;
        MIRROR)    RUN=${B}/mirror_v1/views/MIRROR ;;
        NOEFF)     RUN=${B}/noeff_v1/runs/nominal ;;
        *) echo "ERROR: unknown run ${R}"; exit 1 ;;
    esac
    [ -d "${RUN}" ] || { echo "ERROR: no ${RUN}"; exit 1; }
    if [ -s "${OUT}/${R}.txt" ]; then log "skip ${R}"; continue; fi
    cd "${W}" || exit 1
    root -l -b -q "${W}/response_diag_v2.C+(\"${DIJET_ANA}/configs/unfolding_final_v2/binning_AA.config\",\"${RUN}\",\"${R}\",\"${W}/out\",2,${NTOY},1)" > "${OUT}/${R}.log" 2>&1
    grep -q "^Wrote " "${OUT}/${R}.log" || { echo "ERROR: ${R}"; tail -n 5 "${OUT}/${R}.log"; exit 1; }
    for f in "${W}/out/${R}".txt "${W}/out/${R}"_c*.root; do mv -n "${f}" "${OUT}/"; done
    log "done ${R}"
done
log "response_diag_v2: done"
