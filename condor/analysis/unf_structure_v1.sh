#!/usr/bin/env bash
# unf_structure_v1.sh (2026-12-28): unf_structure_v1.C (structure of the 0-30 % unfolding: iteration grid of the final and primer passes,
# truth-origin split of the refold, NNLS / SVD of the response, pseudo-data closure, alternative configurations) on the stored inputs of
# the run final_v2_20261221/runs/nominal. One class per job; cross check only, the published result is not touched.
# Usage: unf_structure_v1.sh <cent index 0..3> [nrep, default 10]
# Output: ${US_OUT:-/sphenix/tg/tg01/jets/tmengel/ppg14/final_v2_unfstruct_20261228}/unf_structure_c<c>{.txt,.root,.log}
set -o pipefail
CENT=${1:?Usage: unf_structure_v1.sh <cent> [nrep]}; NREP=${2:-10}
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export DIJET_ANA="$(cd "${script_dir}/../.." && pwd)" DIJET_SETUP_QUIET=1
source "${DIJET_ANA}/setup.sh" > /dev/null || { echo "ERROR: setup.sh"; exit 1; }
log() { echo "$(date '+%F %T') $*"; }
RUN=/sphenix/tg/tg01/jets/tmengel/ppg14/final_v2_20261221/runs/nominal
OUT=${US_OUT:-/sphenix/tg/tg01/jets/tmengel/ppg14/final_v2_unfstruct_20261228}
X=${DIJET_ANA}/macros/analysis
# crosschecks/ is left out of the include path: its histo_opps.h copy breaks priorReweightQA.h
export ROOT_INCLUDE_PATH="${OFFLINE_MAIN}/rootmacros:${DIJET_ANA}/src/dijetana:${X}/unfolding:${ROOT_INCLUDE_PATH}"
W=${_CONDOR_SCRATCH_DIR:-$(mktemp -d /tmp/usv1.XXXXXX)}; cp "${X}/crosschecks/unf_structure_v1.C" "${W}/" || exit 1
mkdir -p "${OUT}"
B=unf_structure_c${CENT}
if [ -s "${OUT}/${B}.txt" ]; then log "skip ${B}"; exit 0; fi
cd "${RUN}" || exit 1
log "start ${B} nrep ${NREP}"
root -l -b -q "${W}/unf_structure_v1.C+(\"${DIJET_ANA}/configs/unfolding_final_v2/binning_AA.config\",${CENT},\"${W}/${B}\",${NREP},20261228)" > "${W}/${B}.log" 2>&1
rc=$?
cp "${W}/${B}.log" "${OUT}/"
if [ ${rc} -ne 0 ] || [ ! -s "${W}/${B}.txt" ]; then echo "ERROR: ${B} rc ${rc}"; tail -n 5 "${W}/${B}.log"; exit 1; fi
mv -n "${W}/${B}.txt" "${W}/${B}.root" "${OUT}/"
log "done ${B}"
