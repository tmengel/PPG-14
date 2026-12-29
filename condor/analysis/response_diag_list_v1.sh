#!/usr/bin/env bash
# response_diag_list_v1.sh (2026-12-28): response_diag_v2.C (refold of the stored result with its response; simulation-statistics errors from
# forward toys only) for a list of runs given as "label=rundir=config" items. Output ${RDL_OUT}/<label>{.txt,.log,_c<c>.root}; existing kept.
# Usage: response_diag_list_v1.sh <ntoy> "<label>=<rundir>=<config> ..."      (RDL_OUT must be set)
set -o pipefail
NTOY=${1:?ntoy}; LIST=${2:?list}
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export DIJET_ANA="$(cd "${script_dir}/../.." && pwd)" DIJET_SETUP_QUIET=1
source "${DIJET_ANA}/setup.sh" > /dev/null || { echo "ERROR: setup.sh"; exit 1; }
: "${RDL_OUT:?RDL_OUT not set}"
X=${DIJET_ANA}/macros/analysis
export ROOT_INCLUDE_PATH="${OFFLINE_MAIN}/rootmacros:${DIJET_ANA}/src/dijetana:${X}/crosschecks:${X}/unfolding:${ROOT_INCLUDE_PATH}"
W=${_CONDOR_SCRATCH_DIR:-$(mktemp -d /tmp/rdl.XXXXXX)}; cp "${X}/crosschecks/response_diag_v2.C" "${W}/" || exit 1
mkdir -p "${RDL_OUT}"; cd "${W}" || exit 1
for it in ${LIST}
do
    L=${it%%=*}; rest=${it#*=}; RUN=${rest%%=*}; CFG=${rest#*=}
    [ -d "${RUN}" ] && [ -s "${CFG}" ] || { echo "ERROR: ${L}: no ${RUN} or ${CFG}"; exit 1; }
    if [ -s "${RDL_OUT}/${L}.txt" ]; then echo "skip ${L}"; continue; fi
    root -l -b -q "${W}/response_diag_v2.C+(\"${CFG}\",\"${RUN}\",\"${L}\",\"${W}/out\",2,${NTOY},0)" > "${RDL_OUT}/${L}.log" 2>&1
    grep -q "^Wrote " "${RDL_OUT}/${L}.log" || { echo "ERROR: ${L}"; tail -n 5 "${RDL_OUT}/${L}.log"; exit 1; }
    cp "${W}/out/${L}.txt" "${RDL_OUT}/${L}.txt.tmp" && mv "${RDL_OUT}/${L}.txt.tmp" "${RDL_OUT}/${L}.txt"; cp "${W}"/out/${L}_c*.root "${RDL_OUT}/" 2>/dev/null
    echo "$(date '+%F %T') done ${L}"
done
