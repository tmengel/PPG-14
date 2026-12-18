#!/usr/bin/env bash
# Environment of the nominal chain. Source it; every wrapper and job sources it too.
#   source /path/to/PPG-14/setup.sh
# Sets: the release (ana.589), the CDB tag (calo004; MDC2 for simulation is set by the simulation macros), the local
# install prefix install/ana.589 (./build.sh fills it; no other install is used), the stores on tg01 (configs/paths/store.env:
# N = inputs, FINAL_STORE = products) and the file locations of configs/paths/{data,sim,analysis}.env.
# A variable of configs/paths/*.env that is set in the shell before this file is sourced keeps its value.
# DIJET_SETUP_QUIET=1 suppresses the summary line.
_fa="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export DIJET_ANA="${_fa}"
export DIJET_RELEASE=ana.589
export DIJET_CDBTAG=calo004
export INSTALLDIR="${DIJET_ANA}/install/${DIJET_RELEASE}"
unset _fa

if [ ! -e "${INSTALLDIR}/lib/libmyana.so" ] || [ ! -e "${INSTALLDIR}/include/dijetana/DijetUtils.h" ]
then
    echo "ERROR: ${INSTALLDIR} is not built; run ${DIJET_ANA}/build.sh"
    return 1 2> /dev/null || exit 1
fi

# sphenix_setup.sh and setup_local.sh read unset variables: no "set -u" around them
source /opt/sphenix/core/bin/sphenix_setup.sh -n "${DIJET_RELEASE}"
source "${OPT_SPHENIX}/bin/setup_local.sh" "${INSTALLDIR}" > /dev/null
export ROOT_INCLUDE_PATH="${DIJET_ANA}/macros/fun4all/common:${ROOT_INCLUDE_PATH}"

# stores on tg01: N (inputs, read only) and FINAL_STORE (products of this repository)
for _f in "${DIJET_ANA}"/configs/paths/store.env "${DIJET_ANA}"/configs/paths/data.env "${DIJET_ANA}"/configs/paths/sim.env "${DIJET_ANA}"/configs/paths/analysis.env
do
    source "${_f}"
done
unset _f

unset ANALYSIS_CONFIG_OVERRIDE DIJET_MODE   # one mode only: the final result

[ -n "${DIJET_SETUP_QUIET:-}" ] || echo "PPG-14: ${DIJET_RELEASE}, ${DIJET_CDBTAG}, install ${INSTALLDIR}; data ${AUAU_DATA_FILE}; config ${DIJET_CONFIG_PATH}; response ${UNFOLD_SIM_BASE}"
