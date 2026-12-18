#!/usr/bin/env bash
# One job of the MDC2 UE calibration on the central towers (macros/calibrations/README.md): a block of central
# minimum-bias DST_CALO_CLUSTER files -> one summed output file of the step (smap | ue2), written complete under its name.
#   mdc2_ue_central.sh <step> <todo> <line from 0> <output directory> <knee table> <s-map payload | none> <s_cemc> <s_ihcal> <s_ohcal>
# <todo>: lines "<first segment> <list>" (make_todo_files.sh). Output <output directory>/<step>/<step>_31_<first segment>.root with a
# marker <name>.done (output size, input files, events read, wall time) or <name>.failed next to it.
set -uo pipefail
STEP=${1:?Usage: mdc2_ue_central.sh <step> <todo> <line> <outdir> <knee> <smap|none> <s_cemc> <s_ihcal> <s_ohcal>}
TODO=${2:?todo}
LINE=${3:?line}
OUTDIR=${4:?outdir}
KNEE=${5:?knee table}
SMAP=${6:?s-map payload or none}
S_CEMC=${7:?s_cemc}
S_IHCAL=${8:?s_ihcal}
S_OHCAL=${9:?s_ohcal}
log() { echo "$(date '+%F %T') mdc2_ue_central: $*"; }
case "${STEP}" in smap | ue2) ;; *) echo "ERROR: step ${STEP} (smap | ue2)"; exit 2 ;; esac
read -r SEG LIST <<< "$(sed -n "$((LINE + 1))p" "${TODO}")"
[ -n "${LIST:-}" ] && [ -s "${LIST}" ] || { echo "ERROR: no list for line ${LINE} of ${TODO}"; exit 2; }
OUT=${OUTDIR}/${STEP}/${STEP}_31_${SEG}.root
mkdir -p "$(dirname "${OUT}")"
rm -f "${OUT}.done" "${OUT}.failed"
fail()
{
    local rc=$1; shift
    echo "ERROR: $*"
    echo "$(date '+%F %T') job $(hostname -s): exit ${rc}: $*" > "${OUT}.failed"
    exit "${rc}"
}
[ -e "${OUT}" ] && fail 5 "${OUT} exists already; not overwritten"
set +u    # the sPHENIX setup uses unset variables
source "${DIJET_ANA:?set by the job file}/setup.sh" > /dev/null 2>&1 || fail 1 "environment"
set -u
[ -d "${SIM_CENTRALITY_DIR:-}" ] || fail 1 "SIM_CENTRALITY_DIR not set"
[ -s "${KNEE}" ] || fail 3 "no knee table ${KNEE}"
if [ "${STEP}" = ue2 ]; then
    [ -s "${SMAP}" ] || fail 3 "no s-map payload ${SMAP}"
    PASS1=uncalibrated
else
    SMAP=""
    PASS1=""
fi
SCR=${_CONDOR_SCRATCH_DIR:-$(mktemp -d "/tmp/mdc2_ue_central_${USER}_XXXXXX")}
cd "${SCR}" || fail 1 "cannot enter ${SCR}"
log "${STEP} segment block ${SEG}: $(wc -l < "${LIST}") files from ${LIST} on $(hostname -s), ${INSTALLDIR}, scales ${S_CEMC} ${S_IHCAL} ${S_OHCAL}"
START=$(date +%s)
root -l -b -q "${DIJET_ANA}/macros/calibrations/mdc2_ue_central/Fun4All_RhoUECalib_MDC2Central.C(0, \"${LIST}\", \"${SCR}/out.root\", \"${STEP}\", \"${KNEE}\", \"${SMAP}\", \"${PASS1}\", \"/cvmfs/sphenix.sdcc.bnl.gov/calibrations/sphnxpro/cdb/CEMC_MC_RECALIB/9d/a3/9da399a997843edcf878697cc29ba721_CEMC_MC_EMscale_fineTune.root\", ${S_CEMC}, ${S_IHCAL}, ${S_OHCAL}, \"${SIM_CENTRALITY_DIR}\")" > job.log 2>&1
RC=$?
grep -v "no dictionary\|PHNodeIOManager\|CAVEAT\|You only have\|if you get\|It looks like" job.log | tail -40
[ ${RC} -eq 0 ] || fail ${RC} "macro exit code ${RC}"
grep -q '^Done4All' job.log || fail 4 "no Done4All in the log"
NREAD=$(sed -n 's/.*Fun4All_RhoUECalib_MDC2Central: \([0-9]*\) events read.*/\1/p' job.log | tail -1)
[ -n "${NREAD}" ] && [ "${NREAD}" -gt 0 ] || fail 4 "no events read"
if [ "${STEP}" = ue2 ]; then
    # the macro prints the scales as C++ floats (1 for 1.00): compare in that format
    SC=$(awk -v a="${S_CEMC}" -v b="${S_IHCAL}" -v c="${S_OHCAL}" 'BEGIN {printf "%g (CEMC), %g (HCALIN), %g (HCALOUT)", a, b, c}')
    grep -qF "tower scales ${SC}" job.log || fail 8 "tower scales in the log are not ${S_CEMC} ${S_IHCAL} ${S_OHCAL}"
fi
[ -s out.root ] || fail 4 "output missing or empty"
TMP=$(dirname "${OUT}")/.$(basename "${OUT}").tmp.$$
if ! cp out.root "${TMP}" || [ "$(stat -c %s out.root)" != "$(stat -c %s "${TMP}" 2> /dev/null)" ]; then
    rm -f "${TMP}"
    fail 7 "copy to ${TMP} failed or truncated"
fi
mv "${TMP}" "${OUT}" || { rm -f "${TMP}"; fail 7 "rename to ${OUT} failed"; }
echo "${OUT} $(stat -c %s "${OUT}") files $(wc -l < "${LIST}") events_read ${NREAD} wall $(( $(date +%s) - START )) s" > "${OUT}.done"
log "done: ${OUT}"
