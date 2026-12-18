#!/usr/bin/env bash
# Merge the job outputs of one step of the MDC2 UE calibration on the central towers and make the payload (builders of
# macros/calibrations/rho_ue_calib_sim, default parameters = those of the stored MDC2 payloads: s-map max_half_rms 0.25,
# min_entries 100; UE min_events 50):
#   merge.sh smap <outdir>   -> <outdir>/smap_all.root, <outdir>/smap_payload.root
#   merge.sh ue2  <outdir>   -> <outdir>/ue2_all.root,  <outdir>/rho_ue_payload.root
# Stops if a job failed or has not finished (FORCE=1 merges the finished ones). Never overwrites a product.
set -eo pipefail
STEP=${1:?Usage: merge.sh <smap|ue2> <outdir>}
OUTDIR=$(readlink -f "${2:?outdir}")
MACRODIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${DIJET_ANA:-$(cd "${MACRODIR}/../../.." && pwd)}/setup.sh" > /dev/null 2>&1
case "${STEP}" in
    smap) MACRO=make_tower_shape_payload.C; PRODUCT=smap_payload.root; NEXPECT=${NEXPECT:-250} ;;
    ue2) MACRO=make_rho_ue_payload.C; PRODUCT=rho_ue_payload.root; NEXPECT=${NEXPECT:-300} ;;
    *) echo "usage: merge.sh <smap|ue2> <outdir>"; exit 1 ;;
esac
DIR=${OUTDIR}/${STEP}
ndone=$(find "${DIR}" -name '*.root.done' | wc -l)
nfailed=$(find "${DIR}" -name '*.root.failed' | wc -l)
echo "step ${STEP}: ${ndone} jobs done, ${nfailed} failed, ${NEXPECT} expected"
if [ "${FORCE:-0}" != 1 ] && { [ "${nfailed}" -gt 0 ] || [ "${ndone}" -ne "${NEXPECT}" ]; }; then
    echo "not merging: failed or unfinished jobs (FORCE=1 merges the finished ones)"
    exit 1
fi
[ ! -e "${OUTDIR}/${STEP}_all.root" ] && [ ! -e "${OUTDIR}/${PRODUCT}" ] || { echo "ERROR: ${STEP}_all.root or ${PRODUCT} exists: not overwritten"; exit 1; }
find "${DIR}" -name '*.root.done' | sed 's/\.done$//' | sort > "${OUTDIR}/${STEP}_all.txt"
hadd -f -j 4 "${OUTDIR}/${STEP}_all.root" @"${OUTDIR}/${STEP}_all.txt" > "${OUTDIR}/${STEP}_all.hadd.log" 2>&1 || { tail "${OUTDIR}/${STEP}_all.hadd.log"; exit 1; }
cd "${OUTDIR}"
root -l -b -q "${MACRODIR}/../rho_ue_calib_sim/${MACRO}(\"${OUTDIR}/${STEP}_all.root\", \"${OUTDIR}/${PRODUCT}\")" > "${OUTDIR}/${STEP}_payload.log" 2>&1
tail -4 "${OUTDIR}/${STEP}_payload.log"
[ -s "${OUTDIR}/${PRODUCT}" ] || { echo "ERROR: no ${PRODUCT}"; exit 1; }
echo "events read: $(cat "${DIR}"/*.done | awk '{for (i = 1; i <= NF; i++) if ($i == "events_read") s += $(i + 1)} END {print s}') read in ${ndone} jobs"
echo "-> ${OUTDIR}/${PRODUCT}"
