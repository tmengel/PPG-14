#!/usr/bin/env bash
# overlay_eff_fill_v2.sh (2026-12-29): as overlay_eff_fill_v1.sh, with overlay_eff_fill_v2.C (per-sample truth window: an event is used
# only if its truth leading pT >= the LO edge of its sample, 10 / 21 / 30 GeV for Jet10 / Jet20 / Jet30). Overlay samples only; the
# minimum-bias counts do not depend on the window (overlay_eff_fill_v1.sh MB).
# Input (read only, in place): ${OVL_TREES:-/sphenix/tg/tg01/jets/tmengel/ppg04/auau/overlay_v001/trees}/<Sample>/*.root
# Output: ${OVL_STORE}/fill/<Sample>/part_<part>.root (refuses an existing file).
#   overlay_eff_fill_v2.sh <Jet10|Jet20|Jet30> <part> [files per part, default 38]; OVL_SCALE (default 1.37), OVL_STORE (required)
set -euo pipefail
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export DIJET_ANA="$(cd "${script_dir}/../.." && pwd)" DIJET_SETUP_QUIET=1
SAMPLE=${1:?Usage: overlay_eff_fill_v2.sh <Jet10|Jet20|Jet30> <part> [files per part]}; PART=${2:?part}; NPER=${3:-38}
set +u; source "${DIJET_ANA}/setup.sh" < /dev/null > /dev/null 2>&1 || { echo "ERROR: setup.sh"; exit 1; }; set -u
log() { echo "$(date '+%F %T') $*"; }
SCALE=${OVL_SCALE:-1.37}
STORE=${OVL_STORE:?set OVL_STORE}
N10=${OVL_N10:-1520000}; N20=${OVL_N20:-1520000}; N30=${OVL_N30:-1520000}
case ${SAMPLE} in
    Jet10) TLO=10 ;;
    Jet20) TLO=21 ;;
    Jet30) TLO=30 ;;
    *) echo "ERROR: unknown sample ${SAMPLE}"; exit 1 ;;
esac
IN=${OVL_TREES:-/sphenix/tg/tg01/jets/tmengel/ppg04/auau/overlay_v001/trees}/${SAMPLE}
OUT=${STORE}/fill/${SAMPLE}
mkdir -p "${OUT}"; [ -e "${OUT}/part_${PART}.root" ] && { echo "ERROR: ${OUT}/part_${PART}.root exists"; exit 1; }
SCR=${_CONDOR_SCRATCH_DIR:-$(mktemp -d)}; cd "${SCR}"
ls "${IN}"/*.root | sort | awk -v p="${PART}" -v n="${NPER}" 'NR > p * n && NR <= (p + 1) * n' > files.list
[ -s files.list ] || { echo "ERROR: no files for ${SAMPLE} part ${PART}"; exit 1; }
log "${SAMPLE} part ${PART}: $(wc -l < files.list) files, scale ${SCALE}, truth window >= ${TLO}"
cp "${DIJET_ANA}/macros/analysis/crosschecks/overlay_eff_fill_v2.C" .
root -l -b -q "overlay_eff_fill_v2.C+(\"files.list\",\"out.root\",${SCALE},${N10},${N20},${N30},-1,${TLO})" > fill.log 2>&1 || { tail -5 fill.log; echo "ERROR: fill"; exit 1; }
grep "^OK" fill.log || { tail -5 fill.log; echo "ERROR: no OK line"; exit 1; }
cp out.root "${OUT}/part_${PART}.root.tmp" && mv "${OUT}/part_${PART}.root.tmp" "${OUT}/part_${PART}.root"
log "done ${OUT}/part_${PART}.root"
