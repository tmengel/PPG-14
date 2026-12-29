#!/usr/bin/env bash
# overlay_eff_fill_v1.sh (2026-12-29): fill step of the data-driven sub-leading efficiency and the response study on PYTHIA jets
# embedded into minimum-bias data (macros/analysis/crosschecks/overlay_eff_fill_v1.C), or the minimum-bias jet counts at the same
# scale (overlay_eff_mb_v1.C, sample MB), for one part of the files.
# Input (read only, in place): ${OVL_TREES:-/sphenix/tg/tg01/jets/tmengel/ppg04/auau/overlay_v001/trees}/<Sample>/*.root, or
#   ${OVL_MB:-/sphenix/tg/tg01/jets/tmengel/ppg04/auau/data_v001}/*.root for MB.
# Output: ${OVL_STORE:-/sphenix/tg/tg01/jets/tmengel/ppg14/final_v2_overlayeff_20261229}/fill/<Sample>/part_<part>.root (refuses an existing file).
#   overlay_eff_fill_v1.sh <Jet10|Jet20|Jet30|MB> <part> [files per part, default 38]
set -euo pipefail
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export DIJET_ANA="$(cd "${script_dir}/../.." && pwd)" DIJET_SETUP_QUIET=1
SAMPLE=${1:?Usage: overlay_eff_fill_v1.sh <Jet10|Jet20|Jet30|MB> <part> [files per part]}; PART=${2:?part}; NPER=${3:-38}
set +u; source "${DIJET_ANA}/setup.sh" < /dev/null > /dev/null 2>&1 || { echo "ERROR: setup.sh"; exit 1; }; set -u
log() { echo "$(date '+%F %T') $*"; }
SCALE=${OVL_SCALE:-1.37}
# events of the full overlay samples (sum of n_out of trees/<Sample>/counts, 2026-12-29)
N10=${OVL_N10:-1520000}; N20=${OVL_N20:-1520000}; N30=${OVL_N30:-1520000}
case ${SAMPLE} in
    Jet10|Jet20|Jet30) IN=${OVL_TREES:-/sphenix/tg/tg01/jets/tmengel/ppg04/auau/overlay_v001/trees}/${SAMPLE}; MACRO=overlay_eff_fill_v1 ;;
    MB) IN=${OVL_MB:-/sphenix/tg/tg01/jets/tmengel/ppg04/auau/data_v001}; MACRO=overlay_eff_mb_v1 ;;
    *) echo "ERROR: unknown sample ${SAMPLE}"; exit 1 ;;
esac
OUT=${OVL_STORE:-/sphenix/tg/tg01/jets/tmengel/ppg14/final_v2_overlayeff_20261229}/fill/${SAMPLE}
mkdir -p "${OUT}"; [ -e "${OUT}/part_${PART}.root" ] && { echo "ERROR: ${OUT}/part_${PART}.root exists"; exit 1; }
SCR=${_CONDOR_SCRATCH_DIR:-$(mktemp -d)}; cd "${SCR}"
ls "${IN}"/*.root | sort | awk -v p="${PART}" -v n="${NPER}" 'NR > p * n && NR <= (p + 1) * n' > files.list
[ -s files.list ] || { echo "ERROR: no files for ${SAMPLE} part ${PART}"; exit 1; }
log "${SAMPLE} part ${PART}: $(wc -l < files.list) files, scale ${SCALE}, macro ${MACRO}"
cp "${DIJET_ANA}/macros/analysis/crosschecks/${MACRO}.C" .
if [ "${SAMPLE}" = "MB" ]; then
    ARGS="\"files.list\",\"out.root\",${SCALE},-1"
else
    ARGS="\"files.list\",\"out.root\",${SCALE},${N10},${N20},${N30},-1"
fi
root -l -b -q "${MACRO}.C+(${ARGS})" > fill.log 2>&1 || { tail -5 fill.log; echo "ERROR: fill"; exit 1; }
grep "^OK" fill.log || { tail -5 fill.log; echo "ERROR: no OK line"; exit 1; }
cp out.root "${OUT}/part_${PART}.root.tmp" && mv "${OUT}/part_${PART}.root.tmp" "${OUT}/part_${PART}.root"
log "done ${OUT}/part_${PART}.root"
