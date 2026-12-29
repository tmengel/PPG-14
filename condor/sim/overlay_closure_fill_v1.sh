#!/usr/bin/env bash
# overlay_closure_fill_v1.sh (2026-12-23): fill step of the closure test of the combinatoric subtraction on PYTHIA jets embedded into
# minimum-bias data (macros/analysis/crosschecks/overlay_closure_fill_v1.C) for one sample and one part of its files.
# Input (read only, read in place): ${OVL_TREES:-/sphenix/tg/tg01/jets/tmengel/ppg04/auau/overlay_v001/trees}/<Sample>/*.root.
# Output: ${OVL_STORE:-/sphenix/tg/tg01/jets/tmengel/ppg14/final_v2_overlayclosure_20261223}/fill/<Sample>/part_<part>.root (refuses an existing file).
#   overlay_closure_fill_v1.sh <Jet10|Jet20|Jet30> <part 0-9> [files per part, default 8]
set -euo pipefail
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export DIJET_ANA="$(cd "${script_dir}/../.." && pwd)" DIJET_SETUP_QUIET=1
SAMPLE=${1:?Usage: overlay_closure_fill_v1.sh <Jet10|Jet20|Jet30> <part>}; PART=${2:?part}; NPER=${3:-8}
set +u; source "${DIJET_ANA}/setup.sh" < /dev/null > /dev/null 2>&1 || { echo "ERROR: setup.sh"; exit 1; }; set -u
case ${SAMPLE} in Jet10) LO=10; HI=21 ;; Jet20) LO=21; HI=30 ;; Jet30) LO=30; HI=1e9 ;; *) echo "ERROR: unknown sample ${SAMPLE}"; exit 1 ;; esac
SCALE=${OVL_SCALE:-1.37}
IN=${OVL_TREES:-/sphenix/tg/tg01/jets/tmengel/ppg04/auau/overlay_v001/trees}/${SAMPLE}
OUT=${OVL_STORE:-/sphenix/tg/tg01/jets/tmengel/ppg14/final_v2_overlayclosure_20261223}/fill/${SAMPLE}
mkdir -p "${OUT}"; [ -e "${OUT}/part_${PART}.root" ] && { echo "ERROR: ${OUT}/part_${PART}.root exists"; exit 1; }
SCR=${_CONDOR_SCRATCH_DIR:-$(mktemp -d)}; cd "${SCR}"
ls "${IN}"/*.root | sort | awk -v p="${PART}" -v n="${NPER}" 'NR > p * n && NR <= (p + 1) * n' > files.list
[ -s files.list ] || { echo "ERROR: no files for ${SAMPLE} part ${PART}"; exit 1; }
echo "$(date '+%F %T') ${SAMPLE} part ${PART}: $(wc -l < files.list) files, scale ${SCALE}, truth window ${LO}-${HI}"
cp "${DIJET_ANA}/macros/analysis/crosschecks/overlay_closure_fill_v1.C" .
root -l -b -q "overlay_closure_fill_v1.C+(\"files.list\",\"out.root\",${SCALE},${LO},${HI})" > fill.log 2>&1 || { tail -5 fill.log; echo "ERROR: fill"; exit 1; }
grep "^OK" fill.log || { tail -5 fill.log; echo "ERROR: no OK line"; exit 1; }
cp out.root "${OUT}/part_${PART}.root.tmp" && mv "${OUT}/part_${PART}.root.tmp" "${OUT}/part_${PART}.root"
echo "$(date '+%F %T') done ${OUT}/part_${PART}.root"
