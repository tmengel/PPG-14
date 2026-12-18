#!/usr/bin/env bash
# targets_v2.sh (ppg14 CEO, 2026-12-17): targets_v1.sh with production/weights/l21_response_targets_v2.C, which reads the flow trend of the fallback
# template from a trend file (third argument) instead of the stored trend2 constants. The sum-E_T data target of the response weight on a data input.
# Usage: targets_v2.sh <unfold_input.root> <output.root> <trend file>; the log goes next to the output (<output>.txt, as the desk's data_targets_signal_v1.txt).
set -euo pipefail
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
IN=${1:?Usage: targets_v2.sh <input> <output> <trend file>}; OUT=${2:?output}; TREND=${3:?trend file}
log() { echo "[$(date '+%F %T')] $*"; }
export DIJET_ANA="$(cd "${script_dir}/../.." && pwd)"
export DIJET_SETUP_QUIET=1
set +u; source "${DIJET_ANA}/setup.sh" > /dev/null || { echo "ERROR: setup.sh"; exit 1; }; set -u
[ -e "${OUT}" ] && { echo "ERROR: ${OUT} exists"; exit 1; }
S=${_CONDOR_SCRATCH_DIR:-$(mktemp -d)}; cd "${S}"
log "stage ${IN}"; cp "${IN}" input.root || { echo "ERROR: stage-in"; exit 1; }
cp "${DIJET_ANA}/production/weights/l21_response_targets_v2.C" .
echo "input: ${IN} (staged as input.root); trend: ${TREND}" > out.txt
root -l -b -q "l21_response_targets_v2.C+(\"input.root\",\"out.root\",\"${TREND}\")" >> out.txt 2>&1 || { tail -20 out.txt; echo "ERROR: l21"; exit 1; }
[ -s out.root ] || { tail -20 out.txt; echo "ERROR: no output"; exit 1; }
cp out.root "${OUT}.tmp" && mv "${OUT}.tmp" "${OUT}"; cp out.txt "${OUT%.root}.txt"
log "OK ${OUT}"
