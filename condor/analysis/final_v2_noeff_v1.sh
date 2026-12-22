#!/usr/bin/env bash
# final_v2_noeff_v1.sh (2026-12-22): cross check NOEFF of the chain "final_v2": the nominal chain with the sub-leading efficiency set
# to 1 (file of make_unity_efficiency_v1.C), the four classes in sequence (about 30 min). Own base directory, as b11_unfold_v1.sh.
# Usage: final_v2_noeff_v1.sh [classes, default "0 1 2 3"]
# Environment: DIJET_ANA; NOEFF_BASE (default /sphenix/tg/tg01/jets/tmengel/ppg14/final_v2_20261221/noeff_v1), holding
#   efficiency/probability_hists_AA_r03_unity.root and the prepared run directory runs/nominal.
set -euo pipefail
: "${DIJET_ANA:?DIJET_ANA not set}"
B="${NOEFF_BASE:-/sphenix/tg/tg01/jets/tmengel/ppg14/final_v2_20261221/noeff_v1}"
export FINAL_V2_EFF="${B}/efficiency/probability_hists_AA_r03_unity.root" FINAL_V2_BASE="${B}"
[ -s "${FINAL_V2_EFF}" ] || { echo "ERROR: no ${FINAL_V2_EFF}"; exit 1; }
for C in ${1:-0 1 2 3}
do
    "${DIJET_ANA}/condor/analysis/final_v2_chain_v2.sh" "${C}" nominal || { echo "ERROR: final_v2_noeff_v1 class ${C}"; exit 1; }
done
echo "$(date '+%F %T') final_v2_noeff: done"
