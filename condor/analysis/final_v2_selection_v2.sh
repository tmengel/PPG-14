#!/usr/bin/env bash
# final_v2_selection_v2.sh (2026-12-22): one event-selection cross check of the chain "final_v2" (TDCOFF or SEPTSEL,
# final_v2_chain_v5.sh), the four classes in sequence (about 30 min).
# Usage: final_v2_selection_v2.sh <TDCOFF|SEPTSEL> [classes, default "0 1 2 3"]
set -euo pipefail
: "${DIJET_ANA:?DIJET_ANA not set}"
V="${1:?Usage: final_v2_selection_v2.sh <TDCOFF|SEPTSEL> [classes]}"
for C in ${2:-0 1 2 3}
do
    "${DIJET_ANA}/condor/analysis/final_v2_chain_v5.sh" "${C}" "${V}" || { echo "ERROR: class ${C}"; exit 1; }
    grep "^Event selection:" "${FINAL_V2_BASE:-/sphenix/tg/tg01/jets/tmengel/ppg14/final_v2_20261221}/runs/${V}/logs/chain/datastage_cent${C}.log"
done
echo "$(date '+%F %T') final_v2_selection ${V}: done"
