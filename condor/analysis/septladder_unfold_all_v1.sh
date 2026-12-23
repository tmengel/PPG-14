#!/usr/bin/env bash
# septladder_unfold_all_v1.sh (2026-12-23): septladder_unfold_v1.sh for one step, the four classes in sequence (one class takes about
# 5 min, so they are grouped into one job of about 20 min). Usage: septladder_unfold_all_v1.sh <step>
set -euo pipefail
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
STEP=${1:?Usage: septladder_unfold_all_v1.sh <step>}
for C in 0 1 2 3; do "${script_dir}/septladder_unfold_v1.sh" "${STEP}" "${C}" || { echo "ERROR: ${STEP} class ${C}"; exit 1; }; done
echo "$(date '+%F %T') septladder ${STEP}: done"
