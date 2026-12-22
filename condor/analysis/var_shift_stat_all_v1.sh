#!/usr/bin/env bash
# var_shift_stat_all_v1.sh (2026-12-22): var_shift_stat_v1.sh for a list of variations in one job (one variation takes about a
# minute, so the 16 are grouped: about 20 min in total).
# Usage: var_shift_stat_all_v1.sh "<variations>" [classes] [ndata] [nresp]
set -uo pipefail
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
for V in ${1:?Usage: var_shift_stat_all_v1.sh "<variations>" [classes] [ndata] [nresp]}
do
    "${script_dir}/var_shift_stat_v1.sh" "${V}" "${2:-0 1 2 3}" "${3:-200}" "${4:-100}" || { echo "ERROR: ${V}"; exit 1; }
done
echo "$(date '+%F %T') var_shift_stat_all: done"
