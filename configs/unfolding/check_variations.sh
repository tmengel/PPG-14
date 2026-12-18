#!/usr/bin/env bash
# Print every variation config as a diff of its keys against the nominal ("<" = nominal only, ">" = variation only).
#   configs/unfolding/check_variations.sh
set -euo pipefail
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
keys() { grep -v '^#' "$1" | grep -v '^ *$'; }
for f in "${script_dir}"/binning_*_AA.config
do
    echo "=== $(basename "${f}")"
    diff <(keys "${script_dir}/binning_AA.config") <(keys "${f}") | grep '^[<>]' || true
done
