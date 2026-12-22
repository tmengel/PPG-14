#!/usr/bin/env bash
# make_flavor_pure_v1.sh (2026-12-22): configs of the pure parton-tag cross checks of the chain "final_v2":
#   binning_FLAVQQ_AA.config   = binning_FLAVNOM_AA.config + FLAVOR: 1 (response from the qq-tagged pairs only)
#   binning_FLAVQGGG_AA.config = binning_FLAVNOM_AA.config + FLAVOR: 2 (response from the qg + gg tagged pairs only)
# The reference of both is FLAVNOM (nominal on the nine parton-tagged samples). make_variations.sh is not changed.
set -euo pipefail
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
for entry in "FLAVQQ|1" "FLAVQGGG|2"
do
    name="${entry%%|*}"; out="${script_dir}/binning_${name}_AA.config"
    [ -e "${out}" ] && { echo "ERROR: ${out} exists"; exit 1; }
    {
        echo "# Variation ${name}: binning_FLAVNOM_AA.config with FLAVOR: ${entry#*|} (make_flavor_pure_v1.sh). Do not edit."
        grep -v '^#' "${script_dir}/binning_FLAVNOM_AA.config"
        echo "FLAVOR: ${entry#*|}"
    } > "${out}"
    echo "Wrote ${out}"
done
