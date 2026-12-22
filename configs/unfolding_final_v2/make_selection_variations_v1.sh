#!/usr/bin/env bash
# make_selection_variations_v1.sh (2026-12-22): event-selection cross checks of the chain "final_v2" for the September-to-now
# tracking (not systematic variations):
#   binning_TDCOFF_AA.config  = nominal with UNTIMEDVETO: 0 (no MBD TDC-flag veto)
#   binning_SEPTSEL_AA.config = nominal with UNTIMEDVETO: 0 and JETVETO: 1 (the per-jet <pT,sub> veto of September in place of the flag)
# make_variations.sh is not changed.
set -euo pipefail
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
for entry in "TDCOFF|UNTIMEDVETO: 0" "SEPTSEL|UNTIMEDVETO: 0;JETVETO: 1"
do
    name="${entry%%|*}"; out="${script_dir}/binning_${name}_AA.config"
    [ -e "${out}" ] && { echo "ERROR: ${out} exists"; exit 1; }
    {
        echo "# Variation ${name}: binning_AA.config with ${entry#*|} (make_selection_variations_v1.sh). Do not edit."
        grep -v '^#' "${script_dir}/binning_AA.config" | cat -s
    } > "${out}"
    IFS=';' read -r -a overrides <<< "${entry#*|}"
    for override in "${overrides[@]}"
    do
        key="${override%%:*}"
        grep -q "^${key}:" "${out}" || { echo "ERROR: no key ${key}"; exit 1; }
        sed -i "s|^${key}:.*|${override}|" "${out}"
    done
    echo "Wrote ${out}"
done
