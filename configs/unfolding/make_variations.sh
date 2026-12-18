#!/usr/bin/env bash
# Write the systematic-variation configs binning_<name>_AA.config from the nominal binning_AA.config.
# A variation is the nominal with the overrides listed below: a key that exists is replaced in place,
# a new key is appended. Run it after every change of binning_AA.config.
#   configs/unfolding/make_variations.sh
set -euo pipefail
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
nominal="${script_dir}/binning_AA.config"

# name | overrides ("KEY: value", separated by ";")
variations=(
    "posJES|JES: 0.026"
    "negJES|JES: -0.026"
    "posJER|JER: 0.024"
    "negJER|JER: -0.024"
    "prior|PRIOR: 1"
    "COMBLVLUp|FLOW_SYSTEMATIC_NAME: COMBLVLUp;FLOW_LEVEL_SHIFT: 1.0"
    "COMBLVLDown|FLOW_SYSTEMATIC_NAME: COMBLVLDown;FLOW_LEVEL_SHIFT: -1.0"
    "COMBFIT2Up|FLOW_SYSTEMATIC_NAME: COMBFIT2Up;FLOW_ERR_SHIFT: 1.0;FLOW_ERR_WHICH: 2"
    "COMBFIT2Dn|FLOW_SYSTEMATIC_NAME: COMBFIT2Dn;FLOW_ERR_SHIFT: -1.0;FLOW_ERR_WHICH: 2"
    "COMBFIT3Up|FLOW_SYSTEMATIC_NAME: COMBFIT3Up;FLOW_ERR_SHIFT: 1.0;FLOW_ERR_WHICH: 3"
    "COMBFIT3Dn|FLOW_SYSTEMATIC_NAME: COMBFIT3Dn;FLOW_ERR_SHIFT: -1.0;FLOW_ERR_WHICH: 3"
    "COMBNR04|FLOW_SYSTEMATIC_NAME: COMBNR04;FLOW_FIT_LOW: 0.4"
    "COMBNR20|FLOW_SYSTEMATIC_NAME: COMBNR20;FLOW_FIT_HIGH: 2.0"
    "COMBNSB|FLOW_SYSTEMATIC_NAME: COMBNSB;FLOW_FIT_SOURCE: 1"
    "COMBFLAT3|FLOW_SYSTEMATIC_NAME: COMBFLAT3;FLOW_A2_TREND_C3: 0:0;FLOW_A2_TREND_COV_C3: 0:0:0;FLOW_A3_TREND_C3: 0:0;FLOW_A3_TREND_COV_C3: 0:0:0"
    "COMBPT2Up|FLOW_SYSTEMATIC_NAME: COMBPT2Up;COMB_NC_SIGN: 1;@comb_nonclosure.txt"
    "COMBPT2Dn|FLOW_SYSTEMATIC_NAME: COMBPT2Dn;COMB_NC_SIGN: -1;@comb_nonclosure.txt"
)

for entry in "${variations[@]}"
do
    name="${entry%%|*}"
    out="${script_dir}/binning_${name}_AA.config"
    {
        echo "# Variation ${name}: binning_AA.config with the overrides of make_variations.sh. Do not edit."
        grep -v '^#' "${nominal}" | cat -s
    } > "${out}"
    IFS=';' read -r -a overrides <<< "${entry#*|}"
    for override in "${overrides[@]}"
    do
        if [[ "${override}" == @* ]]
        then
            grep -v '^#' "${script_dir}/${override#@}" >> "${out}"
            continue
        fi
        key="${override%%:*}"
        if grep -q "^${key}:" "${out}"
        then
            sed -i "s|^${key}:.*|${override}|" "${out}"
        else
            echo "${override}" >> "${out}"
        fi
    done
    echo "Wrote ${out}"
done
