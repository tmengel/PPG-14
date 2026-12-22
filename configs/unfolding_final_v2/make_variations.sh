#!/usr/bin/env bash
# Write the variation configs binning_<name>_AA.config of the chain "final_v2" from the nominal binning_AA.config.
# A variation is the nominal with the overrides listed below: a key that exists is replaced in place,
# a new key is appended. Run it after every change of binning_AA.config.
#   configs/unfolding_final_v2/make_variations.sh
# Against configs/unfolding_aajes_is/make_variations.sh (Tanner 2026-12-21, J. Nagle review items B1 / B10): COMBNSB, COMBNR04 and
# COMBNR20 are gone (no effect with FLOW_NORM_MODE: 1), replaced by the sideband range COMBSB20 / COMBSB22 (FLOW_SB_HIGH,
# makeUnfoldingHists_v3.C). Cross checks, not in the total: COMBPT2Up / Dn, INCLUSIVE, priorjewd, and the flavor set
# (FLAVNOM = nominal on the nine parton-tagged samples, QQMIX38 = qq fraction 0.3845 on the same samples).
set -euo pipefail
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
nominal="${script_dir}/binning_AA.config"

# name | overrides ("KEY: value", separated by ";"; "@file" appends a file; "!flavor" reduces the sample list to the tagged samples)
variations=(
    "posJES|JES: 0.026"
    "negJES|JES: -0.026"
    "posJER|JER: 0.024"
    "negJER|JER: -0.024"
    "COMBLVLUp|FLOW_SYSTEMATIC_NAME: COMBLVLUp;FLOW_LEVEL_SHIFT: 1.0"
    "COMBLVLDown|FLOW_SYSTEMATIC_NAME: COMBLVLDown;FLOW_LEVEL_SHIFT: -1.0"
    "COMBFIT2Up|FLOW_SYSTEMATIC_NAME: COMBFIT2Up;FLOW_ERR_SHIFT: 1.0;FLOW_ERR_WHICH: 2"
    "COMBFIT2Dn|FLOW_SYSTEMATIC_NAME: COMBFIT2Dn;FLOW_ERR_SHIFT: -1.0;FLOW_ERR_WHICH: 2"
    "COMBFIT3Up|FLOW_SYSTEMATIC_NAME: COMBFIT3Up;FLOW_ERR_SHIFT: 1.0;FLOW_ERR_WHICH: 3"
    "COMBFIT3Dn|FLOW_SYSTEMATIC_NAME: COMBFIT3Dn;FLOW_ERR_SHIFT: -1.0;FLOW_ERR_WHICH: 3"
    "COMBSB20|FLOW_SYSTEMATIC_NAME: COMBSB20;FLOW_SB_HIGH: 2.0"
    "COMBSB22|FLOW_SYSTEMATIC_NAME: COMBSB22;FLOW_SB_HIGH: 2.2"
    "COMBPT2Up|FLOW_SYSTEMATIC_NAME: COMBPT2Up;COMB_NC_SIGN: 1;@comb_nonclosure.txt"
    "COMBPT2Dn|FLOW_SYSTEMATIC_NAME: COMBPT2Dn;COMB_NC_SIGN: -1;@comb_nonclosure.txt"
    "INCLUSIVE|INCLUSIVE: 1"
    "priorjewd|PRIOR_MODE: 4;PRIOR_SOURCE: JEWDTGT;PRIOR_NAME: PRIORJEWD"
    "FLAVNOM|!flavor"
    "QQMIX38|!flavor;FLAVOR: 3;FLAVOR_QQ_FRAC: 0.3845"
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
        if [[ "${override}" == "!flavor" ]]
        then
            # the samples without parton flavor leave the list (as unfold_task_v2.sh flavor_split)
            awk -v drop='^(jet5|jet10n|jet10m|jet15n)$' 'BEGIN{FS=OFS=": "}
                /^SAMPLES:/      { n=split($2,a,","); s=""; for(i=1;i<=n;i++) if (a[i] !~ drop) s = s (s==""?"":",") a[i]; print "SAMPLES: " s; next }
                /^SAMPLE_MAX:/   { next }
                /^SAMPLE_TURNON:/{ n=split($2,a,","); s=""; for(i=1;i<=n;i++) { split(a[i],b,":"); if (b[1] !~ drop) s = s (s==""?"":",") a[i] } print "SAMPLE_TURNON: " s; next }
                { print }' "${out}" > "${out}.tmp" && mv "${out}.tmp" "${out}"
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
