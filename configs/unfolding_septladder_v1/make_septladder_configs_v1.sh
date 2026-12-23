#!/usr/bin/env bash
# make_septladder_configs_v1.sh (2026-12-22): unfolding configs of the September ladder (docs/SEPT_LADDER.md). Each step is a directory
# <step>/binning_AA.config = configs/unfolding_final_v2/binning_AA.config (the sub1 step-0 nominal) with the overrides below, applied
# cumulatively for the ladder L1-L5 and singly on step 0 for S*. The edits are the September recipes of run_septvariant.sh (ppg14,
# 2026-12-04): comb, veto, floor, samples. Only binning_AA.config is read by the chain (final_v2_chain_v7.sh, variation nominal).
# Also writes analysis_noinsitu.config (ANALYSIS_CONFIG_OVERRIDE for the data stage without in-situ, element E5).
# Usage: make_septladder_configs_v1.sh   (refuses to overwrite an existing step directory)
set -euo pipefail
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SRC=${script_dir}/../unfolding_final_v2/binning_AA.config
[ -s "${SRC}" ] || { echo "ERROR: no ${SRC}"; exit 1; }
log() { echo "$(date '+%H:%M:%S') make_septladder_configs_v1: $*"; }

# E9: September event selection, no MBD TDC-flag veto, per-jet UE veto on (= binning_SEPTSEL_AA.config)
veto()    { sed 's/^UNTIMEDVETO: .*/UNTIMEDVETO: 0/; s/^JETVETO: .*/JETVETO: 1/'; }
# E10: September combinatoric subtraction: per-bin delta-phi fits, no v22 / v33 trends, additive level (FLOW_NORM_MODE default 0)
comb()    { grep -v -E '^(FLOW_A[23]_TREND|COMB_EXTERNAL|FLOW_NORM_MODE)'; }
# E11a: sub-leading efficiency per pT2 bin instead of per pair (the September method; same file)
eff0()    { sed 's/^EFF_PER_PAIR: .*/EFF_PER_PAIR: 0/'; }
# E2: truth leading floor 14.5 GeV (first edge above 13.99), reco and measurement regions as run_septvariant.sh "floor"
floor()   { sed 's/^truth_leading_goal: .*/truth_leading_goal: 13.99/; s/^reco_leading_bin_buffer: .*/reco_leading_bin_buffer: 3/; s/^measure_leading_bin_buffer: .*/measure_leading_bin_buffer: 4/'; }
# E1: the three MDC2 samples only
samples() { sed 's/^SAMPLES: .*/SAMPLES: jet10,jet20,jet30/' | grep -v '^SAMPLE_MAX'; }
# E1b (optional, on top of E1): the read_binning stitching defaults (SAMPLE_LO 13.99 / 19.99 / 29.99, snapped to bin edges, no turn-on)
stitch()  { grep -v -E '^(SAMPLE_LO_|SAMPLE_TURNON)' | sed 's/^SAMPLE_SNAP: .*/SAMPLE_SNAP: 1/'; }
ident()   { cat; }

declare -A RECIPE=(
    [L1_veto]="veto"
    [L2_comb]="veto comb"
    [L3_eff0]="veto comb eff0"
    [L4_floor]="veto comb eff0 floor"
    [L5_samples]="veto comb eff0 floor samples"
    [L5b_stitch]="veto comb eff0 floor samples stitch"
    [S10_comb]="comb"
    [S11a_eff0]="eff0"
    [S2_floor]="floor"
    [S1_floorsamples]="floor samples"
    [L0]="ident"
)
for step in "${!RECIPE[@]}"
do
    d=${script_dir}/${step}
    [ -e "${d}" ] && { log "${step} exists, skipped"; continue; }
    mkdir -p "${d}"
    tmp=$(mktemp)
    cp "${SRC}" "${tmp}"
    for e in ${RECIPE[${step}]}; do ${e} < "${tmp}" > "${tmp}.n"; mv "${tmp}.n" "${tmp}"; done
    { echo "# September ladder step ${step}: configs/unfolding_final_v2/binning_AA.config with: ${RECIPE[${step}]}"
      echo "# (configs/unfolding_septladder_v1/make_septladder_configs_v1.sh, docs/SEPT_LADDER.md). Do not edit."
      cat "${tmp}"; } > "${d}/binning_AA.config"
    rm -f "${tmp}"
    log "${step}: ${RECIPE[${step}]}"
done

o=${script_dir}/analysis_noinsitu.config
if [ ! -e "${o}" ]
then
    cat > "${o}" << 'EOT'
# September ladder, element E5 (docs/SEPT_LADDER.md): ANALYSIS_CONFIG_OVERRIDE for the data stage without the in-situ correction.
# Keys replace those of configs/analysis.config. The divisor 1.0 leaves the calibrated pT unchanged (no multiplication anywhere).
INSITU_SOURCE: constant
INSITU_DIVISOR: 1.0
EOT
    log "wrote analysis_noinsitu.config"
fi
