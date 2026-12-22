#!/usr/bin/env bash
# b11_unfold_v1.sh (2026-12-21): unfolding of the B11 cross check (residual Au+Au JES below 25 GeV: "unity", "map"), one
# centrality class per call: the final_v2 nominal chain (final_v2_chain_v2.sh, variation "nominal") on the data and the
# sub-leading efficiency of each treatment (aajes_chunk_v2 / aajes_merge_v2). Simulation, configs and trend constants are the
# nominal's. Usage: b11_unfold_v1.sh <class 0-3>; environment B11_BASE (directory with data/<low>/ from the merge).
# Output B11_BASE/<low>/{runs/nominal,views}; the run directories are made with make_rundir.sh before submitting (README).
set -euo pipefail
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
C=${1:?Usage: b11_unfold_v1.sh <class 0-3>}; B=${B11_BASE:?B11_BASE}
for L in ${B11_LOW:-unity map}
do
    export FINAL_V2_DATA=${B}/data/${L}/unfold_input_rhonf_emf_div.root
    export FINAL_V2_EFF=${B}/data/${L}/efficiency/probability_hists_AA_r03_rhonf_emf_div_notube.root
    export FINAL_V2_BASE=${B}/${L}
    "${script_dir}/final_v2_chain_v2.sh" "${C}" nominal || { echo "ERROR: b11_unfold_v1 ${L} class ${C}"; exit 1; }
done
