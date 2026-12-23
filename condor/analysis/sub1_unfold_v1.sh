#!/usr/bin/env bash
# sub1_unfold_v1.sh (2026-12-22): unfolding of the sub1 cross check (docs/SUB1_CROSSCHECK.md), one centrality class per call: the
# final_v2 nominal chain (final_v2_chain_v6.sh, variation "nominal") on the data, sub-leading efficiency and response sets of the
# collection JET_COLL (default sub1), all from FINAL_STORE (aajes_merge_sub1_v1, match_sub1_v1). Configs and trend constants: the
# nominal's (configs/unfolding_final_v2) unless SUB1_CFGDIR is set (second pass after a trend refit).
# Usage: sub1_unfold_v1.sh <class 0-3>. Output ${FINAL_STORE}/unfold/{runs/nominal,views}; the run directory is made with
# make_rundir.sh before submitting (README).
set -euo pipefail
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
C=${1:?Usage: sub1_unfold_v1.sh <class 0-3>}
die() { echo "ERROR: sub1_unfold_v1 $*"; exit 1; }
[ -n "${FINAL_STORE:-}" ] || die "FINAL_STORE not set"
case ${FINAL_STORE} in */PPG-14_final_20261217|*/final_v2_20261221) die "FINAL_STORE ${FINAL_STORE} is a published store" ;; esac
COLL=${JET_COLL:-sub1}
export FINAL_V2_DATA=${FINAL_STORE}/data/unfold_input_${COLL}_emf_div.root
export FINAL_V2_EFF=${FINAL_STORE}/data/efficiency/probability_hists_AA_r03_${COLL}_emf_div_notube.root
export FINAL_V2_SIM=${FINAL_STORE}/response_sets
export FINAL_V2_NOMSET=nom_emf_${COLL} POSJER_SET=jerUp_emf_${COLL} NEGJER_SET=jerDn_emf_${COLL}
export FINAL_V2_BASE=${SUB1_UNFOLD_BASE:-${FINAL_STORE}/unfold}
[ -n "${SUB1_CFGDIR:-}" ] && export FINAL_V2_CFGDIR=${SUB1_CFGDIR}
echo "sub1_unfold_v1: collection ${COLL}, data ${FINAL_V2_DATA}, simulation ${FINAL_V2_SIM}/${FINAL_V2_NOMSET}, base ${FINAL_V2_BASE}, configs ${FINAL_V2_CFGDIR:-default}"
"${script_dir}/final_v2_chain_v6.sh" "${C}" nominal || die "class ${C}"
