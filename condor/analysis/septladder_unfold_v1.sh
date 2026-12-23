#!/usr/bin/env bash
# septladder_unfold_v1.sh (2026-12-22): one unfolding run of the September ladder (docs/SEPT_LADDER.md), one centrality class per call:
# the final_v2 nominal chain (final_v2_chain_v7.sh, variation "nominal") with the config, data, efficiency and response set of the
# step's row in configs/unfolding_septladder_v1/steps_v1.txt.
# Usage: septladder_unfold_v1.sh <step> <class 0-3>     the chain (condor job septladder_unfold_v1.job)
#        septladder_unfold_v1.sh <step> prepare         make_rundir.sh for the step's run directory, with the step's efficiency file
#        septladder_unfold_v1.sh <step> print           resolve and check the inputs, print the chain command (dry run, writes nothing)
# Environment: FINAL_STORE = the sub1 store (final_v2_sub1_20261222, read only here); SEPTLADDER_STORE = the new ladder store.
# Output ${SEPTLADDER_STORE}/<step>/{runs/nominal,views}.
set -euo pipefail
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
STEP=${1:?Usage: septladder_unfold_v1.sh <step> <class 0-3|prepare|print>}; MODE=${2:?Usage: septladder_unfold_v1.sh <step> <class 0-3|prepare|print>}
die() { echo "ERROR: septladder_unfold_v1 ${STEP} $*"; exit 1; }
[ -n "${FINAL_STORE:-}" ] && [ -n "${SEPTLADDER_STORE:-}" ] || die "FINAL_STORE and SEPTLADDER_STORE must be set"
for s in "${FINAL_STORE}" "${SEPTLADDER_STORE}"; do case ${s} in */PPG-14_final_20261217|*/final_v2_20261221) die "${s} is a published store" ;; esac; done
[ "${SEPTLADDER_STORE}" != "${FINAL_STORE}" ] || die "SEPTLADDER_STORE must not be the sub1 store"
ANA="$(cd "${script_dir}/../.." && pwd)"
CDIR=${ANA}/configs/unfolding_septladder_v1
read -r _ CFG D E SB SET <<< "$(awk -v s="${STEP}" '$1 == s && $1 !~ /^#/' "${CDIR}/steps_v1.txt")" || true
[ -n "${SET:-}" ] || die "no row in ${CDIR}/steps_v1.txt"
case ${D} in D0) DATA=${FINAL_STORE}/data/unfold_input_sub1_emf_div.root ;; D8) DATA=${SEPTLADDER_STORE}/data_noaajes/unfold_input_sub1_emf_div.root ;;
             D9) DATA=${SEPTLADDER_STORE}/data_raw/unfold_input_sub1_rawpt.root ;; *) die "data token ${D}" ;; esac
case ${E} in E0) EFF=${FINAL_STORE}/data/efficiency/probability_hists_AA_r03_sub1_emf_div_notube.root ;;
             E8) EFF=${SEPTLADDER_STORE}/data_noaajes/efficiency/probability_hists_AA_r03_sub1_emf_div_notube.root ;;
             E11) EFF=${SEPTLADDER_STORE}/data_septeff/probability_hists_AA_r03.root ;; *) die "efficiency token ${E}" ;; esac
case ${SB} in S0) SIM=${FINAL_STORE}/response_sets ;; SL) SIM=${SEPTLADDER_STORE}/response_sets ;; *) die "simulation token ${SB}" ;; esac
export FINAL_V2_DATA=${DATA} FINAL_V2_EFF=${EFF} FINAL_V2_SIM=${SIM} FINAL_V2_NOMSET=${SET}
export FINAL_V2_CFGDIR=${CDIR}/${CFG} FINAL_V2_BASE=${SEPTLADDER_STORE}/${STEP}
echo "septladder_unfold_v1 ${STEP}: config ${FINAL_V2_CFGDIR}, data ${DATA}, efficiency ${EFF}, simulation ${SIM}/${SET}, base ${FINAL_V2_BASE}"
miss=0; for f in "${DATA}" "${EFF}" "${SIM}/${SET}/nevents.txt" "${FINAL_V2_CFGDIR}/binning_AA.config"; do [ -s "${f}" ] || { echo "  missing ${f}"; miss=1; }; done
if [ -s "${SIM}/${SET}/nevents.txt" ]
then
    for nm in $(awk '/^SAMPLES:/{gsub(","," ",$2); print $2}' "${FINAL_V2_CFGDIR}/binning_AA.config")
    do
        grep -q "^${nm} " "${SIM}/${SET}/nevents.txt" && [ -s "${SIM}/${SET}/exclusive/${nm}_scaled.root" ] || { echo "  sample ${nm} not in ${SIM}/${SET}"; miss=1; }
    done
fi
case ${MODE} in
    print)
        echo "  run directory ${FINAL_V2_BASE}/runs/nominal: $([ -s "${FINAL_V2_BASE}/runs/nominal/unfolding_hists/probability_hists_AA_r03.root" ] && echo prepared || echo 'not prepared')"
        echo "  chain: ${script_dir}/final_v2_chain_v7.sh <class> nominal"
        [ ${miss} = 0 ] && echo "  inputs complete" || echo "  inputs INCOMPLETE" ;;
    prepare)
        [ ${miss} = 0 ] || die "inputs incomplete"
        export DIJET_SETUP_QUIET=1; set +u; source "${ANA}/setup.sh" > /dev/null || die "setup.sh"; set -u
        "${ANA}/macros/analysis/unfolding/make_rundir.sh" "${FINAL_V2_BASE}/runs/nominal" "${EFF}" || die "make_rundir.sh"
        cmp -s "${EFF}" "${FINAL_V2_BASE}/runs/nominal/unfolding_hists/probability_hists_AA_r03.root" || die "run directory holds another efficiency file" ;;
    [0-3])
        [ ${miss} = 0 ] || die "inputs incomplete"
        "${script_dir}/final_v2_chain_v7.sh" "${MODE}" nominal || die "class ${MODE}" ;;
    *) die "mode ${MODE}" ;;
esac
