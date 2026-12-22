#!/usr/bin/env bash
# forward_fold_sys_v1.sh (2026-12-22): forward_fold_v1.C (truth hypotheses folded with the response, reconstructed-level x_J of the
# data) in the run views of systematic variations of the chain "final_v2", for the systematic uncertainty of the reco-level model
# comparison: JES / JER change the response the models are folded with, the combinatoric variations change the data.
# About 30 s per class and variation; all in one job (about 25 min).
# Usage: forward_fold_sys_v1.sh "<variations>" [classes, default "0 1 2 3"]
# Output: ${FF_OUT:-/sphenix/tg/tg01/jets/tmengel/ppg14/final_v2_20261221/forward_fold_sys_v1}/<variation>/c<c>.{root,txt,log}; existing outputs are skipped.
set -o pipefail
VARS=${1:?Usage: forward_fold_sys_v1.sh "<variations>" [classes]}; CLASSES=${2:-0 1 2 3}
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export DIJET_ANA="$(cd "${script_dir}/../.." && pwd)" DIJET_SETUP_QUIET=1
source "${DIJET_ANA}/setup.sh" > /dev/null || { echo "ERROR: setup.sh"; exit 1; }
B=/sphenix/tg/tg01/jets/tmengel/ppg14/final_v2_20261221
OUT=${FF_OUT:-${B}/forward_fold_sys_v1}
MODELS=${DIJET_ANA}/output/unfolding/inputs/model_truth/models_nagle_20261218.root
PP=${FF_PP:-/sphenix/user/tmengel/ppg14/slides/pp_aajes_ceo_20261217/plots/jes_v2/pp_final_hists_aajes.root}
[ -s "${MODELS}" ] && [ -s "${PP}" ] || { echo "ERROR: missing ${MODELS} or ${PP}"; exit 1; }
X=${DIJET_ANA}/macros/analysis
export ROOT_INCLUDE_PATH="${OFFLINE_MAIN}/rootmacros:${DIJET_ANA}/src/dijetana:${X}/crosschecks:${X}/unfolding:${ROOT_INCLUDE_PATH}"   # the order of the working interactive runs
W=${_CONDOR_SCRATCH_DIR:-$(mktemp -d /tmp/ffsys.XXXXXX)}; cp "${X}/crosschecks/forward_fold_v1.C" "${W}/" || exit 1
for V in ${VARS}
do
    RUN=${B}/views/${V}; [ -d "${RUN}" ] || { echo "ERROR: no ${RUN}"; exit 1; }
    mkdir -p "${OUT}/${V}"
    for C in ${CLASSES}
    do
        O=${OUT}/${V}/c${C}
        if [ -s "${O}.root" ]; then echo "skip ${V} c${C}"; continue; fi
        cd "${RUN}" || exit 1
        root -l -b -q "${W}/forward_fold_v1.C+(\"${DIJET_ANA}/configs/unfolding_final_v2/binning_AA.config\",${C},\"perbin\",\"${O}.tmp\",0,2,2,\"${RUN}/unfolding_hists/unfolding_hists_AA_cent_${C}_r03_nominal.root\",10,20261212,8,10,2.0,1,\"${MODELS}\",\"${PP}\")" > "${O}.log" 2>&1
        grep -q "^Wrote " "${O}.log" || { echo "ERROR: ${V} c${C}"; tail -n 5 "${O}.log"; exit 1; }
        mv -n "${O}.tmp.root" "${O}.root"; mv -n "${O}.tmp.txt" "${O}.txt"
        echo "$(date '+%F %T') done ${V} c${C}"
    done
done
echo "$(date '+%F %T') forward_fold_sys: done"
