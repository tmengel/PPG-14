#!/usr/bin/env bash
# forward_fit_v2.sh (2026-12-22): forward_fit_v2.C (forward-fold fit of the truth x_J with smooth truth models S1 / S2 / S3, linear V1 / V2 for reference;
# pt1pt2 space, 500 parameter samples + 200 data toys, closure) in the run views of the chain
# "final_v2": the nominal and the systematic variations (JES / JER change the response, the combinatoric variations the data).
# Measured interactively (200 toys): 11-19 s per class after the first compile, 0.55 GB; all in one job (about 15-20 min for 15 x 4 runs).
# Usage: forward_fit_v2.sh "<variations>" [classes, default "0 1 2 3"]
# Output: ${FFIT_OUT:-/sphenix/tg/tg01/jets/tmengel/ppg14/final_v2_20261221/forward_fit_v2}/<variation>/c<c>.{root,txt,log}; existing outputs are skipped.
set -o pipefail
VARS=${1:?Usage: forward_fit_v2.sh "<variations>" [classes]}; CLASSES=${2:-0 1 2 3}
NTOYS=${FFIT_NTOYS:-200}
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export DIJET_ANA="$(cd "${script_dir}/../.." && pwd)" DIJET_SETUP_QUIET=1
source "${DIJET_ANA}/setup.sh" > /dev/null || { echo "ERROR: setup.sh"; exit 1; }
B=/sphenix/tg/tg01/jets/tmengel/ppg14/final_v2_20261221
OUT=${FFIT_OUT:-${B}/forward_fit_v2}
MODELS=${DIJET_ANA}/output/unfolding/inputs/model_truth/models_nagle_20261218.root
PP=${FFIT_PP:-/sphenix/user/tmengel/ppg14/slides/pp_aajes_ceo_20261217/plots/jes_v2/pp_final_hists_aajes.root}
[ -s "${MODELS}" ] && [ -s "${PP}" ] || { echo "ERROR: missing ${MODELS} or ${PP}"; exit 1; }
X=${DIJET_ANA}/macros/analysis
export ROOT_INCLUDE_PATH="${OFFLINE_MAIN}/rootmacros:${DIJET_ANA}/src/dijetana:${X}/crosschecks:${X}/unfolding:${ROOT_INCLUDE_PATH}"   # the order of the working interactive runs
W=${_CONDOR_SCRATCH_DIR:-$(mktemp -d /tmp/ffit.XXXXXX)}; cp "${X}/crosschecks/forward_fit_v2.C" "${W}/" || exit 1
for V in ${VARS}
do
    RUN=${B}/views/${V}; [ -d "${RUN}" ] || { echo "ERROR: no ${RUN}"; exit 1; }
    mkdir -p "${OUT}/${V}"
    for C in ${CLASSES}
    do
        O=${OUT}/${V}/c${C}
        if [ -s "${O}.root" ]; then echo "skip ${V} c${C}"; continue; fi
        cd "${RUN}" || exit 1
        root -l -b -q "${W}/forward_fit_v2.C+(\"${DIJET_ANA}/configs/unfolding_final_v2/binning_AA.config\",${C},\"${O}.tmp\",\"${RUN}/unfolding_hists/unfolding_hists_AA_cent_${C}_r03_nominal.root\",${NTOYS},20261222,\"${MODELS}\",\"${PP}\")" > "${O}.log" 2>&1
        grep -q "^Wrote " "${O}.log" || { echo "ERROR: ${V} c${C}"; tail -n 5 "${O}.log"; exit 1; }
        mv -n "${O}.tmp.root" "${O}.root"; mv -n "${O}.tmp.txt" "${O}.txt"
        echo "$(date '+%F %T') done ${V} c${C}"
    done
done
echo "$(date '+%F %T') forward_fit: done"
