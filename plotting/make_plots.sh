#!/usr/bin/env bash
# make_plots.sh
# Figures of the final result from the systematics file of plotting/make_results.sh: the unfolded x_J distribution per
# class with its statistical and systematic uncertainties (results/plot_xj_result.C; optional overlays: model truth and
# the p+p reference) and the relative uncertainty per source (results/plot_xj_sys.C). The macros are copied to scratch and
# compiled there; PDFs go to $OUT/results/.
# Inputs (environment variables):
#   SYSFILE : default ${UNFOLD_RUN_BASE}/sys/<RESPONSE_SCHEME>_perbin_w30.root
#   MODEL   : model truth file, default output/unfolding/inputs/model_truth/jewel_recoil.root ("" = no overlay)
#   PP      : p+p reference, default output/unfolding/inputs/final_plots_pp_r03.root ("" = no overlay)
#   CONF    : binning config, default configs/unfolding/binning_AA.config
#   TAG     : name tag of the PDFs, default nominal
#   OUT     : output root, default $DIJET_ANA/output/plots
# Usage: source setup.sh; plotting/make_plots.sh
set -euo pipefail

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
: "${DIJET_ANA:?source setup.sh first (DIJET_ANA unset)}"
: "${OFFLINE_MAIN:?source setup.sh first (OFFLINE_MAIN unset)}"

log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*"; }

scheme="$("${DIJET_ANA}/scripts/config_get.sh" RESPONSE_SCHEME)"
SYSFILE="${SYSFILE:-${UNFOLD_RUN_BASE:?UNFOLD_RUN_BASE unset}/sys/${scheme}_perbin_w30.root}"
MODEL="${MODEL-${DIJET_ANA}/output/unfolding/inputs/model_truth/jewel_recoil.root}"
PP="${PP-${DIJET_ANA}/output/unfolding/inputs/final_plots_pp_r03.root}"
CONF="${CONF:-${DIJET_ANA}/configs/unfolding/binning_AA.config}"
TAG="${TAG:-nominal}"
OUT="${OUT:-${DIJET_ANA}/output/plots}"

[ -s "${SYSFILE}" ] || { echo "ERROR: no ${SYSFILE} (run plotting/make_results.sh first)"; exit 1; }
mkdir -p "${OUT}/results" "${SCRATCH:-${TMPDIR:-/tmp}}"
scratch="$(mktemp -d "${SCRATCH:-${TMPDIR:-/tmp}}/result_plots.XXXXXX")"
cp "${script_dir}/results/plot_xj_result.C" "${script_dir}/results/plot_xj_sys.C" "${scratch}/"

rc=0
run()
{
    local r=0
    log "RUN  $1"
    ( cd "${scratch}" && root -l -b -q -e "gSystem->AddIncludePath(\"-I${OFFLINE_MAIN}/rootmacros\");" "$1" ) > "${scratch}/log.txt" 2>&1 || r=1
    grep "^Wrote" "${scratch}/log.txt" | sed 's/^/    /' || true
    if [ "${r}" -ne 0 ] || grep -q "^Error in <ACLiC>" "${scratch}/log.txt"; then
        rc=1
        echo "ERROR: $1 failed"
        tail -20 "${scratch}/log.txt"
    fi
}
run "plot_xj_result.C+(\"${SYSFILE}\",\"data\",\"${MODEL}\",\"${PP}\",1,\"${CONF}\",\"${OUT}/results\",\"${TAG}\")"
run "plot_xj_sys.C+(\"${SYSFILE}\",\"${OUT}/results\",\"${TAG}\")"
rm -rf "${scratch}"
log "done, PDFs in ${OUT}/results/"
exit "${rc}"
