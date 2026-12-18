#!/usr/bin/env bash
# make_final_plots_aajes_v3.sh (PPG-14, 2026-12-17): the result figures of the note (xj_final, relunc, xj_compare, xj_vs_prelim and their
# .txt) from an existing systematics table, with plot_final_aajes_v3.C. Only the plotting step of make_results_aajes_v2.sh; reads the
# run, writes only <outdir>.
#   plotting/make_final_plots_aajes_v3.sh <run base> <outdir>
#     <run base>  name below output/unfolding, or an absolute path (the stored run ${N}/a2w_aajes_is_20261217/runs/aajes_is_20261217);
#                 needs <run base>/sys/unfold_sys_v3.root (make_results_aajes_v2.sh results)
#     <outdir>    new directory
#   RESULT_LOOK   new (default; review fixes: legend names in xj_compare, ratio 0-2.5 in xj_vs_prelim) or old (the v2 pages)
#   F1215, FA2W, RESULTS  inputs of the comparison (defaults: output/comparisons/records/*.root, output/comparisons)
# Seconds, interactive node.
set -euo pipefail
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
RB=${1:?Usage: make_final_plots_aajes_v3.sh <run base> <outdir>}
O=${2:?Usage: make_final_plots_aajes_v3.sh <run base> <outdir>}
F1215=${F1215:-${script_dir}/../output/comparisons/records/A1_scaled_perbin_w30.root}
FA2W=${FA2W:-${script_dir}/../output/comparisons/records/NEWTREND_v2_projnone_perbin_w30.root}
RESULTS=${RESULTS:-${script_dir}/../output/comparisons}
OLD=false; [ "${RESULT_LOOK:-new}" = old ] && OLD=true
log() { echo "[$(date '+%F %T')] $*"; }
export DIJET_SETUP_QUIET=1
set +u; source "${script_dir}/../setup.sh" < /dev/null > /dev/null 2>&1; set -u
export ROOT_INCLUDE_PATH=${OFFLINE_MAIN}/rootmacros:${ROOT_INCLUDE_PATH:-}
case ${RB} in /*) B=${RB} ;; *) B=${DIJET_ANA}/output/unfolding/${RB} ;; esac
SYSF=${B}/sys/unfold_sys_v3.root
[ -s "${SYSF}" ] || { echo "ERROR: no ${SYSF}"; exit 1; }
[ -e "${O}" ] && { echo "ERROR: ${O} exists; not overwritten"; exit 1; }
mkdir -p "${O}"; O=$(readlink -f "${O}")
SCR=$(mktemp -d "${TMPDIR:-/tmp}/make_final_plots_aajes_v3.XXXXXX")
cp "${script_dir}/results/plot_final_aajes_v3.C" "${SCR}/"
( cd "${SCR}" && root -l -b -q "plot_final_aajes_v3.C+(\"${SYSF}\",\"${F1215}\",\"${FA2W}\",\"${RESULTS}\",\"${O}\",${OLD})" > "${O}/plot_final_aajes_v3.log" 2>&1 ) \
    || { echo "ERROR: plot_final_aajes_v3.C failed, see ${O}/plot_final_aajes_v3.log"; exit 1; }
log "Wrote ${O}"
