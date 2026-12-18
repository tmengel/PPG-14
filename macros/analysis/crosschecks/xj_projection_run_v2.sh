#!/usr/bin/env bash
# xj_projection_run_v2.sh (PPG-14, 2026-12-18): run_v1 with xj_projection_v3.C (normalisation corrected, see its header).
# xj_projection_run_v1.sh (PPG-14, 2026-12-17): note figure xj_projection_filled_truth.pdf (and .txt): truth x_J filled per pair
# against the x_J projected from the binned (pT1, pT2) truth, per class, from the response files of the nominal run (xj_projection_v2.C).
# Worker 2 (12-17) ran xj_projection_v1.C on the desk copy of the run; this driver reads the stored run instead (same files).
#   macros/analysis/crosschecks/xj_projection_run_v2.sh <run base> <outdir> [sys]
#     <run base>  name below output/unfolding, or an absolute path (the stored run ${N}/a2w_aajes_is_20261217/runs/aajes_is_20261217); read only
#     <outdir>    new directory; gets xj_projection_<sys>.pdf/.txt and, for sys = nominal, the note names xj_projection_filled_truth.pdf/.txt
#     [sys]       nominal (default) or PRIMER2_nominal
#   PROJ_LOOK     new (default; legend kept inside the pads) or old (the v1 legend as in the 12-17 note)
# Interactive, seconds.
set -o pipefail   # no -u: sphenix_setup.sh uses unset variables
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
RB=${1:?Usage: xj_projection_run_v2.sh <run base> <outdir> [sys]}
O=${2:?Usage: xj_projection_run_v2.sh <run base> <outdir> [sys]}
SYS=${3:-nominal}
export DIJET_SETUP_QUIET=1
source "${script_dir}/../../../setup.sh" < /dev/null > /dev/null 2>&1
OLD=false; [ "${PROJ_LOOK:-new}" = old ] && OLD=true
case ${RB} in /*) B=${RB} ;; *) B=${DIJET_ANA}/output/unfolding/${RB} ;; esac
R=${B}/A1_scaled/perbin/one_update_perbin
[ -d "${R}/response_matrices" ] || { echo "ERROR: no run directory ${R}"; exit 1; }
[ -e "${O}" ] && { echo "ERROR: ${O} exists; not overwritten"; exit 1; }
mkdir -p "${O}"; O=$(readlink -f "${O}")
S=$(mktemp -d "${TMPDIR:-/tmp}/xj_projection.XXXXXX")
cp "${script_dir}/xj_projection_v3.C" "${S}/"
export ROOT_INCLUDE_PATH=${OFFLINE_MAIN}/rootmacros:${ROOT_INCLUDE_PATH:-}
root -l -b -q "${S}/xj_projection_v3.C+(\"${R}\",\"${O}\",\"${SYS}\",0.30,${OLD})" > "${O}/xj_projection.log" 2>&1 \
    || { echo "ERROR: xj_projection_v3.C failed, see ${O}/xj_projection.log"; exit 1; }
grep "^Wrote" "${O}/xj_projection.log"
if [ "${SYS}" = nominal ]; then
    cp "${O}/xj_projection_nominal.pdf" "${O}/xj_projection_filled_truth.pdf"
    cp "${O}/xj_projection_nominal.txt" "${O}/xj_projection_filled_truth.txt"
fi
