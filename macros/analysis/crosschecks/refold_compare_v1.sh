#!/usr/bin/env bash
# refold_compare_v1.sh (PPG-14, 2026-12-17): note figures refold_w30-36_excl_incl.pdf, refold_w36-43_excl_incl.pdf (and refold_compare.txt):
# refolded / measured against reco pT,2 for the nominal (exclusive pairs) and the inclusive-measurement run, with fiveidx_unfold_compare_v4.C.
# Worker 2 (12-17) ran fiveidx_unfold_compare_v3.C on the desk copy of the run; this driver reads the stored run instead (same histograms).
#   macros/analysis/crosschecks/refold_compare_v1.sh <run base> <outdir> [inclusive run dir]
#     <run base>  name below output/unfolding, or an absolute path (the stored run ${N}/a2w_aajes_is_20261217/runs/aajes_is_20261217); read only
#     <outdir>    new directory; gets xj, refold_w30-36, refold_w36-43, prior_pythia, fake_frac, miss_frac .pdf, compare.txt and the two
#                 note names refold_w30-36_excl_incl.pdf, refold_w36-43_excl_incl.pdf, refold_compare.txt (copies)
#     [inclusive] run directory laid out as a nominal run whose files are the INCLUSIVE outputs of an XCHECK=inclusive chain run
#                 (default ${N}/w2_aajes_crosschecks_20261217/refold/incl_as_nominal: links into that area's chain/.../perbin/inclusive)
#   REFOLD_LOOK   new (default; fixes of v4: x range, y range, labels, acceptance text) or old (the v3 pages as in the 12-17 note)
# Interactive, about a minute. cwd = the nominal run directory (read_binning relative paths).
set -o pipefail   # no -u: sphenix_setup.sh uses unset variables
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
RB=${1:?Usage: refold_compare_v1.sh <run base> <outdir> [inclusive run dir]}
O=${2:?Usage: refold_compare_v1.sh <run base> <outdir> [inclusive run dir]}
export DIJET_SETUP_QUIET=1
source "${script_dir}/../../../setup.sh" < /dev/null > /dev/null 2>&1
INCL=${3:-${N}/w2_aajes_crosschecks_20261217/refold/incl_as_nominal}
LOOK=${REFOLD_LOOK:-new}
OLD=false; [ "${LOOK}" = old ] && OLD=true
case ${RB} in /*) B=${RB} ;; *) B=${DIJET_ANA}/output/unfolding/${RB} ;; esac
R=${B}/A1_scaled/perbin/one_update_perbin
CFG=${AUAU_CONFIG}
[ -d "${R}/unfolding_hists" ] || { echo "ERROR: no run directory ${R}"; exit 1; }
[ -d "${INCL}/unfolding_hists" ] || { echo "ERROR: no inclusive run directory ${INCL}"; exit 1; }
[ -e "${O}" ] && { echo "ERROR: ${O} exists; not overwritten"; exit 1; }
mkdir -p "${O}"; O=$(readlink -f "${O}")
S=$(mktemp -d "${TMPDIR:-/tmp}/refold_compare.XXXXXX")
cp "${script_dir}/fiveidx_unfold_compare_v4.C" "${S}/"
export ROOT_INCLUDE_PATH=${OFFLINE_MAIN}/rootmacros:${DIJET_ANA}/macros/analysis/pp:${ROOT_INCLUDE_PATH:-}
cd "${R}"
root -l -b -q "${S}/fiveidx_unfold_compare_v4.C+(\"Exclusive (nominal)=${R};Inclusive=${INCL}\",\"${CFG}\",\"${O}\",2,${OLD})" > "${O}/refold_compare.log" 2>&1 \
    || { echo "ERROR: fiveidx_unfold_compare_v4.C failed, see ${O}/refold_compare.log"; exit 1; }
grep "^Wrote\|^CMP" "${O}/refold_compare.log"
cp "${O}/refold_w30-36.pdf" "${O}/refold_w30-36_excl_incl.pdf"
cp "${O}/refold_w36-43.pdf" "${O}/refold_w36-43_excl_incl.pdf"
cp "${O}/compare.txt" "${O}/refold_compare.txt"
