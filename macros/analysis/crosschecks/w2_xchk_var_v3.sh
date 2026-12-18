#!/usr/bin/env bash
# w2_xchk_var_v3.sh: the prior-update term of the final systematic recipe ("with or without term" as the prior uncertainty) as x_J
# distributions with a ratio to the nominal (w2_xchk_xj_v2.C), per class: nominal (prior updated once, PRIMER2 chain) against the
# result without the prior update (PRIMER2_nominal: 2 iterations from the simulation truth). Note figures
# fig/aajes_is_20261217/priorupdate_v3/var_priorupdate_cent<c>.pdf.
# Ported from the development repository (2026-12-17); only the paths changed: the run base is an argument instead of the development run.
#   macros/analysis/crosschecks/w2_xchk_var_v3.sh <run base> <outdir>
#     <run base>  name below output/unfolding, or an absolute path (e.g. the stored run ${FINAL_STORE}/runs/<name>); read only
#     <outdir>    PDFs and var_means.txt (XCHK lines)
# Interactive, seconds per class. cwd = the nominal run directory (read_binning relative paths); the macro is compiled in a scratch copy.
set -euo pipefail
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
RB=${1:?Usage: w2_xchk_var_v3.sh <run base> <outdir>}
OUT=${2:?Usage: w2_xchk_var_v3.sh <run base> <outdir>}
log() { echo "[$(date '+%F %T')] $*"; }
export DIJET_SETUP_QUIET=1
set +u; source "${script_dir}/../../../setup.sh" < /dev/null > /dev/null 2>&1; set -u
export ROOT_INCLUDE_PATH=${OFFLINE_MAIN}/rootmacros:${ROOT_INCLUDE_PATH:-}
case ${RB} in /*) B=${RB} ;; *) B=${DIJET_ANA}/output/unfolding/${RB} ;; esac
R=${B}/A1_scaled/perbin/one_update_perbin
CFG=${AUAU_CONFIG}
[ -d "${R}/unfolding_hists" ] || { echo "ERROR: no run directory ${R}"; exit 1; }
mkdir -p "${OUT}"; OUT=$(readlink -f "${OUT}")
SCR=$(mktemp -d "${TMPDIR:-/tmp}/w2_xchk_var_v3.XXXXXX")
cp "${script_dir}/w2_xchk_xj_v2.C" "${SCR}/"
cd "${R}"
UH=unfolding_hists/unfolding_hists_AA_cent
run() # tag class header entries [rlo rhi]
{
    root -l -b -q "${SCR}/w2_xchk_xj_v2.C+(\"${CFG}\",\"$4\",\"$1\",\"${OUT}\",$2,\"$3\",1,${5:-0.7},${6:-1.3})" 2>&1 | grep "^XCHK\|^Wrote\|rror" | grep -v jer_smear | tee -a "${OUT}/var_means.txt" || true
}
for c in 0 1 2 3
do
    f() { echo "${R}/${UH}_${c}_r03_$1.root"; }
    NOM="Nominal=$(f nominal)@${R}/uncertainties"
    run var_priorupdate ${c} "" "${NOM};Without prior update=$(f PRIMER2_nominal)" 0.4 1.6
done
log "done; ${OUT}/var_means.txt"
