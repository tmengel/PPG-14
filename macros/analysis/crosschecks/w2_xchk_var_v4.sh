#!/usr/bin/env bash
# w2_xchk_var_v4.sh: the combinatoric-subtraction variations that enter the systematic uncertainty (unfold_sys_v3.C: level up / down,
# v_{2,2} up / down, v_{3,3} up / down) as x_J distributions with a ratio to the nominal (w2_xchk_xj_v2.C), per class. Same as the
# var_comb step of w2_xchk_var_v2.sh with the v_{3,3} downward variation added (final review 2026-12-18: it is part of the term and
# was missing in the figure). Note figures fig/aajes_is_20261217/legfix_v2/var_comb_cent<c>.pdf.
#   macros/analysis/crosschecks/w2_xchk_var_v4.sh <run base> <outdir>
#     <run base>  name below output/unfolding, or an absolute path (e.g. the stored run ${FINAL_STORE}/runs/<name>); read only
#     <outdir>    PDFs and var_means.txt (XCHK lines)
# Interactive, about a minute per class. cwd = the nominal run directory (read_binning relative paths); compiled in a scratch copy.
set -euo pipefail
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
RB=${1:?Usage: w2_xchk_var_v4.sh <run base> <outdir>}
OUT=${2:?Usage: w2_xchk_var_v4.sh <run base> <outdir>}
VNL=${W2_VN_LABEL:-new}
log() { echo "[$(date '+%F %T')] $*"; }
export DIJET_SETUP_QUIET=1
set +u; source "${script_dir}/../../../setup.sh" < /dev/null > /dev/null 2>&1; set -u
export ROOT_INCLUDE_PATH=${OFFLINE_MAIN}/rootmacros:${ROOT_INCLUDE_PATH:-}
case ${RB} in /*) B=${RB} ;; *) B=${DIJET_ANA}/output/unfolding/${RB} ;; esac
R=${B}/A1_scaled/perbin/one_update_perbin
CFG=${AUAU_CONFIG}
[ -d "${R}/unfolding_hists" ] || { echo "ERROR: no run directory ${R}"; exit 1; }
case ${VNL} in new) V2='v_{2,2}'; V3='v_{3,3}' ;; old) V2='v_{2}^{2}'; V3='v_{3}^{3}' ;; *) echo "ERROR: W2_VN_LABEL=new|old"; exit 1 ;; esac
mkdir -p "${OUT}"; OUT=$(readlink -f "${OUT}")
SCR=$(mktemp -d "${TMPDIR:-/tmp}/w2_xchk_var_v4.XXXXXX")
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
    run var_comb  ${c} "" "${NOM};Level up=$(f COMBLVLUp);Level down=$(f COMBLVLDown);${V2} up=$(f COMBFIT2Up);${V2} down=$(f COMBFIT2Dn);${V3} up=$(f COMBFIT3Up);${V3} down=$(f COMBFIT3Dn)"
done
log "done; ${OUT}/var_means.txt"
