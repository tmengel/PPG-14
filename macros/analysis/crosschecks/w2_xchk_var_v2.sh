#!/usr/bin/env bash
# w2_xchk_var_v2.sh: per-source systematic variations of the A2W_AAJES_IS nominal as x_J distributions with a ratio to the nominal
# (w2_xchk_xj_v2.C), per class: JES (posJES, negJES), JER (posJER, negJER), prior (PRIORJEWD = JEWEL prior, PRIOR = half-strength
# prior; both records), comb level and flow fits (LVLUp/Down, FIT2Up/Dn, FIT3Up), comb shape (NSB, NR20, NR04, FIT3Dn). Note figures
# fig/aajes_is_20261217/legfix_v2/var_{jes,jer,prior,comb}_cent<c>.pdf.
# Ported from the development repository (2026-12-17); only the paths changed (the run base is an argument instead of the development run) and
# the flow-coefficient legend: W2_VN_LABEL=new (default) writes v_{2,2}, v_{3,3}; W2_VN_LABEL=old writes v_{2}^{2}, v_{3}^{3} as
# in the note figures of 12-17. No number changes.
#   macros/analysis/crosschecks/w2_xchk_var_v2.sh <run base> <outdir>
#     <run base>  name below output/unfolding, or an absolute path (e.g. the stored run ${FINAL_STORE}/runs/<name>); read only
#     <outdir>    PDFs and var_means.txt (XCHK lines)
# Interactive, about a minute per class. cwd = the nominal run directory (read_binning relative paths); compiled in a scratch copy.
set -euo pipefail
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
RB=${1:?Usage: w2_xchk_var_v2.sh <run base> <outdir>}
OUT=${2:?Usage: w2_xchk_var_v2.sh <run base> <outdir>}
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
SCR=$(mktemp -d "${TMPDIR:-/tmp}/w2_xchk_var_v2.XXXXXX")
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
    run var_jes   ${c} "" "${NOM};JES up=$(f posJES);JES down=$(f negJES)"
    run var_jer   ${c} "" "${NOM};JER up=$(f posJER);JER down=$(f negJER)"
    run var_prior ${c} "" "${NOM};JEWEL prior=$(f PRIORJEWD);Half-strength prior=$(f PRIOR)" 0.4 1.6
    run var_comb  ${c} "" "${NOM};Level up=$(f COMBLVLUp);Level down=$(f COMBLVLDown);${V2} up=$(f COMBFIT2Up);${V2} down=$(f COMBFIT2Dn);${V3} up=$(f COMBFIT3Up)"
    run var_comb_shape ${c} "" "${NOM};Fit source (NSB)=$(f COMBNSB);Fit range (NR20)=$(f COMBNR20);Fit range (NR04)=$(f COMBNR04);${V3} down=$(f COMBFIT3Dn)"
done
log "done; ${OUT}/var_means.txt"
