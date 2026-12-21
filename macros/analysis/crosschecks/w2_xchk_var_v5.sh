#!/usr/bin/env bash
# w2_xchk_var_v5.sh: the variations of the systematic uncertainty as x_J distributions with a ratio to the nominal, AFTER the binning
# correction of the projection (w2_xchk_xj_v3.C): every result is multiplied by the correction derived from its own finer
# unfoldings (h_corr_<result>_cent<c> of proj_correction_v3.root) and normalised to unit area over 0.28-1. Statistical errors of
# the nominal: those of the corrected result (h_xj_after of proj_correction_stat_v1.C, toys through all four unfoldings).
# Figures: var_{jes,jer,comb,priorupdate}_cent<c>.pdf (the note's fig/projcorr_20261219/), means in var_means.txt.
# Same entries, labels and ratio ranges as w2_xchk_var_v2.sh (jes, jer), _v4.sh (comb, six variations) and _v3.sh (priorupdate);
# w2_xchk_run_v3.sh has the cross checks that have no correction of their own.
#   macros/analysis/crosschecks/w2_xchk_var_v5.sh <run base> <proj_correction_v3.root> <stat dir> <outdir>
#     <run base>  name below output/unfolding, or an absolute path (the stored run); read only
#     <stat dir>  directory with proj_correction_stat_c<c>.root
# Interactive, about a minute per class. cwd = the nominal run directory (read_binning relative paths); compiled in a scratch copy.
set -euo pipefail
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
USAGE="Usage: w2_xchk_var_v5.sh <run base> <proj_correction_v3.root> <stat dir> <outdir>"
RB=${1:?${USAGE}}
CORR=$(readlink -f "${2:?${USAGE}}")
STAT=$(readlink -f "${3:?${USAGE}}")
OUT=${4:?${USAGE}}
log() { echo "[$(date '+%F %T')] $*"; }
export DIJET_SETUP_QUIET=1
set +u; source "${script_dir}/../../../setup.sh" < /dev/null > /dev/null 2>&1; set -u
export ROOT_INCLUDE_PATH=${OFFLINE_MAIN}/rootmacros:${ROOT_INCLUDE_PATH:-}
case ${RB} in /*) B=${RB} ;; *) B=${DIJET_ANA}/output/unfolding/${RB} ;; esac
R=${B}/A1_scaled/perbin/one_update_perbin
CFG=${AUAU_CONFIG}
[ -d "${R}/unfolding_hists" ] || { echo "ERROR: no run directory ${R}"; exit 1; }
[ -s "${CORR}" ] || { echo "ERROR: no ${CORR}"; exit 1; }
V2='v_{2,2}'; V3='v_{3,3}'
mkdir -p "${OUT}"; OUT=$(readlink -f "${OUT}")
SCR=$(mktemp -d "${TMPDIR:-/tmp}/w2_xchk_var_v5.XXXXXX")
cp "${script_dir}/w2_xchk_xj_v3.C" "${SCR}/"
cd "${R}"
UH=unfolding_hists/unfolding_hists_AA_cent
run() # tag class header entries [rlo rhi]
{
    root -l -b -q "${SCR}/w2_xchk_xj_v3.C+(\"${CFG}\",\"$4\",\"$1\",\"${OUT}\",$2,\"$3\",1,${5:-0.7},${6:-1.3})" 2>&1 | grep "^XCHK\|^Wrote\|rror" | grep -v jer_smear | tee -a "${OUT}/var_means.txt" || true
}
for c in 0 1 2 3
do
    [ -s "${STAT}/proj_correction_stat_c${c}.root" ] || { echo "ERROR: no ${STAT}/proj_correction_stat_c${c}.root"; exit 1; }
    f() { echo "${R}/${UH}_${c}_r03_$1.root%${CORR}::h_corr_$1_cent${c}"; }
    NOM="Nominal=${R}/${UH}_${c}_r03_nominal.root@${STAT}/proj_correction_stat_c${c}.root::h_xj_after%${CORR}::h_corr_nominal_cent${c}"
    run var_jes   ${c} "" "${NOM};JES up=$(f posJES);JES down=$(f negJES)"
    run var_jer   ${c} "" "${NOM};JER up=$(f posJER);JER down=$(f negJER)"
    run var_comb  ${c} "" "${NOM};Level up=$(f COMBLVLUp);Level down=$(f COMBLVLDown);${V2} up=$(f COMBFIT2Up);${V2} down=$(f COMBFIT2Dn);${V3} up=$(f COMBFIT3Up);${V3} down=$(f COMBFIT3Dn)"
    run var_priorupdate ${c} "" "${NOM};Without prior update=$(f PRIMER2_nominal)" 0.4 1.6
done
log "done; ${OUT}/var_means.txt"
