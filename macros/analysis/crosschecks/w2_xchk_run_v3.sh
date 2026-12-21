#!/usr/bin/env bash
# w2_xchk_run_v3.sh: the cross checks and record variations that have no finer unfoldings of their own, as x_J distributions with a
# ratio to the nominal, AFTER the binning correction of the projection (w2_xchk_xj_v3.C). Every entry of a figure is multiplied by
# the NOMINAL correction of its class (h_corr_nominal_cent<c> of proj_correction_v3.root) and normalised to unit area over 0.28-1;
# the ratio to the nominal therefore differs from the uncorrected one only by the normalisation range. A correction of their own
# would need the x2, x3 and direct unfoldings of each of these runs.
# Figures: xchk_{bunch,inclusive,flavor}_cent<c>.pdf, var_prior_cent<c>.pdf (JEWEL and half-strength prior, records),
# var_comb_nc_cent<c>.pdf (combinatoric non-closure, record); means in xchk_means.txt.
# Same entries, labels and ratio ranges as w2_xchk_run_v2.sh, w2_xchk_var_v2.sh (var_prior) and the control step of
# plotting/make_note_figures_aajes.sh (var_comb_nc). Statistical errors of the nominal: h_xj_after of proj_correction_stat_v1.C.
#   macros/analysis/crosschecks/w2_xchk_run_v3.sh <run base> <proj_correction_v3.root> <stat dir> <outdir> [checks: bunch incl flavor prior combnc]
#     <run base>  name below output/unfolding, or an absolute path (the stored run); read only
#     <stat dir>  directory with proj_correction_stat_c<c>.root
# Cross-check runs from XCHK_STORE (default ${N}/w2_aajes_crosschecks_20261217; read only).
# Interactive (seconds per figure). cwd = the nominal run directory (read_binning relative paths); compiled in a scratch copy.
set -euo pipefail
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
USAGE="Usage: w2_xchk_run_v3.sh <run base> <proj_correction_v3.root> <stat dir> <outdir> [checks]"
RB=${1:?${USAGE}}
CORR=$(readlink -f "${2:?${USAGE}}")
STAT=$(readlink -f "${3:?${USAGE}}")
OUT=${4:?${USAGE}}
shift 4
CHECKS=${*:-bunch incl flavor prior combnc}
log() { echo "[$(date '+%F %T')] $*"; }
export DIJET_SETUP_QUIET=1
set +u; source "${script_dir}/../../../setup.sh" < /dev/null > /dev/null 2>&1; set -u
export ROOT_INCLUDE_PATH=${OFFLINE_MAIN}/rootmacros:${ROOT_INCLUDE_PATH:-}
W=${XCHK_STORE:-${N}/w2_aajes_crosschecks_20261217}
case ${RB} in /*) B=${RB} ;; *) B=${DIJET_ANA}/output/unfolding/${RB} ;; esac
R=${B}/A1_scaled/perbin/one_update_perbin
P=${W}/chain/output/unfolding/AAJES_IS/A1_scaled/perbin
BU=${W}/chain/output/unfolding
CFG=${AUAU_CONFIG}
[ -d "${R}/unfolding_hists" ] || { echo "ERROR: no run directory ${R}"; exit 1; }
[ -d "${P}" ] || { echo "ERROR: no cross-check runs ${P}"; exit 1; }
[ -s "${CORR}" ] || { echo "ERROR: no ${CORR}"; exit 1; }
mkdir -p "${OUT}"; OUT=$(readlink -f "${OUT}")
SCR=$(mktemp -d "${TMPDIR:-/tmp}/w2_xchk_run_v3.XXXXXX")
cp "${script_dir}/w2_xchk_xj_v3.C" "${SCR}/"
cd "${R}"
UH=unfolding_hists/unfolding_hists_AA_cent
run() # tag class header entries [rlo rhi]
{
    root -l -b -q "${SCR}/w2_xchk_xj_v3.C+(\"${CFG}\",\"$4\",\"$1\",\"${OUT}\",$2,\"$3\",1,${5:-0.5},${6:-1.5})" 2>&1 | grep "^XCHK\|^Wrote\|rror" | grep -v jer_smear | tee -a "${OUT}/xchk_means.txt" || true
}
for c in 0 1 2 3
do
    [ -s "${STAT}/proj_correction_stat_c${c}.root" ] || { echo "ERROR: no ${STAT}/proj_correction_stat_c${c}.root"; exit 1; }
    K="%${CORR}::h_corr_nominal_cent${c}"
    NS="@${STAT}/proj_correction_stat_c${c}.root::h_xj_after${K}"
    f() { echo "${R}/${UH}_${c}_r03_$1.root${K}"; }
    for k in ${CHECKS}
    do
        case ${k} in
            bunch)  M=${BU}/AAJES_IS_MAIN/A1_scaled/perbin/one_update_perbin; S=${BU}/AAJES_IS_SAT/A1_scaled/perbin/one_update_perbin
                    run xchk_bunch ${c} "" "Nominal (all bunches)=${R}/${UH}_${c}_r03_nominal.root${NS};Main bunch=${M}/${UH}_${c}_r03_nominal.root@${M}/uncertainties${K};#pm5 ns satellites=${S}/${UH}_${c}_r03_nominal.root@${S}/uncertainties${K}" ;;
            incl)   run xchk_inclusive ${c} "" "Nominal (exclusive)=${R}/${UH}_${c}_r03_nominal.root${NS};Inclusive pairs=${P}/inclusive/${UH}_${c}_r03_INCLUSIVE.root${K}" 0.3 1.7 ;;
            flavor) F=${W}/chain/output/unfolding/AAJES_IS/flavor/A1_scaled/perbin/one_update_perbin
                    run xchk_flavor ${c} "Response from" "Full mix (reduced)=${F}/${UH}_${c}_r03_nominal.root${NS};qq only=${F}/${UH}_${c}_r03_QQ.root${K};qg + gg only=${F}/${UH}_${c}_r03_QGGG.root${K};qq share 38%=${F}/${UH}_${c}_r03_MIX38.root${K}" ;;
            prior)  run var_prior ${c} "" "Nominal=${R}/${UH}_${c}_r03_nominal.root${NS};JEWEL prior=$(f PRIORJEWD);Half-strength prior=$(f PRIOR)" 0.4 1.6 ;;
            combnc) run var_comb_nc ${c} "" "Nominal=${R}/${UH}_${c}_r03_nominal.root${NS};Non-closure up=$(f COMBPT2Up);Non-closure down=$(f COMBPT2Dn)" 0.7 1.3 ;;
        esac
    done
done
log "done; ${OUT}/xchk_means.txt"
