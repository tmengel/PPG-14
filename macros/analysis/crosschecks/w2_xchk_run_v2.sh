#!/usr/bin/env bash
# w2_xchk_run_v2.sh: the cross checks of the A2W_AAJES_IS nominal as x_J distributions with a ratio to the nominal (w2_xchk_xj_v2.C),
# per class: projection (direct x_J unfolding, x3 finer bins), bunch (main bunch, +-5 ns satellites), inclusive pairs, flavor (qq,
# qg + gg, qq share 38 %). Note figures fig/aajes_is_20261217/legfix_v2/xchk_{projection,bunch,inclusive,flavor}_cent<c>.pdf.
# Ported from the ppg14 working area (2026-12-17); only the paths changed: the run base is an argument instead of the desk run, the
# cross-check runs are read from XCHK_STORE (default ${N}/w2_aajes_crosschecks_20261217, the w2 chain of 12-17; read only).
#   macros/analysis/crosschecks/w2_xchk_run_v2.sh <run base> <outdir> [checks: proj bunch incl flavor]
#     <run base>  name below output/unfolding, or an absolute path (e.g. the stored run ${FINAL_STORE}/runs/<name>); read only
#     <outdir>    PDFs and xchk_means.txt (XCHK lines)
# Interactive (seconds per figure). cwd = the nominal run directory (read_binning relative paths); compiled in a scratch copy.
set -euo pipefail
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
RB=${1:?Usage: w2_xchk_run_v2.sh <run base> <outdir> [checks]}
OUT=${2:?Usage: w2_xchk_run_v2.sh <run base> <outdir> [checks]}
shift 2
CHECKS=${*:-proj bunch incl flavor}
log() { echo "[$(date '+%F %T')] $*"; }
export DIJET_SETUP_QUIET=1
set +u; source "${script_dir}/../../../setup.sh" < /dev/null > /dev/null 2>&1; set -u
export ROOT_INCLUDE_PATH=${OFFLINE_MAIN}/rootmacros:${ROOT_INCLUDE_PATH:-}
W=${XCHK_STORE:-${N}/w2_aajes_crosschecks_20261217}
case ${RB} in /*) B=${RB} ;; *) B=${DIJET_ANA}/output/unfolding/${RB} ;; esac
R=${B}/A1_scaled/perbin/one_update_perbin
P=${W}/chain/output/unfolding/AAJES_IS/A1_scaled/perbin
CFG=${AUAU_CONFIG}
[ -d "${R}/unfolding_hists" ] || { echo "ERROR: no run directory ${R}"; exit 1; }
[ -d "${P}" ] || { echo "ERROR: no cross-check runs ${P}"; exit 1; }
mkdir -p "${OUT}"; OUT=$(readlink -f "${OUT}")
SCR=$(mktemp -d "${TMPDIR:-/tmp}/w2_xchk_run_v2.XXXXXX")
cp "${script_dir}/w2_xchk_xj_v2.C" "${SCR}/"
cd "${R}"
UH=unfolding_hists/unfolding_hists_AA_cent
run() # tag class header entries
{
    root -l -b -q "${SCR}/w2_xchk_xj_v2.C+(\"${CFG}\",\"$4\",\"$1\",\"${OUT}\",$2,\"$3\",1,${5:-0.5},${6:-1.5})" 2>&1 | grep "^XCHK\|^Wrote\|rror" | grep -v jer_smear | tee -a "${OUT}/xchk_means.txt" || true
}
for c in 0 1 2 3
do
    NOM="Nominal=${R}/${UH}_${c}_r03_nominal.root@${R}/uncertainties"
    for k in ${CHECKS}
    do
        case ${k} in
            proj)  run xchk_projection ${c} "" "${NOM};Direct x_{J} unfolding=${P}/proj_direct/direct_cent${c}.root::h_xj_direct;Fine bins x3=${P}/proj_x3/finebin_cent${c}.root::h_xj_fine" 0.3 1.7 ;;
            bunch) BU=${W}/chain/output/unfolding; run xchk_bunch ${c} "" "Nominal (all bunches)=${R}/${UH}_${c}_r03_nominal.root@${R}/uncertainties;Main bunch=${BU}/AAJES_IS_MAIN/A1_scaled/perbin/one_update_perbin/${UH}_${c}_r03_nominal.root@${BU}/AAJES_IS_MAIN/A1_scaled/perbin/one_update_perbin/uncertainties;#pm5 ns satellites=${BU}/AAJES_IS_SAT/A1_scaled/perbin/one_update_perbin/${UH}_${c}_r03_nominal.root@${BU}/AAJES_IS_SAT/A1_scaled/perbin/one_update_perbin/uncertainties" ;;
            incl)  run xchk_inclusive ${c} "" "Nominal (exclusive)=${R}/${UH}_${c}_r03_nominal.root@${R}/uncertainties;Inclusive pairs=${P}/inclusive/${UH}_${c}_r03_INCLUSIVE.root" 0.3 1.7 ;;
            flavor) F=${W}/chain/output/unfolding/AAJES_IS/flavor/A1_scaled/perbin/one_update_perbin; run xchk_flavor ${c} "Response from" "Full mix (reduced)=${F}/${UH}_${c}_r03_nominal.root@${R}/uncertainties;qq only=${F}/${UH}_${c}_r03_QQ.root;qg + gg only=${F}/${UH}_${c}_r03_QGGG.root;qq share 38%=${F}/${UH}_${c}_r03_MIX38.root" ;;
        esac
    done
done
log "done; ${OUT}/xchk_means.txt"
