#!/usr/bin/env bash
# make_results_aajes_v2.sh (ppg14 w5, 2026-12-17): end stages of the A2W_AAJES_IS result (docs/NOMINAL_A2W_AAJES_IS_20261217.md) with the
# FINAL systematic recipe (Tanner 12-17: "Make a result with the "with or without term" as the prior uncertainty (no JEWEL or mirror)";
# "Great write that down and we will do that"). make_results_aajes_v1.sh with only the results stage changed.
#   plotting/make_results_aajes_v2.sh targets <run base>   JEWEL targets JEWDTGT (makeModelTruth_v2desk.C, base data) for the 4 classes;
#                                                          unchanged from v1 (PRIORJEWD is no longer in the total, kept as a record variation)
#   plotting/make_results_aajes_v2.sh results <run base>   xjSystematics.C (window 8,10 in every class; quoted <x_J> and stat; skipped if present),
#                                                          unfold_sys_v3.C (recipe: JES, JER, comb, prior update = PRIMER2_nominal vs nominal),
#                                                          plot_final_aajes_v2.C (x_J with stat and sys, relative uncertainties, comparisons,
#                                                          comparison with the preliminary alone)
# <run base> is below output/unfolding (e.g. aajes_is_20261217). Outputs: <run base>/sys/AAJES_IS_perbin_w30{.txt,_mean.txt,.root,.log},
# <run base>/sys/unfold_sys_v3{.txt,_mean.txt,.root,.log}, <run base>/plots/final_v2/. Existing tables and an existing plots/final_v2 are
# not overwritten (v1 outputs unfold_sys_v2*, plots/final/ stay as the record of the JEWEL / mirrored recipe). A few minutes, interactive node.
set -euo pipefail
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
STAGE=${1:?Usage: make_results_aajes_v2.sh <targets|results> <run base>}
RB=${2:?Usage: make_results_aajes_v2.sh <targets|results> <run base>}
F1215=${F1215:-${script_dir}/../output/comparisons/records/A1_scaled_perbin_w30.root}
FA2W=${FA2W:-${script_dir}/../output/comparisons/records/NEWTREND_v2_projnone_perbin_w30.root}
RESULTS=${RESULTS:-${script_dir}/../output/comparisons}
log() { echo "[$(date '+%F %T')] $*"; }
export DIJET_SETUP_QUIET=1
set +u; source "${script_dir}/../setup.sh" < /dev/null > /dev/null 2>&1; set -u
export ROOT_INCLUDE_PATH=${OFFLINE_MAIN}/rootmacros:${ROOT_INCLUDE_PATH:-}
B=${DIJET_ANA}/output/unfolding/${RB}
D=${B}/A1_scaled/perbin/one_update_perbin
CFG=${DIJET_ANA}/configs/unfolding_aajes_is/binning_AA.config
M=${DIJET_ANA}/macros/analysis/unfolding
[ -d "${D}" ] || { echo "ERROR: no run directory ${D}"; exit 1; }
SCR=$(mktemp -d "${TMPDIR:-/tmp}/make_results_aajes_v2.XXXXXX")

if [ "${STAGE}" = "targets" ]
then
    MF=${DIJET_ANA}/output/unfolding/inputs/model_truth/JEWEL_xj_centrality.root
    cp "${M}/makeModelTruth_v2desk.C" "${SCR}/"
    i=0
    for h in h1_medium_0_10 h1_medium_10_30 h1_medium_30_50 h1_medium_50_90
    do
        ( cd "${D}" && root -l -b -q "${SCR}/makeModelTruth_v2desk.C+(\"${CFG}\",${i},\"${MF}\",\"${h}\",\"JEWDTGT\",\"data\")" > "${SCR}/targets_${i}.log" 2>&1 ) \
            || { echo "ERROR: makeModelTruth_v2desk.C class ${i}, see ${SCR}/targets_${i}.log"; exit 1; }
        i=$((i+1))
    done
    log "JEWDTGT files: $(ls ${D}/unfolding_hists/*JEWDTGT* 2>/dev/null | wc -l)"
    exit 0
fi

[ "${STAGE}" = "results" ] || { echo "ERROR: stage must be targets or results"; exit 1; }
for c in 0 1 2 3
do
    for v in nominal posJES negJES posJER negJER COMBNSB COMBNR20 COMBNR04 COMBLVLUp COMBLVLDown COMBFIT2Up COMBFIT2Dn COMBFIT3Up COMBFIT3Dn PRIMER2_nominal
    do
        [ -s "${D}/unfolding_hists/unfolding_hists_AA_cent_${c}_r03_${v}.root" ] || { echo "ERROR: missing ${v} of class ${c}"; exit 1; }
    done
done
P=${B}/plots/final_v2
if [ -e "${P}/final_values.txt" ]
then
    echo "ERROR: ${P} exists; not overwritten (move it or use a new version)"; exit 1
fi
mkdir -p "${B}/sys" "${P}"
O=${B}/sys/AAJES_IS_perbin_w30
if [ -e "${O}_mean.txt" ]
then
    log "skip ${O}: exists"
else
    cp "${M}/xjSystematics.C" "${SCR}/"
    ( cd "${SCR}" && root -l -b -q "xjSystematics.C+(\"${D}\",\"${CFG}\",\"${O}\",\"8,10;8,10;8,10;8,10\",\"${D}\",\"\")" > "${O}.log" 2>&1 ) \
        || { echo "ERROR: xjSystematics.C failed, see ${O}.log"; exit 1; }
    log "Wrote ${O}{.txt,_mean.txt,.root}"
fi
if [ -e "${B}/sys/unfold_sys_v3_mean.txt" ]
then
    log "skip ${B}/sys/unfold_sys_v3: exists"
else
    cp "${M}/unfold_sys_v3.C" "${SCR}/"
    ( cd "${D}" && root -l -b -q "${SCR}/unfold_sys_v3.C+(\"${D}\",\"${CFG}\",\"${O}.root\",\"${B}/sys\")" > "${B}/sys/unfold_sys_v3.log" 2>&1 ) \
        || { echo "ERROR: unfold_sys_v3.C failed, see ${B}/sys/unfold_sys_v3.log"; exit 1; }
    log "Wrote ${B}/sys/unfold_sys_v3{.txt,_mean.txt,.root}"
fi
cp "${script_dir}/results/plot_final_aajes_v2.C" "${SCR}/"
( cd "${SCR}" && root -l -b -q "plot_final_aajes_v2.C+(\"${B}/sys/unfold_sys_v3.root\",\"${F1215}\",\"${FA2W}\",\"${RESULTS}\",\"${P}\")" > "${P}/plot_final_aajes_v2.log" 2>&1 ) \
    || { echo "ERROR: plot_final_aajes_v2.C failed, see ${P}/plot_final_aajes_v2.log"; exit 1; }
log "Wrote ${P}"
cat "${B}/sys/unfold_sys_v3_mean.txt"
