#!/usr/bin/env bash
# make_paper_figures.sh: the result figures of the paper draft and the p+p comparison of the note, from a finished Au+Au run base
# (after make_results_aajes_v2.sh results) and the five p+p runs of condor/analysis/pp_unfold.sh.
#   plotting/make_paper_figures.sh <run base> <p+p base> <outdir>
#     <run base>  below output/unfolding (default chain: final); needs sys/unfold_sys_v3.root and the nominal unfolding_hists
#     <p+p base>  directory with {nominal,jerup,jerdown,jesup,jesdown}/perbin/one_update_perbin (default chain: output/unfolding/pp)
#     <outdir>    new directory; an existing one is not overwritten
# Steps and outputs (<outdir>/...):
#   pp_cmp/, pp_cmp_jes/   fiveidx_unfold_compare_v3.C on the p+p runs (compare.txt: x_J values, refolding)
#   pp/                    note_pp_compare_aajes_v2.C: pp_compare.pdf, pp_values.txt, pp_final_hists_aajes.root (stat = response (+)
#                          data toys, boxes = JER (+) JES per side)
#   paper/                 paper_xj_aajes_v2.C: h_final_xj_unfolded_AA_cent_all_*, h_final_jewel_*_cent_<c>_*, h_final_hybrid_*_cent_0_*,
#                          paper_xj_values_*.txt; paper_comb_dphi_aajes_v1.C: dphi_COMB_modulation_AA_cent_<c>_r03_*
# The macros are compiled in a scratch copy. A few minutes, interactive node.
set -euo pipefail
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
RB=${1:?Usage: make_paper_figures.sh <run base> <p+p base> <outdir>}
PP=${2:?Usage: make_paper_figures.sh <run base> <p+p base> <outdir>}
OUT=${3:?Usage: make_paper_figures.sh <run base> <p+p base> <outdir>}
log() { echo "[$(date '+%F %T')] $*"; }
export DIJET_SETUP_QUIET=1
set +u; source "${script_dir}/../setup.sh" < /dev/null > /dev/null 2>&1; set -u
export ROOT_INCLUDE_PATH=${OFFLINE_MAIN}/rootmacros:${DIJET_ANA}/src/dijetana:${ROOT_INCLUDE_PATH:-}
B=${DIJET_ANA}/output/unfolding/${RB}
D=${B}/A1_scaled/perbin/one_update_perbin
PP=$(readlink -f "${PP}")
[ -s "${B}/sys/unfold_sys_v3.root" ] || { echo "ERROR: no ${B}/sys/unfold_sys_v3.root (run make_results_aajes_v2.sh results first)"; exit 1; }
for v in nominal jerup jerdown jesup jesdown
do
    [ -d "${PP}/${v}/perbin/one_update_perbin/unfolding_hists" ] || { echo "ERROR: no p+p run ${PP}/${v}"; exit 1; }
done
[ -e "${OUT}" ] && { echo "ERROR: ${OUT} exists; not overwritten"; exit 1; }
mkdir -p "${OUT}"; OUT=$(readlink -f "${OUT}")
SCR=$(mktemp -d "${TMPDIR:-/tmp}/make_paper_figures.XXXXXX")
cp "${DIJET_ANA}/macros/analysis/crosschecks/fiveidx_unfold_compare_v3.C" "${DIJET_ANA}"/macros/analysis/figures/{note_pp_compare_aajes_v2,paper_xj_aajes_v2,paper_comb_dphi_aajes_v1}.C "${SCR}/"
ln -s "${DIJET_ANA}/output/comparisons" "${SCR}/results"     # note_pp_compare reads results/{september,preliminary}/final_hists
PPCFG=${DIJET_ANA}/configs/unfolding_pp_lead26_v1/emf_div/binning_AA.config
R=perbin/one_update_perbin
cd "${SCR}"
root -l -b -q "fiveidx_unfold_compare_v3.C+(\"p+p=${PP}/nominal/${R}@0;JER up=${PP}/jerup/${R}@0;JER down=${PP}/jerdown/${R}@0\",\"${PPCFG}\",\"${OUT}/pp_cmp\")" > "${SCR}/pp_cmp.log" 2>&1 \
    || { echo "ERROR: fiveidx_unfold_compare_v3.C (JER), see ${SCR}/pp_cmp.log"; exit 1; }
root -l -b -q "fiveidx_unfold_compare_v3.C+(\"p+p=${PP}/nominal/${R}@0;JES up=${PP}/jesup/${R}@0;JES down=${PP}/jesdown/${R}@0\",\"${PPCFG}\",\"${OUT}/pp_cmp_jes\")" > "${SCR}/pp_cmp_jes.log" 2>&1 \
    || { echo "ERROR: fiveidx_unfold_compare_v3.C (JES), see ${SCR}/pp_cmp_jes.log"; exit 1; }
root -l -b -q "note_pp_compare_aajes_v2.C+(\"${OUT}/pp_cmp/compare.txt\",\"${OUT}/pp_cmp_jes/compare.txt\",\"${PP}/nominal/${R}\",\"${OUT}/pp\")" > "${SCR}/pp.log" 2>&1 \
    || { echo "ERROR: note_pp_compare_aajes_v2.C, see ${SCR}/pp.log"; exit 1; }
MT=${DIJET_ANA}/output/unfolding/inputs/model_truth
root -l -b -q "paper_xj_aajes_v2.C+(\"${B}/sys/unfold_sys_v3.root\",\"${OUT}/pp/pp_final_hists_aajes.root\",\"${MT}/JEWEL_xj_centrality.root\",\"${MT}/XJ_YIELDS.root\",\"${OUT}/paper\",\"_aajes_pu_20261217\")" > "${SCR}/paper_xj.log" 2>&1 \
    || { echo "ERROR: paper_xj_aajes_v2.C, see ${SCR}/paper_xj.log"; exit 1; }
root -l -b -q "paper_comb_dphi_aajes_v1.C+(\"${D}/unfolding_hists\",\"${DIJET_ANA}/configs/unfolding_aajes_is\",\"${OUT}/paper\",\"_aajes_20261217\")" > "${SCR}/paper_dphi.log" 2>&1 \
    || { echo "ERROR: paper_comb_dphi_aajes_v1.C, see ${SCR}/paper_dphi.log"; exit 1; }
cp "${SCR}"/*.log "${OUT}/"
log "Wrote ${OUT}"
cat "${OUT}/pp/pp_values.txt"
