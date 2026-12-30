#!/usr/bin/env bash
# make_final_results.sh: the post-processing of the final result, from the stored unfolding runs to the tables and figures, into a NEW
# directory. Every systematic step reads the output of the one before it:
#   steps/binning          systematics/sys_binning_correction.C   binning correction of the projection; JES, JER, comb, unfolding, method
#                                                                  parts; p+p
#   steps/inclusive        systematics/sys_inclusive_term.C       inclusive sub-leading selection, limited by the size of the efficiency
#                                                                  correction
#   steps/unfolding        systematics/sys_unfolding_term.C       one unfolding part = max(prior update, closure, iterations)
#   steps/comb_nonclosure  systematics/sys_comb_nonclosure.C      comb non-closure from PYTHIA embedded into minimum-bias data (one scale)
#   sys                    systematics/sys_efficiency_nonclosure.C mixed-scale comb non-closure and the direct sub-leading efficiency term
#   steps/signed_cov       systematics/sys_signed_cov.C           signed shifts per source, for the correlated Delta<x_J>
#   sys                    systematics/sys_corr_update.C          Delta<x_J> and Au+Au / p+p ratio boxes with JES / JER correlated
#   steps/pp_mbd           systematics/pp_mbd_apply.C             p+p MBD-efficiency correction
#   pp                     systematics/pp_stat_prior_per_toy.C    p+p statistical uncertainty from the toys that re-derive the prior in
#                                                                  every data toy (PPSTAT), as in Au+Au; central values unchanged
#   figures                plotting/results/plot_final.C          result, relative uncertainties, comparisons    [FIGS=1, default]
#   paper                  figures/make_paper_model_curves.C, paper_xj.C, paper_model_comparison.C, paper_dxj_vs_raa.C
#   pp                     figures/note_pp_compare.C              p+p against the preliminary
# Inputs: the unfolding runs of the final result in the store (STORE, docs/STORE.md), the p+p MBD efficiency (PPMBD, made by
# condor/analysis/pp_mbd_eff.job) and small inputs of this repository (output/systematics/inputs, output/unfolding/inputs/model_truth,
# output/comparisons). Every input is read only; the macros are compiled in a scratch copy, nothing is written into the repository or
# into the store. Refuses an existing output directory and the repository itself. About 5 minutes on an interactive node.
# Usage: macros/analysis/make_final_results.sh <new output directory>
#   overrides: STORE, PPMBD, MODELS (an existing model-curve file; empty: remade), FIGS=0 (tables only)
#              PPSTAT (default the store final_v2_ppstat_20261229 of condor/analysis/pp_stat_prior_per_toy.job: the p+p toys with the
#              prior fixed and re-derived per toy, proj_correction_stat_pp_{fixed,pertoy}.root; the fixed ones must reproduce the
#              statistical uncertainty that sys_binning_correction.C takes from STORE/proj_correction_v3/stat_v1)
#              PP_PRIOR_PER_TOY=0 (record: p+p statistical uncertainty with the prior fixed, as published before 12-29 night)
#              EFF_OWN_RUN (default EFFKOWN, the run of the published result; EFFKOWNGEN = the same variation with the config written
#              by systematics/make_variation_configs.py, three more entries of 0.0099: no total changes, the 50-90 % efficiency part
#              on <x_J> becomes 0.0001; not the published tables)
# Check against the published result: scripts/compare_results.sh <output directory> <published directory>.
set -euo pipefail
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo="$(cd "${script_dir}/../.." && pwd)"
out="${1:?Usage: make_final_results.sh <new output directory>}"

log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*"; }

out="$(realpath -m "${out}")"
case "${out}" in
    "${repo}"|"${repo}"/*) echo "ERROR: refusing ${out} (inside the repository)"; exit 1 ;;
esac
if [ -e "${out}" ]; then echo "ERROR: ${out} exists; give a new directory"; exit 1; fi

S="${S:-/sphenix/tg/tg01/jets/tmengel/ppg14}"
STORE="${STORE:-${S}/final_v2_20261221}"
PPMBD="${PPMBD:-${S}/final_v2_ppmbdeff_v2_20261229/pp_mbd_eff_v2.root}"
MODELS="${MODELS:-}"
FIGS="${FIGS:-1}"
EFF_OWN_RUN="${EFF_OWN_RUN:-EFFKOWN}"
PPSTAT="${PPSTAT:-${S}/final_v2_ppstat_20261229}"
PP_PRIOR_PER_TOY="${PP_PRIOR_PER_TOY:-1}"
config="${repo}/configs/unfolding_final_v2/binning_AA.config"
inputs="${repo}/output/systematics/inputs"
mt="${repo}/output/unfolding/inputs/model_truth"
nom="${STORE}/runs/nominal/unfolding_hists"
alt="${STORE}/ncorr_v1"

for f in "${config}" "${inputs}/pp_final_hists_aajes.root" "${inputs}/mean_xj_parts.txt" "${nom}" \
         "${STORE}/proj_correction_v3" "${STORE}/proj_correction_v3/stat_v1" "${STORE}/iterscan_npnf" "${STORE}/iterscan_npnf_pp" \
         "${STORE}/closure_reweighted" "${STORE}/b11_jes_low_v1/unity/views/all/unfolding_hists" "${STORE}/views/all/unfolding_hists" \
         "${STORE}/noeff_v1/views/all/unfolding_hists" "${STORE}/var_shift_stat_v1" \
         "${alt}"/{OVLUP,OVLDN,OVLMIXUP,OVLMIXDN,EFFK}/runs/nominal/unfolding_hists "${alt}/${EFF_OWN_RUN}/runs/nominal/unfolding_hists" "${PPMBD}" \
         "${PPSTAT}/proj_correction_stat_pp_fixed.root" "${PPSTAT}/proj_correction_stat_pp_pertoy.root" \
         "${mt}/models_nagle_20261218.root" "${mt}/XJ_YIELDS.root" "${mt}/JEWEL_xj_centrality.root" \
         "${repo}/output/comparisons/records/A1_scaled_perbin_w30.root" "${repo}/output/comparisons/records/NEWTREND_v2_projnone_perbin_w30.root"; do
    [ -e "${f}" ] || { echo "ERROR: missing input ${f}"; exit 1; }
done

set +u
source "${repo}/setup.sh" > /dev/null
set -u
export ROOT_INCLUDE_PATH="${OFFLINE_MAIN}/rootmacros:${repo}/src/dijetana:${repo}/macros/analysis/unfolding${ROOT_INCLUDE_PATH:+:${ROOT_INCLUDE_PATH}}"

# "histo_opps.h" of the systematics macros resolves to src/dijetana/histo_opps.h (project_xj)
tmp="$(mktemp -d /tmp/make_final_results_XXXXXX)"
cp "${repo}"/macros/analysis/systematics/*.C \
   "${repo}"/plotting/results/plot_final.C \
   "${repo}"/macros/analysis/figures/{make_paper_model_curves,paper_xj,paper_model_comparison,paper_dxj_vs_raa,note_pp_compare}.C "${tmp}/"
log "scratch ${tmp}, output ${out}"

mkdir -p "${out}/logs" "${out}/steps" "${out}/pp" "${out}/figures"
# the macros resolve some run paths relative to the nominal run directory
run() { log "$1"; ( cd "${STORE}/runs/nominal" && root -l -b -q "$2" ) > "${out}/logs/$1.log" 2>&1 || { echo "ERROR: $1 failed, see ${out}/logs/$1.log"; exit 1; }; }

st="${out}/steps"
run sys_binning_correction "${tmp}/sys_binning_correction.C+(\"${STORE}/proj_correction_v3\",\"\",\"${inputs}/pp_final_hists_aajes.root\",\"${st}/binning\",\"${STORE}/proj_correction_v3/stat_v1\",0.10,0.6,0.0007,\"${STORE}/iterscan_npnf\",\"${STORE}/iterscan_npnf_pp\",\"${STORE}/closure_reweighted\",\"perbindata\",\"${STORE}/b11_jes_low_v1/unity/views/all/unfolding_hists\",\"${nom}\")"
run sys_inclusive_term     "${tmp}/sys_inclusive_term.C+(\"${config}\",\"${STORE}/views/all/unfolding_hists\",\"${st}/binning\",\"${STORE}/noeff_v1/views/all/unfolding_hists\",\"${st}/inclusive\")"
run sys_unfolding_term     "${tmp}/sys_unfolding_term.C+(\"${st}/inclusive\",\"${st}/unfolding\")"
run sys_comb_nonclosure    "${tmp}/sys_comb_nonclosure.C+(\"${config}\",\"${nom}\",\"${alt}/OVLUP/runs/nominal/unfolding_hists\",\"${alt}/OVLDN/runs/nominal/unfolding_hists\",\"${st}/unfolding\",\"${st}/comb_nonclosure\")"
run sys_efficiency_nonclosure "${tmp}/sys_efficiency_nonclosure.C+(\"${config}\",\"${nom}\",\"${alt}/OVLMIXUP/runs/nominal/unfolding_hists\",\"${alt}/OVLMIXDN/runs/nominal/unfolding_hists\",\"${alt}/EFFK/runs/nominal/unfolding_hists\",\"${alt}/${EFF_OWN_RUN}/runs/nominal/unfolding_hists\",\"${st}/comb_nonclosure\",\"${out}/sys\")"
run sys_signed_cov         "${tmp}/sys_signed_cov.C+(\"${STORE}/proj_correction_v3\",\"${st}/inclusive/proj_correction_v11.root\",\"${STORE}/proj_correction_v3/stat_v1\",\"${STORE}/iterscan_npnf\",\"${STORE}/iterscan_npnf_pp\",\"${STORE}/closure_reweighted\",\"${STORE}/b11_jes_low_v1/unity/views/all/unfolding_hists\",\"${nom}\",\"${STORE}/var_shift_stat_v1\",\"${st}/signed_cov\",\"opposite\",\"${inputs}/mean_xj_parts.txt\")"
run sys_corr_update        "${tmp}/sys_corr_update.C+(\"${st}/signed_cov/sys_signed_cov_v2.root\",\"${st}/inclusive/unfold_sys_v3_projcorr.root\",\"${out}/sys/unfold_sys_v3_projcorr.root\",\"${out}/sys\")"
if [ "${PP_PRIOR_PER_TOY}" = "1" ]; then
    mkdir -p "${st}/pp_mbd"
    run pp_mbd_apply       "${tmp}/pp_mbd_apply.C+(\"${st}/comb_nonclosure/pp_final_hists_aajes_projcorr.root\",\"${PPMBD}\",\"${st}/pp_mbd/pp_final_hists_aajes_projcorr.root\")"
    # replaces the p+p statistical errors (bins, mean_stat_pp) by those of the per-toy prior; checks the fixed-prior toys against the chain
    run pp_stat_prior_per_toy "${tmp}/pp_stat_prior_per_toy.C+(\"${st}/pp_mbd/pp_final_hists_aajes_projcorr.root\",\"${PPSTAT}/proj_correction_stat_pp_fixed.root\",\"${PPSTAT}/proj_correction_stat_pp_pertoy.root\",\"${out}/sys/unfold_sys_v3_projcorr.root\",\"${out}/pp\")"
    cp "${st}/pp_mbd/pp_final_hists_aajes_projcorr_mbd.txt" "${out}/pp/"
else
    run pp_mbd_apply       "${tmp}/pp_mbd_apply.C+(\"${st}/comb_nonclosure/pp_final_hists_aajes_projcorr.root\",\"${PPMBD}\",\"${out}/pp/pp_final_hists_aajes_projcorr.root\")"
fi
cp "${PPMBD%.root}.txt" "${out}/pp/"
cp "${st}/comb_nonclosure/proj_correction_v13.txt" "${out}/sys/"
cp "${st}/binning/corrections_per_result.pdf" "${out}/figures/"

if [ "${FIGS}" = "1" ]; then
    mkdir -p "${out}/paper"
    if [ -z "${MODELS}" ]; then
        MODELS="${out}/paper/paper_model_curves.root"
        run make_paper_model_curves "${tmp}/make_paper_model_curves.C+(\"${mt}/models_nagle_20261229b.root\",\"${mt}/XJ_YIELDS.root\",\"${MODELS}\")"
    fi
    run plot_final       "${tmp}/plot_final.C+(\"${out}/sys/unfold_sys_v3_projcorr.root\",\"${repo}/output/comparisons/records/A1_scaled_perbin_w30.root\",\"${repo}/output/comparisons/records/NEWTREND_v2_projnone_perbin_w30.root\",\"${repo}/output/comparisons\",\"${out}/figures\",false)"
    run paper_xj         "${tmp}/paper_xj.C+(\"${out}/sys/unfold_sys_v3_projcorr.root\",\"${out}/pp/pp_final_hists_aajes_projcorr.root\",\"${mt}/JEWEL_xj_centrality.root\",\"${mt}/XJ_YIELDS.root\",\"${out}/paper\",\"\")"
    # paper_model_comparison reads <dir>/unfold_sys_v3_projcorr.root and <dir>/pp_final_hists_aajes_projcorr.root: a view of both
    mkdir -p "${st}/view_paper"
    ln -s "${out}/sys/unfold_sys_v3_projcorr.root" "${st}/view_paper/unfold_sys_v3_projcorr.root"
    ln -s "${out}/pp/pp_final_hists_aajes_projcorr.root" "${st}/view_paper/pp_final_hists_aajes_projcorr.root"
    run paper_model_comparison "${tmp}/paper_model_comparison.C+(\"${st}/view_paper\",\"${MODELS}\",\"${out}/paper\",\"${out}/sys/sys_corr_update_v1.root\")"
    run paper_dxj_vs_raa "${tmp}/paper_dxj_vs_raa.C+(\"${out}\",\"${MODELS}\",\"${out}/paper\")"
    run note_pp_compare  "${tmp}/note_pp_compare.C(\"${out}/pp/pp_final_hists_aajes_projcorr.root\",\"${repo}/output/comparisons\",\"${out}/pp\")"
fi

log "done: ${out}/{sys,pp,figures,paper}; intermediate steps in ${out}/steps; logs in ${out}/logs"
log "scratch copy of the macros left in ${tmp}"
