#!/usr/bin/env bash
# make_final_v2_v14.sh (2026-12-29): the post-processing of the published result "final_v2", recipe v14, from the stored unfolding
# runs, into a NEW directory with the layout of ppg14/results/final:
#   <out>/sys      proj_correction_v14.C   (binning correction applied, recipe v14 boxes; reads the v13 files)
#                  sys_corr_update_v1.C    (Delta<x_J> and Au+Au / p+p ratio boxes with JES / JER correlated)
#   <out>/pp       pp_mbd_apply_v1.C       (p+p MBD-efficiency correction, pp_mbd_eff_v2)
#   <out>/figures  plot_final_aajes_v8.C   (result, relative uncertainties, comparisons)      [FIGS=1, default]
#   <out>/paper    make_paper_model_curves_v2.C (model curves, unless MODELS is given), paper_xj_aajes_v2.C,
#                  paper_f123_drafts_v12.C, paper_dxj_vs_raa_v6.C (paper figures; Figs. 2-4 with _v11 and Fig. 5 as dxj_vs_raa_v5.pdf)
#   <out>/pp       note_pp_compare_projcorr_v2.C (p+p against the preliminary)
# The steps before v14 (v9, v11, v12, v13; docs/REPRODUCTION.md, section "final_v2 post-processing") are not rerun: their outputs are
# inputs here (V13DIR, OLDSYS). Every input is read only; the macros are compiled in a scratch copy, nothing is written into the
# repository or into the inputs. Refuses an existing output directory and anything below ppg14/results.
# Usage: macros/analysis/make_final_v2_v14.sh <new output directory>
#   overrides: F2, SL, V13DIR, OLDSYS, CORRFILE, PPMBD, MODELS, PRELIM_BASE, FIGS=0 (tables only)
set -euo pipefail
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo="$(cd "${script_dir}/../.." && pwd)"
out="${1:?Usage: make_final_v2_v14.sh <new output directory>}"

log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*"; }

out="$(realpath -m "${out}")"
case "${out}" in
    */ppg14/results|*/ppg14/results/*|"${repo}"|"${repo}"/*)
        echo "ERROR: refusing ${out} (published results or the repository)"; exit 1 ;;
esac
if [ -e "${out}" ]; then echo "ERROR: ${out} exists; give a new directory"; exit 1; fi

S="${S:-/sphenix/tg/tg01/jets/tmengel/ppg14}"
F2="${F2:-${S}/final_v2_20261221}"
SL="${SL:-/sphenix/user/tmengel/ppg14/slides/nagle_review_ceo_20261221/plots/final_v2}"
V13DIR="${V13DIR:-${SL}/proj_correction_v13}"                                  # recipe v13 files (= archive/results/final_v2_v13_20261229/sys)
OLDSYS="${OLDSYS:-${SL}/proj_correction_v11/unfold_sys_v3_projcorr.root}"       # recipe v11 file the signed covariance was made with
CORRFILE="${CORRFILE:-${SL}/sys_signed_cov_v2/sys_signed_cov_v2.root}"          # sys_signed_cov_v2.C output
PPMBD="${PPMBD:-${S}/final_v2_ppmbdeff_v2_20261229/pp_mbd_eff_v2.root}"         # pp_mbd_eff_v2.C output
MODELS="${MODELS:-}"                                                            # empty: remade here with make_paper_model_curves_v2.C
PRELIM_BASE="${PRELIM_BASE:-/sphenix/user/tmengel/ppg14/results}"               # holds preliminary/ for the p+p comparison
FIGS="${FIGS:-1}"
config="${repo}/configs/unfolding_final_v2/binning_AA.config"
ncorr="${F2}/ncorr_v1"

for f in "${config}" "${F2}/runs/nominal/unfolding_hists" "${ncorr}/OVLMIXUP/runs/nominal/unfolding_hists" \
         "${ncorr}/OVLMIXDN/runs/nominal/unfolding_hists" "${ncorr}/EFFK/runs/nominal/unfolding_hists" \
         "${ncorr}/EFFKOWN/runs/nominal/unfolding_hists" "${V13DIR}/unfold_sys_v3_projcorr.root" \
         "${V13DIR}/pp_final_hists_aajes_projcorr.root" "${OLDSYS}" "${CORRFILE}" "${PPMBD}"; do
    [ -e "${f}" ] || { echo "ERROR: missing input ${f}"; exit 1; }
done

set +u
source "${repo}/setup.sh" > /dev/null
set -u
export ROOT_INCLUDE_PATH="${OFFLINE_MAIN}/rootmacros:${repo}/src/dijetana:${repo}/macros/analysis/crosschecks:${repo}/macros/analysis/unfolding${ROOT_INCLUDE_PATH:+:${ROOT_INCLUDE_PATH}}"

tmp="$(mktemp -d /tmp/make_final_v2_v14_XXXXXX)"
cp "${repo}"/macros/analysis/crosschecks/{proj_correction_v14,sys_corr_update_v1,pp_mbd_apply_v1}.C \
   "${repo}"/plotting/results/plot_final_aajes_v8.C \
   "${repo}"/macros/analysis/figures/{make_paper_model_curves_v2,paper_xj_aajes_v2,paper_f123_drafts_v12,paper_dxj_vs_raa_v6,note_pp_compare_projcorr_v2}.C "${tmp}/"
log "scratch ${tmp}, output ${out}"

run() { log "$1"; ( cd "${F2}/runs/nominal" && root -l -b -q "$2" ) > "${out}/logs/$1.log" 2>&1 || { echo "ERROR: $1 failed, see ${out}/logs/$1.log"; exit 1; }; }
mkdir -p "${out}/logs" "${out}/pp"

run proj_correction_v14 "${tmp}/proj_correction_v14.C+(\"${config}\",\"${F2}/runs/nominal/unfolding_hists\",\"${ncorr}/OVLMIXUP/runs/nominal/unfolding_hists\",\"${ncorr}/OVLMIXDN/runs/nominal/unfolding_hists\",\"${ncorr}/EFFK/runs/nominal/unfolding_hists\",\"${ncorr}/EFFKOWN/runs/nominal/unfolding_hists\",\"${V13DIR}\",\"${out}/sys\")"
run sys_corr_update_v1  "${tmp}/sys_corr_update_v1.C+(\"${CORRFILE}\",\"${OLDSYS}\",\"${out}/sys/unfold_sys_v3_projcorr.root\",\"${out}/sys\")"
run pp_mbd_apply_v1     "${tmp}/pp_mbd_apply_v1.C+(\"${V13DIR}/pp_final_hists_aajes_projcorr.root\",\"${PPMBD}\",\"${out}/pp/pp_final_hists_aajes_projcorr.root\")"
cp "${PPMBD%.root}.txt" "${out}/pp/" 2> /dev/null || true

if [ "${FIGS}" = "1" ]; then
    mt="${repo}/output/unfolding/inputs/model_truth"
    if [ -z "${MODELS}" ]; then
        mkdir -p "${out}/paper"
        MODELS="${out}/paper/paper_model_curves_v2.root"
        run make_paper_model_curves_v2 "${tmp}/make_paper_model_curves_v2.C+(\"${mt}/models_nagle_20261218.root\",\"${mt}/XJ_YIELDS.root\",\"${MODELS}\")"
    fi
    run plot_final_aajes_v8 "${tmp}/plot_final_aajes_v8.C+(\"${out}/sys/unfold_sys_v3_projcorr.root\",\"${repo}/output/comparisons/records/A1_scaled_perbin_w30.root\",\"${repo}/output/comparisons/records/NEWTREND_v2_projnone_perbin_w30.root\",\"${repo}/output/comparisons\",\"${out}/figures\",false)"
    run paper_xj_aajes_v2   "${tmp}/paper_xj_aajes_v2.C+(\"${out}/sys/unfold_sys_v3_projcorr.root\",\"${out}/pp/pp_final_hists_aajes_projcorr.root\",\"${repo}/output/unfolding/inputs/model_truth/JEWEL_xj_centrality.root\",\"${repo}/output/unfolding/inputs/model_truth/XJ_YIELDS.root\",\"${out}/paper\",\"_final_v2_v14_20261229\")"
    # paper_f123_drafts_v12 reads <dir>/unfold_sys_v3_projcorr.root and <dir>/pp_final_hists_aajes_projcorr.root: give it a view of both
    mkdir -p "${out}/view_f123"
    ln -s "${out}/sys/unfold_sys_v3_projcorr.root" "${out}/view_f123/unfold_sys_v3_projcorr.root"
    ln -s "${out}/pp/pp_final_hists_aajes_projcorr.root" "${out}/view_f123/pp_final_hists_aajes_projcorr.root"
    run paper_f123_drafts_v12 "${tmp}/paper_f123_drafts_v12.C+(\"${out}/view_f123\",\"${MODELS}\",\"${out}/paper\",\"${out}/sys/sys_corr_update_v1.root\")"
    run paper_dxj_vs_raa_v6 "${tmp}/paper_dxj_vs_raa_v6.C+(\"${out}\",\"${MODELS}\",\"${out}/paper\")"
    run note_pp_compare_projcorr_v2 "${tmp}/note_pp_compare_projcorr_v2.C(\"${out}/pp/pp_final_hists_aajes_projcorr.root\",\"${PRELIM_BASE}\",\"${out}/pp\")"
fi

log "done; compare with: diff -r <out>/sys <ppg14>/results/final/sys (text files) and scripts/compare_root.sh for the ROOT files"
log "scratch copy of the macros left in ${tmp}"
