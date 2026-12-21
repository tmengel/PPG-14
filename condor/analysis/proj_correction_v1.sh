#!/usr/bin/env bash
# proj_correction_v1.sh: inputs of the projection correction for one centrality class, in the form of the PPG-08 analysis
# (D. Lis, plotting/produce_projection_correction.sh there): the nominal data are unfolded three more times,
#   direct   truth cells (pT1 bin, pT2 bin) split at the x_J bin edge that crosses them (x_J read off without sharing a cell)
#   x2, x3   truth (pT1, pT2) grid 2 and 3 times finer (strict refinement of the nominal edges), projected to x_J on the fine grid
# each with the reco bins, the data stage, the event weights and the per-bin prior of the nominal. The correction itself (mean of
# the three ratios to the nominal projection, RMS as its uncertainty) is formed by macros/analysis/crosschecks/proj_correction_v1.C.
# The proj function is the one of unfold_task_v2.sh (tasks PROJDIRECT, PROJX3) with the factor as an argument and an output
# directory of its own: nothing is written into the nominal run directory.
#
# Usage: proj_correction_v1.sh <class 0-3> [methods, default "direct x2 x3"]
# Environment (defaults = the products of this repository; set them to read a stored result):
#   PROJ_NOM_RUN   finished nominal run directory (.../A1_scaled/perbin/one_update_perbin), default that of ${UNFOLD_RUN_BASE}
#   PROJ_OUT       output base, default ${FINAL_STORE}/runs/proj_correction_v1 (on tg01)
#   AUAU_DATA_FILE, UNFOLD_EFF_FILE, UNFOLD_SIM_BASE   as configs/paths/analysis.env
# Output: ${PROJ_OUT}/direct/direct_cent<c>.root, ${PROJ_OUT}/x<k>/finebin_cent<c>.root (+ .log, run directories run_c<c>).
# An existing output is skipped. Cost per class (measured 12-15 on the 50-90 % class): direct 1 min / 1.2 GB, x3 5.5 min / 2.1 GB.
set -o pipefail   # no -u or -e: sphenix_setup.sh uses unset variables
export DIJET_SETUP_QUIET=1
C="${1:?Usage: proj_correction_v1.sh <class 0-3> [methods]}"; METHODS="${2:-direct x2 x3}"
[[ "${C}" =~ ^[0-3]$ ]] || { echo "ERROR: class 0-3"; exit 1; }
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
log() { echo "[$(date '+%F %T')] $*"; }
die() { echo "ERROR: $*"; exit 1; }
export DIJET_ANA="$(cd "${script_dir}/../.." && pwd)"
unset DESK_PPG22_WEIGHT_FILE DESK_SUMET_WMAX DESK_ALLJET_RFILE CENT_SIGNAL_FILE COMB_KAPPA_C0 COMB_KAPPA_C1 COMB_KAPPA_C2 COMB_KAPPA_C3 BUNCH_SEL DESK_EMF_WEIGHT_FILE
source "${DIJET_ANA}/setup.sh" > /dev/null || die "setup.sh failed"
export DESK_RESP_WEIGHT=classsumet SUMET_SIGNAL_HIST='h_sumeTue_signal_c%d'
export SUMET_SIGNAL_FILE="${DIJET_ANA}/output/calibrations/response_weights/data_targets_signal_v1.root"
export DIJET_CONFIG_PATH="${DIJET_ANA}/configs/unfolding_aajes_is" AUAU_CONFIG="${DIJET_ANA}/configs/unfolding_aajes_is/binning_AA.config"
NOMCFG="${AUAU_CONFIG}"
RUN="${PROJ_NOM_RUN:-${UNFOLD_RUN_BASE}/A1_scaled/perbin/one_update_perbin}"
OUT="${PROJ_OUT:-${FINAL_STORE}/runs/proj_correction_v1}"
U="${DIJET_ANA}/macros/analysis/unfolding"
X="${DIJET_ANA}/macros/analysis/crosschecks"
NIT="$(awk -F: '/^BAYES_ITERATIONS:/{gsub(/[ \t]/,"",$2); print $2}' "${NOMCFG}")"; NIT="${NIT:-2}"
sys="AA_cent_${C}_r03"
for f in "${NOMCFG}" "${AUAU_DATA_FILE}" "${UNFOLD_EFF_FILE}" "${SUMET_SIGNAL_FILE}" "${UNFOLD_SIM_BASE}/${NOMINAL_SET}/nevents.txt"; do [ -s "${f}" ] || die "missing ${f}"; done
[ -e "${RUN}/logs/sys/one_update_cent${C}.done" ] || die "nominal of class ${C} not done in ${RUN}"
for f in centrality/centrality_reweight vertex/vertex_reweight sumeT/sumeT_reweight; do [ -e "${RUN}/${f}_${sys}_nominal.root" ] || die "missing ${RUN}/${f}_${sys}_nominal.root"; done
export ROOT_INCLUDE_PATH="${U}:${OFFLINE_MAIN}/rootmacros:${OFFLINE_MAIN}/include:${ROOT_INCLUDE_PATH}"
mkdir -p "${OUT}" || die "mkdir ${OUT}"
log "class ${C}, methods ${METHODS}, ${NIT} iterations; nominal ${RUN}; data ${AUAU_DATA_FILE}; response ${UNFOLD_SIM_BASE}/${NOMINAL_SET}; out ${OUT}; $(hostname)"

# proj <direct | k>: response primer 2 (PYTHIA prior, the nominal's weights) on the nominal grid with the direct histograms, or on
# the grid k times finer; then the direct or fine-bin unfolding of the nominal data against the nominal run
proj()
{
    local k="$1" tag=direct cfg="${NOMCFG}" pr out f
    [ "${k}" = direct ] || tag="x${k}"
    pr="${OUT}/${tag}/run_c${C}"; out="${OUT}/${tag}/$( [ "${k}" = direct ] && echo direct || echo finebin )_cent${C}.root"
    if [ -s "${out}" ]; then log "${out} exists, skipped"; return 0; fi
    if [ "${k}" != direct ]
    then
        local cd="${OUT}/${tag}/configs"; cfg="${cd}/binning_AA.config"; mkdir -p "${cd}" || die "mkdir ${cd}"
        if [ ! -e "${cfg}" ]
        then
            local t="${cfg}.tmp_$(hostname)_$$"
            awk -v k="${k}" 'BEGIN{ n["nbins"]; n["bbins"]; n["reco_leading_bin_buffer"]; n["reco_subleading_bin_buffer"]; n["measure_leading_bin_buffer"]; n["measure_subleading_bin_buffer"] }
                /^alpha:/ { next }
                /^minentries:/ { m = $2 / ( k * k ); m = ( m == int( m ) ) ? m : int( m ) + 1; print "minentries: " m; next }
                { key = $1; sub( /:$/, "", key ); if ( key in n ) { print key ": " $2 * k; next } print }
                END { print "# fine-bin projection x" k " (proj_correction_v1.sh): nbins, bbins and the four bin buffers of " FILENAME " times " k ", minentries / k^2 rounded up, alpha dropped" }' "${NOMCFG}" > "${t}" && mv -n "${t}" "${cfg}"; rm -f "${t}"
        fi
        grep -q "^nbins: $(( 15 * k ))\$" "${cfg}" && grep -q "^bbins: $(( 8 * k ))\$" "${cfg}" && grep -q "^measure_leading_bin_buffer: $(( 7 * k ))\$" "${cfg}" || die "${cfg}: not the x${k} grid"
    fi
    DIJET_CONFIG_PATH="$(dirname "${cfg}")" AUAU_CONFIG="${cfg}" "${U}/make_rundir.sh" "${pr}" > /dev/null || die "make_rundir ${pr}"
    cd "${pr}" || die "no ${pr}"
    for f in centrality/centrality_reweight vertex/vertex_reweight sumeT/sumeT_reweight; do ln -sfn "${RUN}/${f}_${sys}_nominal.root" "${f}_${sys}_nominal.root"; done
    log "${tag} class ${C}: response primer 2 in ${pr}"
    DIJET_CONFIG_PATH="$(dirname "${cfg}")" AUAU_CONFIG="${cfg}" root -l -q -b "${U}/createResponse_exclusive_v2_AA.cxx(\"${cfg}\", 0, 10, 3, ${C}, 2, \"${UNFOLD_SIM_BASE}/${NOMINAL_SET}/exclusive\")" > "logs/response_p2_cent${C}.log" 2>&1 || die "response ${tag} class ${C} (${pr}/logs/response_p2_cent${C}.log)"
    [ -s "response_matrices/response_matrix_${sys}_PRIMER2_nominal.root" ] || die "no ${tag} response class ${C}"
    grep -q "RESP_EVENT_WEIGHT: cent" "logs/response_p2_cent${C}.log" || die "${tag} response class ${C} without the event weight"
    grep -q "^DESK_RESP_WEIGHT classsumet" "logs/response_p2_cent${C}.log" || die "logs/response_p2_cent${C}.log: response without the class x sum-E_T weight"
    local tmp="${out%.root}.tmp_$(hostname)_$$.root"
    if [ "${k}" = direct ]
    then root -l -q -b "${X}/direct_xj_unfold_v1.C(\"${pr}\", \"${RUN}\", ${C}, ${NIT}, \"${tmp}\")" > "${out%.root}.log" 2>&1 || die "direct_xj_unfold_v1 class ${C}"
    else root -l -q -b "${X}/finebin_unfold_v1.C(\"${pr}\", \"${RUN}\", ${C}, ${k}, ${NIT}, \"${tmp}\")" > "${out%.root}.log" 2>&1 || die "finebin_unfold_v1 class ${C}"
    fi
    grep "^FINEBIN\|^DIRECT" "${out%.root}.log" || die "no FINEBIN / DIRECT line class ${C}"
    [ -s "${tmp}" ] && mv -n "${tmp}" "${out}" || die "no ${out}"
    log "${tag} class ${C} done"
}

for m in ${METHODS}
do
    case "${m}" in
        direct) proj direct ;;
        x2) proj 2 ;;
        x3) proj 3 ;;
        *) die "unknown method ${m} (direct, x2, x3)" ;;
    esac
done
log "OK proj_correction_v1 class ${C}"
