#!/usr/bin/env bash
# v2 (2026-12-18): proj_correction_pp_v1.sh with createResponse_exclusive_v3e_AA.cxx (v3d crashed on the x3 grid); existing outputs of v1 are kept and skipped.
# proj_correction_pp_v2.sh: inputs of the projection correction for the p+p reference, one correction per variant (nominal,
# jerup, jerdown, jesup, jesdown), as proj_correction_v2.sh does for Au+Au. Per variant the stored p+p data are unfolded three
# more times against the variant's stored run (class 0 = stand-in for p+p):
#   direct   truth cells (pT1 bin, pT2 bin) split at the x_J bin edge that crosses them (macros/analysis/pp/createResponse_exclusive_v3e_AA.cxx)
#   x2, x3   truth (pT1, pT2) grid 2 and 3 times finer, projected to x_J on the fine grid
# Response: primer 2 with the event weights of the variant's stored run (links to its reweight files) and the variant's pair
# trees (jesup / jesdown: the nominal's, as in pp_unfold.sh). Prior and unfolding: finebin_unfold_v2.C / direct_xj_unfold_v2.C
# with result "nominal" of the variant's run. Nothing is written into the stored runs or stores.
#
# Usage: proj_correction_pp_v2.sh [variants, default all five] [methods, default "direct x2 x3"]
# Environment: PP_STORE (trees of pp_unfold.sh, <variant>/response_sets), PP_OUT (its run directories,
#   <variant>/perbin/one_update_perbin), PROJ_OUT (output base, default ${FINAL_STORE}/runs/proj_correction_v2).
# Output: ${PROJ_OUT}/pp/<direct|x2|x3>/vars/<direct|finebin>_cent0_<variant>.root (+ .log), run directories
#   ${PROJ_OUT}/pp/<method>/run_<variant>. Existing outputs and finished responses are skipped.
set -o pipefail   # no -u or -e: sphenix_setup.sh uses unset variables
export DIJET_SETUP_QUIET=1
VARIANTS="${1:-nominal jerup jerdown jesup jesdown}"; METHODS="${2:-direct x2 x3}"
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
log() { echo "[$(date '+%F %T')] $*"; }
die() { echo "ERROR: $*"; exit 1; }
export DIJET_ANA="$(cd "${script_dir}/../.." && pwd)"
source "${DIJET_ANA}/setup.sh" > /dev/null || die "setup.sh failed"
source "${DIJET_ANA}/configs/paths/pp.env" || die "pp.env"
M="${DIJET_ANA}/macros/analysis/pp"
X="${DIJET_ANA}/macros/analysis/crosschecks"
export ROOT_INCLUDE_PATH="${M}:${OFFLINE_MAIN}/rootmacros:${OFFLINE_MAIN}/include:${ROOT_INCLUDE_PATH}"
NOMCFG="${PP_CONFIG_PATH}/binning_AA.config"; [ -s "${NOMCFG}" ] || die "missing ${NOMCFG}"
OUT="${PROJ_OUT:-${FINAL_STORE}/runs/proj_correction_v2}/pp"
NIT=2; sys="AA_cent_0_r03"
export RESP_EVENT_WEIGHT=cent NOMINAL_SET=nom_emf_rhonf
unset PRIOR_TARGET PRIOR_FIXED PRIMER_ITERATIONS
mkdir -p "${OUT}" || die "mkdir ${OUT}"
log "p+p variants ${VARIANTS}, methods ${METHODS}; store ${PP_STORE}; runs ${PP_OUT}; out ${OUT}; $(hostname)"

# fine_cfg <k>: the p+p config on the grid k times finer (the awk of proj_correction_v1.sh)
fine_cfg()
{
    local k="$1" cd="${OUT}/x$1/configs" cfg t
    cfg="${cd}/binning_AA.config"; mkdir -p "${cd}" || die "mkdir ${cd}"
    if [ ! -e "${cfg}" ]
    then
        t="${cfg}.tmp_$(hostname)_$$"
        awk -v k="${k}" 'BEGIN{ n["nbins"]; n["bbins"]; n["reco_leading_bin_buffer"]; n["reco_subleading_bin_buffer"]; n["measure_leading_bin_buffer"]; n["measure_subleading_bin_buffer"] }
            /^alpha:/ { next }
            /^minentries:/ { m = $2 / ( k * k ); m = ( m == int( m ) ) ? m : int( m ) + 1; print "minentries: " m; next }
            { key = $1; sub( /:$/, "", key ); if ( key in n ) { print key ": " $2 * k; next } print }
            END { print "# fine-bin projection x" k " (proj_correction_pp_v2.sh): nbins, bbins and the four bin buffers of " FILENAME " times " k ", minentries / k^2 rounded up, alpha dropped" }' "${NOMCFG}" > "${t}" && mv -n "${t}" "${cfg}"; rm -f "${t}"
    fi
    grep -q "^nbins: $(( 15 * k ))\$" "${cfg}" && grep -q "^bbins: $(( 8 * k ))\$" "${cfg}" && grep -q "^measure_leading_bin_buffer: $(( 7 * k ))\$" "${cfg}" || die "${cfg}: not the x${k} grid"
    echo "${cfg}"
}

for V in ${VARIANTS}
do
    case "${V}" in
        nominal|jerup|jerdown) SETS="${PP_STORE}/${V}/response_sets" ;;
        jesup|jesdown)         SETS="${PP_STORE}/nominal/response_sets" ;;
        *) die "variant nominal, jerup, jerdown, jesup or jesdown" ;;
    esac
    RUN="${PP_OUT}/${V}/perbin/one_update_perbin"
    EFF="${PP_STORE}/${V}/data/probability_hists_unity.root"
    [ -e "${RUN}/logs/sys/one_update_cent0.done" ] || die "p+p variant ${V} not done in ${RUN}"
    [ -s "${SETS}/${NOMINAL_SET}/nevents.txt" ] && [ -s "${EFF}" ] || die "missing ${SETS}/${NOMINAL_SET}/nevents.txt or ${EFF}"
    for f in centrality/centrality_reweight vertex/vertex_reweight sumeT/sumeT_reweight; do [ -e "${RUN}/${f}_${sys}_nominal.root" ] || die "missing ${RUN}/${f}_${sys}_nominal.root"; done
    export UNFOLD_EFF_FILE="${EFF}" DIJET_EFF_FILE="${EFF}" UNFOLD_SIM_BASE="${SETS}" SIM_SETS="${SETS}"
    for m in ${METHODS}
    do
        case "${m}" in direct) k=direct; cfg="${NOMCFG}"; pre=direct ;; x2|x3) k="${m#x}"; cfg="$(fine_cfg "${k}")" || die "fine config ${m}"; pre=finebin ;; *) die "unknown method ${m}" ;; esac
        pr="${OUT}/${m}/run_${V}"; lg="logs/response_p2_${V}.log"
        if [ ! -e "${pr}/logs/response_p2_${V}.done" ]
        then
            DIJET_CONFIG_PATH="$(dirname "${cfg}")" AUAU_CONFIG="${cfg}" "${M}/make_rundir.sh" "${pr}" "${EFF}" > /dev/null || die "make_rundir ${pr}"
            cd "${pr}" || die "no ${pr}"
            for f in centrality/centrality_reweight vertex/vertex_reweight sumeT/sumeT_reweight; do [ -e "${f}_${sys}_nominal.root" ] || ln -sfn "${RUN}/${f}_${sys}_nominal.root" "${f}_${sys}_nominal.root"; done
            log "${m} ${V}: response primer 2 (${SETS}/${NOMINAL_SET}) in ${pr}"
            DIJET_CONFIG_PATH="$(dirname "${cfg}")" AUAU_CONFIG="${cfg}" root -l -q -b "${M}/createResponse_exclusive_v3e_AA.cxx(\"${cfg}\", 0, 10, 3, 0, 2, \"${SETS}/${NOMINAL_SET}/exclusive\")" > "${lg}" 2>&1 || die "response ${m} ${V} (${pr}/${lg})"
            [ -s "response_matrices/response_matrix_${sys}_PRIMER2_nominal.root" ] || die "no ${m} response ${V}"
            grep -q "RESP_EVENT_WEIGHT: cent" "${lg}" || die "${m} response ${V} without the event weight"
            touch "logs/response_p2_${V}.done"
        else log "${m} response ${V} exists, skipped"
        fi
        mkdir -p "${OUT}/${m}/vars" || die "mkdir vars"
        out="${OUT}/${m}/vars/${pre}_cent0_${V}.root"
        if [ -s "${out}" ]; then log "${out} exists, skipped"; continue; fi
        tmp="${out%.root}.tmp_$(hostname)_$$.root"
        cd "${pr}" || die "no ${pr}"
        if [ "${k}" = direct ]
        then root -l -q -b "${X}/direct_xj_unfold_v2.C(\"${pr}\", \"PRIMER2_nominal\", \"${RUN}\", \"nominal\", 0, ${NIT}, \"${tmp}\")" > "${out%.root}.log" 2>&1 || die "direct_xj_unfold_v2 ${V}"
        else root -l -q -b "${X}/finebin_unfold_v2.C(\"${pr}\", \"PRIMER2_nominal\", \"${RUN}\", \"nominal\", 0, ${k}, ${NIT}, \"${tmp}\")" > "${out%.root}.log" 2>&1 || die "finebin_unfold_v2 ${V}"
        fi
        grep "^FINEBIN\|^DIRECT" "${out%.root}.log" || die "no FINEBIN / DIRECT line ${V}"
        [ -s "${tmp}" ] && mv -n "${tmp}" "${out}" || die "no ${out}"
    done
    log "variant ${V} done"
done
log "OK proj_correction_pp_v2"
