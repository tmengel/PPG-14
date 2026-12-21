#!/usr/bin/env bash
# proj_correction_v2.sh: inputs of the projection correction for one centrality class, for the nominal AND every result that
# enters the systematic uncertainty, each with a correction of its own (as in the PPG-08 analysis, where a variation is
# corrected with the correction derived from its own unfolding). Per result the data are unfolded three more times:
#   direct   truth cells (pT1 bin, pT2 bin) split at the x_J bin edge that crosses them
#   x2, x3   truth (pT1, pT2) grid 2 and 3 times finer, projected to x_J on the fine grid
# Results: nominal, posJES, negJES, posJER, negJER, the nine COMB variations of the total, PRIMER2_nominal (no prior update).
# Response: nominal, +-JES and +-JER have a fine / direct response of their own (primer 2, the nominal's event weights; JES shift
# and JER set as in unfold_task_v2.sh); the COMB variations (data stage only) and PRIMER2_nominal use the nominal's. The prior of a
# variation is the nominal's (in the stored run its PRIMER2 files are links to the nominal's), so are the fake fractions' scale.
# v1 (nominal only) is unchanged; its outputs and run directories in the same PROJ_OUT are reused, nothing of them is overwritten.
#
# Usage: proj_correction_v2.sh <class 0-3> [methods, default "direct x2 x3"] [results, default all 15]
# Environment: as proj_correction_v1.sh (PROJ_NOM_RUN, PROJ_OUT, AUAU_DATA_FILE, UNFOLD_EFF_FILE, UNFOLD_SIM_BASE).
# Output: ${PROJ_OUT}/<direct|x2|x3>/vars/<direct|finebin>_cent<c>_<result>.root (+ .log). Existing outputs and finished responses
# are skipped. Cost per class: 5 responses x (1 + 1.3 + 6 min) + 45 unfoldings of 5-10 s, about 50 min, 2.2 GB.
set -o pipefail   # no -u or -e: sphenix_setup.sh uses unset variables
export DIJET_SETUP_QUIET=1
ALLVARS="nominal posJES negJES posJER negJER COMBNSB COMBNR20 COMBNR04 COMBLVLUp COMBLVLDown COMBFIT2Up COMBFIT2Dn COMBFIT3Up COMBFIT3Dn PRIMER2_nominal"
C="${1:?Usage: proj_correction_v2.sh <class 0-3> [methods] [variants]}"; METHODS="${2:-direct x2 x3}"; VARS="${3:-${ALLVARS}}"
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
NOMCFG="${AUAU_CONFIG}"; CFGDIR="${DIJET_CONFIG_PATH}"
RUN="${PROJ_NOM_RUN:-${UNFOLD_RUN_BASE}/A1_scaled/perbin/one_update_perbin}"
OUT="${PROJ_OUT:-${FINAL_STORE}/runs/proj_correction_v2}"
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


# fine_cfg <k> <config tag: AA or <variation>_AA>: the variation's config on the grid k times finer (the awk of v1)
fine_cfg()
{
    local k="$1" name="binning_$2.config" cd="${OUT}/x$1/configs" cfg t
    cfg="${cd}/${name}"; mkdir -p "${cd}" || die "mkdir ${cd}"
    if [ ! -e "${cfg}" ]
    then
        t="${cfg}.tmp_$(hostname)_$$"
        awk -v k="${k}" 'BEGIN{ n["nbins"]; n["bbins"]; n["reco_leading_bin_buffer"]; n["reco_subleading_bin_buffer"]; n["measure_leading_bin_buffer"]; n["measure_subleading_bin_buffer"] }
            /^alpha:/ { next }
            /^minentries:/ { m = $2 / ( k * k ); m = ( m == int( m ) ) ? m : int( m ) + 1; print "minentries: " m; next }
            { key = $1; sub( /:$/, "", key ); if ( key in n ) { print key ": " $2 * k; next } print }
            END { print "# fine-bin projection x" k " (proj_correction_v2.sh): nbins, bbins and the four bin buffers of " FILENAME " times " k ", minentries / k^2 rounded up, alpha dropped" }' "${CFGDIR}/${name}" > "${t}" && mv -n "${t}" "${cfg}"; rm -f "${t}"
    fi
    grep -q "^nbins: $(( 15 * k ))\$" "${cfg}" && grep -q "^bbins: $(( 8 * k ))\$" "${cfg}" && grep -q "^measure_leading_bin_buffer: $(( 7 * k ))\$" "${cfg}" || die "${cfg}: not the x${k} grid"
    echo "${cfg}"
}

# resp <direct | k> <nominal|posJES|negJES|posJER|negJER>: response primer 2 of that variant in the method's run directory
resp()
{
    local k="$1" rv="$2" tag=direct ct=AA set="${NOMINAL_SET}" cfg pr f lg
    [ "${k}" = direct ] || tag="x${k}"
    [ "${rv}" = nominal ] || ct="${rv}_AA"
    [ "${rv}" = posJER ] && set="${POSJER_SET}"; [ "${rv}" = negJER ] && set="${NEGJER_SET}"
    pr="${OUT}/${tag}/run_c${C}"; lg="logs/response_p2_cent${C}_${rv}.log"
    if [ -e "${pr}/logs/response_p2_cent${C}_${rv}.done" ]; then log "${tag} response ${rv} class ${C} exists, skipped"; return 0; fi
    # the nominal response of v1 is complete when v1 wrote its result from it
    if [ "${rv}" = nominal ] && [ -s "${OUT}/${tag}/$( [ "${k}" = direct ] && echo direct || echo finebin )_cent${C}.root" ] && [ -s "${pr}/response_matrices/response_matrix_${sys}_PRIMER2_nominal.root" ]
    then log "${tag} response nominal class ${C}: the one of proj_correction_v1, reused"; return 0; fi
    if [ "${k}" = direct ]; then cfg="${CFGDIR}/binning_${ct}.config"; else cfg="$(fine_cfg "${k}" "${ct}")" || die "fine config x${k} ${rv}"; fi
    [ -s "${cfg}" ] || die "missing ${cfg}"
    [ -s "${UNFOLD_SIM_BASE}/${set}/nevents.txt" ] || die "missing ${UNFOLD_SIM_BASE}/${set}/nevents.txt"
    DIJET_CONFIG_PATH="$(dirname "${cfg}")" AUAU_CONFIG="${cfg}" "${U}/make_rundir.sh" "${pr}" > /dev/null || die "make_rundir ${pr}"
    cd "${pr}" || die "no ${pr}"
    for f in centrality/centrality_reweight vertex/vertex_reweight sumeT/sumeT_reweight; do [ -e "${f}_${sys}_${rv}.root" ] || ln -sfn "${RUN}/${f}_${sys}_nominal.root" "${f}_${sys}_${rv}.root"; done
    log "${tag} class ${C}: response primer 2 ${rv} (set ${set}) in ${pr}"
    DIJET_CONFIG_PATH="$(dirname "${cfg}")" AUAU_CONFIG="${cfg}" root -l -q -b "${U}/createResponse_exclusive_v2_AA.cxx(\"${cfg}\", 0, 10, 3, ${C}, 2, \"${UNFOLD_SIM_BASE}/${set}/exclusive\")" > "${lg}" 2>&1 || die "response ${tag} ${rv} class ${C} (${pr}/${lg})"
    [ -s "response_matrices/response_matrix_${sys}_PRIMER2_${rv}.root" ] || die "no ${tag} response ${rv} class ${C}"
    grep -q "RESP_EVENT_WEIGHT: cent" "${lg}" || die "${tag} response ${rv} class ${C} without the event weight"
    grep -q "^DESK_RESP_WEIGHT classsumet" "${lg}" || die "${lg}: response without the class x sum-E_T weight"
    touch "logs/response_p2_cent${C}_${rv}.done"
}

# unf <direct | k> <result>: the direct or fine-bin unfolding of that result against the nominal run
unf()
{
    local k="$1" v="$2" tag=direct ft=PRIMER2_nominal pr out tmp
    [ "${k}" = direct ] || tag="x${k}"
    case "${v}" in posJES|negJES|posJER|negJER) ft="PRIMER2_${v}" ;; esac
    pr="${OUT}/${tag}/run_c${C}"; mkdir -p "${OUT}/${tag}/vars" || die "mkdir vars"
    out="${OUT}/${tag}/vars/$( [ "${k}" = direct ] && echo direct || echo finebin )_cent${C}_${v}.root"
    if [ -s "${out}" ]; then log "${out} exists, skipped"; return 0; fi
    [ -s "${pr}/response_matrices/response_matrix_${sys}_${ft}.root" ] || die "no response ${ft} in ${pr}"
    tmp="${out%.root}.tmp_$(hostname)_$$.root"
    cd "${pr}" || die "no ${pr}"
    if [ "${k}" = direct ]
    then root -l -q -b "${X}/direct_xj_unfold_v2.C(\"${pr}\", \"${ft}\", \"${RUN}\", \"${v}\", ${C}, ${NIT}, \"${tmp}\")" > "${out%.root}.log" 2>&1 || die "direct_xj_unfold_v2 ${v} class ${C}"
    else root -l -q -b "${X}/finebin_unfold_v2.C(\"${pr}\", \"${ft}\", \"${RUN}\", \"${v}\", ${C}, ${k}, ${NIT}, \"${tmp}\")" > "${out%.root}.log" 2>&1 || die "finebin_unfold_v2 ${v} class ${C}"
    fi
    grep "^FINEBIN\|^DIRECT" "${out%.root}.log" || die "no FINEBIN / DIRECT line ${v} class ${C}"
    [ -s "${tmp}" ] && mv -n "${tmp}" "${out}" || die "no ${out}"
}

for v in ${VARS}
do
    [ -s "${RUN}/unfolding_hists/unfolding_hists_${sys}_${v}.root" ] || die "no result ${v} of class ${C} in ${RUN}"
done
for m in ${METHODS}
do
    case "${m}" in direct) k=direct ;; x2) k=2 ;; x3) k=3 ;; *) die "unknown method ${m} (direct, x2, x3)" ;; esac
    for v in ${VARS}
    do
        case "${v}" in posJES|negJES|posJER|negJER) resp "${k}" "${v}" ;; *) resp "${k}" nominal ;; esac
        unf "${k}" "${v}"
    done
    log "${m} class ${C} done"
done
log "OK proj_correction_v2 class ${C}"
