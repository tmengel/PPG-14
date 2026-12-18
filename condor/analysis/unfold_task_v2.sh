#!/usr/bin/env bash
# unfold_task_v2.sh (ppg14 CEO, 2026-12-17 evening): unfold_task.sh plus the task PRIORJEWD (desk work-sphnxuser03 recipe, Tanner 12-17:
# JEWEL medium x_J on the data leading-jet spectrum as the prior variation; target unfolding_hists_<sys>_JEWDTGT.root made beforehand by
# macros/analysis/unfolding/makeModelTruth_v2desk.C base "data" in the run directory; config binning_priorjewd_AA.config, PRIOR_MODE 4).
# Called by unfold_v2.sh. Otherwise unchanged. Header of unfold_task.sh:
# unfold_task.sh (full-analysis, 2026-12-17): copy of candidates/a2w_jer_sumw_v1/condor/analysis/unfold_desk_v4.sh, the file that made the
# stored result; called by unfold.sh. Unchanged apart from these two lines and the usage message (original header below).
# unfold_desk_v4.sh (ppg14 CEO, 2026-12-17): unfold_desk_v3.sh + the tasks of Tanner's 12-17 request ("include the following
# systematics in the final results ... Perform the following cross checks ..."; projection: "Do all 3", jobs approved):
#   posINSITU negINSITU  in-situ JES uncertainty from jes_insitu_v3.root (gJES_err_up/down_R03), a variation in the nominal run
#                        directory with createResponse_exclusive_v2_AA.cxx / unfoldData_noempty_v2_AA.cxx and binning_<task>_AA.config
#   PROJDIRECT           direct x_J unfolding (truth cells split at the x_J edge): v2 response primer 2 on the nominal grid in
#                        <base>/proj_direct/run_c<c>, then crosschecks/direct_xj_unfold_v1.C -> proj_direct/direct_cent<c>.root
#   PROJX3               truth grid x3: v2 response primer 2 on the x3 grid in <base>/proj_x3/run_c<c>, then
#                        crosschecks/finebin_unfold_v1.C -> proj_x3/finebin_cent<c>.root
#   INCLUSIVE            inclusive pair response (<sim set>/inclusive), primers 1 -> reweighting -> 2 -> 0 in <base>/inclusive
#   FLAVORSPLIT          (once) nine flavor-tagged samples split into qq / qg_gg (crosschecks/split_flavor_f84.C) under
#                        tg01 a2w_jer_sumw_v1/flavor_sets, reduced configs in <trend base>/flavor/configs
#   FLAVOR               reduced-sample nominal (run_one_update_v2.sh) in <trend base>/flavor/..., then QQ, QGGG, QQMIX38 at its target
# BUNCH_SEL main / sat: the configuration copy is written file by file through a temporary name (v3 wrote in place; four classes
# raced on it). Everything else unchanged from v3 (header below).
# unfold_desk.sh (desk work-sphnxuser03, 2026-12-15): unfold.sh split into short jobs. Second argument TASK: "nominal" (the nominal result
# only), or the name of ONE variation (posJES negJES posJER negJER COMB... PRIOR COMBPT2Up COMBPT2Dn COMBFLAT3), run in the run directory
# of a finished nominal (marker logs/sys/one_update_cent<c>.done). Variations of one class can run in parallel: every file they write
# carries the variation name. Everything else as unfold.sh (header below).
# Unfolding of one centrality class: the nominal result and every systematic variation.
#   condor/analysis/unfold_desk.sh <class 0-3> <nominal | variation>
# Nominal chain: 127 runs, trend combinatoric subtraction, nominal response (scaled towers, class cut, z-vertex x
# centrality weight), per-bin (pT1, pT2) prior, 2 Bayes iterations. Data, response and efficiency are read from tg01
# (configs/paths/analysis.env); the configuration is configs/unfolding.
#
# Environment:
#   TREND_BASE    run base, default ${UNFOLD_RUN_BASE}; must be below ${DIJET_ANA}/output/unfolding
#   NOMINAL_ONLY  1 = stop after the nominal result
#   BUNCH_SEL     all (default) | main | sat: bunch cross check. main and sat need a TREND_BASE of their own; the
#                 configuration is copied into it with the BUNCH key set, main takes the main-bunch efficiency
#
# Run directory <run base>/A1_scaled/perbin/one_update_perbin (the one plotting/make_results.sh reads):
#   0. static inputs copied (make_rundir.sh)
#   1. nominal: macros/analysis/run_one_update_v2.sh
#   2. variations, each a full re-unfolding with the prior target of the nominal:
#        posJES negJES                  nominal response set, shifted reco pT in the response
#        posJER negJER                  response sets with JER + / - 2.4 points
#        COMBLVLUp/Down COMBFIT2Up/Dn COMBFIT3Up/Dn COMBNR20 COMBNR04 COMBNSB (+ COMBFLAT3 in 50-90 %)
#                                       data stage redone with the varied combinatoric subtraction
#        PRIOR                          half-strength prior reweighting (PRIOR: 1 in the config)
#        COMBPT2Up COMBPT2Dn            combinatoric non-closure in pT2 (config keys COMB_NC_*); a cross check
# An existing result is an error: nothing is rerun or overwritten.
# Markers: logs/sys/one_update_cent<c>.done (nominal), logs/sys/systematics_cent<c>.done (all).
set -o pipefail   # no -u or -e: sphenix_setup.sh uses unset variables
export DIJET_SETUP_QUIET=1
C="${1:?Usage: unfold_task.sh <class 0-3> <task>}"; TASK="${2:?task: nominal or a variation name}"
[[ "${C}" =~ ^[0-3]$ ]] || { echo "ERROR: class 0-3"; exit 1; }
: "${DIJET_ANA:?DIJET_ANA not set}"
log() { echo "[$(date '+%F %T')] $*"; }
die() { echo "ERROR: $*"; exit 1; }
source "${DIJET_ANA}/setup.sh" > /dev/null || die "setup.sh failed"

# ---- configuration, data, response
[ -s "${AUAU_CONFIG}" ] || die "missing ${AUAU_CONFIG}"
[ -s "${AUAU_DATA_FILE}" ] || die "missing ${AUAU_DATA_FILE}"
for f in "${DIJET_CONFIG_PATH}"/binning*_AA.config
do
    grep -q "^FLOW_A2_TREND_MAX_C${C}:" "${f}" || die "${f}: no trend plateau key of class ${C}"
done

BUNCH_SEL="${BUNCH_SEL:-all}"
TB="${TREND_BASE:-${UNFOLD_RUN_BASE}}"
case "${BUNCH_SEL}" in
    all) ;;
    main|sat)
        [ -n "${TREND_BASE:-}" ] || die "BUNCH_SEL=${BUNCH_SEL} needs a TREND_BASE of its own"
        B=0; [ "${BUNCH_SEL}" = sat ] && B=1
        CD="${TB}/configs_${BUNCH_SEL}"
        if [ ! -e "${CD}/done" ]
        then
            mkdir -p "${CD}" || die "mkdir ${CD}"
            for f in "${DIJET_CONFIG_PATH}"/*.config; do t="${CD}/$(basename "${f}").tmp_$(hostname)_$$"; sed "s/^BUNCH: .*/BUNCH: ${B}/" "${f}" > "${t}" && mv -f "${t}" "${CD}/$(basename "${f}")" || die "config copy ${f}"; done
            touch "${CD}/done"
        fi
        for f in "${CD}"/binning*_AA.config; do grep -q "^BUNCH: ${B}\$" "${f}" || die "${f}: no BUNCH: ${B}"; done
        export DIJET_CONFIG_PATH="${CD}"; export AUAU_CONFIG="${CD}/binning_AA.config"
        if [ "${BUNCH_SEL}" = main ]
        then
            export UNFOLD_EFF_FILE="${UNFOLD_EFF_FILE/_notube.root/_main_notube.root}"
            [ -s "${UNFOLD_EFF_FILE}" ] || die "missing ${UNFOLD_EFF_FILE}"
        fi ;;
    *) die "BUNCH_SEL all, main or sat" ;;
esac

# Bayes iterations of the prior target: config key PRIOR_TARGET_ITERATIONS (default 2, as read_binning.h)
n="$(awk -F: '/^PRIOR_TARGET_ITERATIONS:/{gsub(/[ \t]/,"",$2); print $2}' "${AUAU_CONFIG}")"; n="${n:-2}"
NOMINAL_ONLY="${NOMINAL_ONLY:-0}"
U="${DIJET_ANA}/macros/analysis/unfolding"
CFGDIR="${DIJET_CONFIG_PATH}"

samples() { awk -F: '/^SAMPLES:/{gsub(/[ \t]/,"",$2); gsub(/,/," ",$2); print tolower($2)}' "${AUAU_CONFIG}"; }
CHECK_SETS="${NOMINAL_SET}"; [ "${TASK}" = posJER ] && CHECK_SETS="${POSJER_SET}"; [ "${TASK}" = negJER ] && CHECK_SETS="${NEGJER_SET}"
for set in ${CHECK_SETS}
do
    for s in $(samples)
    do
        [ -s "${UNFOLD_SIM_BASE}/${set}/exclusive/${s}_scaled.root" ] || die "missing ${UNFOLD_SIM_BASE}/${set}/exclusive/${s}_scaled.root"
        awk -v s="${s}" '$1==s{f=1} END{exit !f}' "${UNFOLD_SIM_BASE}/${set}/nevents.txt" || die "no event count of ${s} in ${UNFOLD_SIM_BASE}/${set}/nevents.txt"
    done
done

BASE="${TB}/A1_scaled/perbin"
# v2 (ppg14 CEO, 2026-12-17): the check compares the unresolved paths; output/unfolding of the candidate is a link to tg01
case "${BASE}" in "${DIJET_ANA}"/output/unfolding/*) ;; *) die "run base ${BASE} is not below ${DIJET_ANA}/output/unfolding" ;; esac
RUN="${BASE}/one_update_perbin"
mkdir -p "${BASE}"
[ -e "${BASE}/README.txt" ] || echo "Run directory one_update_perbin of condor/analysis/unfold.sh. Data: ${AUAU_DATA_FILE}. Response: ${UNFOLD_SIM_BASE}/{${NOMINAL_SET},${POSJER_SET},${NEGJER_SET}}. Config: ${DIJET_CONFIG_PATH}. Prior target after ${n} iterations; bunches ${BUNCH_SEL}." > "${BASE}/README.txt"
log "unfold class ${C}: data ${AUAU_DATA_FILE}; response ${UNFOLD_SIM_BASE}; config ${DIJET_CONFIG_PATH}; run ${RUN}; $(hostname)"

if [ "${TASK}" = nominal ]
then
# ---- 0. static inputs; a copy that differs from the source is an error
"${U}/make_rundir.sh" "${RUN}" > /dev/null || die "make_rundir ${RUN}"
cmp -s "${UNFOLD_JER_FILE}" "${RUN}/jer/jer_smear_functions.root" || die "${RUN}/jer/jer_smear_functions.root differs from ${UNFOLD_JER_FILE}"
cmp -s "${UNFOLD_EFF_FILE}" "${RUN}/unfolding_hists/probability_hists_AA_r03.root" || die "${RUN}/unfolding_hists/probability_hists_AA_r03.root differs from ${UNFOLD_EFF_FILE}"

# ---- 1. nominal
[ -e "${RUN}/logs/sys/one_update_cent${C}.done" ] && die "${RUN} class ${C} nominal done already, not rerun"
"${DIJET_ANA}/macros/analysis/run_one_update_v2.sh" "${C}" "${RUN}" || die "run_one_update class ${C}"
grep -q "^trend plateau:" "${RUN}/logs/sys/datastage_cent${C}.log" || die "nominal data stage without the trend plateau"
grep -q "RESP_EVENT_WEIGHT: cent" "${RUN}/logs/sys/nominal_cent${C}.log" || die "final pass without the centrality weight"
[ "${DESK_RESP_WEIGHT:-}" = classsumet ] || die "DESK_RESP_WEIGHT is '${DESK_RESP_WEIGHT:-}', the nominal needs classsumet"
grep -q "^DESK_RESP_WEIGHT classsumet" "${RUN}/logs/sys/nominal_cent${C}.log" || die "final pass without the class x sum-E_T weight"
grep -q "Prior blend space: perbin" "${RUN}/logs/sys/nominal_cent${C}.log" || die "final pass without the per-bin prior"
log "nominal done class ${C}"
log "OK unfold_desk class ${C} nominal"; exit 0

fi
[ -e "${RUN}/logs/sys/one_update_cent${C}.done" ] || die "nominal of class ${C} not done in ${RUN}"

# ---- 2. variations at the prior target of the nominal
cd "${RUN}" || die "no ${RUN}"
sys="AA_cent_${C}_r03"
# files of the nominal that every variation reuses (the response macro opens the sumeT file as well)
links="centrality/centrality_reweight vertex/vertex_reweight sumeT/sumeT_reweight unfolding_hists/unfolding_hists response_matrices/response_matrix"
link_tag() { case "$1" in unfolding_hists/*|response_matrices/*) echo "PRIMER2_" ;; esac; }
for f in ${links}; do [ -e "${f}_${sys}_$(link_tag "${f}")nominal.root" ] || die "missing ${f}_${sys}_$(link_tag "${f}")nominal.root"; done

# variation <name> <config file tag> <simulation set> <data-stage macro, or - to keep the nominal data stage>
# RMAC / UMAC: response and unfolding macro (v4: the in-situ variations take the v2 macros)
RMAC=createResponse_exclusive_AA.cxx; UMAC=unfoldData_noempty_AA.cxx
variation()
{
    local v="$1" cfg="${CFGDIR}/binning_$2_AA.config" set="$3" dm="$4" f
    [ -s "${cfg}" ] || die "missing ${cfg}"
    if [ "${dm}" != - ]
    then
        root -l -q -b "${U}/${dm}(3, ${C}, \"${cfg}\", \"${AUAU_DATA_FILE}\")" > "logs/sys/${v}_datastage_cent${C}.log" 2>&1 || die "data stage ${v} cent ${C}"
        grep -q "^trend plateau:" "logs/sys/${v}_datastage_cent${C}.log" || die "data stage ${v} cent ${C} without the trend plateau"
    fi
    for f in ${links}; do ln -sfn "$(basename "${f}")_${sys}_$(link_tag "${f}")nominal.root" "${f}_${sys}_$(link_tag "${f}")${v}.root"; done
    ( root -l -q -b "${U}/${RMAC}(\"${cfg}\", 0, 10, 3, ${C}, 0, \"${UNFOLD_SIM_BASE}/${set}/exclusive\")" \
          && root -l -q -b "${U}/${UMAC}(\"${cfg}\", 10, 3, ${C}, 0, \"${AUAU_DATA_FILE}\", false)" ) > "logs/sys/${v}_cent${C}.log" 2>&1 || die "${v} cent ${C}"
    if [ "${v}" = QPRIOR ] || [ "${v}" = PRIORJEWD ]; then grep -q "prior target: ${n} Bayes iterations" "logs/sys/${v}_cent${C}.log" || die "${v} cent ${C}: no prior target"   # desk 12-17: PRIOR_MODE 4
    else grep -q "prior target: ${n} Bayes iterations of the unweighted-prior result" "logs/sys/${v}_cent${C}.log" || die "${v} cent ${C}: final pass did not take iteration ${n}"; fi
    grep -q "RESP_EVENT_WEIGHT: cent" "logs/sys/${v}_cent${C}.log" || die "${v} cent ${C}: response without the centrality weight"
    grep -q "^DESK_RESP_WEIGHT classsumet" "logs/sys/${v}_cent${C}.log" || die "logs/sys/${v}_cent${C}.log: response without the class x sum-E_T weight"
    grep -q "Prior blend space: perbin" "logs/sys/${v}_cent${C}.log" || die "${v} cent ${C}: not the per-bin prior"
    [ -s "unfolding_hists/unfolding_hists_${sys}_${v}.root" ] || die "no result ${v} cent ${C}"
    log "class ${C} ${v} done"
}

# ---- v4 tasks with run directories of their own (all read the nominal run ${RUN} of this class)
X="${DIJET_ANA}/macros/analysis/crosschecks"
NIT=2   # Bayes iterations of the nominal result (2 / 2 / 2 / 2, Tanner 2026-12-15)
export ROOT_INCLUDE_PATH="${U}:${OFFLINE_MAIN}/rootmacros:${OFFLINE_MAIN}/include:${ROOT_INCLUDE_PATH}"

# proj <direct | 3>: response primer 2 (PYTHIA prior, the nominal's weights) on the nominal grid with the direct histograms, or on the
# x3 grid; then the direct or fine-bin unfolding of the nominal data against the nominal run
proj()
{
    local k="$1" tag=proj_direct cfg="${AUAU_CONFIG}" pr out f
    [ "${k}" = 3 ] && tag=proj_x3
    pr="${BASE}/${tag}/run_c${C}"; out="${BASE}/${tag}/$( [ "${k}" = 3 ] && echo finebin || echo direct )_cent${C}.root"
    [ -e "${out}" ] && die "${out} exists, not rerun"
    if [ "${k}" = 3 ]
    then
        local cd="${BASE}/${tag}/configs"; cfg="${cd}/binning_AA.config"; mkdir -p "${cd}" || die "mkdir ${cd}"
        if [ ! -e "${cfg}" ]
        then
            local t="${cfg}.tmp_$(hostname)_$$"
            awk -v k=3 'BEGIN{ n["nbins"]; n["bbins"]; n["reco_leading_bin_buffer"]; n["reco_subleading_bin_buffer"]; n["measure_leading_bin_buffer"]; n["measure_subleading_bin_buffer"] }
                /^alpha:/ { next }
                /^minentries:/ { m = $2 / ( k * k ); m = ( m == int( m ) ) ? m : int( m ) + 1; print "minentries: " m; next }
                { key = $1; sub( /:$/, "", key ); if ( key in n ) { print key ": " $2 * k; next } print }
                END { print "# fine-bin projection x3 (unfold_desk_v4.sh): nbins, bbins and the four bin buffers of " FILENAME " times 3, minentries 5 / 9 rounded up, alpha dropped" }' "${AUAU_CONFIG}" > "${t}" && mv -n "${t}" "${cfg}"; rm -f "${t}"
        fi
        grep -q "^nbins: 45\$" "${cfg}" && grep -q "^bbins: 24\$" "${cfg}" && grep -q "^measure_leading_bin_buffer: 21\$" "${cfg}" || die "${cfg}: not the x3 grid"
        export DIJET_CONFIG_PATH="${cd}" AUAU_CONFIG="${cfg}"
    fi
    "${U}/make_rundir.sh" "${pr}" > /dev/null || die "make_rundir ${pr}"
    cd "${pr}" || die "no ${pr}"
    for f in centrality/centrality_reweight vertex/vertex_reweight sumeT/sumeT_reweight
    do
        [ -e "${RUN}/${f}_${sys}_nominal.root" ] || die "missing ${RUN}/${f}_${sys}_nominal.root"
        ln -sfn "${RUN}/${f}_${sys}_nominal.root" "${f}_${sys}_nominal.root"
    done
    log "${tag} class ${C}: response primer 2 in ${pr}"
    root -l -q -b "${U}/createResponse_exclusive_v2_AA.cxx(\"${cfg}\", 0, 10, 3, ${C}, 2, \"${UNFOLD_SIM_BASE}/${NOMINAL_SET}/exclusive\")" > "logs/response_p2_cent${C}.log" 2>&1 || die "response ${tag} class ${C} (${pr}/logs/response_p2_cent${C}.log)"
    [ -s "response_matrices/response_matrix_${sys}_PRIMER2_nominal.root" ] || die "no ${tag} response class ${C}"
    grep -q "RESP_EVENT_WEIGHT: cent" "logs/response_p2_cent${C}.log" || die "${tag} response class ${C} without the event weight"
    grep -q "^DESK_RESP_WEIGHT classsumet" "logs/response_p2_cent${C}.log" || die "logs/response_p2_cent${C}.log: response without the class x sum-E_T weight"
    if [ "${k}" = 3 ]
    then root -l -q -b "${X}/finebin_unfold_v1.C(\"${pr}\", \"${RUN}\", ${C}, 3, ${NIT}, \"${out}\")" > "${out%.root}.log" 2>&1 || die "finebin_unfold_v1 class ${C}"
    else root -l -q -b "${X}/direct_xj_unfold_v1.C(\"${pr}\", \"${RUN}\", ${C}, ${NIT}, \"${out}\")" > "${out%.root}.log" 2>&1 || die "direct_xj_unfold_v1 class ${C}"
    fi
    grep "^FINEBIN\|^DIRECT" "${out%.root}.log" || die "no FINEBIN / DIRECT line class ${C}"
    [ -s "${out}" ] || die "no ${out}"
}

# inclusive: inclusive pair response, the nominal's data stage, own run directory
inclusive()
{
    local ir="${BASE}/inclusive" cfg="${CFGDIR}/binning_INCLUSIVE_AA.config" dir="${UNFOLD_SIM_BASE}/${NOMINAL_SET}/inclusive" f t s primer L
    grep -q "^INCLUSIVE: 1" "${cfg}" || die "${cfg} does not set INCLUSIVE: 1"
    for s in $(samples); do [ -s "${dir}/${s}_scaled.root" ] || die "missing ${dir}/${s}_scaled.root"; done
    mkdir -p "${ir}"/{jer,unfolding_hists,unfolding_plots,response_matrices,centrality,vertex,sumeT,uncertainties,logs/sys} || die "mkdir ${ir}"
    [ -e "${ir}/unfolding_hists/unfolding_hists_${sys}_INCLUSIVE.root" ] && die "inclusive result class ${C} exists, not rerun"
    for f in jer/jer_smear_functions.root unfolding_hists/probability_hists_AA_r03.root "unfolding_hists/unfolding_hists_preload_${sys}_nominal.root" "unfolding_hists/background_hists_${sys}.root"
    do
        [ -s "${RUN}/${f}" ] || die "missing ${RUN}/${f}"
        if [ ! -e "${ir}/${f}" ]; then t="${ir}/${f}.tmp_$(hostname)_$$"; cp "${RUN}/${f}" "${t}" && mv -n "${t}" "${ir}/${f}"; rm -f "${t}"; fi
        cmp -s "${RUN}/${f}" "${ir}/${f}" || die "${ir}/${f} differs from ${RUN}/${f}"
    done
    cd "${ir}" || die "no ${ir}"
    L="logs/sys/INCLUSIVE_cent${C}.log"
    for primer in 1 2 0
    do
        log "inclusive class ${C}: primer ${primer}"
        { root -l -q -b "${U}/createResponse_exclusive_AA.cxx(\"${cfg}\", 0, 10, 3, ${C}, ${primer}, \"${dir}\")" \
          && root -l -q -b "${U}/unfoldData_noempty_AA.cxx(\"${cfg}\", 10, 3, ${C}, ${primer}, \"${AUAU_DATA_FILE}\", false)"; } >> "${L}" 2>&1 || { tail -5 "${L}"; die "inclusive class ${C} primer ${primer}"; }
        if [ "${primer}" = 1 ]; then root -l -q -b "${U}/getCentralityReweighting.C(3, ${C}, \"${cfg}\")" >> "${L}" 2>&1 || die "getCentralityReweighting inclusive class ${C}"; fi
    done
    grep -q "RESP_EVENT_WEIGHT: cent" "${L}" || die "inclusive response without the event weight"
    grep -q "^DESK_RESP_WEIGHT classsumet" "${L}" || die "${L}: response without the class x sum-E_T weight"
    grep -q "prior target: ${n} Bayes iterations of the unweighted-prior result" "${L}" || die "inclusive final pass did not take iteration ${n}"
    [ -s "unfolding_hists/unfolding_hists_${sys}_INCLUSIVE.root" ] || die "no inclusive result class ${C}"
}

# flavor: nine tagged samples (the others carry no parton flavor)
TAGGED="jet10 jet10e jet15e jet20 jet20e jet30 jet30e jet40e jet50e"
FSET="${FSET:-/sphenix/tg/tg01/jets/tmengel/ppg14/remake_20261211_calo004/a2w_jer_sumw_v1/flavor_sets}"   # docs/INPUTS.md section 1
FCD="${TB}/flavor/configs"
flavor_split()
{
    local e="${FSET}/${NOMINAL_SET}/exclusive" s k f b
    [ -e "${FSET}/${NOMINAL_SET}/split.done" ] && [ -e "${FCD}/done" ] && die "flavor split and configs done already"
    if [ ! -e "${FSET}/${NOMINAL_SET}/split.done" ]
    then
        mkdir -p "${e}" || die "mkdir ${e}"
        for s in ${TAGGED}; do [ -s "${UNFOLD_SIM_BASE}/${NOMINAL_SET}/exclusive/${s}_scaled.root" ] || die "missing ${s}"; ln -sfn "${UNFOLD_SIM_BASE}/${NOMINAL_SET}/exclusive/${s}_scaled.root" "${e}/${s}_scaled.root"; done
        cp "${UNFOLD_SIM_BASE}/${NOMINAL_SET}/nevents.txt" "${FSET}/${NOMINAL_SET}/nevents.txt" || die "nevents.txt"
        log "splitting into ${e}"
        root -l -b -q "${X}/split_flavor_f84.C(\"${e}\")" > "${FSET}/${NOMINAL_SET}/split.log" 2>&1 || die "split_flavor_f84"
        for s in ${TAGGED}; do for k in qq qg_gg; do [ -s "${e}/${s}_scaled_${k}.root" ] || die "no ${e}/${s}_scaled_${k}.root"; done; done
        echo "Flavor set of candidates/a2w_jer_sumw_v1/condor/analysis/unfold_desk_v4.sh (ppg14 CEO, 2026-12-17): links to ${UNFOLD_SIM_BASE}/${NOMINAL_SET}/exclusive and their qq / qg_gg splits (split_flavor_f84.C)." > "${FSET}/README.txt"
        touch "${FSET}/${NOMINAL_SET}/split.done"
    fi
    mkdir -p "${FCD}" || die "mkdir ${FCD}"
    awk -v drop='^(jet5|jet10n|jet10m|jet15n)$' 'BEGIN{FS=OFS=": "}
        /^SAMPLES:/      { n=split($2,a,","); s=""; for(i=1;i<=n;i++) if (a[i] !~ drop) s = s (s==""?"":",") a[i]; print "SAMPLES: " s; next }
        /^SAMPLE_MAX:/   { print "# SAMPLE_MAX removed (no jet5 in the flavor set)"; next }
        /^SAMPLE_TURNON:/{ n=split($2,a,","); s=""; for(i=1;i<=n;i++) { split(a[i],b,":"); if (b[1] !~ drop) s = s (s==""?"":",") a[i] } print "SAMPLE_TURNON: " s; next }
        { print }' "${AUAU_CONFIG}" > "${FCD}/binning_AA.config" || die "flavor config"
    { cat "${FCD}/binning_AA.config"; echo "FLAVOR: 1"; } > "${FCD}/binning_QQ_AA.config"
    { cat "${FCD}/binning_AA.config"; echo "FLAVOR: 2"; } > "${FCD}/binning_QGGG_AA.config"
    { cat "${FCD}/binning_AA.config"; echo "FLAVOR: 3"; echo "FLAVOR_QQ_FRAC: 0.3845"; } > "${FCD}/binning_QQMIX38_AA.config"
    for f in "${CFGDIR}"/*; do [ -f "${f}" ] || continue; b="$(basename "${f}")"; case "${b}" in binning*_AA.config) ;; *) cp "${f}" "${FCD}/${b}" ;; esac; done
    [ "$(awk -F: '/^SAMPLES:/{print $2}' "${FCD}/binning_AA.config" | tr -d ' ' | tr ',' ' ')" = "${TAGGED}" ] || die "sample list of ${FCD}/binning_AA.config"
    touch "${FCD}/done"
}
flavor()
{
    local fr="${TB}/flavor/A1_scaled/perbin/one_update_perbin" v cfg ln f p2
    [ -e "${FSET}/${NOMINAL_SET}/split.done" ] && [ -e "${FCD}/done" ] || die "run FLAVORSPLIT first"
    [ -e "${fr}/logs/sys/flavor_cent${C}.done" ] && die "flavor class ${C} done already"
    export DIJET_CONFIG_PATH="${FCD}" AUAU_CONFIG="${FCD}/binning_AA.config" UNFOLD_SIM_BASE="${FSET}"
    if [ -e "${fr}/logs/sys/one_update_cent${C}.done" ]; then log "flavor nominal class ${C} exists, skipped"
    else
        log "flavor class ${C}: reduced-sample nominal in ${fr}"
        "${DIJET_ANA}/macros/analysis/run_one_update_v2.sh" "${C}" "${fr}" || die "run_one_update_v2 flavor class ${C}"
    fi
    grep -q "RESP_EVENT_WEIGHT: cent" "${fr}/logs/sys/nominal_cent${C}.log" || die "flavor final pass without the event weight"
    grep -q "^DESK_RESP_WEIGHT classsumet" "${fr}/logs/sys/nominal_cent${C}.log" || die "${fr}/logs/sys/nominal_cent${C}.log: response without the class x sum-E_T weight"
    cd "${fr}" || die "no ${fr}"
    for v in QQ QGGG QQMIX38
    do
        cfg="${FCD}/binning_${v}_AA.config"; ln="${v}"; [ "${v}" = QQMIX38 ] && ln=MIX38   # the response names the mix MIX<nn>
        [ -s "unfolding_hists/unfolding_hists_${sys}_${ln}.root" ] && { log "class ${C} ${v} exists, skipped"; continue; }
        for f in ${links}; do p2="$(link_tag "${f}")"; [ -e "${f}_${sys}_${p2}nominal.root" ] || die "missing ${f}_${sys}_${p2}nominal.root"; ln -sfn "$(basename "${f}")_${sys}_${p2}nominal.root" "${f}_${sys}_${p2}${ln}.root"; done
        ( root -l -q -b "${U}/createResponse_exclusive_AA.cxx(\"${cfg}\", 0, 10, 3, ${C}, 0, \"${FSET}/${NOMINAL_SET}/exclusive\")" \
              && root -l -q -b "${U}/unfoldData_noempty_AA.cxx(\"${cfg}\", 10, 3, ${C}, 0, \"${AUAU_DATA_FILE}\", false)" ) > "logs/sys/${v}_cent${C}.log" 2>&1 || die "${v} class ${C}"
        grep -q "prior target: ${n} Bayes iterations of the unweighted-prior result" "logs/sys/${v}_cent${C}.log" || die "${v} class ${C}: iteration ${n} not taken"
        [ -s "unfolding_hists/unfolding_hists_${sys}_${ln}.root" ] || die "no result ${v} class ${C}"
        log "class ${C} ${v} done"
    done
    touch "logs/sys/flavor_cent${C}.done"
}

[ -e "unfolding_hists/unfolding_hists_${sys}_${TASK}.root" ] && die "variation ${TASK} class ${C} exists already"
case "${TASK}" in
    posINSITU|negINSITU) RMAC=createResponse_exclusive_v2_AA.cxx; UMAC=unfoldData_noempty_v2_AA.cxx
           grep -q "^JES_INSITU_SIGN:" "${CFGDIR}/binning_${TASK}_AA.config" || die "binning_${TASK}_AA.config does not set JES_INSITU_SIGN"
           variation "${TASK}" "${TASK}" "${NOMINAL_SET}" -; grep -q "In-situ JES variation" "logs/sys/${TASK}_cent${C}.log" || die "${TASK}: in-situ variation not active" ;;
    PROJDIRECT) proj direct ;;
    PROJX3) proj 3 ;;
    INCLUSIVE) inclusive ;;
    FLAVORSPLIT) flavor_split ;;
    FLAVOR) flavor ;;
    posJES|negJES) variation "${TASK}" "${TASK}" "${NOMINAL_SET}" - ;;
    posJER) variation posJER posJER "${POSJER_SET}" - ;;
    negJER) variation negJER negJER "${NEGJER_SET}" - ;;
    COMBLVLUp|COMBLVLDown|COMBFIT2Up|COMBFIT2Dn|COMBFIT3Up|COMBFIT3Dn|COMBNR20|COMBNR04|COMBNSB|COMBFLAT3) variation "${TASK}" "${TASK}" "${NOMINAL_SET}" makeUnfoldingHists.C ;;
    QPRIOR) [ -s "unfolding_hists/unfolding_hists_${sys}_QPRIORTGT.root" ] || die "no QPRIORTGT target (results_a2w_20261216/make_qprior_v1.C)"   # desk 12-17
           grep -q "^PRIOR_MODE: 4" "${CFGDIR}/binning_qprior_AA.config" || die "binning_qprior_AA.config does not set PRIOR_MODE: 4"
           variation QPRIOR qprior "${NOMINAL_SET}" - ;;
    PRIORJEWD) [ -s "unfolding_hists/unfolding_hists_${sys}_JEWDTGT.root" ] || die "no JEWDTGT target (makeModelTruth_v2desk.C base data)"   # v2, 12-17
           grep -q "^PRIOR_MODE: 4" "${CFGDIR}/binning_priorjewd_AA.config" || die "binning_priorjewd_AA.config does not set PRIOR_MODE: 4"
           variation PRIORJEWD priorjewd "${NOMINAL_SET}" - ;;
    PRIOR) grep -q "^PRIOR: 1" "${CFGDIR}/binning_prior_AA.config" || die "binning_prior_AA.config does not set PRIOR: 1"
           variation PRIOR prior "${NOMINAL_SET}" -; grep -q "Prior fraction: 0.5" "logs/sys/PRIOR_cent${C}.log" || die "PRIOR: prior fraction not 0.5" ;;
    COMBPT2Up|COMBPT2Dn) variation "${TASK}" "${TASK}" "${NOMINAL_SET}" makeUnfoldingHists.C
           [ "${TASK}" = COMBPT2Up ] && s=1 || s=-1; grep -q "COMB_NC: sign ${s}," "logs/sys/${TASK}_datastage_cent${C}.log" || die "${TASK}: non-closure variation not active" ;;
    *) die "unknown task ${TASK}" ;;
esac
log "OK unfold_desk_v4 class ${C} ${TASK}"
exit 0
touch "logs/sys/systematics_cent${C}.done"
log "OK unfold class ${C}"
