#!/usr/bin/env bash
# mirror_final_chain_v1.sh (2026-12-21): unfolding of the data with the MIRRORED (all-jet) response of the final recipe A2W_AAJES_IS, the
# cross check "Mirrored response" of the note; the passes of the final_v2 nominal (final_v2_chain_v1.sh). Remake of the 12-16 desk run
# MIRROR_A2WN (routeA_job_v2.sh profile MIRROR_A2WN, recipe A2wv11). Two modes:
#   mirror_final_chain_v1.sh prepare      once, interactively, after the 8 jobs of mirror_final_v1.job and before submitting the class jobs:
#                                         checks the 13 pair trees and nevents.txt, writes the r table, the unit efficiency file and the run
#                                         directory (make_rundir.sh with the unit file)
#   mirror_final_chain_v1.sh <class 0-3>  one class: data stage, passes 1, 2, 0; "0+1+2+3" runs the classes one after the other (the job)
# Against final_v2_chain_v1.sh (nominal), the ONLY differences:
#   - response trees: ${MIRROR_STORE}/response_sets/nom_emf_rhonf/exclusive (mirror_final_v1.sh) instead of the stored final trees
#   - DESK_ALLJET_RFILE = <run>/rsim.txt: createResponse_exclusive_AA.cxx weights the sideband rows by -r(class, reco pT2 bin)
#   - sub-leading efficiency = 1 in the data stage and the unfolding (<run>/unfolding_hists/probability_hists_AA_r03.root from
#     make_unit_efficiency_v1.C): in the mirrored construction the inefficiency is in the response
# Same as the nominal: data file, data-stage config configs/unfolding_final_v2/binning_AA.config (trend constants, EFF_PER_PAIR: 1,
# 2 / 2 / 2 / 2 iterations, per-bin prior, RESP_EVENT_WEIGHT cent), event weights DESK_RESP_WEIGHT=classsumet with SUMET_SIGNAL_FILE,
# centrality / vertex / sum-E_T reweighting after pass 1, one prior update in pass 0.
# r table (MIRROR_RTAB, default cls), from make_rsim_v1.C on the |deta| > 0.8 histograms (h_etain) of MIRROR_RSIM_SRC:
#   cls   per class, the mean of the fit r over reco pT2 bins j = 1-4, used for every j (the 12-16 choice, rsim_cls.txt)
#   fit   per class and reco pT2 bin, the fit r as it comes
#   flat  r = 4/18 (v2 = v3 = 0)
#   file:<path>  a table "class j r" given by hand
# MIRROR_RSIM_SRC default: the desk's A2wv16 kappasim output (even and odd halves; matcher sim_match_calib_v13desk = sim_match_calib_v2.C;
# 12-16 used A1v9, the A1 recipe). PPG-14 condor/sim/kappasim_A2wv16.{sh,job} remakes it.
# Output (tg01): ${MIRROR_STORE}/runs/${MIRROR_RUN}/ (default .../final_v2_20261221/mirror_v1/runs/MIRROR) and the link view
# ${MIRROR_STORE}/views/${MIRROR_RUN}/ (files under the tag "nominal", as final_v2_chain_v1.sh). A class whose result exists is skipped.
set -euo pipefail
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
MODE=${1:?Usage: mirror_final_chain_v1.sh <prepare | class 0-3 | classes joined by +, e.g. 0+1+2+3>}
log() { echo "$(date '+%Y-%m-%d %H:%M:%S') mirror_final_chain ${MODE}: $*"; }
die() { echo "ERROR: $*"; exit 1; }
# several classes in one job, one after the other (one class takes about 4 min)
if [[ "${MODE}" == *+* ]]
then
    for c in ${MODE//+/ }; do bash "${BASH_SOURCE[0]}" "${c}" || die "class ${c}"; done
    exit 0
fi

export DIJET_ANA="$(cd "${script_dir}/../.." && pwd)"
export DIJET_SETUP_QUIET=1
set +u; source "${DIJET_ANA}/setup.sh" > /dev/null || die "setup.sh failed"; set -u
unset DESK_PPG22_WEIGHT_FILE DESK_SUMET_WMAX DESK_ALLJET_RFILE CENT_SIGNAL_FILE COMB_KAPPA_C0 COMB_KAPPA_C1 COMB_KAPPA_C2 COMB_KAPPA_C3 BUNCH_SEL DESK_EMF_WEIGHT_FILE

S=/sphenix/tg/tg01/jets/tmengel/ppg14
DATA=${S}/desk03_aaJES_20261217/data_v2/unfold_input_rhonf_emf_div.root
EFF_SRC=${S}/desk03_aaJES_20261217/data_v2/efficiency/probability_hists_AA_r03_rhonf_emf_div_notube.root
MIRROR_STORE=${MIRROR_STORE:-${S}/final_v2_20261221/mirror_v1}
MIRROR_RUN=${MIRROR_RUN:-MIRROR}
MIRROR_RTAB=${MIRROR_RTAB:-cls}
MIRROR_RSIM_SRC=${MIRROR_RSIM_SRC:?set MIRROR_RSIM_SRC to the mirrored-response fills (kappasim A2wv16 output; not in the stores)}
CFGDIR=${DIJET_ANA}/configs/unfolding_final_v2
CFG=${CFGDIR}/binning_AA.config
SB=${MIRROR_STORE}/response_sets
export NOMINAL_SET=nom_emf_rhonf
SIM=${SB}/${NOMINAL_SET}/exclusive
RUN=${MIRROR_STORE}/runs/${MIRROR_RUN}
SAMPLES="jet5 jet10 jet10e jet10n jet10m jet15e jet15n jet20 jet20e jet30 jet30e jet40e jet50e"
export DESK_RESP_WEIGHT=classsumet SUMET_SIGNAL_HIST='h_sumeTue_signal_c%d'
export SUMET_SIGNAL_FILE=${DIJET_ANA}/output/calibrations/response_weights/data_targets_signal_v1.root
for f in "${DATA}" "${EFF_SRC}" "${SUMET_SIGNAL_FILE}" "${UNFOLD_JER_FILE}" "${CFG}"; do [ -s "${f}" ] || die "missing ${f}"; done
grep -q "^EFF_PER_PAIR: 1" "${CFG}" || die "${CFG} is not the final_v2 nominal"
for s in ${SAMPLES}; do [ -s "${SIM}/${s}_scaled.root" ] && grep -q "^${s} " "${SB}/${NOMINAL_SET}/nevents.txt" || die "missing pair tree or event count of ${s} in ${SB}/${NOMINAL_SET} (mirror_final_v1.job)"; done

W=${_CONDOR_SCRATCH_DIR:-$(mktemp -d /tmp/mirror_final_chain_${MODE}.XXXXXX)}
A=${W}/macros
mkdir -p "${A}"
cp "${DIJET_ANA}"/macros/analysis/unfolding/*.{C,cxx,h} "${A}/" 2> /dev/null || true
[ -s "${A}/makeUnfoldingHists_v3.C" ] && [ -s "${A}/make_rsim_v1.C" ] && [ -s "${A}/make_unit_efficiency_v1.C" ] || die "macros not staged"
export ROOT_INCLUDE_PATH="${A}:${DIJET_ANA}/macros/analysis/unfolding:${OFFLINE_MAIN}/rootmacros:${OFFLINE_MAIN}/include:${ROOT_INCLUDE_PATH:-}"

if [ "${MODE}" = prepare ]
then
    [ -e "${RUN}/rsim.txt" ] && die "${RUN}/rsim.txt exists: a prepared run directory is not changed (new MIRROR_RUN for another r table)"
    mkdir -p "${RUN}/inputs"
    # r table
    case "${MIRROR_RTAB}" in
        cls|fit|flat)
            mkdir -p "${W}/rsim_src"
            for h in even odd; do for f in "${MIRROR_RSIM_SRC}/${h}"/*.root; do ln -s "${f}" "${W}/rsim_src/${h}_$(basename "${f}")"; done; done
            n=$(ls "${W}/rsim_src" | wc -l); [ "${n}" -ge 13 ] || die "only ${n} h_etain files in ${MIRROR_RSIM_SRC}/{even,odd}"
            ( cd "${W}" && root -l -b -q "${A}/make_rsim_v1.C+(\"${W}/rsim_src\",\"${RUN}/inputs/rsim\")" ) > "${RUN}/inputs/make_rsim.log" 2>&1 || die "make_rsim_v1"
            [ -s "${RUN}/inputs/rsim_fit.txt" ] && [ -s "${RUN}/inputs/rsim_flat.txt" ] || die "make_rsim_v1 wrote no table"
            ls -l "${MIRROR_RSIM_SRC}"/{even,odd}/*.root > "${RUN}/inputs/rsim_src.txt"
            case "${MIRROR_RTAB}" in
                fit) cp "${RUN}/inputs/rsim_fit.txt" "${RUN}/rsim.txt" ;;
                flat) cp "${RUN}/inputs/rsim_flat.txt" "${RUN}/rsim.txt" ;;
                cls) awk -v src="${RUN}/inputs/rsim_fit.txt" 'BEGIN { print "# r per class: mean of the simulation fit r over reco pT2 bins j = 1-4 (" src "), used for every j" }
                         !/^#/ && $2 >= 1 && $2 <= 4 { s[$1] += $3; n[$1]++ }
                         END { for( c = 0; c < 4; ++c ) { if( !n[c] ) exit 1; for( j = 0; j < 15; ++j ) printf "%d %d %.5f\n", c, j, s[c] / n[c] } }' \
                         "${RUN}/inputs/rsim_fit.txt" > "${RUN}/rsim.txt" || die "cls table" ;;
            esac ;;
        file:*) f=${MIRROR_RTAB#file:}; [ -s "${f}" ] || die "no r table ${f}"; cp "${f}" "${RUN}/rsim.txt" ;;
        *) die "MIRROR_RTAB cls | fit | flat | file:<path>" ;;
    esac
    [ "$(grep -vc '^#' "${RUN}/rsim.txt")" -eq 60 ] || die "${RUN}/rsim.txt does not have 4 x 15 entries"
    echo "MIRROR_RTAB=${MIRROR_RTAB} MIRROR_RSIM_SRC=${MIRROR_RSIM_SRC} $(date '+%F %T')" > "${RUN}/inputs/rtab_mode.txt"
    # unit efficiency file, then the run directory with it
    root -l -b -q "${A}/make_unit_efficiency_v1.C+(\"${EFF_SRC}\",\"${RUN}/inputs/probability_hists_AA_r03_unit.root\")" > "${RUN}/inputs/make_unit_efficiency.log" 2>&1 || { cat "${RUN}/inputs/make_unit_efficiency.log"; die "unit efficiency"; }
    bash "${DIJET_ANA}/macros/analysis/unfolding/make_rundir.sh" "${RUN}" "${RUN}/inputs/probability_hists_AA_r03_unit.root" || die "make_rundir.sh"
    cmp -s "${RUN}/inputs/probability_hists_AA_r03_unit.root" "${RUN}/unfolding_hists/probability_hists_AA_r03.root" || die "${RUN}: efficiency file is not the unit file"
    log "prepared ${RUN} (r table ${MIRROR_RTAB}); r at reco pT2 bin 1 and the fit r of bins 1-4:"
    grep -v '^#' "${RUN}/rsim.txt" | awk '$2 == 1'
    [ -s "${RUN}/inputs/rsim_fit.txt" ] && awk '!/^#/ && $2 >= 1 && $2 <= 4' "${RUN}/inputs/rsim_fit.txt"
    [ -n "${_CONDOR_SCRATCH_DIR:-}" ] || rm -rf "${W}"
    exit 0
fi

C=${MODE}
[[ "${C}" =~ ^[0-3]$ ]] || die "class 0-3 or prepare"
[ -s "${RUN}/rsim.txt" ] && [ -s "${RUN}/unfolding_hists/probability_hists_AA_r03.root" ] || die "${RUN} not prepared (mirror_final_chain_v1.sh prepare)"
cmp -s "${RUN}/inputs/probability_hists_AA_r03_unit.root" "${RUN}/unfolding_hists/probability_hists_AA_r03.root" || die "${RUN}: efficiency file is not the unit file"
export DESK_ALLJET_RFILE=${RUN}/rsim.txt
export UNFOLD_EFF_FILE=${RUN}/inputs/probability_hists_AA_r03_unit.root
export DIJET_CONFIG_PATH="${CFGDIR}" AUAU_CONFIG="${CFG}" UNFOLD_SIM_BASE="${SB}"
sys="AA_cent_${C}_r03"; tag=nominal
log "start on $(hostname), scratch ${W}, run ${RUN}, r table $(cat "${RUN}/inputs/rtab_mode.txt" 2> /dev/null || echo "${DESK_ALLJET_RFILE}")"
out=${RUN}/unfolding_hists/unfolding_hists_${sys}_${tag}.root
if [ -s "${out}" ] && [ -e "${RUN}/logs/chain/cent${C}.done" ]; then log "done already, skipped"
else
    cd "${RUN}"; mkdir -p logs/chain; L=logs/chain
    log "data stage (config ${CFG}, unit efficiency)"
    root -l -q -b "${A}/makeUnfoldingHists_v3.C(3, ${C}, \"${CFG}\", \"${DATA}\")" > "${L}/datastage_cent${C}.log" 2>&1 || die "data stage"
    root -l -q -b "${A}/getBackground_v2.C(3, ${C}, \"${CFG}\", \"${DATA}\")" > "${L}/background_cent${C}.log" 2>&1 || die "background"
    grep -q "^trend plateau:" "${L}/datastage_cent${C}.log" || die "data stage without the trend plateau"
    grep -q "^EFF_PER_PAIR: 1" "${L}/datastage_cent${C}.log" || die "data stage without the per-pair efficiency"
    [ -e "unfolding_hists/unfolding_hists_preload_${sys}_nominal.root" ] || die "no preload file"
    log "passes 1, 2, 0 (simulation ${SIM}, mirrored)"
    for p in 1 2 0
    do
        {
            root -l -q -b "${A}/createResponse_exclusive_AA.cxx(\"${CFG}\", 0, 10, 3, ${C}, ${p}, \"${SIM}\")" || die "response pass ${p}"
            if [ "${p}" = 0 ]; then root -l -q -b "${A}/validateReweighting_AA.C(3, ${C}, \"${CFG}\")" || die "validateReweighting"; fi
            root -l -q -b "${A}/unfoldData_noempty_AA.cxx(\"${CFG}\", 10, 3, ${C}, ${p}, \"${DATA}\", false)" || die "unfolding pass ${p}"
            if [ "${p}" = 1 ]; then root -l -q -b "${A}/getCentralityReweighting.C(3, ${C}, \"${CFG}\")" || die "centrality reweighting"; fi
        } > "${L}/pass${p}_cent${C}.log" 2>&1
        grep -q "^DESK_ALLJET: mirrored response, r table ${DESK_ALLJET_RFILE} (60 entries)" "${L}/pass${p}_cent${C}.log" || die "pass ${p}: response not mirrored"
        if [ "${p}" = 1 ]; then for r in centrality/centrality vertex/vertex sumeT/sumeT; do [ -s "${r}_reweight_${sys}_${tag}.root" ] || die "no ${r} reweighting"; done; fi
        log "pass ${p} done"
    done
    grep -q "^DESK_RESP_WEIGHT classsumet" "${L}/pass0_cent${C}.log" || die "response without the class x sum-E_T weight"
    grep -q "RESP_EVENT_WEIGHT: cent" "${L}/pass0_cent${C}.log" || die "response without the centrality weight"
    grep -q "Prior blend space: perbin" "${L}/pass0_cent${C}.log" || die "not the per-bin prior"
    grep -q "prior target: 2 Bayes iterations of the unweighted-prior result" "${L}/pass0_cent${C}.log" || die "final pass did not take iteration 2"
    for q in "" PRIMER1_ PRIMER2_; do [ -s "${RUN}/unfolding_hists/unfolding_hists_${sys}_${q}${tag}.root" ] || die "no result ${q}${tag}"; done
    touch "${L}/cent${C}.done"
fi

# link view, as final_v2_chain_v1.sh
VW=${MIRROR_STORE}/views/${MIRROR_RUN}
mkdir -p "${VW}"/{unfolding_hists,response_matrices,centrality,vertex,sumeT,jer}
for f in unfolding_hists/unfolding_hists response_matrices/response_matrix centrality/centrality_reweight vertex/vertex_reweight sumeT/sumeT_reweight
do
    for q in "" PRIMER1_ PRIMER2_
    do
        [ -e "${RUN}/${f}_${sys}_${q}${tag}.root" ] && ln -sfn "${RUN}/${f}_${sys}_${q}${tag}.root" "${VW}/${f}_${sys}_${q}nominal.root"
    done
done
for f in "unfolding_hists/unfolding_hists_preload_${sys}_nominal.root" "unfolding_hists/background_hists_${sys}.root" unfolding_hists/probability_hists_AA_r03.root jer/jer_smear_functions.root
do
    [ -e "${RUN}/${f}" ] && ln -sfn "${RUN}/${f}" "${VW}/${f}"
done
[ -e "${VW}/unfolding_hists/unfolding_hists_${sys}_nominal.root" ] || die "view incomplete"
[ -n "${_CONDOR_SCRATCH_DIR:-}" ] || rm -rf "${W}"
log "done, ${out}"
