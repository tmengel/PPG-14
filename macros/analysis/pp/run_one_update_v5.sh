#!/bin/bash
# run_one_update_v5.sh (2026-12-14; Tanner 12-14: the closure-deck comb fit method is the nominal): run_one_update_v4.sh (lead 24, STATPRIOR_SKIP)
# with the data-stage macro taken from DATASTAGE_MACRO (file name in macros/analysis/unfolding, default makeUnfoldingHists.C = v4 exactly),
# for makeUnfoldingHists_v3.C (FLOW_A2/A3_TREND_MAX_C<c> plateau keys; comb_trend_unfold_v11.sh). Below: the header of v4.
# run_one_update_v4.sh (lead 24, 2026-12-14): run_one_update_v3.sh with STATPRIOR_SKIP=1, which skips the prior-re-deriving toys
# (unfoldDataStatPrior_AA.C). Needed by the remedy / truth-floor study runs (comb_trend_unfold_v8.sh with FAKEOUT or FLOOR): that macro
# rebuilds the chain without the out-of-binning fake weights and the floor reassignment, so its reproduction check fails by design.
# Unset = v3 exactly. Below: the header of v3.
# run_one_update_v3.sh (lead 25, 2026-12-13): run_one_update_v2.sh with the response macro taken from RESPONSE_MACRO (file name in
# macros/analysis/unfolding, default createResponse_exclusive_v3_AA.cxx = v2 of this script exactly), for createResponse_exclusive_v4_AA.cxx
# (FAKE_TRUTH_MODE, PRIOR_PERBIN_NORM). With a response macro other than v3 the prior variation (run_variation.sh, v2 response) is skipped,
# so nothing in the run directory mixes two response macros. Below: the header of v2.
# run_one_update_v2.sh (lead 25, 2026-12-12): run_one_update.sh with the response macro createResponse_exclusive_v3_AA.cxx, whose
# RESP_EVENT_WEIGHT switch selects the event weighting (unset / sumet = v2 exactly; cent = centrality cut on the simulation and
# z-vertex x centrality weight instead of z-vertex x sum-ET). With RESP_EVENT_WEIGHT=cent the prior variation (run_variation.sh,
# which calls createResponse_exclusive_v2_AA.cxx) is skipped, so nothing in the run directory mixes the two weightings.
# Below: the header of run_one_update.sh.
# One prior update with the target chosen by the iteration scan (2026-12-04, user), one centrality class per call:
#   run_one_update.sh <class 0-3 | all> [run directory, default $UNFOLD_RUN_BASE/one_update]
# 1. data stage of the class; primer 1 (truth as generated), centrality / vertex / sum-ET reweighting, primer 2: the unfolding
#    without any prior reweighting, with its response and data toys.
# 2. Sigma curves of that unfolding against the number of Bayes iterations (prior/primer_iteration_sigma.C): the iteration with the
#    smallest sigma_conv = sigma_sim (+) sigma_data (+) sigma_bin-by-bin is the prior target -> priorscan/primer_iteration_cent<c>.txt.
#    PRIMER_ITERATIONS_FORCE=<n> skips the choice (the table is still written).
# 3. Final pass with PRIMER_ITERATIONS = that number: the truth pairs are reweighted toward the target (x_J shape per leading range,
#    createResponse_exclusive_v2_AA.cxx), response, unfolding, response and data toys, sigma curves of the result
#    (priorscan/final_iteration_cent<c>.txt), data toys that re-derive the prior per toy (unfoldDataStatPrior_AA.C, 200 toys,
#    3 final iterations in 0-30 %, 2 in 30-90 %), and the prior variation at half strength (the prior systematic of a one-update chain).
# PRIOR_BLEND_SPACE=perbin: the reweighting is one weight per truth (pT1, pT2) bin, unfolded / truth, instead of the x_J shape per
# leading range; default run directory one_update_perbin.
# The constrained fits of run_datastage.sh must exist ($COMB_DIR/dphi_constrained). 15 to 20 minutes per class, peak below 1 GB.
# Marker: <run directory>/logs/sys/one_update_cent<c>.done
[ -n "${DIJET_ANA:-}" ] || { echo "source setup.sh first"; exit 1; }
c="${1:?usage: run_one_update.sh <class 0-3 | all> [run directory]}"; [ "${PRIOR_BLEND_SPACE:-xj}" = "perbin" ] && def=one_update_perbin || { def=one_update; unset PRIOR_BLEND_SPACE; }; RUN="${2:-${UNFOLD_RUN_BASE}/${def}}"
if [ "$c" = "all" ]; then for k in 0 1 2 3; do "${BASH_SOURCE[0]}" $k "${RUN}" || exit 1; done; exit 0; fi
A="${DIJET_ANA}/macros/analysis/pp"; P="${DIJET_ANA}/macros/analysis/pp"; CFG="${AUAU_CONFIG}"; DATA="${AUAU_DATA_FILE}"; DIR="${UNFOLD_SIM_BASE}/${NOMINAL_SET}/exclusive"
"${A}/make_rundir.sh" "${RUN}" > /dev/null || exit 1; cd "${RUN}" || exit 1; mkdir -p logs/sys priorscan; rm -f logs/sys/one_update_cent$c.done
unset PRIOR_TARGET PRIOR_FIXED PRIMER_ITERATIONS
step() { echo "class $c: $1 $(date +%H:%M:%S)"; }
toys() { ( export TOY_SYSNAME=$1; root -l -q -b "${A}/unfoldDataUncertainties_noempty_AA.cxx(10, 3, $c, 0, \"${CFG}\", \"${DATA}\")" > logs/sys/toys_$1_cent$c.log 2>&1 && root -l -q -b "${A}/unfoldDataStat_noempty_AA.cxx(10, 3, $c, 0, \"${CFG}\", \"${DATA}\")" >> logs/sys/toys_$1_cent$c.log 2>&1 ) || { echo "FAILED toys $1 cent $c"; exit 1; }; }
RM="${RESPONSE_MACRO:-createResponse_exclusive_v3_AA.cxx}"; [ -s "${A}/${RM}" ] || { echo "missing ${A}/${RM}"; exit 1; }
pass() { root -l -q -b "${A}/${RM}(\"${CFG}\", 0, 10, 3, $c, $1, \"${DIR}\")" && { [ "$1" != "0" ] || root -l -q -b "${A}/validateReweighting_AA.C(3, $c, \"${CFG}\")"; } && root -l -q -b "${A}/unfoldData_noempty_AA.cxx(\"${CFG}\", 10, 3, $c, $1, \"${DATA}\", false)"; }
# 1. data stage and the unfolding without prior reweighting
DM="${DATASTAGE_MACRO:-makeUnfoldingHists.C}"; [ -s "${A}/${DM}" ] || { echo "missing ${A}/${DM}"; exit 1; }
( root -l -q -b "${A}/${DM}(3, $c, \"${CFG}\", \"${DATA}\")" > logs/sys/datastage_cent$c.log 2>&1 && root -l -q -b "${A}/getBackground.C(3, $c, \"${CFG}\", \"${DATA}\")" > logs/sys/background_cent$c.log 2>&1 ) || { echo "FAILED data cent $c"; exit 1; }
[ "$c" -lt 2 ] && grep -q "COMB_EXTERNAL: missing" logs/sys/datastage_cent$c.log && { echo "constrained-fit files missing: run run_datastage.sh first"; exit 1; }
( pass 1 && root -l -q -b "${A}/getCentralityReweighting.C(3, $c, \"${CFG}\")" && pass 2 ) > logs/sys/primer_cent$c.log 2>&1 || { echo "FAILED primer passes cent $c"; exit 1; }
toys PRIMER2_nominal; step "unweighted-prior unfolding and toys"
# 2. the iteration of the prior target
root -l -b -q "${P}/primer_iteration_sigma.C(\"${CFG}\", $c, \"PRIMER2_nominal\", \"priorscan/primer_iteration_cent$c.txt\")" > logs/sys/primer_iteration_cent$c.log 2>&1 || { echo "FAILED sigma curves cent $c"; exit 1; }
n=$(awk -v c=$c '$1=="CHOSEN" && $2==c {print $3}' priorscan/primer_iteration_cent$c.txt)
[ -n "${PRIMER_ITERATIONS_FORCE:-}" ] && { n="${PRIMER_ITERATIONS_FORCE}"; echo "FORCED $c $n" >> priorscan/primer_iteration_cent$c.txt; }
[ -n "$n" ] && [ "$n" -ge 1 ] && [ "$n" -le 10 ] || { echo "no iteration chosen for class $c"; exit 1; }
export PRIMER_ITERATIONS=$n; step "prior target: $n Bayes iterations of the unweighted-prior unfolding"
# 3. the one-update result
pass 0 > logs/sys/nominal_cent$c.log 2>&1 || { echo "FAILED final pass cent $c"; exit 1; }
grep -q "prior target: $n Bayes iterations of the unweighted-prior result" logs/sys/nominal_cent$c.log || { echo "final pass did not take iteration $n"; exit 1; }
toys nominal
root -l -b -q "${P}/primer_iteration_sigma.C(\"${CFG}\", $c, \"nominal\", \"priorscan/final_iteration_cent$c.txt\")" > logs/sys/final_iteration_cent$c.log 2>&1 || echo "FAILED final sigma curves cent $c"
if [ "${STATPRIOR_SKIP:-0}" = 1 ]; then step "prior-re-deriving toys skipped (STATPRIOR_SKIP=1)"; else ( [ "$c" -lt 2 ] && export STATPRIOR_FINAL_ITER=3; root -l -b -q "${A}/unfoldDataStatPrior_AA.C(\"${CFG}\", $c, 0, \"nominal\", 200, 4357)" > logs/sys/statprior_nominal_cent$c.log 2>&1 ) || { echo "FAILED prior-re-deriving toys cent $c"; exit 1; }; fi
step "one-update result and toys"
if [ "${RESP_EVENT_WEIGHT:-sumet}" = cent ]; then step "prior variation skipped (RESP_EVENT_WEIGHT=cent; run_variation.sh uses the v2 response)"
elif [ "${RM}" != createResponse_exclusive_v3_AA.cxx ]; then step "prior variation skipped (response macro ${RM}; run_variation.sh uses the v2 response)"
else "${A}/run_variation.sh" "${RUN}" $c prior > logs/sys/prior_cent$c.log 2>&1 || { echo "FAILED prior variation cent $c"; exit 1; }; fi
touch logs/sys/one_update_cent$c.done; step "finished"
