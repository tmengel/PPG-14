#!/usr/bin/env bash
# Nominal unfolding of one centrality class in one run directory.
#   run_one_update.sh <class 0-3 | all> [run directory, default ${UNFOLD_RUN_BASE}/A1_scaled/perbin/one_update_perbin]
# after "source setup.sh". Inputs come from configs/paths/analysis.env (data file, response set, efficiency,
# configuration); the number of Bayes iterations of the prior target is the config key PRIOR_TARGET_ITERATIONS
# (2, the nominal of all four classes).
#
# Steps (the macros read and write relative to the run directory):
#   1. data stage: combinatoric subtraction and efficiency correction (makeUnfoldingHists.C), background (getBackground.C)
#   2. unfolding with the unweighted prior: response pass 1, centrality reweighting, response pass 2 (tag PRIMER2_nominal),
#      with its toys
#   3. statistical error per iteration of that unfolding (primer_iteration_sigma.C), written to
#      priorscan/primer_iteration_cent<c>.txt; the iteration number used is added as a line "FORCED <c> <n>"
#   4. final pass: the prior is the unweighted-prior result after n iterations, per (pT1, pT2) bin (tag nominal), its
#      toys, and the toys that re-derive the prior per toy (unfoldDataStatPrior_AA.C)
# Logs in <run directory>/logs/sys; marker logs/sys/one_update_cent<c>.done.
set -o pipefail
[ -n "${DIJET_ANA:-}" ] || { echo "ERROR: source setup.sh first"; exit 1; }
c="${1:?Usage: run_one_update.sh <class 0-3 | all> [run directory]}"
RUN="${2:-${UNFOLD_RUN_BASE}/A1_scaled/perbin/one_update_perbin}"
if [ "${c}" = all ]
then
    for k in 0 1 2 3; do "${BASH_SOURCE[0]}" "${k}" "${RUN}" || exit 1; done
    exit 0
fi
[[ "${c}" =~ ^[0-3]$ ]] || { echo "ERROR: class 0-3 or all"; exit 1; }

A="${DIJET_ANA}/macros/analysis/unfolding"
P="${DIJET_ANA}/macros/analysis/prior"
CFG="${AUAU_CONFIG}"
DATA="${AUAU_DATA_FILE}"
SIM="${UNFOLD_SIM_BASE}/${NOMINAL_SET}/exclusive"
# Bayes iterations of the prior target: config key PRIOR_TARGET_ITERATIONS (default 2, as read_binning.h)
n="$(awk -F: '/^PRIOR_TARGET_ITERATIONS:/{gsub(/[ \t]/,"",$2); print $2}' "${CFG}")"; n="${n:-2}"
[[ "${n}" =~ ^([1-9]|10)$ ]] || { echo "ERROR: PRIOR_TARGET_ITERATIONS=${n}: 1-10"; exit 1; }

"${A}/make_rundir.sh" "${RUN}" > /dev/null || exit 1
cd "${RUN}" || exit 1
mkdir -p logs/sys priorscan
rm -f "logs/sys/one_update_cent${c}.done"

step() { echo "class ${c}: $1 $(date +%H:%M:%S)"; }
fail() { echo "FAILED $1 cent ${c}"; exit 1; }

# response pass <p> (0 final, 1 and 2 unweighted prior) and the unfolding with it
pass()
{
    root -l -q -b "${A}/createResponse_exclusive_AA.cxx(\"${CFG}\", 0, 10, 3, ${c}, $1, \"${SIM}\")" || return 1
    if [ "$1" = 0 ]; then root -l -q -b "${A}/validateReweighting_AA.C(3, ${c}, \"${CFG}\")" || return 1; fi
    root -l -q -b "${A}/unfoldData_noempty_AA.cxx(\"${CFG}\", 10, 3, ${c}, $1, \"${DATA}\", false)"
}

# toys of the result with tag <tag>: response and data fluctuations
toys()
{
    ( root -l -q -b "${A}/unfoldDataUncertainties_noempty_AA.cxx(10, 3, ${c}, 0, \"${CFG}\", \"${DATA}\", \"$1\")" > "logs/sys/toys_$1_cent${c}.log" 2>&1 \
          && root -l -q -b "${A}/unfoldDataStat_noempty_AA.cxx(10, 3, ${c}, 0, \"${CFG}\", \"${DATA}\", \"$1\")" >> "logs/sys/toys_$1_cent${c}.log" 2>&1 ) || fail "toys $1"
}

# 1. data stage
( root -l -q -b "${A}/makeUnfoldingHists.C(3, ${c}, \"${CFG}\", \"${DATA}\")" > "logs/sys/datastage_cent${c}.log" 2>&1 \
      && root -l -q -b "${A}/getBackground_v2.C(3, ${c}, \"${CFG}\", \"${DATA}\")" > "logs/sys/background_cent${c}.log" 2>&1 ) || fail "data stage"

# 2. unweighted prior
( pass 1 && root -l -q -b "${A}/getCentralityReweighting.C(3, ${c}, \"${CFG}\")" && pass 2 ) > "logs/sys/primer_cent${c}.log" 2>&1 || fail "unweighted-prior passes"
toys PRIMER2_nominal
step "unweighted-prior unfolding and toys"

# 3. statistical error per iteration; the iteration number of the prior target
root -l -b -q "${P}/primer_iteration_sigma.C(\"${CFG}\", ${c}, \"PRIMER2_nominal\", \"priorscan/primer_iteration_cent${c}.txt\")" > "logs/sys/primer_iteration_cent${c}.log" 2>&1 || fail "sigma curves"
echo "FORCED ${c} ${n}" >> "priorscan/primer_iteration_cent${c}.txt"
step "prior target: ${n} Bayes iterations of the unweighted-prior unfolding"

# 4. final pass
pass 0 > "logs/sys/nominal_cent${c}.log" 2>&1 || fail "final pass"
grep -q "prior target: ${n} Bayes iterations of the unweighted-prior result" "logs/sys/nominal_cent${c}.log" || fail "final pass (iteration ${n} not taken)"
toys nominal
root -l -b -q "${P}/primer_iteration_sigma.C(\"${CFG}\", ${c}, \"nominal\", \"priorscan/final_iteration_cent${c}.txt\")" > "logs/sys/final_iteration_cent${c}.log" 2>&1 || echo "FAILED final sigma curves cent ${c}"
root -l -b -q "${A}/unfoldDataStatPrior_AA.C(\"${CFG}\", ${c}, 0, \"nominal\", 200, 4357)" > "logs/sys/statprior_nominal_cent${c}.log" 2>&1 || fail "prior-re-deriving toys"

touch "logs/sys/one_update_cent${c}.done"
step "finished"
