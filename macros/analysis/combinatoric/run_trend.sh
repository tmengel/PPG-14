#!/usr/bin/env bash
# Smooth trends of the combinatoric harmonics against the sub-leading pT (derivation of the FLOW_A3_TREND_C<c> and
# FLOW_A2_TREND_C<c> keys of the configs). Reads the data input tree $AUAU_DATA_FILE; about 2 minutes.
#   run_trend.sh [output directory, default $COMB_DIR/trend]
# 1. v33: a3_trend_allpt1.C, |delta eta| > 0.8 pairs of the leading jet with every other jet, all leading bins added:
#      0-10 and 10-30 %: leading > 25 GeV, bins with >= 300 pairs  -> <out>/a3_allpt1/
#      30-50 %:          leading > 17.4 GeV, bins with >= 100 pairs -> <out>/a3_allpt1_l5/   (50-90 % has no bin with 100 pairs: it uses the 30-50 % trend)
#    The "CONFIG class <c>" lines of a3_trend_allpt1.txt are the values of FLOW_A3_TREND_C<c> and FLOW_A3_TREND_COV_C<c>.
# 2. v22: v22_trend.C on the same histograms with v33 fixed to its trend (read from the config) -> <out>/v22_trend/v22_trend.txt;
#    its "TREND class <c>" lines are FLOW_A2_TREND_C<c> (p0:p1) and FLOW_A2_TREND_COV_C<c> (COV).
# The shipped configs already hold these values. After a change of the data input, rerun this, copy the new values into
# configs/unfolding/binning*_AA.config (every file), run configs/unfolding/make_variations.sh, and rerun condor/analysis/unfold.job.
[ -n "${DIJET_ANA:-}" ] || { echo "source setup.sh first"; exit 1; }
O="${1:-${COMB_DIR}/trend}"; M="${DIJET_ANA}/macros/analysis/combinatoric"; mkdir -p "${O}/a3_allpt1" "${O}/a3_allpt1_l5" "${O}/v22_trend"
root -l -b -q "${M}/a3_trend_allpt1.C(\"${O}/a3_allpt1\", 7, 300)" > "${O}/a3_allpt1/log.txt" 2>&1 || { echo "FAILED v33 trend (leading > 25 GeV)"; exit 1; }
root -l -b -q "${M}/a3_trend_allpt1.C(\"${O}/a3_allpt1_l5\", 5, 100)" > "${O}/a3_allpt1_l5/log.txt" 2>&1 || { echo "FAILED v33 trend (leading > 17.4 GeV)"; exit 1; }
root -l -b -q "${M}/v22_trend.C(\"${O}/v22_trend\", \"${O}\", \"${AUAU_CONFIG}\")" > "${O}/v22_trend/log.txt" 2>&1 || { echo "FAILED v22 trend"; exit 1; }
echo "v33 (configs: classes 0, 1 from a3_allpt1; classes 2, 3 from class 2 of a3_allpt1_l5):"; grep "CONFIG class [01]" "${O}/a3_allpt1/a3_trend_allpt1.txt"; grep "CONFIG class 2" "${O}/a3_allpt1_l5/a3_trend_allpt1.txt"
echo "v22 (classes 2 and 3 share the class-2 trend):"; grep "TREND class" "${O}/v22_trend/v22_trend.txt"
echo "config now:"; grep "^FLOW_A[23]_TREND" "${AUAU_CONFIG}"
