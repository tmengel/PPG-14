#!/usr/bin/env bash
# var_comb_nc_ovl_run_v1.sh (2026-12-29): note figure var_comb_nc_cent<c>.pdf for recipe v13: unfolded x_J with the subtracted yield
# varied up / down by the closure of the combinatoric subtraction on PYTHIA embedded into minimum-bias data (runs OVLUP / OVLDN of
# condor/analysis/final_v2_ncorr_v4.job) against the nominal, with the nominal binning correction of the class
# (macros/analysis/crosschecks/w2_xchk_xj_v3.C, unchanged).
# Usage: var_comb_nc_ovl_run_v1.sh <outdir> <corr file: proj_correction_v13.root, steps/comb_nonclosure of make_final_results.sh> [store, default final_v2_20261221]
set -euo pipefail
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
OUT=${1:?Usage: var_comb_nc_ovl_run_v1.sh <outdir> [corr file] [store]}
CORR=${2:?Usage: var_comb_nc_ovl_run_v1.sh <outdir> <corr file> [store]}
B=${3:-/sphenix/tg/tg01/jets/tmengel/ppg14/final_v2_20261221}
export DIJET_SETUP_QUIET=1
set +u; source "${script_dir}/../../../setup.sh" < /dev/null > /dev/null 2>&1; set -u
export ROOT_INCLUDE_PATH=${OFFLINE_MAIN}/rootmacros:${DIJET_ANA}/src/dijetana:${ROOT_INCLUDE_PATH:-}
CFG=${DIJET_ANA}/configs/unfolding_final_v2/binning_AA.config
STAT=${B}/proj_correction_v3/stat_v1
A=${B}/views/all/unfolding_hists/unfolding_hists_AA_cent
mkdir -p "${OUT}"; OUT=$(cd "${OUT}" && pwd)
SCR=$(mktemp -d /tmp/var_comb_nc.XXXXXX); cp "${DIJET_ANA}/macros/analysis/crosschecks/w2_xchk_xj_v3.C" "${SCR}/"
cd "${B}/views/nominal"
for c in 0 1 2 3; do
  K="%${CORR}::h_corr_nominal_cent${c}"
  NOM="Nominal=${A}_${c}_r03_nominal.root@${STAT}/proj_correction_stat_c${c}.root::h_xj_after${K}"
  U=${B}/ncorr_v1/OVLUP/runs/nominal/unfolding_hists/unfolding_hists_AA_cent_${c}_r03_nominal.root
  D=${B}/ncorr_v1/OVLDN/runs/nominal/unfolding_hists/unfolding_hists_AA_cent_${c}_r03_nominal.root
  root -l -b -q "${SCR}/w2_xchk_xj_v3.C+(\"${CFG}\",\"${NOM};Non-closure up=${U}${K};Non-closure down=${D}${K}\",\"var_comb_nc\",\"${OUT}\",${c},\"\",1,0.7,1.3)" 2>&1 | grep "^XCHK\|^Wrote\|rror" | grep -v jer_smear || true
done
