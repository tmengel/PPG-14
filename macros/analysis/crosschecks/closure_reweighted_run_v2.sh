#!/usr/bin/env bash
# closure_reweighted_run_v2.sh (PPG-14, 2026-12-22): closure_reweighted_run_v1.sh with prior_scheme_scan_v7.C (CPSEUDO lines: chi2 of each
# generator's pseudo-data against the data). v1 text: closure of the unfolding chain on a truth that is not the simulation's
# (J. Nagle's final review, check 2). prior_scheme_scan_v7.C with the generator test on (do_gen = 1) and no toys: the simulated truth
# is reweighted (generators xjdata = measured x_J shape, perbindata = per-bin (pT1, pT2) weights of the data primer, quenched, tilts),
# folded with the response of the run (fakes included, data integral, no fluctuations) and unfolded as in the analysis (per-bin prior,
# one update, N_p = N_f = 2; iterations 1-10 of the final pass are stored too). A deviation from the input is a bias of the method.
#   closure_reweighted_run_v2.sh <run dir> <config> <outdir> [class list]
#     <run dir>  directory with unfolding_hists/unfolding_hists_AA_cent_<c>_r03_nominal.root (final_v2: <store>/views/nominal); read only
#     <outdir>   writes <outdir>/c<c>.{txt,root,log}; existing outputs are kept
# About 1 minute per class; interactive. cwd = the run directory (read_binning relative paths).
# Figure: figures/note_closure_reweighted_v1.C.
set -o pipefail   # no -u: sphenix_setup.sh uses unset variables
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
U="Usage: closure_reweighted_run_v2.sh <run dir> <config> <outdir> [class list]"
R=${1:?${U}}; CFG=${2:?${U}}; O=${3:?${U}}
CLIST=${4:-0 1 2 3}
export DIJET_SETUP_QUIET=1
source "${script_dir}/../../../setup.sh" < /dev/null > /dev/null 2>&1
[ -d "${R}/unfolding_hists" ] || { echo "ERROR: no run directory ${R}"; exit 1; }
[ -s "${CFG}" ] || { echo "ERROR: no configuration ${CFG}"; exit 1; }
R=$(cd "${R}" && pwd); CFG=$(readlink -f "${CFG}")
mkdir -p "${O}"; O=$(readlink -f "${O}")
S=$(mktemp -d "${TMPDIR:-/tmp}/closure_reweighted.XXXXXX")
cp "${script_dir}/prior_scheme_scan_v7.C" "${S}/"
export ROOT_INCLUDE_PATH=${DIJET_ANA}/macros/analysis/pp:${DIJET_ANA}/macros/analysis/unfolding:${ROOT_INCLUDE_PATH:-}
cd "${R}"
rc_all=0
for c in ${CLIST}; do
  [ -f ${O}/c${c}.txt ] && continue
  root -l -b -q "${S}/prior_scheme_scan_v7.C+(\"${CFG}\",${c},\"perbin\",\"${O}/c${c}\",0,2,2,\"${R}/unfolding_hists/unfolding_hists_AA_cent_${c}_r03_nominal.root\",10,20261212,8,10,2.0,1)" > ${O}/c${c}.log 2>&1
  rc=$?; echo "c${c} rc=${rc}"; [ ${rc} -eq 0 ] || rc_all=1
done
exit ${rc_all}
