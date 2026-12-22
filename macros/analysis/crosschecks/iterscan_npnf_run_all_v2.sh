#!/usr/bin/env bash
# iterscan_npnf_run_all_v2.sh (PPG-14, 2026-12-21): iterscan_npnf_run_all.sh with the run directory and the configuration as
# arguments, for the chain "final_v2" (the v1 script is fixed to <run base>/A1_scaled/perbin/one_update_perbin and $AUAU_CONFIG).
# One run of prior_scheme_scan_v6.C per class and N gives the full grid <x_J>(N_p, N_f), 1-10 x 1-10, and the x_J distributions
# h_xj_np<p>_nf<f>; the toys (500, seed 20261212) are made for the row N_p = N only. N = 2 alone is enough for the figure
# figures/note_iterscan_grid_v1.C; N = 2, 3, 4 are the input of the note figures iterscan_npnf_cent<c>.pdf.
#   macros/analysis/crosschecks/iterscan_npnf_run_all_v2.sh <run dir> <config> <outdir> [n list, default "2 3 4"] [class list, default "0 1 2 3"]
#     <run dir>  directory with unfolding_hists/unfolding_hists_AA_cent_<c>_r03_nominal.root (final_v2: <store>/views/nominal); read only
#     <outdir>   writes <outdir>/np<n>/perbin/c<c>.{txt,root,log}; existing outputs are kept
# About 30 s per class and N; interactive. cwd = the run directory (read_binning relative paths).
set -o pipefail   # no -u: sphenix_setup.sh uses unset variables
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
U="Usage: iterscan_npnf_run_all_v2.sh <run dir> <config> <outdir> [n list] [class list]"
R=${1:?${U}}; CFG=${2:?${U}}; O=${3:?${U}}
NLIST=${4:-2 3 4}; CLIST=${5:-0 1 2 3}
export DIJET_SETUP_QUIET=1
source "${script_dir}/../../../setup.sh" < /dev/null > /dev/null 2>&1
[ -d "${R}/unfolding_hists" ] || { echo "ERROR: no run directory ${R}"; exit 1; }
[ -s "${CFG}" ] || { echo "ERROR: no configuration ${CFG}"; exit 1; }
R=$(cd "${R}" && pwd); CFG=$(readlink -f "${CFG}")
mkdir -p "${O}"; O=$(readlink -f "${O}")
S=$(mktemp -d "${TMPDIR:-/tmp}/iterscan_npnf.XXXXXX")
cp "${script_dir}/prior_scheme_scan_v6.C" "${S}/"
export ROOT_INCLUDE_PATH=${DIJET_ANA}/macros/analysis/pp:${DIJET_ANA}/macros/analysis/unfolding:${ROOT_INCLUDE_PATH:-}
cd "${R}"
rc_all=0
for n in ${NLIST}; do for c in ${CLIST}; do
  [ -f ${O}/np${n}/perbin/c${c}.txt ] && continue
  mkdir -p ${O}/np${n}/perbin
  root -l -b -q "${S}/prior_scheme_scan_v6.C+(\"${CFG}\",${c},\"perbin\",\"${O}/np${n}/perbin/c${c}\",500,${n},${n},\"${R}/unfolding_hists/unfolding_hists_AA_cent_${c}_r03_nominal.root\",10,20261212,8,10,2.0,0)" > ${O}/np${n}/perbin/c${c}.log 2>&1
  rc=$?; echo "np${n} c${c} rc=${rc}"; [ ${rc} -eq 0 ] || rc_all=1
done; done
exit ${rc_all}
