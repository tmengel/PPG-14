#!/usr/bin/env bash
# iterscan_npnf_run_all.sh (PPG-14, 2026-12-17): the iteration scan N_p = N_f = 2, 3, 4 of the nominal (prior_scheme_scan_v6.C, per-bin
# prior, 500 toys, seed 20261212), input of the note figures iterscan_npnf_cent<c>.pdf (plotting/make_note_figures_aajes.sh iterscan, which
# reads <outdir> as ITERSCAN_DIR). Port of ${N}/w3_notefigs_20261217/iterscan_npnf/run_all.sh (worker 3, 12-17); only the paths changed: the
# run base and the output directory are arguments. Existing outputs are kept (a class is skipped when its c<c>.txt exists).
#   macros/analysis/crosschecks/iterscan_npnf_run_all.sh <run base> <outdir> [n list, default "2 3 4"] [class list, default "0 1 2 3"]
#     <run base>  name below output/unfolding, or an absolute path (the stored run ${N}/a2w_aajes_is_20261217/runs/aajes_is_20261217); read only
#     <outdir>    writes <outdir>/np<n>/perbin/c<c>.{txt,root,log}
# About 30 s per class and N (12 runs, 6 min); interactive. cwd = the nominal run directory (read_binning relative paths).
set -o pipefail   # no -u: sphenix_setup.sh uses unset variables
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
RB=${1:?Usage: iterscan_npnf_run_all.sh <run base> <outdir> [n list] [class list]}
O=${2:?Usage: iterscan_npnf_run_all.sh <run base> <outdir> [n list] [class list]}
NLIST=${3:-2 3 4}; CLIST=${4:-0 1 2 3}
export DIJET_SETUP_QUIET=1
source "${script_dir}/../../../setup.sh" < /dev/null > /dev/null 2>&1
case ${RB} in /*) B=${RB} ;; *) B=${DIJET_ANA}/output/unfolding/${RB} ;; esac
R=${B}/A1_scaled/perbin/one_update_perbin
CFG=${AUAU_CONFIG}
[ -d "${R}/unfolding_hists" ] || { echo "ERROR: no run directory ${R}"; exit 1; }
mkdir -p "${O}"; O=$(readlink -f "${O}")
S=$(mktemp -d "${TMPDIR:-/tmp}/iterscan_npnf.XXXXXX")
cp "${script_dir}/prior_scheme_scan_v6.C" "${S}/"
export ROOT_INCLUDE_PATH=${DIJET_ANA}/macros/analysis/pp:${DIJET_ANA}/macros/analysis/unfolding:${ROOT_INCLUDE_PATH:-}
cd "${R}"
for n in ${NLIST}; do for c in ${CLIST}; do
  [ -f ${O}/np${n}/perbin/c${c}.txt ] && continue
  mkdir -p ${O}/np${n}/perbin
  root -l -b -q "${S}/prior_scheme_scan_v6.C+(\"${CFG}\",${c},\"perbin\",\"${O}/np${n}/perbin/c${c}\",500,${n},${n},\"${R}/unfolding_hists/unfolding_hists_AA_cent_${c}_r03_nominal.root\",10,20261212,8,10,2.0,0)" > ${O}/np${n}/perbin/c${c}.log 2>&1
  echo "np${n} c${c} rc=$?"
done; done
