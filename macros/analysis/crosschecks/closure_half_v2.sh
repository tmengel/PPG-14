#!/usr/bin/env bash
# closure_half_v2.sh (PPG-14, 2026-12-18): v1 with l22_mirror_closure_v3.C (figure with the simulation-truth closure only).
# closure_half_v1.sh (PPG-14, 2026-12-17): closure test of the full chain on independent simulation halves (l22_mirror_closure_v3.C), note
# figures legfix_v2/closure_half_cent<c>.pdf (= <outdir>/l22_mirror_closure_cent<c>.pdf) and the numbers of l22_mirror_closure.txt.
# The driver of the note run (w2 chain, output ${N}/w2_aajes_crosschecks_20261217/closure_half_sle_data_v2_legfix) was a command line; this
# script is that call with the inputs as arguments.
#   macros/analysis/crosschecks/closure_half_v2.sh <even dir> <odd dir> <SLE file> <published sys file> <outdir>
#     <even dir>, <odd dir>  the halves of condor/sim/kappasim_A2wv16.sh (${CC_STORE}/even, /odd). Note run: the desk's
#                            desks/work-sphnxuser03/condor_kappasim/out/A2wv16/{even,odd} (desk only, see docs/INPUTS.md)
#     <SLE file>             sub-leading efficiency probability_hists_AA_r03_rhonf_emf_div_notube.root. Note run:
#                            /sphenix/tg/tg01/jets/tmengel/ppg14/desk03_aaJES_20261217/data_v2/efficiency/
#     <published sys file>   x_J result that defines the quenched test truth q = published / simulation truth. Note run: the 12-15 file
#                            output/unfolding/comb_trend2_cnn_it2222_20261215/sys/A1_scaled_perbin_w30.root of tmengel/ppg14, identical
#                            (cmp) to output/comparisons/records/A1_scaled_perbin_w30.root of this repository
#     <outdir>               PDFs and l22_mirror_closure.txt
# Interactive, a few minutes. Compiled in a scratch copy.
set -euo pipefail
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
U="Usage: closure_half_v2.sh <even dir> <odd dir> <SLE file> <published sys file> <outdir>"
EVEN=${1:?${U}}; ODD=${2:?${U}}; SLE=${3:?${U}}; PUB=${4:?${U}}; OUT=${5:?${U}}
log() { echo "[$(date '+%F %T')] $*"; }
export DIJET_SETUP_QUIET=1
set +u; source "${script_dir}/../../../setup.sh" < /dev/null > /dev/null 2>&1; set -u
export ROOT_INCLUDE_PATH=${OFFLINE_MAIN}/rootmacros:${ROOT_INCLUDE_PATH:-}
for d in "${EVEN}" "${ODD}"; do [ -d "${d}" ] || { echo "ERROR: no directory ${d}"; exit 1; }; done
for f in "${SLE}" "${PUB}"; do [ -s "${f}" ] || { echo "ERROR: no file ${f}"; exit 1; }; done
mkdir -p "${OUT}"; OUT=$(readlink -f "${OUT}")
SCR=$(mktemp -d "${TMPDIR:-/tmp}/closure_half_v2.XXXXXX")
cp "${script_dir}/l22_mirror_closure_v3.C" "${SCR}/"
cd "${SCR}"
root -l -b -q "l22_mirror_closure_v3.C+(\"${EVEN}\",\"${ODD}\",\"${SLE}\",\"${PUB}\",\"${OUT}\")" 2>&1 | tee "${OUT}/l22_mirror_closure.log" | grep -i "^Wrote\|error" || true
[ -s "${OUT}/l22_mirror_closure.txt" ] || { echo "ERROR: no ${OUT}/l22_mirror_closure.txt"; exit 1; }
log "done; ${OUT}"
