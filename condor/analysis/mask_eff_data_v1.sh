#!/usr/bin/env bash
# mask_eff_data_v1.sh (PPG-14, 2026-12-28): data side of the sub-leading (masking) efficiency study. Runs
# macros/analysis/crosschecks/mask_eff_data_v1.C on one group of the 358 unfolding-input chunks (data stage selection of
# makeUnfoldingHists_v3.C): other jets per event in leading-jet events, their centrality, and centrality x cell of the window pairs.
#   mask_eff_data_v1.sh <group> [ngroups]
# Required: CC_STORE (writes ${CC_STORE}/data/group_<group>.root; stops if it exists).
set -euo pipefail
log() { echo "[$(date '+%F %T')] $*"; }
fail() { echo "ERROR: mask_eff_data_v1 $*"; exit 1; }
GROUP=${1:?Usage: mask_eff_data_v1.sh <group> [ngroups]}
NGROUPS=${2:-8}
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export DIJET_ANA="$(cd "${script_dir}/../.." && pwd)" DIJET_SETUP_QUIET=1
set +u; source "${DIJET_ANA}/setup.sh" < /dev/null > /dev/null 2>&1 || fail "setup.sh failed"; set -u
CC_STORE=${CC_STORE:?set CC_STORE (output directory)}
INDIR=/sphenix/tg/tg01/jets/tmengel/ppg14/desk03_aaJES_20261217/data_v2/unfold_input
CONFIG=${CC_CONFIG:-${DIJET_ANA}/configs/unfolding_final_v2/binning_AA.config}
export ROOT_INCLUDE_PATH=${OFFLINE_MAIN}/rootmacros:${DIJET_ANA}/src/dijetana:${DIJET_ANA}/macros/analysis/crosschecks:${DIJET_ANA}/macros/analysis/unfolding:${ROOT_INCLUDE_PATH:-}
OUT=${CC_STORE}/data/group_$(printf '%02d' "${GROUP}").root
[ -e "${OUT}" ] && fail "${OUT} exists, not overwritten"
mkdir -p "${CC_STORE}/data"
SCR=${_CONDOR_SCRATCH_DIR:-$(mktemp -d)}/d${GROUP}; mkdir -p "${SCR}/in"; cd "${SCR}" || fail "no scratch"
ls "${INDIR}"/unfold_input_*_rhonf_emf_div.root | sort | awk -v g="${GROUP}" -v n="${NGROUPS}" '(NR-1)%n==g' > files.src
[ -s files.src ] || fail "no chunks for group ${GROUP}"
: > files.list; while read -r f; do cp "${f}" in/ || fail "stage-in ${f}"; echo "${PWD}/in/$(basename "${f}")" >> files.list; done < files.src
log "$(wc -l < files.list) chunks staged ($(du -sh in | cut -f1)); $(hostname -s)"
cp "${DIJET_ANA}/macros/analysis/crosschecks/mask_eff_data_v1.C" . || fail "cannot copy the macro"
root -l -b -q "mask_eff_data_v1.C+(\"files.list\",\"${CONFIG}\",\"out.root\",-1)" > data.log 2>&1 || { tail -5 data.log; fail "mask_eff_data_v1.C"; }
grep -q "^ERROR" data.log && { grep "^ERROR" data.log; fail "mask_eff_data_v1.C"; }
tail -3 data.log
cp out.root "${OUT}.tmp" && mv "${OUT}.tmp" "${OUT}" || fail "cannot write ${OUT}"
log "wrote ${OUT}"
