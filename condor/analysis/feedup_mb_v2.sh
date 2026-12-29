#!/usr/bin/env bash
# feedup_mb_v2.sh (v1 failed: setup.sh under set -u): runs macros/analysis/crosschecks/feedup_mb_v1.C (random-cone tails and inclusive MB jets, data vs MB HIJING
# with the response's UE term and JER) on scratch copies of the inputs; output to $S/final_v2_feedup_20261228/mb_v2.
set -euo pipefail
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
log() { echo "[$(date '+%F %T')] $*"; }
cd "${script_dir}/../.."
export DIJET_ANA="$(pwd)"; export DIJET_SETUP_QUIET=1
set +u; source setup.sh > /dev/null 2>&1 || { echo "ERROR: setup.sh failed"; exit 1; }; set -u
export ROOT_INCLUDE_PATH=${OFFLINE_MAIN}/rootmacros:${DIJET_ANA}/src/dijetana:${DIJET_ANA}/macros/analysis/crosschecks:${DIJET_ANA}/macros/analysis/unfolding:${ROOT_INCLUDE_PATH:-}
N=/sphenix/tg/tg01/jets/tmengel/ppg14/remake_20261211_calo004
OUT=${OUT:-/sphenix/tg/tg01/jets/tmengel/ppg14/final_v2_feedup_20261228/mb_v2}
if [ -e "${OUT}" ]; then echo "ERROR: ${OUT} exists"; exit 1; fi
mkdir -p "${OUT}"
WORK=${_CONDOR_SCRATCH_DIR:-$(mktemp -d /tmp/feedup_mb_XXXX)}/feedup_mb
mkdir -p "${WORK}/mb"
log "staging inputs to ${WORK}"
cp ${N}/mdc2_mb_tree_v1_unscaled/mbtree_v1_*.root "${WORK}/mb/"
cp ${N}/ue_sumet_lead24_20261212/cones/cevents_mb_unscaled.root ${N}/ue_sumet_lead24_20261212/cones/cevents_data.root "${WORK}/"
ls "${WORK}"/mb/*.root > "${WORK}/mb.list"
cp macros/analysis/crosschecks/feedup_mb_v1.C "${WORK}/"
W=/sphenix/user/tmengel/ppg14/output/ue_smearing/ue_mb_lead24_20261213/ue_mb_mb_unscaled_weight.txt
E=/sphenix/tg/tg01/jets/tmengel/ppg14/desk03_aaJES_20261217/data_v2/efficiency/probability_hists_AA_r03_rhonf_emf_div_notube.root
C=${DIJET_ANA}/output/calibrations
cd "${WORK}"
log "running"
root -l -b -q "feedup_mb_v1.C+(\"${WORK}/cevents_data.root\",\"${WORK}/cevents_mb_unscaled.root\",\"${WORK}/mb.list\",\"${W}\",\"${C}/ue_term/A2w_unscaled_sumet/ue_mb_mb_unscaled_uesumet_core_applied.txt\",\"${C}/jer/JERSmear_dlis_2026-12-09.root\",\"${C}/aa_residual_jes/aa_residual_jes_v1.root\",\"${E}\",\"${OUT}\")" > "${OUT}/run.log" 2>&1 || { echo "ERROR: root failed"; tail -20 "${OUT}/run.log"; exit 1; }
log "done"
