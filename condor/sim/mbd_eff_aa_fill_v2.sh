#!/usr/bin/env bash
# mbd_eff_aa_fill_v2.sh (PPG-14, 2026-12-29; v1 globbed _c* and missed the Jet5 / Jet10n / Jet10m / Jet15n files, named _v* / _a*): fills of the Au+Au MBD-efficiency study (macros/analysis/crosschecks/mbd_eff_aa_fill_v2.C)
# on one contiguous part of the embedding trees of one sample, with the HIJING-only friends (b of the HIJING event).
#   mbd_eff_aa_fill_v2.sh <Sample> <part> <nparts> <output directory> [max files, default all]
# Inputs: ${EMBED_DIR}/embed_v3_<Sample>_*.root and ${HIJ_EMB}/hijsumet_<Sample>_*.root (configs/paths/sim.env), the final_v2 binning
# config and the nevents.txt of the final_v2 response set. Output <output directory>/<sample>_p<part>.root; an existing file is not overwritten.
set -euo pipefail
log() { echo "[$(date '+%F %T')] $*"; }
fail() { echo "ERROR: mbd_eff_aa_fill_v2 $*"; exit 1; }
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export DIJET_ANA="$(cd "${script_dir}/../.." && pwd)" DIJET_SETUP_QUIET=1
SAMPLE=${1:?Usage: mbd_eff_aa_fill_v2.sh <Sample> <part> <nparts> <output directory> [max files]}
PART=${2:?part}
NPART=${3:?nparts}
OUTDIR=${4:?output directory}
MAXF=${5:-0}
set +u; source "${DIJET_ANA}/setup.sh" < /dev/null > /dev/null 2>&1 || fail "setup.sh failed"; set -u
CONFIG=${MBDEFF_CONFIG:-${DIJET_ANA}/configs/unfolding_final_v2/binning_AA.config}
NEVENTS=${MBDEFF_NEVENTS:-/sphenix/tg/tg01/jets/tmengel/ppg14/remake_20261211_calo004/a2w_aajes_is_20261217/response_sets/nom_emf_rhonf/nevents.txt}
for f in "${CONFIG}" "${NEVENTS}"; do [ -s "${f}" ] || fail "no ${f}"; done
case ${SAMPLE} in Jet5) NM=jet5 ;; Jet10) NM=jet10e ;; Jet10n) NM=jet10n ;; Jet10m) NM=jet10m ;; Jet15) NM=jet15e ;; Jet15n) NM=jet15n ;;
                  Jet20) NM=jet20e ;; Jet30) NM=jet30e ;; Jet40) NM=jet40e ;; Jet50) NM=jet50e ;; *) fail "unknown sample ${SAMPLE}" ;; esac
OUT=${OUTDIR}/${NM}_p${PART}.root
[ -e "${OUT}" ] && fail "${OUT} exists, not overwritten"
SCR=${_CONDOR_SCRATCH_DIR:-$(mktemp -d)}/mbdeff_${SAMPLE}_${PART}; mkdir -p "${SCR}/in" "${SCR}/inh"; cd "${SCR}" || fail "no scratch"
ls "${EMBED_DIR}"/embed_v3_${SAMPLE}_*.root 2> /dev/null | sort > all.list
N=$(wc -l < all.list); [ "${N}" -gt 0 ] || fail "no files of ${SAMPLE} in ${EMBED_DIR}"
awk -v p="${PART}" -v np="${NPART}" -v n="${N}" -v m="${MAXF}" 'NR > int(p * n / np) && NR <= int((p + 1) * n / np) && ( m == 0 || k++ < m )' all.list > part.list
[ -s part.list ] || fail "part ${PART} of ${NPART} is empty"
: > e.list; : > h.list
while read -r f; do
    b=$(basename "${f}"); h=${HIJ_EMB}/hijsumet_${b#embed_v3_}
    [ -s "${h}" ] || fail "no friend ${h}"
    cp "${f}" in/ && cp "${h}" inh/ || fail "stage-in ${b}"
    echo "${PWD}/in/${b}" >> e.list; echo "${PWD}/inh/$(basename "${h}")" >> h.list
done < part.list
log "$(hostname -s) ${SAMPLE} (${NM}) part ${PART}/${NPART}: $(wc -l < e.list) of ${N} files staged ($(du -sh in | cut -f1) + $(du -sh inh | cut -f1))"
cp "${DIJET_ANA}/macros/analysis/crosschecks/mbd_eff_aa_fill_v2.C" . || fail "cannot copy the macro"
root -l -b -q "mbd_eff_aa_fill_v2.C+(\"e.list\",\"h.list\",\"${NM}\",\"${CONFIG}\",\"${NEVENTS}\",\"fill.root\",-1)" > fill.log 2>&1 || { tail -5 fill.log; fail "fill of ${SAMPLE} part ${PART}"; }
grep -q "^ERROR" fill.log && { grep "^ERROR" fill.log; fail "fill of ${SAMPLE} part ${PART}"; }
grep -q "^Wrote fill.root" fill.log || { tail -5 fill.log; fail "no output"; }
grep -E "^sample|^events read|^truth dijets" fill.log
cp fill.root "${OUT}.tmp" && mv "${OUT}.tmp" "${OUT}" || fail "cannot write ${OUT}"
rm -rf in inh
log "wrote ${OUT}"
