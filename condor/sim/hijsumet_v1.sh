#!/usr/bin/env bash
# HIJING-only reco sum E_T of the embedded events (Tanner's order of 12-13, step 4a), one part of one block of embedded DSTs:
#   per DST macros/fun4all/sim/Fun4All_HijSumET_v1.C (tree "hij": segment, event_id, zvrtx, sumeT_hij[3] unscaled, sumeT_emb[3])
#   -> hadd of the part. The per-block friend trees in the entry order of embed_v002 come from hijsumet_merge_v1.C.
#   hijsumet_v1.sh <list of lines "sample block part nparts"> <line number from 0> <output directory> [DSTs, default 0 = all]
# Same build (ana.589_rho6), CDB tag (MDC2) and EMCal mask (54424) as the embed_v002 campaign (embed_reco_v5.sh); the HIJ
# towers are not scaled here: the scaled HIJING-only sum is s_L x sumeT_hij with s = 1.00 / 1.29 / 1.32.
# segment = 2 x DST segment + half, as the tree maker (base 10: Jet10m segments are zero-padded, 12-13 fix). Output <output directory>/hij_<block>_p<part>.root, moved at the end.
set -eo pipefail
JOBLIST=${1:?Usage: hijsumet_v1.sh <job list> <line> <output directory> [DSTs]}
LINE=${2:?line number}
OUTDIR=${3:?output directory}
NDST=${4:-0}
source "${DIJET_ANA:?set by the job file}/setup.sh" > /dev/null 2>&1
read -r SAMPLE BLOCK PART NPART <<< "$(sed -n "$((LINE + 1))p" "${JOBLIST}")"
[ -n "${NPART}" ] || { echo "ERROR: no line ${LINE} in ${JOBLIST}"; exit 1; }
MASK=${DIJET_ANA}/output/calibrations/sim/rho_v4_emb_scaled_20261211/emcal_mask_${EMCAL_MASK:-54424}.root
[ -s "${MASK}" ] || { echo "ERROR: no mask ${MASK}"; exit 1; }
DSTS=${DIJET_ANA}/lists/sim/embed_dsts/${SAMPLE}.txt
OUT=${OUTDIR}/hij_${BLOCK}_p${PART}.root
[ -e "${OUT}" ] && { echo "ERROR: ${OUT} exists, not overwritten"; exit 1; }
SCR=${_CONDOR_SCRATCH_DIR:-$(mktemp -d)}
cd "${SCR}"
awk -v b="${BLOCK}" '$4 == b { print $1, $2, $3 }' "${DSTS}" > all.list
N=$(wc -l < all.list)
[ "${N}" -gt 0 ] || { echo "ERROR: block ${BLOCK} not in ${DSTS}"; exit 1; }
# contiguous part PART of NPART
awk -v p="${PART}" -v np="${NPART}" -v n="${N}" -v m="${NDST}" 'NR > int(p * n / np) && NR <= int((p + 1) * n / np) && ( m == 0 || k++ < m )' all.list > part.list
echo "$(date '+%F %T') $(hostname -s) ${SAMPLE} ${BLOCK} part ${PART}/${NPART}, $(wc -l < part.list) of ${N} DSTs, ${INSTALLDIR}"
: > trees.list
NBAD=0
while read -r DST SEG HALF; do
    tree=hij_${SEG}_${HALF}.root
    root -l -b -q "${DIJET_ANA}/macros/fun4all/sim/Fun4All_HijSumET_v1.C(0, \"${DST}\", $((2 * 10#${SEG} + 10#${HALF})), \"${tree}\", \"${MASK}\")" > reco.log 2>&1 < /dev/null || true
    if grep -q '^Done4All' reco.log && [ -s "${tree}" ]; then
        echo "${tree}" >> trees.list
        grep '^HijSumETTree::End' reco.log
    else
        echo "DST ${DST} failed"; tail -3 reco.log; NBAD=$((NBAD + 1))
    fi
done < part.list
grep -q 'EmcalMask::InitRun - [1-9][0-9]* EMCal towers masked' reco.log || { echo "ERROR: mask not applied"; exit 1; }
[ "${NBAD}" -eq 0 ] || { echo "ERROR: ${SAMPLE} ${BLOCK} part ${PART}: ${NBAD} DSTs failed"; exit 1; }
hadd -f part.root $(cat trees.list) > hadd.log 2>&1 || { tail -3 hadd.log; echo "ERROR: hadd failed"; exit 1; }
cp part.root "${OUT}.tmp" && mv "${OUT}.tmp" "${OUT}"
echo "$(date '+%F %T') OK ${SAMPLE} ${BLOCK} part ${PART} size $(stat -c %s "${OUT}")"
