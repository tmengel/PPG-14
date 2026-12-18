#!/usr/bin/env bash
# Embedding chain, one block of about 50 embedded DSTs of one sample:
#   tree per DST (macros/fun4all/sim/Fun4All_DijetTree_Embed.C) -> one skim with the R = 0.3 truth joined
#   (macros/preprocessing/sim/embed_skim.C).
#   make_embed_trees.sh <list of lines "sample block"> <line number from 0> <output directory> [DSTs, default 0 = all]
# Blocks and truth chunks: lists/sim/embed_dsts/<sample>.txt (DST segment half block chunk).
# Payloads, HIJING scales and the EMCal mask: EMBED_CALIB, EMBED_HIJ_SCALE, EMCAL_MASK of configs/paths/sim.env.
# Output <output directory>/embed_v3_<block>.root (the name of the stored skims), written in scratch and moved at the end.
# A missing or failed DST is listed in the log ("DST ... failed") and the job ends with ERROR without output.
set -eo pipefail
JOBLIST=${1:?Usage: make_embed_trees.sh <job list> <line> <output directory> [DSTs]}
LINE=${2:?line number}
OUTDIR=${3:?output directory}
NDST=${4:-0}
source "${DIJET_ANA:?set by the job file}/setup.sh" > /dev/null 2>&1
read -r SAMPLE BLOCK <<< "$(sed -n "$((LINE + 1))p" "${JOBLIST}")"
[ -n "${BLOCK}" ] || { echo "ERROR: no line ${LINE} in ${JOBLIST}"; exit 1; }
CALIB=${EMBED_CALIB}
SCALE=${EMBED_HIJ_SCALE}
# empty EMCAL_MASK = no mask and the UE payload without mask
UE=${CALIB}/rho_ue_payload_emb_scaled_v4.root
MASK=
if [ -n "${EMCAL_MASK:-}" ]; then
    MASK=${CALIB}/emcal_mask_${EMCAL_MASK}.root
    UE=${CALIB}/rho_ue_payload_emb_scaled_mask${EMCAL_MASK}_v4.root
    [ -s "${MASK}" ] && [ -s "${UE}" ] || { echo "ERROR: no mask or payload for ${EMCAL_MASK}"; exit 1; }
fi
DSTS=${DIJET_ANA}/lists/sim/embed_dsts/${SAMPLE}.txt
case ${SAMPLE} in
    Jet5|Jet10n|Jet10m|Jet15n) TRUTH=DST; TNODE=AntiKt_Truth_r03 ;;
    Jet10|Jet15|Jet20|Jet30|Jet40|Jet50)
        TRUTH=${SIM_TRUTH_REGEN}/${SAMPLE}/truth_${SAMPLE}_chunk$(awk -v b="${BLOCK}" '$4 == b { print $5; exit }' "${DSTS}").root
        TNODE=AntiKt_Truth_r04
        [ -s "${TRUTH}" ] || { echo "ERROR: no truth file ${TRUTH}"; exit 1; } ;;
    *) echo "ERROR: unknown sample ${SAMPLE}"; exit 1 ;;
esac
OUT=${OUTDIR}/embed_v3_${BLOCK}.root
[ -e "${OUT}" ] && { echo "ERROR: ${OUT} exists, not overwritten"; exit 1; }
SCR=${_CONDOR_SCRATCH_DIR:-$(mktemp -d)}
cd "${SCR}"
awk -v b="${BLOCK}" -v n="${NDST}" '$4 == b && ( n == 0 || k++ < n ) { print $1, $2, $3 }' "${DSTS}" > block.list
[ -s block.list ] || { echo "ERROR: block ${BLOCK} not in ${DSTS}"; exit 1; }
echo "$(date '+%F %T') $(hostname -s) ${SAMPLE} ${BLOCK}, $(wc -l < block.list) DSTs, truth ${TRUTH}, ${INSTALLDIR}"
: > trees.list
NBAD=0
NREAD=0
while read -r DST SEG HALF; do
    tree=ana_${SEG}_${HALF}.root
    root -l -b -q "${DIJET_ANA}/macros/fun4all/sim/Fun4All_DijetTree_Embed.C(0, \"${DST}\", \"${tree}\", \"${CALIB}/knee.txt\", \"${CALIB}/smap_payload_emb_unscaled_v4.root\", \"${UE}\", \"${TNODE}\", false, ${SCALE}, \"${MASK}\")" > reco.log 2>&1 < /dev/null || true
    if grep -q '^Done4All' reco.log && [ -s "${tree}" ]; then
        echo "${tree}" >> trees.list
        NREAD=$((NREAD + $(awk '/^HijingTowerScale::End - / { n = $3 } END { print n + 0 }' reco.log)))
    else
        echo "DST ${DST} failed"; tail -3 reco.log; NBAD=$((NBAD + 1))
    fi
done < block.list
grep 'HijingTowerScale::' reco.log | tail -3 || true
grep 'EmcalMask::' reco.log | tail -1 || true
[ -z "${MASK}" ] || grep -q 'EmcalMask::InitRun - [1-9][0-9]* EMCal towers masked' reco.log || { echo "ERROR: mask not applied"; exit 1; }
awk '{ print $1 }' block.list > dsts.list
root -l -b -q "${DIJET_ANA}/condor/data/count_entries.C(\"dsts.list\")" > entries.log 2>&1 || { tail -3 entries.log; echo "ERROR: cannot count the input entries"; exit 1; }
NIN=$(awk '/^INPUT/ { print $2 }' entries.log)
echo "READ ${NREAD} of ${NIN}"
[ "${NREAD}" = "${NIN}" ] || { echo "ERROR: ${SAMPLE} ${BLOCK}: ${NREAD} events read of ${NIN}"; exit 1; }
[ "${NBAD}" -eq 0 ] || { echo "ERROR: ${SAMPLE} ${BLOCK}: ${NBAD} DSTs failed"; exit 1; }
root -l -b -q "${DIJET_ANA}/macros/preprocessing/sim/embed_skim.C(\"trees.list\", \"${TRUTH}\", \"${SAMPLE%[nm]}\", \"skim.root\")" > skim.log 2>&1 || { tail -5 skim.log; echo "ERROR: ${SAMPLE} ${BLOCK}: skim failed"; exit 1; }
grep '^SKIM' skim.log
cp skim.root "${OUT}.tmp" && mv "${OUT}.tmp" "${OUT}"
echo "$(date '+%F %T') OK ${SAMPLE} ${BLOCK} size $(stat -c %s "${OUT}")"
