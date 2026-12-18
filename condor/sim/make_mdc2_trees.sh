#!/usr/bin/env bash
# MDC2 chain, one group of segments of one sample (jet10, jet20, jet30):
#   tree per segment (macros/fun4all/sim/Fun4All_DijetTree_MDC2.C: central DST_CALO_CLUSTER / GLOBAL / MBD_EPD / TRUTH_JET
#   plus the pass-1 HIJING tower tree) and the repaired truth from DST_TRUTH_G4HIT (macros/preprocessing/sim/mdc2_truth.C)
#   -> one skim (macros/preprocessing/sim/embed_skim.C).
#   make_mdc2_trees.sh <list of lines "sample first_segment number"> <line number from 0> <output directory> [events per segment, default 0 = all]
# Payloads, HIJING scales and input directories: MDC2_CALIB, MDC2_HIJ_SCALE, MDC2_CENTRAL, SIM_MDC2_DST of configs/paths/sim.env.
# Output <output directory>/mdc2_v4_<sample>_<first segment>.root (the name of the stored skims), complete under its name.
# Missing input segments are skipped and listed; a failed segment ends the job with ERROR and no output.
set -eo pipefail
JOBLIST=${1:?Usage: make_mdc2_trees.sh <job list> <line> <output directory> [events]}
LINE=${2:?line number}
OUTDIR=${3:?output directory}
NEV=${4:-0}
source "${DIJET_ANA:?set by the job file}/setup.sh" > /dev/null 2>&1
CALIB=${MDC2_CALIB}
SCALE=${MDC2_HIJ_SCALE}
read -r SAMPLE FIRST NSEG <<< "$(sed -n "$((LINE + 1))p" "${JOBLIST}")"
[ -n "${NSEG}" ] || { echo "ERROR: no line ${LINE} in ${JOBLIST}"; exit 1; }
for f in knee.txt smap_payload.root rho_ue_payload.root; do [ -s "${CALIB}/${f}" ] || { echo "ERROR: no ${CALIB}/${f}"; exit 1; }; done
OUT=${OUTDIR}/mdc2_v4_${SAMPLE}_$(printf '%05d' "${FIRST}").root
[ -e "${OUT}" ] && { echo "ERROR: ${OUT} exists, not overwritten"; exit 1; }
CENTRAL=${MDC2_CENTRAL}
JN=${SAMPLE#jet}
SCR=${_CONDOR_SCRATCH_DIR:-$(mktemp -d)}
cd "${SCR}"
echo "$(date '+%F %T') $(hostname -s) ${SAMPLE} segments ${FIRST} + ${NSEG}, ${CALIB}, scales ${SCALE}, ${INSTALLDIR}"
NREAD=0
NMISS=0
: > trees.list
: > dsts.list
TRUTH=()
for (( s = FIRST; s < FIRST + NSEG; ++s )); do
    SEG5=$(printf '%05d' "${s}")
    TAIL=pythia8_Jet${JN}_sHijing_0_20fm-0000000031-$(printf '%06d' "${s}").root
    HIJ=${SIM_MDC2_DST}/trees/CALO_TREE_noNoise_hijing31_pass1-${SEG5}.root
    G4=${CENTRAL}/embed_auau_nopileup/g4hits/0_20fm/run0031/${SAMPLE}/DST_TRUTH_G4HIT_${TAIL}
    missing=""
    for f in "${HIJ}" "${G4}" "${CENTRAL}/embed_auau_nopileup/calocluster/0_20fm/run0031/${SAMPLE}/DST_CALO_CLUSTER_${TAIL}" \
             "${CENTRAL}/embed_auau_nopileup/global/0_20fm/run0031/${SAMPLE}/DST_GLOBAL_${TAIL}" \
             "${CENTRAL}/embed_auau/mbdepd/0_20fm/run0031/${SAMPLE}/DST_MBD_EPD_${TAIL}" \
             "${CENTRAL}/embed_auau_nopileup/jets/0_20fm/run0031/${SAMPLE}/DST_TRUTH_JET_${TAIL}"; do
        [ -s "${f}" ] || missing="${missing} $(basename "${f}")"
    done
    if [ -n "${missing}" ]; then echo "segment ${SEG5}: no input:${missing}"; NMISS=$((NMISS + 1)); continue; fi
    root -l -b -q "${DIJET_ANA}/macros/fun4all/sim/Fun4All_DijetTree_MDC2.C(${NEV}, ${JN}, ${s}, \"${HIJ}\", \"ana_${s}_0.root\", \"${CALIB}/knee.txt\", \"${CALIB}/smap_payload.root\", \"${CALIB}/rho_ue_payload.root\", \"AntiKt_Truth_r04\", false, ${SCALE})" > reco.log 2>&1 || true
    grep -q '^Done4All' reco.log || { tail -3 reco.log; echo "ERROR: ${SAMPLE} segment ${SEG5}: reconstruction failed"; exit 1; }
    [ -s trees.list ] || grep -o '/cvmfs[^ ,"]*' reco.log | sort -u | sed 's/^/CDB /'
    root -l -b -q "${DIJET_ANA}/macros/preprocessing/sim/mdc2_truth.C(\"${G4}\", ${s}, \"truth_${s}.root\")" > truth.log 2>&1 || true
    grep -q '^TRUTH' truth.log || { tail -3 truth.log; echo "ERROR: ${SAMPLE} segment ${SEG5}: truth failed"; exit 1; }
    echo "ana_${s}_0.root" >> trees.list
    echo "${CENTRAL}/embed_auau_nopileup/calocluster/0_20fm/run0031/${SAMPLE}/DST_CALO_CLUSTER_${TAIL}" >> dsts.list
    NREAD=$((NREAD + $(awk '/^HijingTowerScale::End - / { n = $3 } END { print n + 0 }' reco.log)))
    TRUTH+=("truth_${s}.root")
done
[ -s trees.list ] || { echo "ERROR: ${SAMPLE} ${FIRST}: no segment"; exit 1; }
grep 'HijingTowerScale::InitRun' reco.log || true
root -l -b -q "${DIJET_ANA}/condor/data/count_entries.C(\"dsts.list\")" > entries.log 2>&1 || { tail -3 entries.log; echo "ERROR: cannot count the input entries"; exit 1; }
NIN=$(awk '/^INPUT/ { print $2 }' entries.log)
echo "READ ${NREAD} of ${NIN}, ${NMISS} segments without input"
[ "${NEV}" -ne 0 ] || [ "${NREAD}" = "${NIN}" ] || { echo "ERROR: ${SAMPLE} ${FIRST}: ${NREAD} events read of ${NIN}"; exit 1; }
hadd -f truth.root "${TRUTH[@]}" > hadd.log 2>&1
root -l -b -q "${DIJET_ANA}/macros/preprocessing/sim/embed_skim.C(\"trees.list\", \"truth.root\", \"Jet${JN}\", \"skim.root\")" > skim.log 2>&1 || { tail -5 skim.log; echo "ERROR: ${SAMPLE} ${FIRST}: skim failed"; exit 1; }
grep '^SKIM' skim.log
cp skim.root "${OUT}.tmp" && mv "${OUT}.tmp" "${OUT}"
echo "$(date '+%F %T') OK ${SAMPLE} ${FIRST} segments $(wc -l < trees.list) size $(stat -c %s "${OUT}")"
