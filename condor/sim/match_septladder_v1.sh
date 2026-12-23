#!/usr/bin/env bash
# match_septladder_v1.sh (2026-12-22): matched response trees for the September ladder (docs/SEPT_LADDER.md), one set and one sample.
# match_sub1_v1.sh (collection sub1, same samples, macros and checks) with sim_match_calib_v3.C and the elements switched off by the set name,
# a "_"-separated list of tokens:
#   noue     no UE term (ue_table empty, class terms 0)                      element E3
#   nojer    no resolution term (jer_file empty, smear_sigma 0)               element E4
#   noaajes  no residual Au+Au JES (aajes_file empty)                         element E5 (simulation part; the in-situ factor is data only)
#   raw      reco jets at the uncalibrated pT (raw_pt = 1; needs noaajes)     element E6
# Usage: match_septladder_v1.sh <set, e.g. noue_nojer> <Sample: Jet5 ... Jet50 | jet10 jet20 jet30>
# Environment: FINAL_STORE (sub1 store; paths of setup.sh), SEPTLADDER_STORE (output). Output ${SEPTLADDER_STORE}/response_sets/<set>/
# {exclusive,inclusive}/<name>_scaled.root and nevents.txt. Nothing is overwritten. Test: MATCH_MAXFILES=<n> first n files.
set -o pipefail
fail() { echo "ERROR: match_septladder_v1 $*"; exit 1; }
stage() { local list=$1 dir=$2 f; mkdir -p "${dir}"; : > "${list}.local"; while read -r f; do cp "${f}" "${dir}/" || fail "stage-in ${f}"; echo "${PWD}/${dir}/$(basename "${f}")" >> "${list}.local"; done < "${list}"; mv "${list}.local" "${list}"; }
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export DIJET_ANA="$(cd "${script_dir}/../.." && pwd)" DIJET_SETUP_QUIET=1
SET=${1:?Usage: match_septladder_v1.sh <set> <Sample>}; SAMPLE=${2:?sample}
COLL=sub1
[ -n "${FINAL_STORE:-}" ] && [ -n "${SEPTLADDER_STORE:-}" ] || fail "FINAL_STORE and SEPTLADDER_STORE must be set"
for s in "${FINAL_STORE}" "${SEPTLADDER_STORE}"; do case ${s} in */PPG-14_final_20261217|*/final_v2_20261221) fail "${s} is a published store" ;; esac; done
[ "${SEPTLADDER_STORE}" != "${FINAL_STORE}" ] || fail "SEPTLADDER_STORE must not be the sub1 store"
SL=${SEPTLADDER_STORE}
source "${DIJET_ANA}/setup.sh" < /dev/null > /dev/null 2>&1 || fail "setup.sh"
AAJES_FILE=${FINAL_STORE}/calibrations/aa_residual_jes/aa_residual_jes_${COLL}_v1.root
NOUE=0; NOJER=0; NOAAJES=0; RAW=0
for t in ${SET//_/ }; do case ${t} in noue) NOUE=1 ;; nojer) NOJER=1 ;; noaajes) NOAAJES=1 ;; raw) RAW=1 ;; *) fail "unknown token ${t} in set ${SET}" ;; esac; done
[ ${RAW} = 1 ] && [ ${NOAAJES} = 0 ] && fail "set ${SET}: raw needs noaajes"
UE_ARG=${UE_TABLE}; [ ${NOUE} = 1 ] && UE_ARG=""
JER_ARG=${JER_FILE}; JER_HIST=h_jer_smear_r03_EMfracJES_nominal; [ ${NOJER} = 1 ] && { JER_ARG=""; JER_HIST=""; }
AAJES_ARG=${AAJES_FILE}; [ ${NOAAJES} = 1 ] && AAJES_ARG=""
for f in "${UE_ARG}" "${JER_ARG}" "${AAJES_ARG}"; do [ -z "${f}" ] || [ -s "${f}" ] || fail "no ${f}"; done
echo "set ${SET}: UE ${UE_ARG:-off}, JER ${JER_ARG:-off}, residual JES ${AAJES_ARG:-off}, raw_pt ${RAW}; output ${SL}/response_sets/${SET}"
echo "release $(basename "${OFFLINE_MAIN}"), $(date '+%F %T') $(hostname -s)"
MDC2_PFX=${MDC2_PFX:-mdc2_v4}; HIJ_BRANCH=${HIJ_BRANCH:-sumeT_hij_dat}; HIJ_CLAMP=${HIJ_CLAMP:-1}
case ${SAMPLE} in Jet5) NM=jet5; TT=7 ;; Jet10) NM=jet10e; TT=7 ;; Jet10n) NM=jet10n; TT=7 ;; Jet10m) NM=jet10m; TT=7 ;; Jet15) NM=jet15e; TT=default ;; Jet15n) NM=jet15n; TT=default ;;
                  Jet20) NM=jet20e; TT=default ;; Jet30) NM=jet30e; TT=default ;; Jet40) NM=jet40e; TT=default ;; Jet50) NM=jet50e; TT=default ;;
                  jet10) NM=jet10; TT=7 ;; jet20) NM=jet20; TT=default ;; jet30) NM=jet30; TT=default ;; *) fail "unknown sample ${SAMPLE}" ;; esac
case ${SAMPLE} in jet*) INDIR=${MDC2_DIR}; PFX=${MDC2_PFX}; HIJ_DIR=${HIJ_MDC2} ;; *) INDIR=${EMBED_DIR}; PFX=embed_v3; HIJ_DIR=${HIJ_EMB} ;; esac
OUT=${SL}/response_sets/${SET}
for d in exclusive inclusive; do mkdir -p "${OUT}/${d}" || fail "mkdir ${OUT}/${d}"; [ -e "${OUT}/${d}/${NM}_scaled.root" ] && fail "${OUT}/${d}/${NM}_scaled.root exists"; done
SCR=${_CONDOR_SCRATCH_DIR:-$(mktemp -d)}; cd "${SCR}" || fail "no scratch"
ls "${INDIR}"/${PFX}_${SAMPLE}_*.root 2>/dev/null | sort > files.all; [ -s files.all ] || fail "no files of ${SAMPLE} in ${INDIR}"
if [ -n "${MATCH_MAXFILES:-}" ]; then head -n "${MATCH_MAXFILES}" files.all > files.list; else cp files.all files.list; fi
while read -r f; do b=$(basename "${f}"); h=${HIJ_DIR}/hijsumet_${b#${PFX}_}; [ -s "${h}" ] || fail "no friend ${h}"; echo "${h}"; done < files.list > hij.list || exit 1
NF=$(wc -l < files.list); echo "${SAMPLE}: ${NF} files from ${INDIR}, HIJ-only ${HIJ_BRANCH} from ${HIJ_DIR}"
stage files.list in; stage hij.list inh
M=${DIJET_ANA}/macros/preprocessing/matching
cp ${M}/{sim_match_calib_v3.C,slim_matched_jets.C,dijet_pair_matching_v3.C,dijet_pair_matching_inclusive_v3.C,filter_jet5_pairs.C} . || fail "copy macros"
targ=""; [ "${TT}" = "7" ] && targ=",7.0,7.0"
root -l -b -q "sim_match_calib_v3.C+(\"files.list\",\"matched.root\",\"${COLL}\",\"emf\",-1,0,1,0,0,0,0,\"hij.list\",\"${HIJ_BRANCH}\",${HIJ_CLAMP},\"${UE_ARG}\",\"${JER_ARG}\",\"${JER_HIST}\",\"${AAJES_ARG}\",${RAW})" > match.log 2>&1
[ -s matched.root ] && ! grep -q "^ERROR" match.log || { tail -5 match.log; fail "match of ${SAMPLE}"; }
# the switches must be visible in the log
if [ ${NOUE} = 1 ]; then grep -q "^UE term from" match.log && fail "UE term printed for set ${SET}"; else grep -q "^UE term from" match.log || fail "no UE term in the log"; fi
if [ ${NOJER} = 1 ]; then grep -q "resolution term" match.log && fail "resolution term printed for set ${SET}"; else grep -q "resolution term" match.log || fail "no resolution term in the log"; fi
if [ ${NOAAJES} = 1 ]; then grep -q "Au+Au residual JES from" match.log && fail "residual JES printed for set ${SET}"; else grep -q "Au+Au residual JES from" match.log || fail "no residual JES in the log"; fi
if [ ${RAW} = 1 ]; then grep -q "^RAW_PT: 1" match.log || fail "no RAW_PT line in the log"; fi
grep -E "^UE term|resolution term|RAW_PT|residual|aajes" match.log | head -6
echo "${PWD}/matched.root" > matched.list
root -l -b -q "slim_matched_jets.C(\"matched.list\",\"slim.root\")" > slim.log 2>&1; [ -s slim.root ] || { tail -5 slim.log; fail "slim of ${SAMPLE}"; }
echo "${PWD}/slim.root" > slim.list
root -l -b -q "dijet_pair_matching_v3.C(\"slim.list\",\"excl.root\",17.38,7.0${targ})" > excl.log 2>&1 && [ -s excl.root ] || { tail -5 excl.log; fail "exclusive pairs of ${SAMPLE}"; }
root -l -b -q "dijet_pair_matching_inclusive_v3.C(\"slim.list\",\"incl.root\",-1,17.38,7.0${targ})" > incl.log 2>&1 && [ -s incl.root ] || { tail -5 incl.log; fail "inclusive pairs of ${SAMPLE}"; }
if [ "${NM}" = "jet5" ]; then for k in excl incl; do root -l -b -q "filter_jet5_pairs.C(\"${k}.root\", \"${k}_f.root\")" 2>&1 | grep filter; [ -s ${k}_f.root ] || fail "jet5 filter ${k}"; mv ${k}_f.root ${k}.root; done; fi
root -l -b -q -e 'TChain c("T"); std::ifstream in("files.list"); std::string l; while(std::getline(in,l)) c.Add(l.c_str()); printf("ENTRIES %lld %lld\n", c.GetEntries(), c.GetEntries("is_minbias"));' > count.log 2>&1
read -r TOT MB <<< "$(awk '/^ENTRIES/{print $2, $3}' count.log)"; [ -n "${MB:-}" ] || { tail -3 count.log; fail "event count of ${SAMPLE}"; }
for pair in "exclusive excl" "inclusive incl"; do read -r d f <<< "${pair}"; cp ${f}.root "${OUT}/${d}/${NM}_scaled.root.tmp" && mv "${OUT}/${d}/${NM}_scaled.root.tmp" "${OUT}/${d}/${NM}_scaled.root" || fail "write ${OUT}/${d}/${NM}_scaled.root"; done
( flock 9; touch "${OUT}/nevents.txt"; grep -v "^${NM} " "${OUT}/nevents.txt" > "${OUT}/nevents.tmp.$$"; echo "${NM} ${MB}" >> "${OUT}/nevents.tmp.$$"; mv "${OUT}/nevents.tmp.$$" "${OUT}/nevents.txt" ) 9> "${OUT}/.lock"
echo "${NM} done $(date +%H:%M:%S): ${TOT} events, ${MB} minimum bias, ${NF} files, ${OUT}"
