#!/usr/bin/env bash
# match_sub1_v1.sh (2026-12-22): match_aajes_v1.sh with the reco jet collection from JET_COLL (default sub1) instead of the hard-coded rhonf,
# for the sub1 cross check of final_v2 (docs/SUB1_CROSSCHECK.md). Same macros (sim_match_calib_v2.C takes the collection; the later steps
# read the matched tree only), samples, smearing sets and checks. Differences from v1: (1) collection; (2) AAJES_FILE defaults to the
# residual JES of the collection, ${FINAL_STORE}/calibrations/aa_residual_jes/aa_residual_jes_${JET_COLL}_v1.root (AAJES_COLL_FILE overrides);
# (3) FINAL_STORE must be set and not a published store; (4) set directory ${RESP_STORE}/response_sets/<set>_emf_${JET_COLL}.
# NOT re-derived for the collection: UE_TABLE (rhonf random cones), JER_FILE (D. Lis, rhonf), HIJING-only sum-E_T friends (collection free).
# Usage: match_sub1_v1.sh <nom|jerUp|jerDn> <Sample>
# --- header of v1 follows ---
# match_aajes_v1.sh (2026-12-17): matched response trees of the A2W_AAJES_IS nominal (12-17) for one
# smearing set and one sample. Port of condor_rw/cand_match_v16si.sh (jobs rw_A2wv16aajes{,_jer}_si.job, which made the
# v16aajes response sets). Chain per sample, inputs staged to scratch first:
#   macros/preprocessing/matching/sim_match_calib_v2.C (calibrated pT x residual JES c(class, pT, f_EM) of AAJES_FILE; pT-dependent JER of
#     JER_FILE at the truth pT; UE term of UE_TABLE at the event's HIJING-only sum E_T, friend HIJ_EMB / HIJ_MDC2, clamped at 0)
#   -> slim_matched_jets.C -> dijet_pair_matching_v3.C (exclusive) -> dijet_pair_matching_inclusive_v3.C (inclusive) [-> filter_jet5_pairs.C]
#   match_aajes_v1.sh <nom|jerUp|jerDn> <Sample: Jet5 Jet10 Jet10n Jet10m Jet15 Jet15n Jet20 Jet30 Jet40 Jet50 | MDC2: jet10 jet20 jet30>
# Writes ${RESP_STORE}/response_sets/<set>_emf_rhonf/{exclusive,inclusive}/<name>_scaled.root (the "_scaled" suffix is the original name, the towers
# are unscaled, A2w) and nevents.txt (is_minbias entries, no vertex cut). Nothing is overwritten. Test: MATCH_MAXFILES=<n> first n files.
# The A2w event weight (class cut x z-vertex x in-class sum-E_T to the signal-like dijets) is applied later, when the response is filled
# (DESK_RESP_WEIGHT=classsumet in condor/analysis/unfold_v3.sh).
set -o pipefail
fail() { echo "ERROR: match_sub1_v1 $*"; exit 1; }
stage() { local list=$1 dir=$2 f; mkdir -p "${dir}"; : > "${list}.local"; while read -r f; do cp "${f}" "${dir}/" || fail "stage-in ${f}"; echo "${PWD}/${dir}/$(basename "${f}")" >> "${list}.local"; done < "${list}"; mv "${list}.local" "${list}"; }
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export DIJET_ANA="$(cd "${script_dir}/../.." && pwd)" DIJET_SETUP_QUIET=1
SET=${1:?Usage: match_sub1_v1.sh <nom|jerUp|jerDn> <Sample>}; SAMPLE=${2:?sample}
COLL=${JET_COLL:-sub1}
[ -n "${FINAL_STORE:-}" ] || fail "FINAL_STORE not set"
case ${FINAL_STORE} in */PPG-14_final_20261217|*/final_v2_20261221) fail "FINAL_STORE ${FINAL_STORE} is a published store" ;; esac
source "${DIJET_ANA}/setup.sh" < /dev/null > /dev/null 2>&1 || fail "setup.sh"
AAJES_FILE=${AAJES_COLL_FILE:-${FINAL_STORE}/calibrations/aa_residual_jes/aa_residual_jes_${COLL}_v1.root}
echo "collection ${COLL}, residual JES ${AAJES_FILE}, response store ${RESP_STORE}"
echo "release $(basename "${OFFLINE_MAIN}"), $(date '+%F %T') $(hostname -s)"
# RESP_STORE, EMBED_DIR, HIJ_EMB, MDC2_DIR, HIJ_MDC2, AAJES_FILE, UE_TABLE, JER_FILE: configs/paths/{analysis,sim,data}.env
MDC2_PFX=${MDC2_PFX:-mdc2_v4}; HIJ_BRANCH=${HIJ_BRANCH:-sumeT_hij_dat}; HIJ_CLAMP=${HIJ_CLAMP:-1}
for f in "${AAJES_FILE}" "${UE_TABLE}" "${JER_FILE}"; do [ -s "${f}" ] || fail "no ${f}"; done
case ${SET} in nom) JER_HIST=h_jer_smear_r03_EMfracJES_nominal ;; jerUp) JER_HIST=h_jer_smear_r03_EMfracJES_sysup ;; jerDn) JER_HIST=h_jer_smear_r03_EMfracJES_sysdown ;; *) fail "unknown set ${SET}" ;; esac
case ${SAMPLE} in Jet5) NM=jet5; TT=7 ;; Jet10) NM=jet10e; TT=7 ;; Jet10n) NM=jet10n; TT=7 ;; Jet10m) NM=jet10m; TT=7 ;; Jet15) NM=jet15e; TT=default ;; Jet15n) NM=jet15n; TT=default ;;
                  Jet20) NM=jet20e; TT=default ;; Jet30) NM=jet30e; TT=default ;; Jet40) NM=jet40e; TT=default ;; Jet50) NM=jet50e; TT=default ;;
                  jet10) NM=jet10; TT=7 ;; jet20) NM=jet20; TT=default ;; jet30) NM=jet30; TT=default ;; *) fail "unknown sample ${SAMPLE}" ;; esac
case ${SAMPLE} in jet*) INDIR=${MDC2_DIR}; PFX=${MDC2_PFX}; HIJ_DIR=${HIJ_MDC2} ;; *) INDIR=${EMBED_DIR}; PFX=embed_v3; HIJ_DIR=${HIJ_EMB} ;; esac
OUT=${RESP_STORE}/response_sets/${SET}_emf_${COLL}
for d in exclusive inclusive; do mkdir -p "${OUT}/${d}" || fail "mkdir ${OUT}/${d}"; [ -e "${OUT}/${d}/${NM}_scaled.root" ] && fail "${OUT}/${d}/${NM}_scaled.root exists"; done
SCR=${_CONDOR_SCRATCH_DIR:-$(mktemp -d)}; cd "${SCR}" || fail "no scratch"
ls "${INDIR}"/${PFX}_${SAMPLE}_*.root 2>/dev/null | sort > files.all; [ -s files.all ] || fail "no files of ${SAMPLE} in ${INDIR}"
if [ -n "${MATCH_MAXFILES:-}" ]; then head -n "${MATCH_MAXFILES}" files.all > files.list; else cp files.all files.list; fi
while read -r f; do b=$(basename "${f}"); h=${HIJ_DIR}/hijsumet_${b#${PFX}_}; [ -s "${h}" ] || fail "no friend ${h}"; echo "${h}"; done < files.list > hij.list || exit 1
NF=$(wc -l < files.list); echo "${SAMPLE}: ${NF} files, set ${SET} (${JER_HIST}), residual ${AAJES_FILE}, UE table ${UE_TABLE}, HIJ-only ${HIJ_BRANCH} from ${HIJ_DIR}"
stage files.list in; stage hij.list inh
M=${DIJET_ANA}/macros/preprocessing/matching
cp ${M}/{sim_match_calib_v2.C,slim_matched_jets.C,dijet_pair_matching_v3.C,dijet_pair_matching_inclusive_v3.C,filter_jet5_pairs.C} . || fail "copy macros"
targ=""; [ "${TT}" = "7" ] && targ=",7.0,7.0"
root -l -b -q "sim_match_calib_v2.C+(\"files.list\",\"matched.root\",\"${COLL}\",\"emf\",-1,0,1,0,0,0,0,\"hij.list\",\"${HIJ_BRANCH}\",${HIJ_CLAMP},\"${UE_TABLE}\",\"${JER_FILE}\",\"${JER_HIST}\",\"${AAJES_FILE}\")" > match.log 2>&1
[ -s matched.root ] && ! grep -q "^ERROR" match.log || { tail -5 match.log; fail "match of ${SAMPLE}"; }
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
