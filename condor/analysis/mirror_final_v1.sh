#!/usr/bin/env bash
# mirror_final_v1.sh (2026-12-21): pair trees of the MIRRORED (all-jet) response with the final response recipe A2W_AAJES_IS, for the
# cross check "Mirrored response" of the note. Remake of the 12-16 desk chain condor_mirror/mirror_match_v3.sh (recipe A2wv11) with the
# matcher of the final result. Per sample, inputs staged to scratch first:
#   macros/preprocessing/matching/sim_match_calib_v2.C, called exactly as condor/sim/match_aajes_v1.sh calls it (calibrated pT x residual
#     JES c(class, pT, f_EM) of AAJES_FILE, per-jet JER of JER_FILE at the truth pT, UE term of UE_TABLE at the HIJING-only sum E_T of the
#     friend trees HIJ_EMB / HIJ_MDC2, clamped; A2w unscaled towers, inputs ${EMBED_DIR}/embed_v3_*, ${MDC2_DIR}/mdc2_v4_*)
#   -> macros/preprocessing/matching/alljet_pairs_v1.C (reco pair = the two leading reco jets with the data selection, matched or not;
#      dphi_region 1 window / 2 sideband; jet5 filter for jet5)
# Against 12-16: matcher sim_match_calib_v11desk (flat sigma 0.060, no residual JES) -> sim_match_calib_v2 (residual JES, per-jet JER);
# inputs mdc2_v003_unscaled / embed_v002_unscaled -> mdc2_v4 / embed_v3 (the inputs of the stored final response trees).
#   mirror_final_v1.sh <nom|jerUp|jerDn> <Sample1+Sample2+...>   samples: Jet5 Jet10 Jet10n Jet10m Jet15 Jet15n Jet20 Jet30 Jet40 Jet50 jet10 jet20 jet30
# Output: ${MIRROR_STORE}/response_sets/<set>_emf_rhonf/exclusive/<name>_scaled.root and nevents.txt (is_minbias entries, as
# match_aajes_v1.sh), MIRROR_STORE default /sphenix/tg/tg01/jets/tmengel/ppg14/final_v2_20261221/mirror_v1. A sample whose output exists is
# skipped; files are written as .tmp and moved. Test: MATCH_MAXFILES=<n> (first n files), MIRROR_STORE=<scratch>, MIRROR_KEEP=1 (keep the
# matched tree in the scratch directory).
set -o pipefail
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SET=${1:?Usage: mirror_final_v1.sh <nom|jerUp|jerDn> <Sample1+Sample2+...>}; LIST=${2:?Usage: mirror_final_v1.sh <set> <Sample1+Sample2+...>}
log() { echo "[$(date '+%F %T')] mirror_final_v1: $*"; }
fail() { echo "ERROR: mirror_final_v1 $*"; exit 1; }
stage() { local list=$1 dir=$2 f; mkdir -p "${dir}"; : > "${list}.local"; while read -r f; do cp "${f}" "${dir}/" || fail "stage-in ${f}"; echo "${PWD}/${dir}/$(basename "${f}")" >> "${list}.local"; done < "${list}"; mv "${list}.local" "${list}"; }
export DIJET_ANA="$(cd "${script_dir}/../.." && pwd)" DIJET_SETUP_QUIET=1
set +u; source "${DIJET_ANA}/setup.sh" < /dev/null > /dev/null 2>&1 || fail "setup.sh"
log "release $(basename "${OFFLINE_MAIN}"), $(hostname -s)"
# EMBED_DIR, HIJ_EMB, MDC2_DIR, HIJ_MDC2, AAJES_FILE, UE_TABLE, JER_FILE: configs/paths/{analysis,sim,data}.env
MDC2_PFX=${MDC2_PFX:-mdc2_v4}; HIJ_BRANCH=${HIJ_BRANCH:-sumeT_hij_dat}; HIJ_CLAMP=${HIJ_CLAMP:-1}
MIRROR_STORE=${MIRROR_STORE:-/sphenix/tg/tg01/jets/tmengel/ppg14/final_v2_20261221/mirror_v1}
for f in "${AAJES_FILE}" "${UE_TABLE}" "${JER_FILE}"; do [ -s "${f}" ] || fail "no ${f}"; done
case ${SET} in nom) JER_HIST=h_jer_smear_r03_EMfracJES_nominal ;; jerUp) JER_HIST=h_jer_smear_r03_EMfracJES_sysup ;; jerDn) JER_HIST=h_jer_smear_r03_EMfracJES_sysdown ;; *) fail "unknown set ${SET}" ;; esac
OUT=${MIRROR_STORE}/response_sets/${SET}_emf_rhonf
mkdir -p "${OUT}/exclusive" || fail "mkdir ${OUT}/exclusive"
BASE=${_CONDOR_SCRATCH_DIR:-$(mktemp -d /tmp/mirror_final_v1.XXXXXX)}
M=${DIJET_ANA}/macros/preprocessing/matching
for SAMPLE in ${LIST//+/ }
do
    case ${SAMPLE} in Jet5) NM=jet5 ;; Jet10) NM=jet10e ;; Jet10n) NM=jet10n ;; Jet10m) NM=jet10m ;; Jet15) NM=jet15e ;; Jet15n) NM=jet15n ;;
                      Jet20) NM=jet20e ;; Jet30) NM=jet30e ;; Jet40) NM=jet40e ;; Jet50) NM=jet50e ;;
                      jet10) NM=jet10 ;; jet20) NM=jet20 ;; jet30) NM=jet30 ;; *) fail "unknown sample ${SAMPLE}" ;; esac
    case ${SAMPLE} in jet*) INDIR=${MDC2_DIR}; PFX=${MDC2_PFX}; HIJ_DIR=${HIJ_MDC2} ;; *) INDIR=${EMBED_DIR}; PFX=embed_v3; HIJ_DIR=${HIJ_EMB} ;; esac
    J5=0; [ "${NM}" = jet5 ] && J5=1
    DEST=${OUT}/exclusive/${NM}_scaled.root
    if [ -s "${DEST}" ] && grep -q "^${NM} " "${OUT}/nevents.txt" 2> /dev/null; then log "${SAMPLE}: ${DEST} exists, skipped"; continue; fi
    SCR=${BASE}/${SAMPLE}; mkdir -p "${SCR}" && cd "${SCR}" || fail "no scratch ${SCR}"
    log "start ${SAMPLE} (${NM}), scratch ${SCR}"
    ls "${INDIR}"/${PFX}_${SAMPLE}_*.root 2> /dev/null | sort > files.all; [ -s files.all ] || fail "no files of ${SAMPLE} in ${INDIR}"
    if [ -n "${MATCH_MAXFILES:-}" ]; then head -n "${MATCH_MAXFILES}" files.all > files.list; else cp files.all files.list; fi
    while read -r f; do b=$(basename "${f}"); h=${HIJ_DIR}/hijsumet_${b#${PFX}_}; [ -s "${h}" ] || fail "no friend ${h}"; echo "${h}"; done < files.list > hij.list || exit 1
    NF=$(wc -l < files.list); log "${SAMPLE}: ${NF} files, set ${SET} (${JER_HIST}), residual ${AAJES_FILE}, UE table ${UE_TABLE}, HIJ-only ${HIJ_BRANCH} from ${HIJ_DIR}"
    stage files.list in; stage hij.list inh
    cp ${M}/{sim_match_calib_v2.C,alljet_pairs_v1.C} . || fail "copy macros"
    root -l -b -q "sim_match_calib_v2.C+(\"files.list\",\"matched.root\",\"rhonf\",\"emf\",-1,0,1,0,0,0,0,\"hij.list\",\"${HIJ_BRANCH}\",${HIJ_CLAMP},\"${UE_TABLE}\",\"${JER_FILE}\",\"${JER_HIST}\",\"${AAJES_FILE}\")" > match.log 2>&1
    [ -s matched.root ] && ! grep -q "^ERROR" match.log || { tail -5 match.log; fail "match of ${SAMPLE}"; }
    root -l -b -q "alljet_pairs_v1.C+(\"matched.root\",\"excl.root\",${J5})" > alljet.log 2>&1 && [ -s excl.root ] || { tail -5 alljet.log; fail "all-jet pairs of ${SAMPLE}"; }
    grep "^alljet_pairs_v1:" alljet.log
    root -l -b -q -e 'TChain c("T"); std::ifstream in("files.list"); std::string l; while(std::getline(in,l)) c.Add(l.c_str()); printf("ENTRIES %lld %lld\n", c.GetEntries(), c.GetEntries("is_minbias"));' > count.log 2>&1
    read -r TOT MB <<< "$(awk '/^ENTRIES/{print $2, $3}' count.log)"; [ -n "${MB:-}" ] || { tail -3 count.log; fail "event count of ${SAMPLE}"; }
    cp excl.root "${DEST}.tmp" && mv "${DEST}.tmp" "${DEST}" || fail "write ${DEST}"
    ( flock 9; touch "${OUT}/nevents.txt"; grep -v "^${NM} " "${OUT}/nevents.txt" > "${OUT}/nevents.tmp.$$"; echo "${NM} ${MB}" >> "${OUT}/nevents.tmp.$$"; mv "${OUT}/nevents.tmp.$$" "${OUT}/nevents.txt" ) 9> "${OUT}/.lock"
    log "${NM} done: ${TOT} events, ${MB} minimum bias, ${NF} files, ${DEST}"
    cd "${BASE}"; [ -n "${MIRROR_KEEP:-}" ] || rm -rf "${SCR}/in" "${SCR}/inh" "${SCR}/matched.root"
done
log "all done: ${SET} ${LIST}"
