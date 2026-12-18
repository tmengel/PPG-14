#!/usr/bin/env bash
# kappasim_A2wv16.sh (PPG-14, 2026-12-17): the even / odd simulation halves of the closure test of the full chain (note figures
# legfix_v2/closure_half_cent<c>.pdf, analysed by macros/analysis/crosschecks/closure_half_v1.sh). Port of
# desks/work-sphnxuser03/condor_kappasim/kappasim_A2wv16.sh (job kappasim_v16.job, which made the halves the note uses); only the paths
# changed. Per sample:
#   1. macros/preprocessing/matching/sim_match_calib_v2.C (= the desk's sim_match_calib_v13desk.C): calibrated pT x residual Au+Au JES
#      (AAJES_FILE), pT-dependent JER (JER_FILE, h_jer_smear_r03_EMfracJES_nominal), UE term of UE_TABLE at the HIJING-only sum E_T; the
#      matched tree keeps all reco jets.
#   2. macros/analysis/crosschecks/comb_closure_fill_v11.C twice on that tree, CC_PARITY 0 (even entries, response half) and 1 (odd entries,
#      pseudo-data half), CC_CENTMODE 3 (class cut x z-vertex x sum-E_T reweight of the run directory CC_RWDIR).
#   kappasim_A2wv16.sh "<Sample>[+<Sample>...]"    (Jet5 Jet10 Jet10n Jet10m Jet15 Jet15n Jet20 Jet30 Jet40 Jet50 jet10 jet20 jet30)
# Required environment (no defaults on purpose):
#   CC_STORE   output directory; writes ${CC_STORE}/{even,odd}/<name>.root (small histogram files); nothing is overwritten
#   CC_RWDIR   run directory with centrality/ vertex/ sumeT/ reweights. The note's halves used the desk run
#              desks/work-sphnxuser03/fa_copy/output/unfolding/A2W_AAJES/A1_scaled/perbin/one_update_perbin (A2W_AAJES, not the final
#              A2W_AAJES_IS; desk only, not copied, see docs/INPUTS.md)
# Optional: CC_CONFIG (default configs/closure_half/binning_AA_ctl.config, the desk's config), CC_NEVENTS (default
#   ${RESP_STORE}/response_sets/nom_emf_rhonf/nevents.txt, the same counts as the desk's), CC_MAXFILES (first n files, for a test), CC_SCALES (0).
# Inputs on tg01 are staged to the job scratch before ROOT reads them (small reads on tg01 are slow). Test one sample with CC_MAXFILES=1 first.
set -euo pipefail
log() { echo "[$(date '+%F %T')] $*"; }
fail() { echo "ERROR: kappasim_A2wv16 $*"; exit 1; }
stage() { local list=$1 dir=$2 f; mkdir -p "${dir}"; : > "${list}.local"; while read -r f; do cp "${f}" "${dir}/" || fail "stage-in ${f}"; echo "${PWD}/${dir}/$(basename "${f}")" >> "${list}.local"; done < "${list}"; mv "${list}.local" "${list}"; }
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export DIJET_ANA="$(cd "${script_dir}/../.." && pwd)" DIJET_SETUP_QUIET=1
SAMPLES=${1:?Usage: kappasim_A2wv16.sh "<Sample>[+<Sample>...]"}; SAMPLES=${SAMPLES//[+,]/ }
set +u; source "${DIJET_ANA}/setup.sh" < /dev/null > /dev/null 2>&1 || fail "setup.sh failed"; set -u
CC_STORE=${CC_STORE:?set CC_STORE (output directory)}
RWDIR=${CC_RWDIR:?set CC_RWDIR (run directory with the centrality / vertex / sumeT reweights)}
export CC_MAXRATIO=${CC_MAXRATIO:-2.5}
export CC_CENTMODE=3
CC_SCALES=${CC_SCALES:-0}
CONFIG=${CC_CONFIG:-${DIJET_ANA}/configs/closure_half/binning_AA_ctl.config}
NEVENTS=${CC_NEVENTS:-${RESP_STORE}/response_sets/nom_emf_rhonf/nevents.txt}
JER_HIST=h_jer_smear_r03_EMfracJES_nominal
export ROOT_INCLUDE_PATH=${DIJET_ANA}/macros/analysis/pp:${ROOT_INCLUDE_PATH:-}
for f in "${AAJES_FILE}" "${UE_TABLE}" "${JER_FILE}" "${CONFIG}" "${NEVENTS}"; do [ -s "${f}" ] || fail "no ${f}"; done
one_sample()
{
    case ${SAMPLE} in Jet5) NM=jet5 ;; Jet10) NM=jet10e ;; Jet10n) NM=jet10n ;; Jet10m) NM=jet10m ;; Jet15) NM=jet15e ;; Jet15n) NM=jet15n ;;
                      Jet20) NM=jet20e ;; Jet30) NM=jet30e ;; Jet40) NM=jet40e ;; Jet50) NM=jet50e ;; jet10|jet20|jet30) NM=${SAMPLE} ;; *) fail "unknown sample ${SAMPLE}" ;; esac
    case ${SAMPLE} in jet*) INDIR=${MDC2_DIR}; PFX=mdc2_v4; HIJ=${HIJ_MDC2} ;; *) INDIR=${EMBED_DIR}; PFX=embed_v3; HIJ=${HIJ_EMB} ;; esac
    mkdir -p "${CC_STORE}/even" "${CC_STORE}/odd" || fail "cannot create ${CC_STORE}/{even,odd}"
    for h in even odd; do [ -e "${CC_STORE}/${h}/${NM}.root" ] && { log "${CC_STORE}/${h}/${NM}.root exists, not overwritten, skipped"; return 0; }; done
    SCR=${_CONDOR_SCRATCH_DIR:-$(mktemp -d)}/${SAMPLE}; mkdir -p "${SCR}"; cd "${SCR}" || fail "no scratch"
    ls "${INDIR}"/${PFX}_${SAMPLE}_*.root 2> /dev/null | sort > files.all; [ -s files.all ] || fail "no files of ${SAMPLE} in ${INDIR}"
    if [ -n "${CC_MAXFILES:-}" ]; then head -n "${CC_MAXFILES}" files.all > files.list; else cp files.all files.list; fi
    while read -r f; do b=$(basename "${f}"); h=${HIJ}/hijsumet_${b#${PFX}_}; [ -s "${h}" ] || fail "no friend ${h}"; echo "${h}"; done < files.list > hij.list || exit 1
    log "${SAMPLE} (${NM}): $(wc -l < files.list) files, JER ${JER_HIST}, UE term ${UE_TABLE}; $(hostname -s)"
    stage files.list in; stage hij.list inh; log "staged $(du -sh in | cut -f1) + $(du -sh inh | cut -f1)"
    cp "${DIJET_ANA}/macros/preprocessing/matching/sim_match_calib_v2.C" "${DIJET_ANA}/macros/analysis/crosschecks/comb_closure_fill_v11.C" . || fail "cannot copy the macros"
    root -l -b -q "sim_match_calib_v2.C+(\"files.list\",\"matched.root\",\"rhonf\",\"emf\",-1,0,1,0,0,0,0,\"hij.list\",\"sumeT_hij_dat\",1,\"${UE_TABLE}\",\"${JER_FILE}\",\"${JER_HIST}\",\"${AAJES_FILE}\")" > match.log 2>&1 || { tail -5 match.log; fail "match of ${SAMPLE}"; }
    [ -s matched.root ] && ! grep -q "^ERROR" match.log || { tail -5 match.log; fail "match of ${SAMPLE}"; }
    tail -1 match.log
    for P in 0 1; do
        h=even; [ ${P} -eq 1 ] && h=odd; OUTF=${CC_STORE}/${h}/${NM}.root
        CC_PARITY=${P} root -l -b -q "comb_closure_fill_v11.C+(\"matched.root\",\"${NM}\",\"${CONFIG}\",\"${NEVENTS}\",\"${RWDIR}\",\"fill_${h}.root\",-1,\"${CC_SCALES}\")" > fill_${h}.log 2>&1 || { tail -5 fill_${h}.log; fail "fill ${h} of ${SAMPLE}"; }
        grep -q "^ERROR" fill_${h}.log && { grep "^ERROR" fill_${h}.log; fail "fill ${h} of ${SAMPLE}"; }
        grep -q "^CC_PARITY ${P}" fill_${h}.log || fail "fill ${h}: parity ${P} not active"
        grep -q "^CC_CENTMODE 3" fill_${h}.log || fail "fill ${h}: class-cut weighting not active"
        grep -E "^sample|^events read" fill_${h}.log
        cp fill_${h}.root "${OUTF}.tmp" && mv "${OUTF}.tmp" "${OUTF}" || fail "cannot write ${OUTF}"
        log "wrote ${OUTF}"
    done
}
for SAMPLE in ${SAMPLES}; do ( one_sample ) || exit 1; done
log "all done: ${SAMPLES}"
