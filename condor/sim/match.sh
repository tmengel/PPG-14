#!/usr/bin/env bash
# Matched response trees of one simulation sample and one resolution set:
#   sim_match_calib.C (truth-reco jet matching; reco pT = EM-fraction-calibrated pT, smeared by the flat JER term (+) UE term)
#   -> slim_matched_jets.C -> dijet_pair_matching.C (exclusive pairs) and dijet_pair_matching_inclusive.C (inclusive pairs)
#   [-> filter_jet5_pairs.C for Jet5]
#   match.sh <nom|jerUp|jerDn> <Sample: Jet5 Jet10 Jet10n Jet10m Jet15 Jet15n Jet20 Jet30 Jet40 Jet50 | MDC2: jet10 jet20 jet30>
# Resolution term (configs/analysis.config, read with scripts/config_get.sh): JER_SOURCE file: the histograms JER_HIST_NOMINAL /
# _UP / _DOWN of JER_FILE for nom / jerUp / jerDn, evaluated per jet at the truth pT; JER_SOURCE flat (DIJET_MODE=stored, the
# stored result): JER_FLAT for nom, JER_FLAT +- JER_STEP for jerUp / jerDn. Other settings (configs/paths/sim.env): UE_TERM_DIR
# (ueterm_<emb|mdc2>_nom.txt, line "UE term s0,s1,s2,s3" per centrality class), EMBED_SKIMS, MDC2_SKIMS, RESPONSE_STORE.
# Writes ${RESPONSE_STORE}/response_sets/<set>_emf_rhonf/{exclusive,inclusive}/<name><RESPONSE_TOWER_SUFFIX>.root (MATCH_KEEP_ALL=1: also matched
# and slim) and nevents.txt ("<name> <minimum-bias events>": entries with is_minbias, no vertex cut). Nothing is overwritten;
# files are written as .tmp and moved.
# Test: MATCH_MAXFILES=<n> uses the first n files of the sample; RESPONSE_STORE=<directory> to write elsewhere.
# Thresholds: reco 17.38 / 7.0 GeV; truth leading and sub-leading 7 GeV for Jet5 / Jet10 / Jet10n / Jet10m / jet10, macro
# default otherwise. Output names: jet5 jet10e jet10n jet10m jet15e jet15n jet20e jet30e jet40e jet50e, MDC2 jet10 jet20 jet30.
set -o pipefail
fail() { echo "ERROR: match.sh $*"; exit 1; }
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export DIJET_ANA="${DIJET_ANA:-$(cd "${script_dir}/../.." && pwd)}"
SET=${1:?Usage: match.sh <nom|jerUp|jerDn> <Sample>}
SAMPLE=${2:?sample}
source "${DIJET_ANA}/setup.sh" > /dev/null 2>&1 || fail "setup.sh failed"
echo "release $(basename "${OFFLINE_MAIN}"), local libraries ${INSTALLDIR}, $(date '+%F %T') $(hostname -s)"

cfg() { "${DIJET_ANA}/scripts/config_get.sh" "$1" || fail "config key $1"; }
case ${SET} in nom) HKEY=JER_HIST_NOMINAL ;; jerUp) HKEY=JER_HIST_UP ;; jerDn) HKEY=JER_HIST_DOWN ;; *) fail "unknown set ${SET}" ;; esac
JER_SOURCE=$(cfg JER_SOURCE)
JERARG=""
case ${JER_SOURCE} in
    flat)
        JER_FLAT=$(cfg JER_FLAT); JER_STEP=$(cfg JER_STEP)
        case ${SET} in
            nom)   SIG=${JER_FLAT} ;;
            jerUp) SIG=$(awk -v a="${JER_FLAT}" -v b="${JER_STEP}" 'BEGIN{printf "%.4f", a+b}') ;;
            jerDn) SIG=$(awk -v a="${JER_FLAT}" -v b="${JER_STEP}" 'BEGIN{printf "%.4f", a-b}') ;;
        esac ;;
    file)
        JER_FILE=$(cfg JER_FILE); case ${JER_FILE} in /*) ;; *) JER_FILE=${DIJET_ANA}/${JER_FILE} ;; esac
        [ -s "${JER_FILE}" ] || fail "no ${JER_FILE}"
        SIG=0; JERARG=",\"${JER_FILE}\",\"$(cfg ${HKEY})\"" ;;
    *) fail "JER_SOURCE must be file or flat, not ${JER_SOURCE}" ;;
esac
# output name and truth threshold (7 = 7 GeV for both truth jets, default = thresholds of the pairing macros)
case ${SAMPLE} in
    Jet5)   NM=jet5;   TT=7 ;;
    Jet10)  NM=jet10e; TT=7 ;;
    Jet10n) NM=jet10n; TT=7 ;;
    Jet10m) NM=jet10m; TT=7 ;;
    Jet15)  NM=jet15e; TT=default ;;
    Jet15n) NM=jet15n; TT=default ;;
    Jet20)  NM=jet20e; TT=default ;;
    Jet30)  NM=jet30e; TT=default ;;
    Jet40)  NM=jet40e; TT=default ;;
    Jet50)  NM=jet50e; TT=default ;;
    jet10)  NM=jet10;  TT=7 ;;
    jet20)  NM=jet20;  TT=default ;;
    jet30)  NM=jet30;  TT=default ;;
    *) fail "unknown sample ${SAMPLE}" ;;
esac
# MDC2 samples (lower case) have their own UE term
case ${SAMPLE} in
    jet*) CHAIN=mdc2; INDIR=${MDC2_SKIMS};  PFX=mdc2_v4 ;;
    *)    CHAIN=emb;  INDIR=${EMBED_SKIMS}; PFX=embed_v3 ;;
esac
UE_TERM_FILE=$(cfg UE_TERM_FILE); case ${UE_TERM_FILE} in /*) ;; *) UE_TERM_FILE=${DIJET_ANA}/${UE_TERM_FILE} ;; esac
[ -s "${UE_TERM_FILE}" ] || fail "missing ${UE_TERM_FILE}"
UE_TERM_MODE=$(cfg UE_TERM_MODE)
case ${UE_TERM_MODE} in
    class) UE=$(sed -n 's/^UE_TERM_CLASS: *//p' "${UE_TERM_FILE}" | head -1)
           [[ "${UE}" =~ ^[0-9.]+,[0-9.]+,[0-9.]+,[0-9.]+$ ]] || fail "no UE_TERM_CLASS with four values in ${UE_TERM_FILE}"
           # sim_match_calib.C assigns the four values to the classes 0-10, 10-30, 30-50, 50-90 %
           [ "$(sed -n 's/^UE_TERM_CLASS_EDGES: *//p' "${UE_TERM_FILE}" | head -1)" = "0,10,30,50,90" ] && [ "$(cfg CENTRALITY_EDGES)" = "0,10,30,50,90" ] \
               || fail "UE_TERM_CLASS_EDGES of ${UE_TERM_FILE} or CENTRALITY_EDGES is not 0,10,30,50,90"
           UEARG="" ;;
    sumet) UE=0,0,0,0; UEARG="\"${UE_TERM_FILE}\"" ;;
    *) fail "UE_TERM_MODE must be class or sumet, not ${UE_TERM_MODE}" ;;
esac
# trailing arguments of sim_match_calib: jer_file, jer_hist, ue_sumet_config
TAIL=${JERARG}
[ -n "${UEARG}" ] && TAIL="${JERARG:-,\"\",\"\"},${UEARG}"

OUT=${RESPONSE_STORE}/response_sets/${SET}_emf_rhonf
SUF="$("${DIJET_ANA}/scripts/config_get.sh" RESPONSE_TOWER_SUFFIX)" || fail "no RESPONSE_TOWER_SUFFIX in the analysis config"
KEEP="exclusive inclusive"
[ "${MATCH_KEEP_ALL:-0}" = 1 ] && KEEP="matched slim exclusive inclusive"
for d in ${KEEP}; do
    mkdir -p "${OUT}/${d}" || fail "cannot create ${OUT}/${d}"
    [ -e "${OUT}/${d}/${NM}${SUF}.root" ] && fail "${OUT}/${d}/${NM}${SUF}.root exists, not overwritten"
done
SCR=${_CONDOR_SCRATCH_DIR:-$(mktemp -d)}
cd "${SCR}" || fail "no scratch"
ls "${INDIR}"/${PFX}_${SAMPLE}_*.root 2> /dev/null | sort > files.all
[ -s files.all ] || fail "no files of ${SAMPLE} in ${INDIR}"
if [ -n "${MATCH_MAXFILES:-}" ]; then head -n "${MATCH_MAXFILES}" files.all > files.list; else cp files.all files.list; fi
NF=$(wc -l < files.list)
echo "${SAMPLE}: ${NF} files, set ${SET} (JER ${JER_SOURCE}, sigma ${SIG}${JERARG}, UE term ${UE_TERM_MODE} ${UE}${UEARG:+ }${UEARG}), JES emf"

M=${DIJET_ANA}/macros/preprocessing/matching
cp "${M}"/{sim_match_calib.C,slim_matched_jets.C,dijet_pair_matching.C,dijet_pair_matching_inclusive.C,filter_jet5_pairs.C} . || fail "cannot copy the macros"
targ=""
[ "${TT}" = "7" ] && targ=",7.0,7.0"
root -l -b -q "sim_match_calib.C+(\"files.list\",\"matched.root\",\"rhonf\",-1,${SIG},1,${UE}${TAIL})" > match.log 2>&1
[ -s matched.root ] && ! grep -q "^ERROR" match.log || { tail -5 match.log; fail "match of ${SAMPLE}"; }
echo "${PWD}/matched.root" > matched.list
root -l -b -q "slim_matched_jets.C(\"matched.list\",\"slim.root\")" > slim.log 2>&1
[ -s slim.root ] || { tail -5 slim.log; fail "slim of ${SAMPLE}"; }
echo "${PWD}/slim.root" > slim.list
root -l -b -q "dijet_pair_matching.C(\"slim.list\",\"excl.root\",17.38,7.0${targ})" > excl.log 2>&1 && [ -s excl.root ] || { tail -5 excl.log; fail "exclusive pairs of ${SAMPLE}"; }
root -l -b -q "dijet_pair_matching_inclusive.C(\"slim.list\",\"incl.root\",-1,17.38,7.0${targ})" > incl.log 2>&1 && [ -s incl.root ] || { tail -5 incl.log; fail "inclusive pairs of ${SAMPLE}"; }
if [ "${NM}" = "jet5" ]; then
    for k in excl incl; do
        root -l -b -q "filter_jet5_pairs.C(\"${k}.root\", \"${k}_f.root\")" 2>&1 | grep filter
        [ -s ${k}_f.root ] || fail "jet5 filter ${k}"
        mv ${k}_f.root ${k}.root
    done
fi
# minimum-bias events of the sample (is_minbias entries, no vertex cut): the normalization of the sample
root -l -b -q -e 'TChain c("T"); std::ifstream in("files.list"); std::string l; while(std::getline(in,l)) c.Add(l.c_str()); printf("ENTRIES %lld %lld\n", c.GetEntries(), c.GetEntries("is_minbias"));' > count.log 2>&1
read -r TOT MB <<< "$(awk '/^ENTRIES/{print $2, $3}' count.log)"
[ -n "${MB:-}" ] || { tail -3 count.log; fail "event count of ${SAMPLE}"; }
for pair in "matched matched" "slim slim" "exclusive excl" "inclusive incl"; do
    read -r d f <<< "${pair}"
    case " ${KEEP} " in *" ${d} "*) ;; *) continue ;; esac
    cp ${f}.root "${OUT}/${d}/${NM}${SUF}.root.tmp" && mv "${OUT}/${d}/${NM}${SUF}.root.tmp" "${OUT}/${d}/${NM}${SUF}.root" || fail "cannot write ${OUT}/${d}/${NM}${SUF}.root"
done
(
    flock 9
    touch "${OUT}/nevents.txt"
    grep -v "^${NM} " "${OUT}/nevents.txt" > "${OUT}/nevents.tmp.$$"
    echo "${NM} ${MB}" >> "${OUT}/nevents.tmp.$$"
    mv "${OUT}/nevents.tmp.$$" "${OUT}/nevents.txt"
) 9> "${OUT}/.lock"
echo "${NM} done $(date +%H:%M:%S): ${TOT} events, ${MB} minimum bias, ${NF} files, ${OUT}"
