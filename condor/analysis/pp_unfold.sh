#!/usr/bin/env bash
# p+p reference of the final result: D. Lis's p+p trees re-unfolded with the A2W_AAJES_IS settings that apply to p+p, through the
# Au+Au unfolding machinery (frozen copy in macros/analysis/pp). One driver for the five variants (merge of the 12-17 drivers
# pp_unfold_v2.sh = nominal / jerup / jerdown and pp_unfold_v3.sh = jesup / jesdown; physics unchanged):
#   pp_unfold.sh [variant ...]          default: nominal jerup jerdown jesup jesdown (in this order; jes* use the nominal response)
#   nominal   data pT / 0.9311 (in-situ); simulation smeared with h_jer_smear_r03_EMfracJES_nominal of PP_JER_FILE
#   jerup     as nominal, simulation with h_jer_smear_r03_EMfracJES_sysup
#   jerdown   as nominal, simulation with h_jer_smear_r03_EMfracJES_sysdown
#   jesup     data pT / 0.9311 x 1.026, response of nominal (no simulation conversion)
#   jesdown   data pT / 0.9311 x 0.974, response of nominal
# Per variant: (1) p+p data tree -> unfolding-input tree (macros/preprocessing/data/pp_data_tree_v3.C; scale 1 for nominal / jer*,
# identical to the v2 converter of the 12-17 run); (2) the seven PYTHIA samples -> pair trees (macros/preprocessing/matching/
# pp_to_pairs_v2.C; no UE term, no weights; nominal / jer* only); (3) class 0 as stand-in (cent = 5, sumeT = 500 constant) through
# macros/analysis/pp/run_one_update_v5.sh with makeUnfoldingHists_pp_v1.C (no combinatoric subtraction), a unity efficiency file
# (no 1 / eff), per-bin prior updated once, 2 iterations, RESP_EVENT_WEIGHT=cent, config configs/unfolding_pp_lead26_v1/emf_div.
# Event counts of the samples = entries of his trees (as he normalises). His trees are ana.583 / calo001.
# Inputs: configs/paths/pp.env. Outputs (new; a finished variant is skipped, nothing is overwritten):
#   ${PP_STORE}/<variant>/{data,response_sets,logs}          default ${FINAL_STORE}/pp
#   ${PP_OUT}/<variant>/perbin/one_update_perbin              default ${DIJET_ANA}/output/unfolding/pp
# Environment: PP_MAXEV (events per file, tests only), PP_STORE / PP_OUT (output bases), PP_NPAR (parallel conversions, 4).
# Test (one variant, few events, scratch outputs):
#   PP_MAXEV=20000 PP_STORE=/tmp/pp_test_$$/store PP_OUT=/tmp/pp_test_$$/out condor/analysis/pp_unfold.sh nominal
# Measured (12-17 run, condor 789182 + 789186): 29 min for nominal / jerup / jerdown, 17 min for jesup / jesdown, peak 1 GB.
set -o pipefail   # no -u or -e: sphenix_setup.sh uses unset variables
export DIJET_SETUP_QUIET=1
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
DIJET_ANA="${DIJET_ANA:-$(cd "${script_dir}/../.." && pwd)}"
log() { echo "[$(date '+%F %T')] $*"; }
die() { echo "ERROR: $*"; exit 1; }
source "${DIJET_ANA}/setup.sh" > /dev/null || die "setup.sh failed"
source "${DIJET_ANA}/configs/paths/pp.env" || die "pp.env"
M="${DIJET_ANA}/macros/analysis/pp"
export ROOT_INCLUDE_PATH="${M}:${ROOT_INCLUDE_PATH}"
EFF_AA="${PP_EFF_TEMPLATE}"; [ -s "${EFF_AA}" ] || die "missing ${EFF_AA}"
DATA_IN="${PP_DATA_FILE}"
STORE="${PP_STORE}"; OUT="${PP_OUT}"
JERF="${PP_JER_FILE}"; [ -s "${JERF}" ] || die "missing ${JERF}"
MAXEV="${PP_MAXEV:--1}"; NPAR="${PP_NPAR:-4}"
export DIJET_CONFIG_PATH="${PP_CONFIG_PATH}"; export AUAU_CONFIG="${DIJET_CONFIG_PATH}/binning_AA.config"
[ -s "${AUAU_CONFIG}" ] || die "missing ${AUAU_CONFIG}"
SAMPLES="8 12 20 30 40 50 60"
simfile() { printf "${PP_SIM_PATTERN}" "$1"; }
[ -s "${DATA_IN}" ] || die "missing ${DATA_IN}"
for s in ${SAMPLES}; do [ -s "$(simfile ${s})" ] || die "missing sample ${s}"; done
# compile the converters once in scratch (no ACLiC products in the repository)
W="$(mktemp -d "${_CONDOR_SCRATCH_DIR:-/tmp}/tmengel_pp_XXXX")" || die "mktemp"
cp "${DIJET_ANA}/macros/preprocessing/data/pp_data_tree_v3.C" "${DIJET_ANA}/macros/preprocessing/matching/pp_to_pairs_v2.C" "${W}/" || die "cp"
( cd "${W}" && root -l -b -q -e '.L pp_data_tree_v3.C+' > compile.log 2>&1 && root -l -b -q -e '.L pp_to_pairs_v2.C+' >> compile.log 2>&1 ) || { cat "${W}/compile.log"; die "compile"; }
VARIANTS="${*:-nominal jerup jerdown jesup jesdown}"
for V in ${VARIANTS}; do
    INSITU=1; JER=0.0; SCALE=1.0; SIMCONV=1
    case "${V}" in
        nominal) JH=h_jer_smear_r03_EMfracJES_nominal ;;
        jerup)   JH=h_jer_smear_r03_EMfracJES_sysup ;;
        jerdown) JH=h_jer_smear_r03_EMfracJES_sysdown ;;
        jesup)   JH=h_jer_smear_r03_EMfracJES_nominal; SCALE=1.026; SIMCONV=0 ;;
        jesdown) JH=h_jer_smear_r03_EMfracJES_nominal; SCALE=0.974; SIMCONV=0 ;;
        *) die "variant nominal, jerup, jerdown, jesup or jesdown" ;;
    esac
    D="${STORE}/${V}"; RUN="${OUT}/${V}/perbin/one_update_perbin"
    if [ "${SIMCONV}" = 1 ]; then SETS="${D}/response_sets"; else SETS="${STORE}/nominal/response_sets"; fi
    SET="${SETS}/nom_emf_rhonf"
    if [ -e "${RUN}/logs/sys/one_update_cent0.done" ]; then log "variant ${V}: ${RUN} done already, skipped"; continue; fi
    [ "${SIMCONV}" = 1 ] || [ -s "${SET}/nevents.txt" ] || die "missing nominal response ${SET} (run variant nominal first)"
    mkdir -p "${D}/data" "${D}/logs" "${OUT}/${V}/perbin" || die "mkdir"
    [ "${SIMCONV}" = 1 ] && { mkdir -p "${SET}/exclusive" || die "mkdir"; }
    log "variant ${V}: in-situ ${INSITU} (0.9311) x ${SCALE}, JER ${JH}; store ${D}; response ${SET}; run ${RUN}; $(hostname)"
    # 1., 2. conversions (skipped where the output and its log line exist)
    n=0
    if ! grep -q "^PP_DATA" "${D}/logs/data.log" 2>/dev/null; then
        ( cd "${W}" && root -l -b -q "pp_data_tree_v3.C+(\"${DATA_IN}\", \"${D}/data/unfold_input_pp.root.tmp\", ${INSITU}, ${MAXEV}, ${SCALE})" > "${D}/logs/data.log" 2>&1 && mv "${D}/data/unfold_input_pp.root.tmp" "${D}/data/unfold_input_pp.root" ) &
        n=$((n + 1))
    fi
    if [ "${SIMCONV}" = 1 ]; then
        id=0
        for s in ${SAMPLES}; do
            id=$((id + 1))
            if ! grep -q "^PP_PAIRS" "${D}/logs/jet${s}.log" 2>/dev/null; then
                ( cd "${W}" && root -l -b -q "pp_to_pairs_v2.C+(\"$(simfile ${s})\", \"${SET}/exclusive/jet${s}_scaled.root.tmp\", ${JER}, ${id}, ${MAXEV}, 7.0, 17.38, \"${JERF}\", \"${JH}\")" > "${D}/logs/jet${s}.log" 2>&1 && mv "${SET}/exclusive/jet${s}_scaled.root.tmp" "${SET}/exclusive/jet${s}_scaled.root" ) &
                n=$((n + 1))
            fi
            if [ "${n}" -ge "${NPAR}" ]; then wait; n=0; fi
        done
    fi
    wait
    grep -h "^PP_DATA" "${D}/logs/data.log" || die "data conversion (${D}/logs/data.log)"; [ -s "${D}/data/unfold_input_pp.root" ] || die "no data tree"
    if [ "${SIMCONV}" = 1 ]; then
        : > "${SET}/nevents.txt.tmp"
        for s in ${SAMPLES}; do
            grep -h "^PP_PAIRS" "${D}/logs/jet${s}.log" || die "conversion of jet${s} (${D}/logs/jet${s}.log)"; [ -s "${SET}/exclusive/jet${s}_scaled.root" ] || die "no pair tree jet${s}"
            ne="$(awk '/^PP_PAIRS/{for(i=1;i<NF;i++) if($i=="read"){print $(i+1); exit}}' "${D}/logs/jet${s}.log")"; [ -n "${ne}" ] && [ "${ne}" -gt 0 ] || die "event count jet${s}"
            echo "jet${s} ${ne}" >> "${SET}/nevents.txt.tmp"
        done
        mv "${SET}/nevents.txt.tmp" "${SET}/nevents.txt"
    fi
    cat "${SET}/nevents.txt"
    # unity efficiency file: the Au+Au file with every sub-leading correction histogram set to 1 (no 1 / eff in p+p)
    EFF="${D}/data/probability_hists_unity.root"
    if [ ! -s "${EFF}" ]; then
        cp "${EFF_AA}" "${EFF}.tmp" || die "cp eff"
        root -l -b -q -e "TFile f(\"${EFF}.tmp\", \"UPDATE\"); int n = 0; std::vector< TString > names; { TIter it(f.GetListOfKeys()); while (auto * k = (TKey *) it()) { TString nm = k->GetName(); if (nm.Contains(\"correction\")) names.push_back(nm); } } for (const auto & nm : names) { auto * h = dynamic_cast< TH1 * >(f.Get(nm)); if (!h) continue; for (int i = 0; i <= h->GetNcells(); ++i) { h->SetBinContent(i, 1.0); h->SetBinError(i, 0.0); } h->Write(nm, TObject::kOverwrite); ++n; } std::cout << \"UNITY \" << n << std::endl; f.Close();" | grep "^UNITY [1-9]" || die "unity efficiency file"
        mv "${EFF}.tmp" "${EFF}"
    fi
    # 3. unfolding, class 0 as stand-in
    export AUAU_DATA_FILE="${D}/data/unfold_input_pp.root" UNFOLD_EFF_FILE="${EFF}" DIJET_EFF_FILE="${EFF}"
    export UNFOLD_SIM_BASE="${SETS}" SIM_SETS="${SETS}" NOMINAL_SET=nom_emf_rhonf
    export RESP_EVENT_WEIGHT=cent RESPONSE_MACRO=createResponse_exclusive_v3_AA.cxx PRIOR_BLEND_SPACE=perbin PRIMER_ITERATIONS_FORCE=2 STATPRIOR_SKIP=1
    [ -e "${OUT}/${V}/README.txt" ] || echo "p+p reference, variant ${V} (in-situ pT / 0.9311 x ${SCALE}, JER ${JH}), condor/analysis/pp_unfold.sh. Data ${AUAU_DATA_FILE} from ${DATA_IN}; response ${SET}; class 0 = stand-in for p+p; no comb, no 1 / eff, per-bin prior, 2 iterations." > "${OUT}/${V}/README.txt"
    ( unset PRIMER_ITERATIONS; export DATASTAGE_MACRO=makeUnfoldingHists_pp_v1.C; "${M}/run_one_update_v5.sh" 0 "${RUN}" ) || die "run_one_update_v5 variant ${V}"
    log "variant ${V} finished"
done
rm -rf "${W}"
log "pp_unfold finished"
