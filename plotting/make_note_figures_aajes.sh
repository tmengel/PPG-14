#!/usr/bin/env bash
# make_note_figures_aajes.sh: the note figures of the A2W_AAJES_IS nominal that worker 3 and the note worker made on 12-17 from the
# stored run, without any unfolding. Ported from the ppg14 working area (slides/notefigs_aajes_w3_20261217/SOURCES.md and
# macros/analysis/figures/note_comb_nc_aajes_v1.sh); only the paths changed.
#   plotting/make_note_figures_aajes.sh <run base> <outdir> [steps]
#     <run base>  name below output/unfolding, or an absolute path (e.g. the stored run ${FINAL_STORE}/runs/<name>); read only
#     <outdir>    new directory; an existing one is not overwritten
#     [steps]     subset of: flow example iterscan closure control calib (default all; calib only with EMF_FILE set)
# Inputs besides the run (read only; override in the shell):
#   ITERSCAN_DIR  np<n>/perbin/c<c>.txt of macros/analysis/crosschecks/iterscan_npnf_run_all.sh
#                 (default ${N}/w3_notefigs_20261217/iterscan_npnf/A2W_AAJES_IS)
#   CLOSURE_DIR   cent<c>/response_matrices/response_matrix_AA_cent_<c>_r03_FULL_nominal.root of condor/analysis/closure_full_v1.sh
#                 (default ${N}/w3_notefigs_20261217/closure_full)
#   CLOSURE_LABEL Simulation (default; "#it{#bf{sPHENIX}} Simulation") or Internal (as the 12-17 note figures)
#   CONTROL_LEGEND new (default; sumet_weight legend clear of the curves) or old (as the 12-17 note figures)
#   EMF_FILE      the p+p EM-fraction JES payload (CDB JES_Calibration_EMfrac of calo004 / MDC2; resolve with
#                 CDBInterface::instance()->getUrl("JES_Calibration_EMfrac")); no default, the calib step needs it
#   JER_FILE      default ${DIJET_ANA}/output/calibrations/jer/JERSmear_dlis_2026-12-09.root; residual JES = ${AAJES_FILE}
# Steps and outputs (<outdir>/...):
#   flow      flow_v9/ (comb_closure_v2_plots_v9.C "data", CC_NOEXT=1: points, groups, trend text files and fit PDFs) and
#             flow_trend_data127.pdf (note_flow_trend_aajes_v1.C)
#   example   comb_example_c<c>_lead8_sub3.pdf, subleading_eff_per_class.pdf (method_map_plots_v1.C)
#   iterscan  iterscan_npnf_cent<c>.pdf (note_iter_npnf_v2.C)
#   closure   closure_FULL_cent<c>.pdf (note_closure_full_aajes_v2.C)
#   control   control_leadpt.pdf, sumet_weight.pdf (note_control_figs_aajes_v2.C); var_comb_nc_cent<c>.pdf,
#             var_comb_nc_means.txt, comb_nc_bins.txt (w2_xchk_xj_v2.C, note_comb_nc_bins_aajes_v1.C)
#   calib     emf_jes_calib_r03.pdf, residual_jes_mu.pdf, residual_jes_corr.pdf, jer_smear_r03.pdf (note_calib_figs_aajes_v1.C)
# Interactive, a few minutes. Macros are compiled in a scratch copy; one log per step in <outdir>/logs.
set -euo pipefail
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
RB=${1:?Usage: make_note_figures_aajes.sh <run base> <outdir> [steps]}
OUT=${2:?Usage: make_note_figures_aajes.sh <run base> <outdir> [steps]}
shift 2
STEPS=${*:-flow example iterscan closure control calib}
log() { echo "[$(date '+%F %T')] $*"; }
export DIJET_SETUP_QUIET=1
set +u; source "${script_dir}/../setup.sh" < /dev/null > /dev/null 2>&1; set -u
M=${DIJET_ANA}/macros/analysis
export ROOT_INCLUDE_PATH=${OFFLINE_MAIN}/rootmacros:${DIJET_ANA}/src/dijetana:${ROOT_INCLUDE_PATH:-}
case ${RB} in /*) B=${RB} ;; *) B=${DIJET_ANA}/output/unfolding/${RB} ;; esac
R=${B}/A1_scaled/perbin/one_update_perbin
CFG=${AUAU_CONFIG}
ITERSCAN_DIR=${ITERSCAN_DIR:-${N}/w3_notefigs_20261217/iterscan_npnf/A2W_AAJES_IS}
CLOSURE_DIR=${CLOSURE_DIR:-${N}/w3_notefigs_20261217/closure_full}
CLOSURE_LABEL=${CLOSURE_LABEL:-Simulation}
CONTROL_LEGEND=${CONTROL_LEGEND:-new}
EMF_FILE=${EMF_FILE:-}
JER_FILE=${JER_FILE:-${DIJET_ANA}/output/calibrations/jer/JERSmear_dlis_2026-12-09.root}
[ -d "${R}/unfolding_hists" ] || { echo "ERROR: no run directory ${R}"; exit 1; }
[ -e "${OUT}" ] && { echo "ERROR: ${OUT} exists; not overwritten"; exit 1; }
mkdir -p "${OUT}/logs"; OUT=$(readlink -f "${OUT}")
SCR=$(mktemp -d "${TMPDIR:-/tmp}/make_note_figures_aajes.XXXXXX")
cp "${M}/crosschecks/"{comb_closure_v2_plots_v9,method_map_plots_v1,w2_xchk_xj_v2}.C "${SCR}/"
cp "${M}/figures/"{note_flow_trend_aajes_v1,note_iter_npnf_v2,note_closure_full_aajes_v2,note_control_figs_aajes_v2,note_comb_nc_bins_aajes_v1,note_calib_figs_aajes_v1}.C "${SCR}/"
cd "${SCR}"
rr() # log macro-call
{
    root -l -b -q "$2" > "${OUT}/logs/$1.log" 2>&1 || { echo "ERROR: $1, see ${OUT}/logs/$1.log"; exit 1; }
    grep "^Wrote\|^XCHK" "${OUT}/logs/$1.log" || true
}
for s in ${STEPS}
do
    case ${s} in
        flow)
            CC_NOEXT=1 rr flow_v9 "comb_closure_v2_plots_v9.C+(\"data\",\"${R}/unfolding_hists\",\"${CFG}\",\"${OUT}/flow_v9\",\"aajes_is\",\"\")"
            rr flow_trend "note_flow_trend_aajes_v1.C+(\"${OUT}/flow_v9\",\"aajes_is\",\"${CFG}\",\"${OUT}/flow_trend_data127.pdf\")" ;;
        example)
            rr example "method_map_plots_v1.C+(\"${R}\",\"${CFG}\",\"${OUT}\",8,3)" ;;
        iterscan)
            rr iterscan "note_iter_npnf_v2.C+(\"${ITERSCAN_DIR}\",\"${OUT}\")" ;;
        closure)
            rr closure "note_closure_full_aajes_v2.C+(\"${CLOSURE_DIR}\",\"${CFG}\",\"${OUT}\",\"${CLOSURE_LABEL}\")" ;;
        control)
            ( cd "${R}" && for c in 0 1 2 3
              do
                  f() { echo "${R}/unfolding_hists/unfolding_hists_AA_cent_${c}_r03_$1.root"; }
                  ENT="Nominal=$(f nominal)@${R}/uncertainties;Non-closure up=$(f COMBPT2Up);Non-closure down=$(f COMBPT2Dn)"
                  root -l -b -q "${SCR}/w2_xchk_xj_v2.C+(\"${CFG}\",\"${ENT}\",\"var_comb_nc\",\"${OUT}\",${c},\"\",1,0.7,1.3)" 2>&1 | grep "^XCHK\|^Wrote\|rror" | grep -v jer_smear | tee -a "${OUT}/var_comb_nc_means.txt" || true
              done )
            rr comb_nc_bins "note_comb_nc_bins_aajes_v1.C+(\"${CFG}\",\"${R}\",\"${OUT}\")"
            OLDL=false; [ "${CONTROL_LEGEND}" = old ] && OLDL=true
            rr control "note_control_figs_aajes_v2.C+(\"${R}\",\"${OUT}\",6,2,${OLDL})" ;;
        calib)
            [ -n "${EMF_FILE}" ] || { log "calib skipped: EMF_FILE unset"; continue; }
            rr calib "note_calib_figs_aajes_v1.C+(\"${EMF_FILE}\",\"${AAJES_FILE}\",\"${JER_FILE}\",\"${OUT}\")" ;;
        *) echo "ERROR: unknown step ${s}"; exit 1 ;;
    esac
done
log "Wrote ${OUT}"
