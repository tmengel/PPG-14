#!/usr/bin/env bash
# final_v2_xchk_run_v1.sh: variation and cross-check figures of the final_v2 chain (store final_v2_20261221) AFTER the binning
# correction of the projection, as x_J distributions with a ratio to the nominal (w2_xchk_xj_v3.C).
# Variations of the systematic recipe (JES, JER, comb level / v22 / v33 / sideband range, without the prior update) carry their OWN
# correction (h_corr_<V>_cent<c> of proj_correction_v6.root). Runs without finer unfoldings of their own (inclusive pairs, flavor mix,
# JEWEL prior, comb non-closure, mirrored response, residual JES below 25 GeV) use the NOMINAL correction of their class; their ratio
# to the nominal then differs from the uncorrected one only by the normalisation range.
# Statistical errors of the nominal: h_xj_after of proj_correction_stat_c<c>.root. Means in <outdir>/xchk_means.txt.
#   macros/analysis/crosschecks/final_v2_xchk_run_v1.sh <store> <proj_correction_v6.root> <outdir> [checks]
#     <store>   final_v2 store (read only): views/{nominal,all}, mirror_v1, b11_jes_low_v1, proj_correction_v3/stat_v1
#     checks    jes jer comb priorupdate incl flavor prior combnc mirror b11 (default: all)
# Interactive (seconds per figure). cwd = <store>/views/nominal (read_binning relative paths); compiled in a scratch copy.
set -euo pipefail
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
USAGE="Usage: final_v2_xchk_run_v1.sh <store> <proj_correction_v6.root> <outdir> [checks]"
B=$(readlink -f "${1:?${USAGE}}")
CORR=$(readlink -f "${2:?${USAGE}}")
OUT=${3:?${USAGE}}
shift 3
CHECKS=${*:-jes jer comb priorupdate incl flavor prior combnc mirror b11}
log() { echo "[$(date '+%F %T')] $*"; }
export DIJET_SETUP_QUIET=1
set +u; source "${script_dir}/../../../setup.sh" < /dev/null > /dev/null 2>&1; set -u
export ROOT_INCLUDE_PATH=${OFFLINE_MAIN}/rootmacros:${DIJET_ANA}/src/dijetana:${ROOT_INCLUDE_PATH:-}
CFG=${DIJET_ANA}/configs/unfolding_final_v2/binning_AA.config
STAT=${B}/proj_correction_v3/stat_v1
A=${B}/views/all/unfolding_hists/unfolding_hists_AA_cent
[ -d "${B}/views/nominal" ] || { echo "ERROR: no ${B}/views/nominal"; exit 1; }
[ -s "${CORR}" ] || { echo "ERROR: no ${CORR}"; exit 1; }
[ -s "${CFG}" ] || { echo "ERROR: no ${CFG}"; exit 1; }
mkdir -p "${OUT}"; OUT=$(readlink -f "${OUT}")
SCR=$(mktemp -d "${TMPDIR:-/tmp}/final_v2_xchk_run_v1.XXXXXX")
cp "${script_dir}/w2_xchk_xj_v3.C" "${SCR}/"
cd "${B}/views/nominal"
run() # tag class header entries [rlo rhi]
{
    root -l -b -q "${SCR}/w2_xchk_xj_v3.C+(\"${CFG}\",\"$4\",\"$1\",\"${OUT}\",$2,\"$3\",1,${5:-0.5},${6:-1.5})" 2>&1 | grep "^XCHK\|^Wrote\|rror" | grep -v jer_smear | tee -a "${OUT}/xchk_means.txt" || true
}
for c in 0 1 2 3
do
    [ -s "${STAT}/proj_correction_stat_c${c}.root" ] || { echo "ERROR: no ${STAT}/proj_correction_stat_c${c}.root"; exit 1; }
    K="%${CORR}::h_corr_nominal_cent${c}"
    NOM="Nominal=${A}_${c}_r03_nominal.root@${STAT}/proj_correction_stat_c${c}.root::h_xj_after${K}"
    own() { echo "${A}_${c}_r03_$1.root%${CORR}::h_corr_$1_cent${c}"; }   # variation with its own correction
    nom() { echo "$1${K}"; }                                              # run with the nominal correction
    for k in ${CHECKS}
    do
        case ${k} in
            jes)    run var_jes ${c} "" "${NOM};JES +2.6%=$(own posJES);JES -2.6%=$(own negJES)" 0.5 1.5 ;;
            jer)    run var_jer ${c} "" "${NOM};JER up=$(own posJER);JER down=$(own negJER)" 0.5 1.5 ;;
            comb)   run var_comb ${c} "" "${NOM};Level up=$(own COMBLVLUp);Level down=$(own COMBLVLDown);v_{2}^{2} up=$(own COMBFIT2Up);v_{2}^{2} down=$(own COMBFIT2Dn);v_{3}^{2} up=$(own COMBFIT3Up);v_{3}^{2} down=$(own COMBFIT3Dn);Sideband 2.0=$(own COMBSB20);Sideband 2.2=$(own COMBSB22)" 0.6 1.4 ;;
            priorupdate) run var_priorupdate ${c} "" "${NOM};Without the prior update=$(own PRIMER2_nominal)" 0.3 1.7 ;;
            incl)   run xchk_inclusive ${c} "" "${NOM/Nominal=/Nominal (exclusive)=};Inclusive pairs=$(nom ${A}_${c}_r03_INCLUSIVE.root)" 0.3 1.7 ;;
            flavor) run xchk_flavor ${c} "Response from" "Parton-tagged samples=${A}_${c}_r03_FLAVNOM.root@${STAT}/proj_correction_stat_c${c}.root::h_xj_after${K};qq share 38%=$(nom ${A}_${c}_r03_QQMIX38.root)" 0.5 1.5 ;;
            prior)  run var_prior ${c} "" "${NOM};JEWEL prior=$(nom ${A}_${c}_r03_PRIORJEWD.root)" 0.4 1.6 ;;
            combnc) run var_comb_nc ${c} "" "${NOM};Non-closure up=$(nom ${A}_${c}_r03_COMBPT2Up.root);Non-closure down=$(nom ${A}_${c}_r03_COMBPT2Dn.root)" 0.7 1.3 ;;
            mirror) run xchk_mirror ${c} "Response" "${NOM};Mirrored=$(nom ${B}/mirror_v1/views/MIRROR/unfolding_hists/unfolding_hists_AA_cent_${c}_r03_nominal.root)" 0.3 1.7 ;;
            b11)    U=${B}/b11_jes_low_v1
                    run xchk_jes_low ${c} "Residual JES below 25 GeV" "${NOM/Nominal=/Nominal (25 GeV value)=};Unity=$(nom ${U}/unity/views/all/unfolding_hists/unfolding_hists_AA_cent_${c}_r03_nominal.root);Map down to 10 GeV=$(nom ${U}/map/views/all/unfolding_hists/unfolding_hists_AA_cent_${c}_r03_nominal.root)" 0.5 1.5 ;;
        esac
    done
done
log "done; ${OUT}/xchk_means.txt"
