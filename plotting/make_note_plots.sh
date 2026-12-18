#!/usr/bin/env bash
# make_note_plots.sh
# Figures of the PPG14 analysis note from the fixed nominal chain, with the note_*.C macros of plotting/note. Each macro is
# copied to a scratch directory and compiled with ACLiC (macro.C+), with $OFFLINE_MAIN/rootmacros (sPhenixStyle.C) and
# the installed dijetana headers (read_binning.h, histo_opps.h; ROOT_INCLUDE_PATH of setup.sh) on the include path. PDFs go to $OUT/<topic>/, one log
# per macro to $OUT/logs/. A macro whose input variable is unset or whose input is missing is skipped with a message.
# Inputs (environment variables; defaults from setup.sh and configs/analysis.config, table in plotting/README.md):
#   UNFOLD        : unfolding run directory, default ${UNFOLD_RUN_BASE}/<RESPONSE_SCHEME>/perbin/one_update_perbin
#   CONF          : config directory of that run, default configs/unfolding
#   COMB          : combinatoric directory of that run (dphi_constrained, trend), default ${COMB_DIR}
#   COMB_CLOSURE  : directory with comb_closure.root (condor/analysis/comb_closure.sh); no default
#   DATA          : directory with evtselhist_all.root, default ${DATA_MERGED}
#   MATCHED       : glob of matched trees (match.sh with MATCH_KEEP_ALL=1); no default (the nominal store keeps no matched trees)
#   SCALES_V4, RHO_V4, RHO_V4_FILE : HIJING-scale fit inputs and rho payloads of the calibration project (read only)
#   UESMEAR       : random-cone outputs cones_{data,emb,mdc2}.root; no default
#   INCL_UNFOLD   : optional inclusive-measurement unfolding run (lower panel of the truth / unfolded comparison)
#   PRELIM, SEPT  : final_hists directories of the preliminary and September results (comparison, p+p reference)
#   ITERS         : iteration index per class, default from BAYES_ITERATIONS / BAYES_ITERATIONS_C<class> of $CONF/binning_AA.config (2 -> 1111)
#   MAX_EVENTS    : events per matched-tree macro (-1 = all)
#   OUT           : output root, default $DIJET_ANA/output/plots/note
#   ONLY          : optional space-separated list of topics (e.g. ONLY="systematics results")
# Usage: source setup.sh; plotting/make_note_plots.sh
set -euo pipefail

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/note"
: "${DIJET_ANA:?source setup.sh first (DIJET_ANA unset)}"
: "${OFFLINE_MAIN:?source setup.sh first (OFFLINE_MAIN unset)}"

log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*"; }
cfg() { "${DIJET_ANA}/scripts/config_get.sh" "$1"; }

scheme="$(cfg RESPONSE_SCHEME)"
nits=""
for c in 0 1 2 3; do
    n="$(awk -F: -v k="BAYES_ITERATIONS_C${c}" '$1==k{gsub(/[ \t]/,"",$2); print $2}' "${CONF:-$DIJET_ANA/configs/unfolding}/binning_AA.config")"
    [ -n "$n" ] || n="$(awk -F: '$1=="BAYES_ITERATIONS"{gsub(/[ \t]/,"",$2); print $2}' "${CONF:-$DIJET_ANA/configs/unfolding}/binning_AA.config")"
    nits="${nits}$(( ${n:-2} - 1 ))"
done
iters_default="${nits}"
export DATA="${DATA:-${DATA_MERGED:-}}"
export UNFOLD="${UNFOLD:-${UNFOLD_RUN_BASE:-}/${scheme}/perbin/one_update_perbin}"
export CONF="${CONF:-$DIJET_ANA/configs/unfolding}"
export COMB="${COMB:-${COMB_DIR:-}}"
export MATCHED="${MATCHED:-}"
export COMB_CLOSURE="${COMB_CLOSURE:-}"
export SCALES_V4="${SCALES_V4:-/sphenix/user/tmengel/jstgtf03/calibrations/campaign_v4set/scales/fit}"
export RHO_V4="${RHO_V4:-/sphenix/user/tmengel/jstgtf03/calibrations/rho_ue_cdb_v4}"
export RHO_V4_FILE="${RHO_V4_FILE:-jet_rho_ue_calib_run2auau_v4_054918_054974.root}"
export UESMEAR="${UESMEAR:-}"
export INCL_UNFOLD="${INCL_UNFOLD:-}"
export PRELIM="${PRELIM:-$DIJET_ANA/../results/preliminary/final_hists}"
export SEPT="${SEPT:-$DIJET_ANA/../results/september/final_hists}"
export SUBEFF_FILE="${SUBEFF_FILE:-${UNFOLD_EFF_FILE:-}}"
export ITERS="${ITERS:-${iters_default}}"
export MAX_EVENTS="${MAX_EVENTS:-200000}"
export OUT="${OUT:-$DIJET_ANA/output/plots/note}"
export DIJET_ANA OFFLINE_MAIN
ONLY="${ONLY:-}"
mkdir -p "$OUT/logs" "${SCRATCH:-${TMPDIR:-/tmp}}"
scratch="$(mktemp -d "${SCRATCH:-${TMPDIR:-/tmp}}/note_plots.XXXXXX")"   # own directory, removed at the end
n_ok=0
n_skip=0
n_fail=0

# expand '$VAR' references of a single-quoted argument string from the exported environment
expand() { printf '%s' "$1" | envsubst; }

# run_macro <topic> <macro> '<root args>' ['<required path or glob>' ...]
run_macro()
{
    local section=$1 macro=$2 args req p
    args="$(expand "$3")"
    shift 3
    if [[ -n "$ONLY" && " $ONLY " != *" $section "* ]]; then
        return 0
    fi
    for req in "$@"; do
        for v in $( grep -o '\$[A-Za-z_][A-Za-z_0-9]*' <<< "$req" | tr -d '$' ); do
            if [[ -z "${!v:-}" ]]; then
                log "SKIP $section/$macro: $v is unset"
                n_skip=$(( n_skip + 1 ))
                return 0
            fi
        done
        p="$(expand "$req")"
        if ! compgen -G "$p" > /dev/null; then
            log "SKIP $section/$macro: input missing: $p"
            n_skip=$(( n_skip + 1 ))
            return 0
        fi
    done
    mkdir -p "$OUT/$section"
    cp "$script_dir/$macro.C" "$scratch/"
    local lg="$OUT/logs/${section}_${macro}_$(( n_ok + n_fail )).log"
    log "RUN  $section/$macro ($args)"
    local rc=0
    ( cd "$scratch" && root -l -b -q \
        -e "gSystem->AddIncludePath(\"-I$OFFLINE_MAIN/rootmacros\");" \
        "$scratch/$macro.C+($args)" ) > "$lg" 2>&1 || rc=$?
    if [[ $rc -ne 0 ]] || grep -q "^Error in <ACLiC>" "$lg"; then
        echo "ERROR: $section/$macro failed (exit $rc), log $lg"
        n_fail=$(( n_fail + 1 ))
    else
        grep "^Wrote" "$lg" | sed 's/^/    /' || true
        n_ok=$(( n_ok + 1 ))
    fi
}

log "OUT=$OUT  UNFOLD=${UNFOLD:-<unset>}  ITERS=$ITERS"
if [[ -z "$UNFOLD" ]]; then
    log "UNFOLD is unset: every figure that needs the unfolding run (comb, systematics, results, unfolding, closure,"
    log "comparison to the preliminary) is skipped. Set UNFOLD=<run directory> to make them."
fi

# --- event selection (Sec. event selection; replaces fig:banana_cut)
run_macro event_selection note_event_selection '"$DATA/evtselhist_all.root","$OUT/event_selection","rho"' '$DATA/evtselhist_all.root'

# --- sub-leading jet efficiency (fig:sub_eff)
run_macro subeff note_sub_eff '"$SUBEFF_FILE","$OUT/subeff"' '$SUBEFF_FILE'

# --- combinatoric subtraction (fig:comb_result, fig:cpt1_25-30_*, fig:2d_*, fig:fitrangescan replacement, fig:combdef)
run_macro combsub       note_comb_dphi     '"$UNFOLD/unfolding_hists","$CONF","$COMB","$OUT/combsub","all",7,"01"' '$UNFOLD/unfolding_hists' '$CONF/binning_AA.config' '$COMB/dphi_constrained'
run_macro data_comb_sub note_signal_2d     '"$UNFOLD/unfolding_hists","$OUT/data_comb_sub"' '$UNFOLD/unfolding_hists'
run_macro combsub       note_flow_trend    '"$COMB/trend/v22_trend/v22_trend.txt","$COMB/trend/a3_allpt1/a3_trend_allpt1.txt,$COMB/trend/a3_allpt1/a3_trend_allpt1.txt,$COMB/trend/a3_allpt1_l5/a3_trend_allpt1.txt","$CONF/binning_AA.config","$OUT/combsub"' '$COMB/trend/v22_trend/v22_trend.txt' '$CONF/binning_AA.config'
run_macro sim_closure   note_comb_closure  '"$COMB_CLOSURE/comb_closure.root","$OUT/sim_closure",7' '$COMB_CLOSURE/comb_closure.root'
run_macro combsub_sys   note_comb_data_sim '"$UNFOLD/unfolding_hists","$CONF","$COMB","$COMB_CLOSURE/comb_closure.root","$OUT/combsub_sys"' '$UNFOLD/unfolding_hists' '$COMB_CLOSURE/comb_closure.root'

# --- simulation: matching, JES / JER, HIJING scaling, rho payloads, random cones
run_macro matching     note_matching_eff '"$MATCHED","$OUT/matching","",$MAX_EVENTS' '$MATCHED'
run_macro jes          note_jes_response '"$MATCHED","$OUT/jes","",$MAX_EVENTS' '$MATCHED'
run_macro hijing_scale note_hijing_scale '"$SCALES_V4/data/all.root","","$SCALES_V4/data/hijing_emb.root","$OUT/hijing_scale","",1.00,1.29,1.32' '$SCALES_V4/data/all.root' '$SCALES_V4/data/hijing_emb.root'
run_macro hijing_scale note_hijing_scale '"$SCALES_V4/data/all.root","","$SCALES_V4/data/hijing_mb.root","$OUT/hijing_scale","_mdc2",1.03,1.29,1.34' '$SCALES_V4/data/all.root' '$SCALES_V4/data/hijing_mb.root'
run_macro rho          note_rho_weight   '"$RHO_V4/JET_RHO_UE_CALIB/$RHO_V4_FILE","$OUT/rho","",5,"Internal"' '$RHO_V4/JET_RHO_UE_CALIB/$RHO_V4_FILE'
run_macro rho          note_rho_weight   '"$DIJET_ANA/output/calibrations/sim/rho_v4_emb_scaled_20261211/rho_ue_payload_emb_scaled_v4.root","$OUT/rho","_emb",5,"Simulation","PYTHIA 8 + HIJING Au+Au #sqrt{s_{NN}} = 200 GeV"' '$DIJET_ANA/output/calibrations/sim/rho_v4_emb_scaled_20261211/rho_ue_payload_emb_scaled_v4.root'
run_macro jer          note_rc_cones     '"$UESMEAR/cones_data.root","$UESMEAR/cones_emb.root","$UESMEAR/cones_mdc2.root","$OUT/jer"' '$UESMEAR/cones_data.root' '$UESMEAR/cones_emb.root' '$UESMEAR/cones_mdc2.root'

# --- unfolding (fig:priorreweight, fig:iterationtune, fig:truthunfoldcompare)
run_macro unfolding note_reweight_validation  '"$UNFOLD","$OUT/unfolding"' '$UNFOLD/unfolding_hists/reweight_validation_AA_cent_0_r03.root'
run_macro unfolding note_iteration_tune       '"$UNFOLD","$OUT/unfolding","$ITERS"' '$UNFOLD/priorscan/final_iteration_cent0.txt'
for c in 0 1 2 3; do
    run_macro unfolding note_truth_unfold_compare "\"\$UNFOLD\",\"\$CONF/binning_AA.config\",\"\$OUT/unfolding\",$c,\"\$ITERS\",\"\$INCL_UNFOLD\"" "\$UNFOLD/response_matrices/response_matrix_AA_cent_${c}_r03_PRIMER1_nominal.root" '$CONF/binning_AA.config'
done

# --- closure (fig:fullclosure, fig:halfclosure); needs the FULL / HALF passes of the run
for k in FULL HALF; do
    run_macro closure note_closure "\"\$UNFOLD\",\"\$CONF/binning_AA.config\",\"\$OUT/closure\",\"$k\",\"\$ITERS\"" "\$UNFOLD/response_matrices/response_matrix_AA_cent_0_r03_${k}_nominal.root"
done

# --- systematics (fig:jessys, fig:jersys, fig:combsys, fig:priorsys, fig:allsys); writes note_xj_result.root used below
run_macro systematics note_sys_variations '"$UNFOLD","$CONF/binning_AA.config","$OUT/systematics","$ITERS","mean",1' '$UNFOLD/response_matrices' '$CONF/binning_AA.config'

# --- results (fig:dxjdpair, fig:dxjdpairall); p+p reference = preliminary p+p (no new p+p unfolding)
run_macro results note_final_xj '"$OUT/systematics/note_xj_result.root","$CONF/binning_AA.config","$OUT/results","$PRELIM/final_hists_AA_cent_0_r03.root",1,1' '$OUT/systematics/note_xj_result.root' '$CONF/binning_AA.config'

# --- appendix: comparison to the preliminary and September results (fig:prelimcomp, fig:sysprelimcomp)
run_macro prelim_comp note_prelim_comp '"$OUT/systematics/note_xj_result.root","$PRELIM","$OUT/prelim_comp","$SEPT",1,1' '$OUT/systematics/note_xj_result.root' '$PRELIM/final_hists_AA_cent_0_r03.root'

# The flavor comparison is macros/analysis/crosschecks/xjFlavorCompare.C on an XCHECK=flavor run; it is not run here.

rm -rf "$scratch"
log "done: $n_ok run, $n_skip skipped, $n_fail failed. PDFs in $OUT/<topic>/, logs in $OUT/logs/"
[[ $n_fail -eq 0 ]]
