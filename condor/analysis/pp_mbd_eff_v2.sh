#!/usr/bin/env bash
# pp_mbd_eff_v2.sh (2026-12-29; v1 with macros/analysis/crosschecks/pp_mbd_eff_v2.C: "pass" = the full event selection of the p+p response): fills of macros/analysis/crosschecks/pp_mbd_eff_v2.C (MBD efficiency of truth dijets in p+p against x_J)
# for the seven PYTHIA samples of D. Lis (read only), stitched on the hardest R = 0.4 truth jet at the boundaries of the p+p config,
# then the merge with the cross sections of that config. One job, the samples in sequence (inputs staged to scratch).
# Usage: pp_mbd_eff_v2.sh            (PPMBD_OUT: new directory on tg01, required)
set -euo pipefail
log() { echo "$(date '+%F %T') pp_mbd_eff: $*"; }
die() { echo "ERROR: pp_mbd_eff_v2 $*"; exit 1; }
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export DIJET_ANA="$(cd "${script_dir}/../.." && pwd)" DIJET_SETUP_QUIET=1
set +u; source "${DIJET_ANA}/setup.sh" > /dev/null || die "setup.sh"; source "${DIJET_ANA}/configs/paths/pp.env"; set -u
: "${PPMBD_OUT:?PPMBD_OUT not set}"
mkdir -p "${PPMBD_OUT}/fill"
W=${_CONDOR_SCRATCH_DIR:-$(mktemp -d /tmp/ppmbd.XXXXXX)}; cp "${DIJET_ANA}/macros/analysis/crosschecks/pp_mbd_eff_v2.C" "${W}/"; cd "${W}"
# sample : lower stitching edge : upper edge : cross section [b]  (configs/unfolding_pp_lead26_v1/emf_div/binning_AA.config)
SAMPLES="8:8:14:1.3878e-5 12:14:22:1.4903e-6 20:22:33:6.2623e-8 30:33:42:2.5298e-9 40:42:52:1.3553e-10 50:52:62:7.3113e-12 60:62:1e9:3.3261e-13"
LIST=""
for it in ${SAMPLES}
do
    IFS=: read -r s lo hi xs <<< "${it}"
    out=${PPMBD_OUT}/fill/pp_mbd_eff_jet${s}.root
    if [ ! -s "${out}" ]; then
        in=$(printf "${PP_SIM_PATTERN}" "${s}"); [ -s "${in}" ] || die "missing ${in}"
        cp "${in}" in.root || die "stage-in ${in}"
        root -l -b -q "pp_mbd_eff_v2.C+(\"in.root\",\"out_${s}.root\",${lo},${hi})" > "fill_${s}.log" 2>&1 || { tail -n 5 "fill_${s}.log"; die "fill jet${s}"; }
        grep -q "^Wrote " "fill_${s}.log" || die "fill jet${s} did not finish"
        cp "out_${s}.root" "${out}.tmp" && mv "${out}.tmp" "${out}"; rm -f in.root
        log "jet${s} done"
    fi
    LIST="${LIST}${out}:${xs};"
done
root -l -b -q -e ".L pp_mbd_eff_v2.C+" -e "pp_mbd_eff_merge_v2(\"${LIST}\",\"merged.root\")" > merge.log 2>&1 || { tail -n 5 merge.log; die "merge"; }
cp merge.log "${PPMBD_OUT}/pp_mbd_eff_v2.txt"; cp merged.root "${PPMBD_OUT}/pp_mbd_eff_v2.root.tmp" && mv "${PPMBD_OUT}/pp_mbd_eff_v2.root.tmp" "${PPMBD_OUT}/pp_mbd_eff_v2.root"
log "done"
