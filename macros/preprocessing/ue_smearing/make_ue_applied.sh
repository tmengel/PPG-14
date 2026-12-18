#!/usr/bin/env bash
# Applied (clamped) UE terms of lead 24, 2026-12-13. Tanner 12-13 (via the CEO): "Put negative UE terms to 0": every term handed to the
#   response is max(0, value), per class and pointwise in sum E_T; the signed tables stay as they are (plots and tables show the signed values).
# Reads  <dir>/ue_mb_mb_<mode>_{class,ppg22,uesumet_core,uesumet_plain}.txt (ue_mb_terms.C), mode = unscaled, scaled.
# Writes <dir>/ue_mb_mb_<mode>_<term>_applied.txt: d -> max(0, d), s = sqrt(d), errors unchanged, a zeroed flag per row (class tables: core, plain);
#        <dir>/ueterm_A1_<mode>/ (class term) and ueterm_A2_<mode>/ (PPG22 class term): ueterm_{emb,mdc2}_nom.txt in the "UE term s0,s1,s2,s3"
#        format read by condor/sim/match.sh (classes 0-10, 10-30, 30-50, 50-90, core width; the same MB term for both chains).
# Existing outputs are not overwritten unless FORCE=1.
#   macros/preprocessing/ue_smearing/make_ue_applied.sh output/ue_smearing/ue_mb_lead24_20261213 [outdir]
set -euo pipefail
in=${1:?Usage: make_ue_applied.sh <terms dir> [outdir]}; out=${2:-${in}}
log() { echo "[$(date '+%F %T')] $*"; }
mkdir -p "${out}"
put() { [ -e "$1" ] && [ "${FORCE:-0}" != 1 ] && { echo "ERROR: $1 exists, not overwritten"; exit 1; }; cat > "$1"; }
for m in unscaled scaled; do
    for t in class ppg22; do
        src=${in}/ue_mb_mb_${m}_${t}.txt; [ -s "${src}" ] || { echo "ERROR: no ${src}"; exit 1; }
        awk -v src="$(basename "${src}")" 'NR == 1 { print "# APPLIED (clamped) version of " src ": Tanner 12-13 \"Put negative UE terms to 0\"; d -> max(0, d), s = sqrt(d); errors as in the signed table; zeroed rows marked 1 in the last two columns" }
             /^#/ { if ( $0 ~ /cent_lo/ ) print $0 " zeroed_core zeroed_plain"; else print; next }
             NF > 0 { zc = ( $5 < 0 ); zp = ( $9 < 0 ); dc = zc ? 0 : $5; dp = zp ? 0 : $9
                      printf "%s %s %.4f %s %.4f %s %.4f %s %.4f %s", $1, $2, sqrt( dc ), $4, dc, $6, sqrt( dp ), $8, dp, $10
                      if ( NF > 10 ) printf " %s", $11; printf " %d %d\n", zc, zp }' "${src}" | put "${out}/ue_mb_mb_${m}_${t}_applied.txt"
        a=$( [ "${t}" = class ] && echo A1 || echo A2 ); d=${out}/ueterm_${a}_${m}; mkdir -p "${d}"
        s=$(awk '!/^#/ && NF > 0 && n < 4 { printf "%s%.3f", ( n ? "," : "" ), $3; n++ }' "${out}/ue_mb_mb_${m}_${t}_applied.txt")
        echo "embedding chain, set nom: sigma 0.060, UE term ${s}" | put "${d}/ueterm_emb_nom.txt"
        echo "MDC2 chain, set nom: sigma 0.060, UE term ${s}" | put "${d}/ueterm_mdc2_nom.txt"
        log "${m} ${t}: ${a} term ${s}"
    done
    for w in core plain; do
        src=${in}/ue_mb_mb_${m}_uesumet_${w}.txt; [ -s "${src}" ] || { echo "ERROR: no ${src}"; exit 1; }
        awk -v src="$(basename "${src}")" 'NR == 1 { print "# APPLIED (clamped) version of " src ": Tanner 12-13 \"Put negative UE terms to 0\"; d -> max(0, d) pointwise in sum E_T, s = sqrt(d); zeroed points marked 1" }
             /^#/ { if ( $0 ~ /sumeT\[/ ) print $0 " zeroed"; else print; next }
             NF > 0 { z = ( $3 < 0 ); dd = z ? 0 : $3; printf "%7.1f %7.4f %7.4f %7.4f  %d\n", $1, sqrt( dd ), dd, $4, z }' "${src}" | put "${out}/ue_mb_mb_${m}_uesumet_${w}_applied.txt"
        log "${m} uesumet_${w}: $(awk '!/^#/ && NF { n++; z += $NF } END { print z " of " n " points zeroed" }' "${out}/ue_mb_mb_${m}_uesumet_${w}_applied.txt")"
    done
done
