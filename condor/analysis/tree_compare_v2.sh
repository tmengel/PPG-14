#!/usr/bin/env bash
# tree_compare_v2.sh (2026-12-22): macros/analysis/crosschecks/tree_compare_v2.C on two files, as a job (large trees).
# Usage: tree_compare_v2.sh <file a> <file b> <output txt> [tree, default T]
set -o pipefail
A=${1:?file a}; B=${2:?file b}; OUT=${3:?output txt}; T=${4:-T}
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export DIJET_ANA="$(cd "${script_dir}/../.." && pwd)" DIJET_SETUP_QUIET=1
source "${DIJET_ANA}/setup.sh" > /dev/null || { echo "ERROR: setup.sh"; exit 1; }
[ -e "${OUT}" ] && { echo "ERROR: ${OUT} exists"; exit 1; }
root -l -b -q "${DIJET_ANA}/macros/analysis/crosschecks/tree_compare_v2.C(\"${A}\",\"${B}\",\"${T}\")" > "${OUT}.tmp" 2>&1
rc=$?
grep "TREECMP\|  column" "${OUT}.tmp" > "${OUT}"; cat "${OUT}"; rm -f "${OUT}.tmp"
echo "$(date '+%F %T') tree_compare: root exit ${rc}"
