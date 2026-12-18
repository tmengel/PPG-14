#!/usr/bin/env bash
# compare_root.sh: content comparison of two ROOT files or of two directories of ROOT files (same relative names) with
# scripts/root_digest.C (bit-exact histogram contents and errors, tree leaves; independent of write date and compression).
# Usage: compare_root.sh <file or directory A> <file or directory B> [name pattern, default *.root]
# Output: one line per file, "SAME" or "DIFF" (with the first differing objects), and a summary line; exit 1 if anything differs.
# Needs the environment of setup.sh. Used for the reproduction test (docs/REPRODUCTION.md).
set -uo pipefail
A=${1:?Usage: compare_root.sh <A> <B> [pattern]}; B=${2:?B}; PAT=${3:-*.root}
: "${DIJET_ANA:?source setup.sh first}"; A=$(readlink -f "${A}"); B=$(readlink -f "${B}")
W=$(mktemp -d); cp "${DIJET_ANA}/scripts/root_digest.C" "${W}/"; cd "${W}" || exit 1
digest() { root -l -b -q -e 'gSystem->Load("libRooUnfold")' "root_digest.C+(\"$1\")" 2> /dev/null | grep "^OBJ" | sort; }
if [ -f "${A}" ]; then LIST="."; else LIST=$(cd "${A}" && find -L . -name "${PAT}" -type f | sort); fi
nsame=0; ndiff=0
for f in ${LIST}
do
    a="${A}/${f}"; b="${B}/${f}"; [ "${f}" = "." ] && { a="${A}"; b="${B}"; }
    if [ ! -s "${b}" ]; then echo "DIFF ${f}: missing in B"; ndiff=$((ndiff + 1)); continue; fi
    digest "${a}" > a.txt; digest "${b}" > b.txt
    if [ -s a.txt ] && cmp -s a.txt b.txt; then echo "SAME ${f} ($(wc -l < a.txt) objects)"; nsame=$((nsame + 1))
    else echo "DIFF ${f}"; diff a.txt b.txt | head -6; ndiff=$((ndiff + 1)); fi
done
echo "compare_root: ${nsame} same, ${ndiff} different"
[ ${ndiff} -eq 0 ]
