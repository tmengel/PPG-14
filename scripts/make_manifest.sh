#!/usr/bin/env bash
# make_manifest.sh: writes docs/MANIFEST.tsv, one row per tracked file of this repository.
#   file    path below the repository root
#   md5     of the file as it is in the working tree; "link:<target>" for a symbolic link
# The manifest itself is not listed. Check a checkout against it with
#   tail -n +2 docs/MANIFEST.tsv | grep -v "link:" | awk -F'\t' '{ print $2"  "$1 }' | md5sum -c --quiet
# Usage: scripts/make_manifest.sh
set -euo pipefail
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
top="$(cd "${script_dir}/.." && pwd)"
out="${top}/docs/MANIFEST.tsv"

cd "${top}"
{
    printf 'file\tmd5\n'
    git ls-files | LC_ALL=C sort | grep -v '^docs/MANIFEST.tsv$' | while read -r f; do
        if [ -L "${f}" ]; then
            printf '%s\tlink:%s\n' "${f}" "$(readlink "${f}")"
        else
            printf '%s\t%s\n' "${f}" "$(md5sum "${f}" | cut -d' ' -f1)"
        fi
    done
} > "${out}.tmp"
mv "${out}.tmp" "${out}"
echo "Wrote ${out} ($(( $(wc -l < "${out}") - 1 )) files)"
