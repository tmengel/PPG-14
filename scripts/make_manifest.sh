#!/usr/bin/env bash
# make_manifest.sh: writes docs/MANIFEST.tsv, one row per file of full-analysis/ against a baseline commit.
#   file    path below full-analysis/ ("-" for a removed file)
#   origin  path below full-analysis/ at the baseline commit ("-" for a new file)
#   state   identical | modified | renamed | renamed+modified | new | removed
#   md5     of the file as it is now (of the baseline blob for a removed file)
# Renames are found by git's similarity detection (>= 40 %) on a temporary index, so the index of the repository is not
# touched; ignored files (install, build) and untracked files below output/ (run directories, benchmark records) are not listed. Usage: scripts/make_manifest.sh [baseline commit]
set -euo pipefail
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
top="$(cd "${script_dir}/.." && pwd)"
base="${1:-1494530}"
out="${top}/docs/MANIFEST.tsv"

cd "$(git -C "${top}" rev-parse --show-toplevel)"
prefix="$(git -C "${top}" rev-parse --show-prefix)"
tmp_index="$(mktemp /tmp/manifest_index.XXXXXX)"
tmp_rows="$(mktemp /tmp/manifest_rows.XXXXXX)"
export GIT_INDEX_FILE="${tmp_index}"
git read-tree "${base}"
git add -A -- "${prefix}"

blob_md5() { git cat-file blob "${base}:$1" | md5sum | cut -d' ' -f1; }
file_md5() { md5sum "$1" | cut -d' ' -f1; }

git diff --cached -M40% --name-status "${base}" -- "${prefix}" | while IFS=$'\t' read -r st a b; do
    case "${st}" in
        A)    printf '%s\t-\tnew\t%s\n' "${a#"${prefix}"}" "$(file_md5 "${a}")" ;;
        D)    printf -- '-\t%s\tremoved\t%s\n' "${a#"${prefix}"}" "$(blob_md5 "${a}")" ;;
        M)    printf '%s\t%s\tmodified\t%s\n' "${a#"${prefix}"}" "${a#"${prefix}"}" "$(file_md5 "${a}")" ;;
        R100) printf '%s\t%s\trenamed\t%s\n' "${b#"${prefix}"}" "${a#"${prefix}"}" "$(file_md5 "${b}")" ;;
        R*)   printf '%s\t%s\trenamed+modified\t%s\n' "${b#"${prefix}"}" "${a#"${prefix}"}" "$(file_md5 "${b}")" ;;
        *)    printf '%s\t%s\t%s\t-\n' "${a#"${prefix}"}" "${b:-${a}}" "${st}" ;;
    esac
done > "${tmp_rows}"

# files that did not change
git diff --cached -M40% --name-only "${base}" -- "${prefix}" | sort > "${tmp_rows}.changed"
git ls-files -- "${prefix}" | sort | comm -23 - "${tmp_rows}.changed" | while read -r f; do
    printf '%s\t%s\tidentical\t%s\n' "${f#"${prefix}"}" "${f#"${prefix}"}" "$(file_md5 "${f}")"
done >> "${tmp_rows}"

{
    printf 'file\torigin\tstate\tmd5\n'
    sort -t$'\t' -k3,3 -k1,1 -k2,2 "${tmp_rows}" | grep -v $'^docs/MANIFEST.tsv\t'
} | awk -F'\t' '!( $3 == "new" && $1 ~ /^output\// )' > "${out}"
unset GIT_INDEX_FILE
cut -f3 "${out}" | tail -n +2 | sort | uniq -c
echo "Wrote ${out}"
