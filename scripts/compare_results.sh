#!/usr/bin/env bash
# compare_results.sh: compares the output of macros/analysis/make_final_results.sh with a published result directory (same layout:
# sys/, pp/, figures/, paper/). Three kinds of comparison:
#   text tables  the sequence of numbers in each file; words, spacing, input paths, comment lines and numbers that are part of a
#                word (macro and file versions such as "v14") are ignored
#   ROOT files   object by object with scripts/root_digest.C (bit-exact contents and errors); text objects (TNamed, e.g. a readme
#                that names the macro) are compared separately: if only they differ the file is "SAME (text)"
#   PDFs         rendered at 60 dpi with ghostscript and compared pixel by pixel
# Files only in the published directory that the driver does not make (records of cross checks) are listed as "not made".
# Usage: scripts/compare_results.sh <driver output> <published directory>
# Output: one line per file (SAME / DIFF / not made) and a summary; exit 1 if anything differs. Needs the environment of setup.sh.
set -uo pipefail
NEW=$(readlink -f "${1:?Usage: compare_results.sh <driver output> <published directory>}")
PUB=$(readlink -f "${2:?Usage: compare_results.sh <driver output> <published directory>}")
: "${DIJET_ANA:?source setup.sh first}"
W=$(mktemp -d); cp "${DIJET_ANA}/scripts/root_digest.C" "${W}/"

# names in the published directory that differ from the driver's
newname()
{
    local f="$1"
    f="${f/_final_v2_v14_20261229/}"
    f="${f/paper_model_curves_v2.root/paper_model_curves.root}"
    f="${f/_v11.pdf/.pdf}"; f="${f/_v11.txt/.txt}"
    f="${f/dxj_vs_raa_v5.pdf/dxj_vs_raa.pdf}"
    echo "${f}"
}
numbers() { grep -v '^#' "$1" | sed -E 's#(/[^ ,;:]+)+##g' | perl -ne 'print "$1\n" while /(?<![A-Za-z_0-9.])([-+]?[0-9]+(?:\.[0-9]+)?(?:[eE][-+]?[0-9]+)?)(?![A-Za-z_0-9])/g' ; }
pages() { ( cd "${W}" && rm -f p_*.png && gs -q -dNOPAUSE -dBATCH -dSAFER -sDEVICE=png16m -r60 -o p_%03d.png "$1" > /dev/null 2>&1 && md5sum p_*.png | awk '{print $1}' ) ; }
digest() { ( cd "${W}" && root -l -b -q -e 'gSystem->Load("libRooUnfold")' "root_digest.C+(\"$1\")" 2> /dev/null | grep "^OBJ" | sort ); }

nsame=0; ndiff=0; nmiss=0; text=""
for p in $(cd "${PUB}" && find . -type f \( -name '*.txt' -o -name '*.root' -o -name '*.pdf' \) | sort)
do
    n="$(newname "${p}")"; a="${PUB}/${p}"; b="${NEW}/${n}"
    if [ ! -e "${b}" ]; then echo "not made  ${p}"; nmiss=$((nmiss + 1)); continue; fi
    case "${p}" in
        *.txt)  numbers "${a}" > "${W}/a"; numbers "${b}" > "${W}/b"; how="$(wc -l < "${W}/a") numbers" ;;
        *.root) digest "${a}" > "${W}/da"; digest "${b}" > "${W}/db"
                grep -v ' TNamed ' "${W}/da" > "${W}/a"; grep -v ' TNamed ' "${W}/db" > "${W}/b"
                if ! cmp -s <(grep ' TNamed ' "${W}/da") <(grep ' TNamed ' "${W}/db"); then text=" (text)"; fi
                how="$(wc -l < "${W}/da") objects" ;;
        *.pdf)  pages "${a}" > "${W}/a"; pages "${b}" > "${W}/b"; how="$(wc -l < "${W}/a") pages" ;;
    esac
    if [ -s "${W}/a" ] && cmp -s "${W}/a" "${W}/b"; then echo "SAME${text:-}      ${p} (${how})"; nsame=$((nsame + 1))
    else echo "DIFF      ${p} -> ${n}"; diff "${W}/a" "${W}/b" | head -4; ndiff=$((ndiff + 1)); fi
    text=""
done
echo "compare_results: ${nsame} same, ${ndiff} different, ${nmiss} not made by the driver"
rm -f "${W}"/*; rmdir "${W}"
[ ${ndiff} -eq 0 ]
