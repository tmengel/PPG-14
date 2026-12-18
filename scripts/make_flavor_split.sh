#!/usr/bin/env bash
# Cross check input: flavor split of the nominal response set (read by macros/analysis/crosschecks/xjFlavorCompare.C).
#   scripts/make_flavor_split.sh [response store, default $UNFOLD_SIM_BASE]
# Makes <store>/nom_emf_rhonf_flav: nevents.txt copied, exclusive/*_scaled.root as symbolic links to nom_emf_rhonf, then
# macros/analysis/crosschecks/split_flavor_f84.C writes the qq / qg+gg files next to the links. The input set is not touched.
# Stops if the directory exists. A few minutes.
set -euo pipefail
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export DIJET_SETUP_QUIET=1
set +u; source "${script_dir}/../setup.sh" > /dev/null; set -u
S="${1:-${UNFOLD_SIM_BASE}}"; F="${S}/nom_emf_rhonf_flav"
[ -d "${S}/nom_emf_rhonf/exclusive" ] || { echo "ERROR: no ${S}/nom_emf_rhonf/exclusive"; exit 1; }
[ -e "${F}" ] && { echo "exists, nothing done: ${F}"; exit 0; }
mkdir -p "${F}/exclusive"; cp "${S}/nom_emf_rhonf/nevents.txt" "${F}/"
for f in "${S}"/nom_emf_rhonf/exclusive/*_scaled.root; do ln -s "$(readlink -f "${f}")" "${F}/exclusive/"; done
echo "Flavor split (split_flavor_f84.C) of nom_emf_rhonf of this store; $(date '+%F %T')" > "${F}/README.txt"
scr="$(mktemp -d)"; cd "${scr}"
root -l -b -q "${DIJET_ANA}/macros/analysis/crosschecks/split_flavor_f84.C(\"${F}/exclusive\")" 2>&1 | tail -5
echo "made ${F}"
