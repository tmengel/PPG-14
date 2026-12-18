#!/usr/bin/env bash
# Several runs of the per-run data pass in one condor job (no job of a few minutes): perrun.sh for every run of the list.
#   perrun_group.sh <main|nine> <run>[,<run>...]
# A failed run does not stop the others; the exit code is then 1.
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
GROUP=${1:?Usage: perrun_group.sh <main|nine> <run>[,<run>...]}
RUNS=${2:?Usage: perrun_group.sh <main|nine> <run>[,<run>...]}
rc=0; top=${_CONDOR_SCRATCH_DIR:-$(mktemp -d)}
for r in ${RUNS//,/ }; do
    mkdir -p "${top}/${r}" && ( cd "${top}/${r}" && _CONDOR_SCRATCH_DIR="${top}/${r}" "${script_dir}/perrun.sh" "${GROUP}" "${r}" ) || { echo "ERROR: run ${r} failed"; rc=1; }
    rm -rf "${top:?}/${r}"
done
exit ${rc}
