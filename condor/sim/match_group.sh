#!/usr/bin/env bash
# Runs match.sh over several samples in one condor job, so that the short embedded samples make jobs of 20 min or more.
# Each sample gets its own scratch subdirectory. Stops at the first failing sample.
#   match_group.sh <nom|jerUp|jerDn> <Sample1+Sample2+...>
set -euo pipefail
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SET=${1:?Usage: match_group.sh <set> <Sample1+Sample2+...>}
LIST=${2:?samples}
log() { echo "[$(date '+%F %T')] $*"; }
BASE=${_CONDOR_SCRATCH_DIR:-$(mktemp -d)}
for s in ${LIST//+/ }; do
    log "start ${s}"
    mkdir -p "${BASE}/${s}"
    _CONDOR_SCRATCH_DIR="${BASE}/${s}" bash "${script_dir}/match.sh" "${SET}" "${s}" || { echo "ERROR: match_group.sh ${s} failed"; exit 1; }
    log "done ${s}"
done
