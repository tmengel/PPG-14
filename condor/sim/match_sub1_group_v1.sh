#!/usr/bin/env bash
# match_sub1_group_v1.sh (2026-12-22): match_aajes_group_v1.sh calling match_sub1_v1.sh (collection JET_COLL, default sub1).
# Header of match_aajes_group_v1.sh (2026-12-17): match_aajes_v1.sh over several samples in one condor job (jobs of
# 20 min or more), one scratch subdirectory per sample; stops at the first failure. Port of condor_rw/cand_match_group_v1.sh.
#   match_sub1_group_v1.sh <nom|jerUp|jerDn> <Sample1+Sample2+...>
set -euo pipefail
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SET=${1:?Usage: match_sub1_group_v1.sh <set> <Sample1+Sample2+...>}; LIST=${2:?samples}
log() { echo "[$(date '+%F %T')] $*"; }
BASE=${_CONDOR_SCRATCH_DIR:-$(mktemp -d)}
for s in ${LIST//+/ }
do
    log "start ${s}"; mkdir -p "${BASE}/${s}"
    _CONDOR_SCRATCH_DIR="${BASE}/${s}" bash "${script_dir}/match_sub1_v1.sh" "${SET}" "${s}" || { echo "ERROR: match_sub1_group_v1 ${s} failed"; exit 1; }
    log "done ${s}"
done
