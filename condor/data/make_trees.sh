#!/usr/bin/env bash
# Data analysis trees: the DST_CALOFITTING segments of one line of the job list -> one tree (Fun4All_DijetTree_Data.C).
#   make_trees.sh <main|nine> <line number from 0> [events, default 0 = all]
# main = the 118 runs, nine = the nine late runs; job list ("run chunk file [file ...]"), run table (payloads of the rho
# calibration per run) and output directory of the group come from configs/paths/data.env.
# Output: <tree directory>/<DATA_TREE_PREFIX>_<run>_<chunk>.root, written in the scratch directory and moved at the end,
# so a file under the final name is complete. An existing file is not overwritten.
set -eo pipefail
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export DIJET_ANA="${DIJET_ANA:-$(cd "${script_dir}/../.." && pwd)}"
GROUP=${1:?Usage: make_trees.sh <main|nine> <line> [events]}
LINE=${2:?line number}
NEV=${3:-0}
export DIJET_SETUP_QUIET=1
source "${DIJET_ANA}/setup.sh"
case "${GROUP}" in
    main) JOBLIST=${DATA_JOBS_MAIN}; RTAB=${DATA_RUNTABLE_MAIN}; OUTDIR=${DATA_TREES_MAIN} ;;
    nine) JOBLIST=${DATA_JOBS_NINE}; RTAB=${DATA_RUNTABLE_NINE}; OUTDIR=${DATA_TREES_NINE} ;;
    *) echo "ERROR: group ${GROUP} is not main or nine"; exit 1 ;;
esac
# the rho payloads of the run table are valid with calo004 only
[ "${DIJET_CDBTAG}" = calo004 ] || { echo "ERROR: the rho payloads need calo004, not ${DIJET_CDBTAG}"; exit 1; }
read -r RUN CHUNK FILES <<< "$(sed -n "$((LINE + 1))p" "${JOBLIST}")"
[ -n "${FILES}" ] || { echo "ERROR: no line ${LINE} in ${JOBLIST}"; exit 1; }
# run table: run, s-map payload, rho / UE payload, ..., flag
read -r SMAP UE FLAG <<< "$(awk -v r="${RUN}" '$1 == r { print $2, $3, $5 }' "${RTAB}")"
[ -n "${UE}" ] || { echo "ERROR: run ${RUN} not in ${RTAB}"; exit 1; }
OUT=${OUTDIR}/${DATA_TREE_PREFIX}_${RUN}_${CHUNK}.root
[ -e "${OUT}" ] && { echo "ERROR: ${OUT} exists, not overwritten"; exit 1; }
mkdir -p "${OUTDIR}"
SCR=${_CONDOR_SCRATCH_DIR:-$(mktemp -d)}
cd "${SCR}"
tr ' ' '\n' <<< "${FILES}" > in.list
echo "$(date '+%F %T') $(hostname -s) run ${RUN} chunk ${CHUNK} (${FLAG}), $(wc -l < in.list) segments, ${INSTALLDIR}, ${DIJET_CDBTAG}, GL1 ${DATA_TRIGGER_BITS}"
cat in.list
root -l -b -q "${DIJET_ANA}/macros/fun4all/data/Fun4All_DijetTree_Data.C(${NEV}, \"in.list\", \"tree.root\", \"${DATA_KNEE_PAYLOAD_DIR}\", \"${DATA_T0_FALLBACK}\", \"${SMAP}\", \"${UE}\", false, \"${DIJET_CDBTAG}\", \"counts.txt\", \"${DATA_TRIGGER_BITS}\")" 2>&1 | tee job.log
grep -q '^Done4All' job.log || { echo "ERROR: run ${RUN} chunk ${CHUNK}: no Done4All"; exit 1; }
if grep -qE 'segmentation violation|Could not open|error reading|TFile::ReadBuffer' job.log; then echo "ERROR: run ${RUN} chunk ${CHUNK}: read error in the log"; exit 1; fi
# every input entry was read
root -l -b -q "${DIJET_ANA}/condor/data/count_entries.C(\"in.list\")" > entries.log 2>&1 || { echo "ERROR: cannot count the input entries"; tail -3 entries.log; exit 1; }
NIN=$(awk '/^INPUT/ { print $2 }' entries.log)
NREAD=$(awk '/events read, run status/ { print $2 }' job.log)
if [ "${NEV}" -eq 0 ] && [ "${NIN}" != "${NREAD}" ]; then echo "ERROR: run ${RUN} chunk ${CHUNK}: ${NREAD} events read of ${NIN}"; exit 1; fi
[ -s counts.txt ] && sed "s/^/COUNT /" counts.txt
cp tree.root "${OUT}.tmp" && mv "${OUT}.tmp" "${OUT}"
echo "$(date '+%F %T') OK run ${RUN} chunk ${CHUNK} read ${NREAD} of ${NIN} size $(stat -c %s "${OUT}")"
