#!/usr/bin/env bash
# Job lists of the MDC2 UE calibration on the central towers: splits the master list of central DST_CALO_CLUSTER files into blocks.
#   make_todo_files.sh <master list> <list directory> <files per job>
# Writes <list directory>/<first segment>.list per job and <list directory>/todo.txt with lines "<first segment> <list path>".
# Existing lists in the directory are not overwritten: the script stops.
set -euo pipefail
MASTER=${1:?Usage: make_todo_files.sh <master list> <list directory> <files per job>}
LISTDIR=${2:?list directory}
PERJOB=${3:?files per job}
mkdir -p "${LISTDIR}"
LISTDIR=$(cd "${LISTDIR}" && pwd)
[ -z "$(ls -A "${LISTDIR}")" ] || { echo "ERROR: ${LISTDIR} is not empty"; exit 1; }
n=0
njobs=0
list=""
while read -r file; do
    [ -n "${file}" ] || continue
    if [ $((n % PERJOB)) -eq 0 ]; then
        seg=$(echo "${file}" | sed -E 's/.*-([0-9]+)\.root$/\1/')
        list="${LISTDIR}/${seg}.list"
        echo "${seg} ${list}" >> "${LISTDIR}/todo.txt"
        njobs=$((njobs + 1))
    fi
    echo "${file}" >> "${list}"
    n=$((n + 1))
done < "${MASTER}"
echo "${n} files in ${njobs} jobs -> ${LISTDIR}/todo.txt"
