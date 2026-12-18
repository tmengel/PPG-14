#!/usr/bin/env bash
# After mdc2_ue_central.job: merge the 300 outputs, make the UE payload and fill a new payload directory. Interactive, minutes.
#   condor/sim/mdc2_ue_payload.sh <output directory of the jobs> <new payload directory>       (stops if a job failed or is missing, or if a file exists already)
set -eo pipefail   # no -u: the sPHENIX setup uses unset variables
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export DIJET_ANA="${DIJET_ANA:-$(cd "${script_dir}/../.." && pwd)}"
OLD=/sphenix/tg/tg01/jets/tmengel/ppg14/remake_20261206/mdc2_ue_central_v001
O=${1:?Usage: mdc2_ue_payload.sh <job output directory> <new payload directory>}
D=${2:?new payload directory}
[ ! -e "${D}" ] || { echo "ERROR: ${D} exists"; exit 1; }
"${DIJET_ANA}/macros/calibrations/mdc2_ue_central/merge.sh" ue2 "${O}"
[ -s "${O}/rho_ue_payload.root" ] || { echo "ERROR: no payload in ${O}"; tail -3 "${O}/ue2_payload.log"; exit 1; }
mkdir -p "${D}"
cp "${DIJET_ANA}/output/calibrations/sim/rho_cand4_mdc2_central_20261209/knee.txt" "${OLD}/smap_payload.root" "${O}/rho_ue_payload.root" "${D}/"
( cd "${D}" && md5sum ./*.root knee.txt > MANIFEST.md5 )
echo "OK ${D}"
