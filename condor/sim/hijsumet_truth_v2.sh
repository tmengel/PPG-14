#!/usr/bin/env bash
# HIJING truth sum E_T of the HIJING events under the 10 embedding samples (step 4a of 12-13, ppg14 lead 25; copy of mdc2_mb_truth_v1.sh, lead 24).
# v2 (12-13, lead 24 / Tanner: truth sum E_T = "the sum eT of the particles in the towers"): hijing_truth_sumet_v2.C, adds et_truth_vtx[3] (vertex-projected tower acceptance; use [1]) and vtx_z. v1 jobs (clusters 1027840/41) removed before they started.
# One job = 400 G4Hits DSTs (lines 400 x job + 1 ... of lists/sim/hijsumet_v1/g4hits_embed_segments.list = the 18329 run-31 HIJING
# segments used by the embedding), ~3 s each (only PHHepMCGenEventMap and EventHeader are read). Join (12-13, checked beyond segment 49): HIJING segment = embedded or MDC2 tree segment / 2 and event_id = evtseq; evtseq alone repeats every 50 segments. The macro
# macros/preprocessing/ue_smearing/hijing_truth_sumet_v2.C is compiled standalone with g++ (cling fails on a HepMC2/HepMC3 dictionary clash).
#   hijsumet_truth_v2.sh <job from 0> <output directory> [files per job, default 400]
# Output <output directory>/truth_v2_<job 2>.root (tree H), complete under its name.
set -eo pipefail   # no -u: the sPHENIX setup scripts use unset variables
JOB=${1:?Usage: hijsumet_truth_v2.sh <job> <output directory> [files per job]}
OUTDIR=${2:?output directory}
NPER=${3:-400}
LIST=${TRUTH_LIST:-${DIJET_ANA:?set by the job file}/lists/sim/hijsumet_v1/g4hits_embed_segments.list}   # TRUTH_LIST: another G4Hits list (MDC2 jet segments not in the embedding: g4hits_mdc2_extra_segments.list)
source /opt/sphenix/core/bin/sphenix_setup.sh -n ana.589 > /dev/null 2>&1
log() { echo "$(date '+%F %T') $*"; }
OUT=${OUTDIR}/truth_v2_$(printf '%02d' "${JOB}").root
[ -e "${OUT}" ] && { echo "ERROR: ${OUT} exists, not overwritten"; exit 1; }
cd "${_CONDOR_SCRATCH_DIR:-$(mktemp -d)}"
sed -n "$((NPER * JOB + 1)),$((NPER * JOB + NPER))p" "${LIST}" > in.list
[ -s in.list ] || { echo "ERROR: no input lines for job ${JOB}"; exit 1; }
cp "${DIJET_ANA}/macros/preprocessing/ue_smearing/hijing_truth_sumet_v2.C" ht.cc
sed -i 's/^R__LOAD_LIBRARY.*//' ht.cc
echo 'int main( int argc, char ** argv ) { return hijing_truth_sumet_v2( argv[1], argv[2], argc > 3 ? std::atoi( argv[3] ) : 0 ); }' >> ht.cc
g++ -O2 -std=c++17 -o ht ht.cc -I"${OFFLINE_MAIN}/include" $(root-config --cflags --libs) -L"${OFFLINE_MAIN}/lib" -lphhepmc_io -lffaobjects -lHepMC > build.log 2>&1 || { echo "ERROR: build"; grep error build.log | head; exit 1; }
log "$(hostname -s) job ${JOB}: $(wc -l < in.list) G4Hits DSTs from $(head -1 in.list)"
rc=0
./ht in.list out.root > job.log 2>&1 || rc=$?
tail -1 job.log
if [ "${rc}" -ne 0 ] || ! grep -q 'events -> out.root' job.log || [ ! -s out.root ]; then
    echo "ERROR: ht exit ${rc}"; grep -v TStreamerInfo job.log | tail -20; exit 1
fi
cp out.root "${OUT}.tmp" && mv "${OUT}.tmp" "${OUT}"
log "OK ${OUT} $(stat -c %s "${OUT}")"
