#!/usr/bin/env bash
# Build and install the local packages of the chain into full-analysis/install/<release> (default ana.589):
#   ./build.sh            all packages, in dependency order
#   ./build.sh myana      one or several packages
# Packages (all autotools, -Wall -Werror -Wextra -Wshadow):
#   jetbase jetbackground rhouecalib   src/coresoftware_cand6 (rho calibration, candidate 6)
#   myana                              tree maker AnaTreev3, AnaUtils, HIJING tower scaling
#   mbskim rhocalsel                   minimum-bias skim and selection of the rho calibration
#   embedana                           HIJING tower loader and EPD geometry of the MDC2 chain
#   dijetana                           headers shared by the macros (<dijetana/read_binning.h>, ...)
# RooUnfold is the library of the release; there is no local build.
# The script sets its own environment (release + this prefix only), so nothing links against another install.
# Each package is built from a copy of its sources in build/<release>/<package>/src (autogen.sh writes into the
# source directory), objects in build/<release>/<package>/obj; build/ is not tracked.
set -eo pipefail
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
release="${DIJET_RELEASE:-ana.589}"
prefix="${script_dir}/install/${release}"
build_base="${script_dir}/build/${release}"
n_jobs="${BUILD_JOBS:-4}"

log() { echo "[$(date '+%F %T')] $*"; }

mkdir -p "${prefix}"
source /opt/sphenix/core/bin/sphenix_setup.sh -n "${release}"
source "${OPT_SPHENIX}/bin/setup_local.sh" "${prefix}"

cs_root="${script_dir}/src/coresoftware_cand6"
declare -A src_dir
src_dir[jetbase]="${cs_root}/offline/packages/jetbase"
src_dir[jetbackground]="${cs_root}/offline/packages/jetbackground"
src_dir[rhouecalib]="${cs_root}/calibrations/jets/rho_ue_calib"
src_dir[myana]="${script_dir}/src/myana"
src_dir[mbskim]="${script_dir}/src/mbskim"
src_dir[rhocalsel]="${script_dir}/src/rhocalsel"
src_dir[embedana]="${script_dir}/src/embedana"
src_dir[dijetana]="${script_dir}/src/dijetana"

packages=( "$@" )
if [ ${#packages[@]} -eq 0 ]
then
    packages=( jetbase jetbackground rhouecalib myana mbskim rhocalsel embedana dijetana )
fi

for pkg in "${packages[@]}"
do
    [ -n "${src_dir[$pkg]:-}" ] || { echo "ERROR: unknown package ${pkg}"; exit 1; }
    bdir="${build_base}/${pkg}"
    rm -rf "${bdir}/src"
    mkdir -p "${bdir}/src" "${bdir}/obj"
    cp -r "${src_dir[$pkg]}"/. "${bdir}/src/"
    cd "${bdir}/obj"
    log "${pkg}: building from ${src_dir[$pkg]}"
    ../src/autogen.sh --prefix="${prefix}" > autogen.log 2>&1 || { echo "ERROR: autogen failed, see ${bdir}/obj/autogen.log"; exit 1; }
    make -j"${n_jobs}" > make.log 2>&1 || { echo "ERROR: make failed, see ${bdir}/obj/make.log"; grep -E 'error' make.log | head; exit 1; }
    make install > install.log 2>&1 || { echo "ERROR: install failed, see ${bdir}/obj/install.log"; exit 1; }
    log "${pkg}: installed in ${prefix}"
done
