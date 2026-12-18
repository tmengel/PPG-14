#!/bin/bash
# Create (or complete) an unfolding run directory. The unfolding macros read and write paths relative to the
# current directory (unfolding_hists/, response_matrices/, ...), so every configuration runs in its own directory
# and the code stays in macros/analysis.
#   make_rundir.sh <run directory> [efficiency file, default $UNFOLD_EFF_FILE]
# Copies the two static inputs every macro opens: jer/jer_smear_functions.root and
# unfolding_hists/probability_hists_AA_r03.root (sub-leading jet efficiency). Existing files are kept.
[ -n "${DIJET_ANA:-}" ] || { echo "source setup.sh first"; exit 1; }
RUN="${1:?usage: make_rundir.sh <run directory> [efficiency file]}"; EFF="${2:-${UNFOLD_EFF_FILE}}"
for d in unfolding_hists response_matrices centrality vertex sumeT uncertainties unfolding_plots jer logs; do mkdir -p "${RUN}/${d}" || exit 1; done
[ -s "${UNFOLD_JER_FILE}" ] && [ -s "${EFF}" ] || { echo "missing ${UNFOLD_JER_FILE} or ${EFF}"; exit 1; }
[ -e "${RUN}/jer/jer_smear_functions.root" ] || cp "${UNFOLD_JER_FILE}" "${RUN}/jer/jer_smear_functions.root" || exit 1
[ -e "${RUN}/unfolding_hists/probability_hists_AA_r03.root" ] || cp "${EFF}" "${RUN}/unfolding_hists/probability_hists_AA_r03.root" || exit 1
echo "run directory ${RUN}"
