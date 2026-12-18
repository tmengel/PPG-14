#!/usr/bin/env bash
# Value of a key of the analysis config for shell scripts:
#   config_get.sh <KEY> [file]
# Reads $ANALYSIS_CONFIG_OVERRIDE first (if set), then $ANALYSIS_CONFIG (or the file given). "%02d" in a value is
# replaced by 10 x JET_RADIUS. A missing key is an error (exit 9): there are no defaults.
set -euo pipefail
key="${1:?Usage: config_get.sh <KEY> [file]}"
files=( "${2:-${ANALYSIS_CONFIG:?ANALYSIS_CONFIG is not set (source setup.sh)}}" )
[ -n "${2:-}" ] || [ -z "${ANALYSIS_CONFIG_OVERRIDE:-}" ] || files=( "${ANALYSIS_CONFIG_OVERRIDE}" "${files[@]}" )
lookup() { sed -n "s/^${1}:[[:space:]]*//p" "${2}" | head -1 | sed 's/[[:space:]]*$//'; }
for f in "${files[@]}"
do
    if grep -q "^${key}:" "${f}"
    then
        value="$(lookup "${key}" "${f}")"
        case "${value}" in
            *%02d*)
                radius=""
                for g in "${files[@]}"; do [ -n "${radius}" ] || radius="$(lookup JET_RADIUS "${g}")"; done
                tag="$(awk -v r="${radius}" 'BEGIN{printf "%02d", r * 10 + 0.5}')"
                value="${value//%02d/${tag}}"
                ;;
        esac
        echo "${value}"
        exit 0
    fi
done
echo "ERROR: key ${key} is not in ${files[*]}" >&2
exit 9
