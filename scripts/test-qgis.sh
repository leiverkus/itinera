#!/usr/bin/env bash
#
# Run tests_qgis/ inside an official QGIS container (Docker Hub, qgis/qgis).
# Needs Docker, not QGIS, and touches neither your QGIS profile nor, on macOS,
# the keychain.
#
# Usage:
#   scripts/test-qgis.sh [tag] [pytest arguments]   # default tag: ltr
#   scripts/test-qgis.sh stable -k maximum_slope
#
#   ITINERA_PLUGIN=/path/to/unzipped/itinera scripts/test-qgis.sh
#                                    # test an unpacked release zip instead
#
set -euo pipefail

cd "$(dirname "$0")/.."
tag="${1:-ltr}"
shift || true
plugin="$(cd "${ITINERA_PLUGIN:-.}" && pwd)"

docker run --rm --platform linux/amd64 \
    -v "$PWD:/repo:ro" -v "$plugin:/plugin:ro" -w /repo \
    -e ITINERA_PLUGIN=/plugin "qgis/qgis:$tag" \
    bash tests_qgis/run.sh "$@"
