#!/usr/bin/env bash
#
# Inside a QGIS container: get pytest and run the tests. Used by the CI and by
# scripts/test-qgis.sh.
#
set -euo pipefail

cd "$(dirname "$0")/.."
export PYTHONDONTWRITEBYTECODE=1
export PYTHONPATH="/tmp/pytest:/usr/share/qgis/python/plugins:${PYTHONPATH:-}"

python3 -c "import pytest" 2>/dev/null \
    || python3 -m pip install --quiet --no-warn-script-location \
        --target /tmp/pytest "pytest<9"
# The QGIS packages of Debian and Ubuntu do not bring scipy along; users install it.
python3 -c "import scipy" 2>/dev/null \
    || { apt-get -qq update && apt-get -qq install -y python3-scipy > /dev/null; }
python3 -m pytest -p no:cacheprovider -W ignore tests_qgis "$@"
