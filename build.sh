#!/usr/bin/env bash
# One command from a clean clone: makes a python environment if there is none, then rebuilds everything from design/.
set -e; cd "$(dirname "$0")"
. tools/env.sh
exec "$PY" build.py "$@"
