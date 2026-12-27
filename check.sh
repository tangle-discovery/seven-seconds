#!/usr/bin/env bash
# Reruns the headline numbers from source, in under ten minutes, and fails if one has drifted.
set -e; cd "$(dirname "$0")"
. tools/env.sh
exec "$PY" check.py "$@"
