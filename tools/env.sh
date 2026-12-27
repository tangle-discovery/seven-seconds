# Sourced by build.sh and check.sh from the repository's root. Leaves in $PY a python that can really load what is needed.
PY=${PYTHON:-}
need='import build123d, gmsh, ngsolve, numba, scipy'
if [ -z "$PY" ]; then
  if python3 -c "$need" 2>/dev/null; then PY=python3
  else
    if ! .venv/bin/python -c "$need" 2>/dev/null; then
      new=; for p in python3 python3.13 python3.12; do $p -c 'import sys; sys.exit(sys.version_info < (3, 12))' 2>/dev/null && { new=$p; break; }; done
      [ -n "$new" ] || { echo "This needs Python 3.12 or newer and found none. Install one, or name it: PYTHON=/path/to/python $0"; exit 1; }
      echo "making .venv and installing requirements.txt (once, a few minutes)"
      $new -m venv .venv && .venv/bin/pip -q install -r requirements.txt
      if ! why=$(.venv/bin/python -c "$need" 2>&1); then
        echo "$why" | tail -1
        echo "The packages are installed but cannot load. If the line above names a .so file, the system lacks a drawing library, which happens on computers without a screen."
        echo "Debian and Ubuntu: apt-get install libgl1 libglu1-mesa libexpat1 libxrender1. Then run this again."; exit 1
      fi
    fi
    PY=.venv/bin/python
  fi
fi
