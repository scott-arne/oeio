#!/usr/bin/env bash
# Run the Python test suite against a static OpenEye build of oeio.
#
# The Windows wheel links OpenEye statically, so _oeio carries its own OEChem
# beside the one in Python's openeye package. This lane reproduces that link
# on macOS or Linux in build-mmcif-static, with the module in its own package
# directory so the shared build's module in python/oeio is left alone.
set -euo pipefail

usage() {
    cat >&2 <<'EOF'
usage: OPENEYE_ROOT=<sdk> PYTHON=<python> [CMAKE_ARGS="..."] scripts/test_static.sh [pytest args...]

  OPENEYE_ROOT  OpenEye C++ SDK root (its static libraries are linked)
  PYTHON        interpreter with openeye-toolkits and pytest installed
  CMAKE_ARGS    extra configure arguments, e.g. FetchContent source directories
EOF
    exit 2
}

[[ -n "${OPENEYE_ROOT:-}" && -n "${PYTHON:-}" ]] || usage

repo=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
build="$repo/build-mmcif-static"
pkg="$build/python/oeio"

# Configure every time with explicit arguments, so an existing build
# directory also picks up the isolated output directory.
# shellcheck disable=SC2086  # CMAKE_ARGS is a word list by design
cmake -S "$repo" -B "$build" \
    -DCMAKE_BUILD_TYPE=Release \
    -DOPENEYE_ROOT="$OPENEYE_ROOT" \
    -DOPENEYE_USE_SHARED=OFF \
    -DOEIO_BUILD_TESTS=OFF \
    -DOEIO_PYTHON_OUTPUT_DIR="$pkg" \
    -DPython3_EXECUTABLE="$PYTHON" \
    ${CMAKE_ARGS:-}

# Makefiles rerun the POST_BUILD copy into $pkg only when the module relinks,
# so remove the built module to make the copy certain.
rm -f "$build"/swig/_oeio*.so
cmake --build "$build" --target oeio_python -j

# The tracked package sources sit beside the static module; the generated
# oeio.py and _build_info.py come from the build.
git -C "$repo" ls-files -z -- 'python/oeio/*.py' |
    while IFS= read -r -d '' src; do
        cp "$repo/$src" "$pkg/"
    done

PYTHONPATH="$build/python" "$PYTHON" - "$pkg" <<'EOF'
import os
import sys

import oeio
import oeio._oeio

pkg = os.path.realpath(sys.argv[1])
kind = oeio._build_info.OPENEYE_LIBRARY_TYPE
if kind != "STATIC":
    sys.exit(f"test_static.sh: expected a STATIC build, got {kind!r}")
for module in (oeio, oeio._oeio):
    where = os.path.dirname(os.path.realpath(module.__file__))
    if where != pkg:
        sys.exit(f"test_static.sh: {module.__name__} imported from {where}, not {pkg}")
print(f"test_static.sh: testing the static oeio in {pkg}")
EOF

cd "$repo"
PYTHONPATH="$build/python" exec "$PYTHON" -m pytest tests/python "$@"
