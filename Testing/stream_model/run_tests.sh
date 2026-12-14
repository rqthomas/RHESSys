#!/usr/bin/env bash
# Build the stream-model unit driver from rhessys/hydro/compute_stream_bgc.c and compute_stream_temperature.c
# and check it against an independent Python implementation of the equations in STREAM_MODEL.md.
#   bash Testing/stream_model/run_tests.sh        (needs a C compiler and python3; exit 0 = all pass)
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SRC="$HERE/../../rhessys"
BUILD="$(mktemp -d)"
trap 'rm -rf "$BUILD"' EXIT
${CC:-cc} -O2 -std=gnu99 -D_POSIX_C_SOURCE=200809L -I "$SRC/include" "$HERE/driver.c" \
  "$SRC/hydro/compute_stream_bgc.c" "$SRC/hydro/compute_stream_temperature.c" -lm -o "$BUILD/driver"
python3 "$HERE/test_equations.py" "$BUILD/driver"
