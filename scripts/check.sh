#!/bin/sh
set -eu
cd "$(dirname "$0")/.."
out=$(mktemp)
trap 'rm -f "$out"' EXIT
python3 -B checks/verify.py >"$out"
python3 -B checks/algebra.py >>"$out"
diff -u checks/expected.txt "$out"
cat "$out"
