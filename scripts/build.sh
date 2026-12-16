#!/bin/sh
# From any working directory, use the TeX sources next to this script.
set -eu
cd "$(dirname "$0")/../paper"
tmpdir=$(mktemp -d)
trap 'rm -rf "$tmpdir"' EXIT
for pass in 1 2 3
do
    pdflatex -halt-on-error -interaction=nonstopmode -no-shell-escape \
        -output-directory="$tmpdir" main.tex >"$tmpdir/console" || {
        tail -n 15 "$tmpdir/console"
        exit 1
    }
done
if grep -E 'Overfull|Underfull|LaTeX Warning:' "$tmpdir/main.log"
then
    exit 1
fi
cp "$tmpdir/main.pdf" main.pdf
printf 'Built paper/main.pdf\n'
