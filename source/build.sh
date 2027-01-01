#!/bin/sh
set -eu
cd "$(dirname "$0")"
export LC_ALL=C SOURCE_DATE_EPOCH=1798761600 FORCE_SOURCE_DATE=1
build_dir=$(mktemp -d)
trap 'rm -rf "$build_dir"' EXIT
cp ./*.tex "$build_dir/"
cp -R figures "$build_dir/"
(
    cd "$build_dir"
    for pass in 1 2 3
    do
        pdflatex -no-shell-escape -file-line-error -interaction=nonstopmode -halt-on-error Integer-3SUM.tex > runlog || { tail -45 runlog; exit 1; }
    done
    if grep -E 'undefined (references|citations)|Overfull|LaTeX Warning:|Package .* Warning:' runlog
    then
        exit 1
    fi
    grep 'Output written' runlog
)
cp "$build_dir"/Integer-3SUM.pdf ./Integer-3SUM.pdf
