#!/bin/sh
set -eu
cd "$(dirname "$0")"
export LC_ALL=C PYTHONDONTWRITEBYTECODE=1 PYTHONHASHSEED=0
unset PYTHONOPTIMIZE
out=$(mktemp)
trap 'rm -f "$out"' EXIT
sh certificate/replay.sh > "$out"
cmp "$out" certificate/replay.txt
cat "$out"
