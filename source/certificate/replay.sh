#!/bin/sh
set -eu
unset PYTHONOPTIMIZE
cd "$(dirname "$0")"
export LC_ALL=C PYTHONDONTWRITEBYTECODE=1 PYTHONHASHSEED=0
for f in check_sites.py check_moments.py check_geometry.py
do
    echo "--- $f"
    python3 -B "$f"
done
