#!/bin/sh
set -eu
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
export LC_ALL=C PYTHONDONTWRITEBYTECODE=1 PYTHONHASHSEED=0
python3 -B retuned/check_sites.py
python3 -B check_geometry.py retuned
python3 -B widths.py
python3 -B independent/trajectory.py
