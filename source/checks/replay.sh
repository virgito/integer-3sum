#!/bin/sh
set -eu
unset PYTHONOPTIMIZE
export PYTHONDONTWRITEBYTECODE=1 PYTHONHASHSEED=0 LC_ALL=C
cd "$(dirname "$0")"
for test in check_reduction check_flag check_join walkthrough log_boundary
do
    echo "--- $test.py"
    python3 -B "$test.py"
done
for test in check_counts check_prices
do
    echo "--- $test.py"
    python3 -B "$test.py" ../certificate
done
