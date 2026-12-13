#!/bin/sh
# QW8_STRONG_LAB -- regenerate every capture.  Run from anywhere; paths are repo-relative.
set -e
LANE="$(cd "$(dirname "$0")/.." && pwd)"
python3 -u "$LANE/scripts/qw8_tiers.py"       > "$LANE/QW8_STRONG_LAB_results.out" 2>&1
python3 -u "$LANE/controls/run_controls.py"   > "$LANE/qw8_controls.out" 2>&1
python3 -u "$LANE/twins/run_twins.py"         > "$LANE/qw8_twins.out" 2>&1
python3 -u "$LANE/scripts/qw8_qnm_attempt.py" > "$LANE/qw8_qnm_attempt.out" 2>&1
echo "QW8_STRONG_LAB CAPTURES OK"
