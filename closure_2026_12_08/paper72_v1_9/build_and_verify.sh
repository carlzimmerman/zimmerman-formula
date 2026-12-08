#!/bin/bash
# PAPER72 v1.9: build && verify. NOT DEPOSITED: this script never contacts Zenodo (the publish script runs with --check only,
# which runs its gates and returns before reading any token). A deposit needs the owner's own "publish".
# Run after apply_v1_9.py has been applied and committed:  bash build_and_verify.sh  (log: BUILD_VERIFY.out beside this file)
set -euo pipefail
KIT="$(cd "$(dirname "$0")" && pwd)"
cd "$KIT/../../qwen_claude_field_theory/papers_2026"
build() {
  nice -n 15 tectonic -X compile PAPER72_law_with_cold_dark_energy_counted_once_2026.tex 2>&1 | grep -c "warning" | sed 's/^/build: TeX warnings (underfull boxes and the like): /'
  echo "build: pages $(pdfinfo PAPER72_law_with_cold_dark_energy_counted_once_2026.pdf | awk '/^Pages/{print $2}')"
  nice -n 15 python3 -I -B PAPER72_build_supplement.py | head -1
}
verify() {
  nice -n 15 python3 -I -B PAPER72_audit.py | grep -v '^NOTE' | tail -2
  nice -n 15 python3 -I -B PAPER72_audit.py --mutate | tail -2
  nice -n 15 python3 -I -B PAPER72_zenodo_publish.py --check | tail -3
}
# the log is written beside the kit only at the end: the kit folder is in the supplement, whose builder refuses dirty tracked files
LOG="$(mktemp)"
{ build && verify && echo "BUILD && VERIFY: PASS (NOT DEPOSITED)"; } 2>&1 | sed "s#$HOME#~#g" | tee "$LOG"
mv "$LOG" "$KIT/BUILD_VERIFY.out"
