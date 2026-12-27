#!/bin/bash
# PAPER72 version 1.9 (2026-12-27): build && verify. This script never contacts Zenodo: the publish script runs with --check only,
# which runs its gates and returns before it reads any token.
# Run after apply_v1_9_final.py has been applied and committed:  bash build_and_verify.sh   (log: BUILD_VERIFY.out beside this file)
# The three checks do not depend on each other and run at the same time; the log is written only at the end, because this folder is
# in the supplement, whose builder refuses changed files.
set -euo pipefail
KIT="$(cd "$(dirname "$0")" && pwd)"
cd "$KIT/../../qwen_claude_field_theory/papers_2026"
W="$(mktemp -d)"
build() {
  nice -n 15 tectonic -X compile PAPER72_law_with_cold_dark_energy_counted_once_2026.tex > "$W/tex.log" 2>&1 || { tail -20 "$W/tex.log"; return 1; }
  echo "build: TeX warnings (underfull boxes and the like): $(grep -c warning "$W/tex.log")"
  echo "build: pages $(pdfinfo PAPER72_law_with_cold_dark_energy_counted_once_2026.pdf | awk '/^Pages/{print $2}')"
  nice -n 15 python3 -I -B PAPER72_build_supplement.py > "$W/sup.log" 2>&1 || { cat "$W/sup.log"; return 1; }
  head -1 "$W/sup.log"
}
verify() {
  nice -n 15 python3 -I -B PAPER72_audit.py > "$W/audit.log" 2>&1 & A=$!
  nice -n 15 python3 -I -B PAPER72_audit.py --mutate > "$W/mutate.log" 2>&1 & M=$!
  nice -n 15 python3 -I -B PAPER72_zenodo_publish.py --check > "$W/check.log" 2>&1 & C=$!
  BAD=0
  wait $A || BAD=1; wait $M || BAD=1; wait $C || BAD=1
  grep -v '^NOTE' "$W/audit.log" | tail -2; tail -2 "$W/mutate.log"; tail -3 "$W/check.log"
  if [ $BAD -ne 0 ]; then grep -h -E '^FAIL|Error|error' "$W/audit.log" "$W/mutate.log" "$W/check.log" | cut -c1-400 | head -40; return 1; fi
}
if { build && verify; } > "$W/all.log" 2>&1; then echo "BUILD && VERIFY: PASS (this script publishes nothing)" >> "$W/all.log"; RC=0; else echo "BUILD && VERIFY: FAIL" >> "$W/all.log"; RC=1; fi
sed "s#$HOME#~#g" "$W/all.log" > "$KIT/BUILD_VERIFY.out"
cat "$KIT/BUILD_VERIFY.out"
exit $RC
