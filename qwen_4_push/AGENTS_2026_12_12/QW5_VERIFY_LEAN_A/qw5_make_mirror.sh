#!/bin/sh
# QW5_VERIFY_LEAN_A: build the scratch mirror used by qw5_verify_lane.py.
# usage: QW5_REPO=<repo root> QW5_SCRATCH=<scratch root> sh qw5_make_mirror.sh
# macOS APFS: cp -Rc is copy-on-write (clonefile); on other systems use cp -R.
set -e
: "${QW5_REPO:?set QW5_REPO}"
: "${QW5_SCRATCH:?set QW5_SCRATCH}"
mkdir -p "$QW5_SCRATCH/mirror/fable_independent_2026" "$QW5_SCRATCH/mirror/qwen_4_push/AGENTS_2026_12_11"
cd "$QW5_REPO"
cp -Rc fable_independent_2026/lean_2026 "$QW5_SCRATCH/mirror/fable_independent_2026/"
# the record's own lake build folder must not exist in the scratch copy
rm -rf "$QW5_SCRATCH/mirror/fable_independent_2026/lean_2026/.lake/build"
cp -Rc closure_2026_12_11 closure_2026_12_10 "$QW5_SCRATCH/mirror/"
# S14B's committed build script indexes deepseek_push/AGENTS_2026_12_10/SPINE3 (S14b_formdomain)
mkdir -p "$QW5_SCRATCH/mirror/deepseek_push/AGENTS_2026_12_10"
cp -Rc deepseek_push/AGENTS_2026_12_10/SPINE3 "$QW5_SCRATCH/mirror/deepseek_push/AGENTS_2026_12_10/"
for L in QW4_S18_INTEGRATED QW4_SYMCRIT_P QW4_SLIP_LIFT QW4_CHART_DENSITY QW4_WLAW_LOCAL QW4_S2B_WEAK QW4_S14B_DOMAIN; do
  cp -Rc "qwen_4_push/AGENTS_2026_12_11/$L" "$QW5_SCRATCH/mirror/qwen_4_push/AGENTS_2026_12_11/"
done
echo "mirror ready: $QW5_SCRATCH/mirror"

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
