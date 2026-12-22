#!/bin/bash
# Compile one file of this lane: bash grd1_lean.sh NAME   (NAME without .lean). Its .olean goes to the folder GRD1_BUILD (default: grd1_build under TMPDIR), where the
# other files of the lane find it. Lean writes the .olean only when the file has no error. The modules DRV1, ELV1, SOB1 and Mathlib are taken as built in the project.
H=$(cd "$(dirname "$0")" && pwd); ROOT=$(cd "$H/../.." && pwd); BD=${GRD1_BUILD:-${TMPDIR:-/tmp}/grd1_build}; mkdir -p "$BD"
cd "$ROOT/fable_independent_2026/lean_2026" || exit 1
export LEAN_NUM_THREADS=2; P=$(lake env printenv LEAN_PATH); LEAN=$(lake env which lean); export LEAN_PATH="$BD:$P"
"$LEAN" -R "$H" -o "$BD/$1.olean" "$H/$1.lean"; x=$?; echo "$1.lean exit $x"; exit $x
