#!/bin/bash
# FBC1: compile the certificate, its mutation twin and its axiom listing with the repository's own Lean build.
# kappa = 1/2 FITTED; not theory closed. Adopts nothing.
# Run from this folder: bash run_compile.sh
# Each output file holds Lean's full output and a last line `exit N`. Paths are relative: no home path is written.
HERE="$(cd "$(dirname "$0")" && pwd)"
REL="../../closure_2026_11_20/FBC1_form_b_whole_theory_certificate"
cd "$HERE/../../fable_independent_2026/lean_2026" || exit 2
lake env lean "$REL/FBC1.lean" > "$HERE/compile.txt" 2>&1
echo "exit $?" >> "$HERE/compile.txt"
lake env lean "$REL/FBC1_MUTATE.lean" > "$HERE/compile_MUTATE.txt" 2>&1
echo "exit $?" >> "$HERE/compile_MUTATE.txt"
lake env lean "$REL/FBC1_AXIOMS.lean" > "$HERE/compile_AXIOMS.txt" 2>&1
echo "exit $?" >> "$HERE/compile_AXIOMS.txt"
tail -n 1 "$HERE/compile.txt" "$HERE/compile_MUTATE.txt" "$HERE/compile_AXIOMS.txt"
