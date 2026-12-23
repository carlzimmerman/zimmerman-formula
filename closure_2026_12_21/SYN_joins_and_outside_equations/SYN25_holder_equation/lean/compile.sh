#!/bin/bash
# compiles the certificate, then its false twin, one after the other, with the pinned Mathlib; paths are relative to the repository
cd "$(dirname "$0")/../../../../fable_independent_2026/lean_2026" || exit 9
D=../../closure_2026_12_21/SYN_joins_and_outside_equations/SYN25_holder_equation/lean
one() { lake env lean -j1 "$D/$1.lean" > "$D/$2" 2>&1; echo "exit $?" >> "$D/$2"; }
case "${1:-both}" in true|both) one SYN25 compile.txt;; esac
case "${1:-both}" in twin|both) one SYN25_TWINS_FALSE compile_TWINS_FALSE.txt;; esac
