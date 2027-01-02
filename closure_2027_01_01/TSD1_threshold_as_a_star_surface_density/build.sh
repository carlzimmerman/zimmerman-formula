#!/bin/sh
# builds TSD1.lean against the pinned Mathlib of the repository; no output means no error and no sorry
HERE="$(cd "$(dirname "$0")" && pwd)"
cd "$HERE/../../fable_independent_2026/lean_2026" && lake env lean "$HERE/TSD1.lean"
