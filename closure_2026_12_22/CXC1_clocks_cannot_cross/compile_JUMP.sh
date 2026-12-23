#!/bin/bash
# compiles the jump certificate and its altered copies; expected: exit 0, then exit 1 with three refusals
cd "$(dirname "$0")/../../fable_independent_2026/lean_2026" || exit 9
D=../../closure_2026_12_22/CXC1_clocks_cannot_cross
nice -n 5 lake env lean $D/CXC1_JUMP.lean > $D/compile_JUMP.txt 2>&1; echo "exit $?" >> $D/compile_JUMP.txt
nice -n 5 lake env lean $D/CXC1_JUMP_TWINS_FALSE.lean > $D/compile_JUMP_TWINS_FALSE.txt 2>&1; echo "exit $?" >> $D/compile_JUMP_TWINS_FALSE.txt
