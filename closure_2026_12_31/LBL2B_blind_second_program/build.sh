#!/bin/sh
# builds the C core as a library in the data folder
cd "$(dirname "$0")" || exit 1
OUT=${LBL2B_DATA:-../../_external_data/lbl2b}
mkdir -p "$OUT"
cc -O3 -mcpu=native -ffast-math -fno-finite-math-only -Wall -Wno-unused-function -shared -fPIC -o "$OUT/liblbl2b.new.dylib" lbl2b.c -framework Accelerate -lm && mv -f "$OUT/liblbl2b.new.dylib" "$OUT/liblbl2b.dylib"
