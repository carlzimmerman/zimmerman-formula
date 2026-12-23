#!/bin/sh
# builds the program into the big-file folder
cd "$(dirname "$0")" && mkdir -p ../../_external_data/cxc3b && cc -O3 -mcpu=native -ffast-math -DLEAF=16 -DGL=1 -o ../../_external_data/cxc3b/sph cxc3b_sph.c -lm
