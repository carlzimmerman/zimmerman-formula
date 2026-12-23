#!/bin/bash
# builds the inner loop outside git
cd "$(dirname "$0")" && mkdir -p ../../_external_data/clf6 && clang -O3 -mcpu=native -fveclib=Darwin_libsystem_m -ffast-math -fno-finite-math-only -shared -fPIC -Wall -o ../../_external_data/clf6/new.so clf6_core.c && mv ../../_external_data/clf6/new.so ../../_external_data/clf6/clf6_core.so && echo built
