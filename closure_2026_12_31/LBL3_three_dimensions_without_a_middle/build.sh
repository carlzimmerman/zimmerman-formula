#!/bin/bash
# LBL3; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
cd "$(dirname "$0")" && clang++ -std=c++17 -O3 -ffast-math -fno-finite-math-only -fobjc-arc -Wall -Wno-unused-variable -o ../../_external_data/lbl3/lbl3 lbl3.mm -framework Metal -framework Foundation
