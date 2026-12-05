#!/bin/bash
# DR4TIA2: (re)make the byte copy of the registered pipeline in this lane's git-ignored pipeline_copy/ (as DR4TIA1 does; the
# registered file carries a machine path in an unused constant, so the copy is never committed) and check it against
# DR4TIA1's sha256 values. Run from the repo root. Information only; adopts nothing.
set -eu
F=closure_2026_12_05/DR4TIA2_velocity_free_companion_fit_then_blind_gamma
T=closure_2026_12_05/DR4TIA1_blind_triple_injection_audit
mkdir -p $F/pipeline_copy/catalog_builder
cp prep_2026/gaia_dr4_prep/wide_binary_pipeline.py $F/pipeline_copy/
cp prep_2026/gaia_dr4_prep/catalog_builder/build_catalog.py $F/pipeline_copy/catalog_builder/
sed "s#$T/pipeline_copy#$F/pipeline_copy#" $T/pipeline_copy/SHA256.txt > $F/pipeline_copy/SHA256.txt
shasum -a 256 -c $F/pipeline_copy/SHA256.txt
