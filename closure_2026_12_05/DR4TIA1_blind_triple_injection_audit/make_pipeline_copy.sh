#!/bin/bash
# DR4TIA1: (re)make the byte copy of the registered pipeline in pipeline_copy/ (kept out of git because the registered file
# carries a machine path in an unused DR3 dry-run constant; the copy is checked against pipeline_copy/SHA256.txt).
# Run from the repo root. Information only; adopts nothing.
set -eu
F=closure_2026_12_05/DR4TIA1_blind_triple_injection_audit
mkdir -p $F/pipeline_copy/catalog_builder
cp prep_2026/gaia_dr4_prep/wide_binary_pipeline.py $F/pipeline_copy/
cp prep_2026/gaia_dr4_prep/catalog_builder/build_catalog.py $F/pipeline_copy/catalog_builder/
shasum -a 256 -c $F/pipeline_copy/SHA256.txt
