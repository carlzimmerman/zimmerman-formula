# HIP1 kit: a decisive HI test for gas-rich ultra-diffuse galaxies (design note and pre-registration, 2026-12-09)

Title: "A Decisive HI Test for Gas-Rich Ultra-Diffuse Galaxies: Sixteen Targets, the Power to Test an Acceleration Law
and LCDM Separately, and What Each Result Would Mean". Carl, 2026-12-09: "can you make this proposal into a zenodo
paper?" **BUILD ONLY, NOT PUBLISHED.**

- **Freeze:** `FREEZE.md` and `plan/` (the plan script, `plan_numbers.json`, `targets_ranked_97.csv`) were committed
  first, alone, and pushed: origin `90c9a012ef` (local `3bfa9dde37`). That commit freezes the rule, the 16 targets and
  the 8 reserves before any resolved HI data exist for them. It is the pin (`HIP1_pin.txt`).
- **Sources:** every number and word in the note is a macro read by `HIP1_sources.py` from committed files at the pin:
  the plan outputs and the plan script's own constants; FRZ1 closure sheet and freeze file; HCR1 (RESULT, hcr1.json);
  SMR1 (RESULT, RESULT_S, numbers, numbers_S); RAW10; G10C_BIAS; G10C_DISP; PRX1 and addendum A1; Carl's decision
  2026-12-09b; FRD1's SEAL.md (cited as existing and sealed; the prediction is not quoted). The target table is
  typeset from the committed CSV. One stated sensitivity case (weighting penalties 20 % worse) is computed in the
  sources script and labelled as such.
- **Not on the record, stated as such in the note:** every facility number (SEFD, efficiency, weighting penalties,
  overheads) is nominal and TO CONFIRM in the VLA Exposure Calculator and the MeerKAT calculator; no fetch was made.

Order (from the repository root):

    nice -n 17 python3 -I -B closure_2026_12_09/HIP1_hi_test_preregistration_DRAFT/HIP1_sources.py
    nice -n 17 python3 -I -B closure_2026_12_09/HIP1_hi_test_preregistration_DRAFT/HIP1_build.py
    nice -n 17 python3 -I -B closure_2026_12_09/HIP1_hi_test_preregistration_DRAFT/HIP1_audit.py
    nice -n 17 python3 -I -B closure_2026_12_09/HIP1_hi_test_preregistration_DRAFT/HIP1_audit.py --twin

**State:** see `HIP1_build.out` (BUILD: FINAL, tectonic with SOURCE_DATE_EPOCH 2026-12-09, PDF and archive each built
twice identical) and `HIP1_audit.out` (A1-A10; A10 re-runs the plan from a clean export at the pin and requires its
outputs byte for byte). Twin: `HIP1_audit_twin.out`.

**Publish kit (NOT RUN):**
- `HIP1_zenodo_metadata.json`: a NEW standalone record, no related identifiers. Unpublished.
- `HIP1_publish.py`: copied from CLN1's, gates unchanged in logic.

Publishing needs Carl's typed "publish", recorded as a committed decision file
`closure_2026_12_09/CARLS_DECISION_2026-12-*_HIP1_ZENODO.md` carrying the line `DECISION: publish the note HIP1 on
Zenodo`, committed alone after this kit. Then:

    python3 -B closure_2026_12_09/HIP1_hi_test_preregistration_DRAFT/HIP1_publish.py --owner-permission-recorded <that file> --check
    python3 -B closure_2026_12_09/HIP1_hi_test_preregistration_DRAFT/HIP1_publish.py --owner-permission-recorded <that file> --publish

Counting resolved data for this subset as PRX1's D10c (and so touching G10c's word) is Carl's separate decision.
kappa = 1/2 FITTED, 5.41 FITTED. Footings never pooled. Adopts nothing; changes no gate word.
