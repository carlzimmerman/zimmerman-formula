# BHN1 kit: a machine-checked stealth Schwarzschild-de Sitter solution of a khronon-flux action, modulo the Hilbert variation (research note, DRAFT, NOT PUBLISHED)

Title: "A Machine-Checked Stealth Schwarzschild-de Sitter Solution of a Khronon-Flux Action, Modulo the Hilbert
Variation". It reports lane BHS1's addenda A5 to A8 (explicit geometry, matter variations, the first variation of the
action, the equation-level locator of the cited premise) and DRV1 addendum A19's grading of row S18 in both readings.
A companion to FCN1 (published, doi:10.5281/zenodo.25078451; read from `FCN1_record.json` at the pin). Built on Carl's
decision (2026-12-11): **prepare only; do not publish.** Publishing needs Carl's separate go and a decision file (below).
This kit writes no decision file.

- **Pin:** `BHN1_pin.txt` (first word: an origin commit). Everything is driven by it; nothing in the TeX is edited by
  hand when the pin moves.
- **Sources:** every number and record word is a macro read by `BHN1_sources.py` from committed files at the pin:
  BHS1's `RESULT.md` and `RESULT_A5.md` to `RESULT_A8.md`, its `DEPARTURES.md` (D52), its Lean outputs
  (`bhs1_axioms.out`, `bhs1_a8_mutate_lean.out`, `bhs1_a8_build.out`: axiom lines, sorryAx, the twin's exit and errors,
  the build line); DRV1's `RESULT.md` (A19's words, both readings, the counts); Carl's decision 2026-12-10 (the gate
  tally); FRZ1's closure sheet (footings and fitted constants); the Lean toolchain and Mathlib commit; FCN1's DOI; the
  author and affiliation from CLN1's Zenodo metadata (as the SPN1 and FCN1 kits).
- **Zenodo metadata** (`BHN1_zenodo_metadata.json`) is written by the build from the facts: a NEW standalone record,
  version 1.0, related identifier FCN1's DOI with relation `continues`. Its description carries the limits.

Order (from the repository root):

    nice -n 17 python3 -I -B closure_2026_12_10/BHN1_black_hole_note_DRAFT/BHN1_sources.py
    nice -n 17 python3 -I -B closure_2026_12_10/BHN1_black_hole_note_DRAFT/BHN1_build.py
    nice -n 17 python3 -I -B closure_2026_12_10/BHN1_black_hole_note_DRAFT/BHN1_audit.py
    nice -n 17 python3 -I -B closure_2026_12_10/BHN1_black_hole_note_DRAFT/BHN1_audit.py --twin

**State:** see `BHN1_build.out` (BUILD: FINAL; tectonic with SOURCE_DATE_EPOCH 2026-12-11; PDF and archive each built
twice identical; 0 warnings), `BHN1_audit.out` (A1-A14: facts re-read, macros, typed numbers, inline and display math
integers, the action and the cited premise as typed against fixed forms and the record's own forms, build, hygiene,
record words in the PDF, commit ancestry, the Zenodo description and related identifier, archive members equal to local
HEAD's copies and no PDF member, spine counts and Lean outputs, Lean names declared in the archived sources, the limits
in the abstract and the description, the Carroll disclaimer and D52) and `BHN1_audit_twin.out` (A1 catches a changed
equation number). The referee's report and the fixes made are in `REFEREE.md`.

**Re-pin** (after a lane lands on origin; no fetch is done by the kit):

    git rev-parse --short=10 origin/main          # read the new origin commit
    # write it as the first word of closure_2026_12_10/BHN1_black_hole_note_DRAFT/BHN1_pin.txt, then run the four
    # commands above in order. A10 and the publish gate compare archived files with local HEAD, so local HEAD must
    # carry the pinned files unchanged.

**Publish kit (NOT RUN):** `BHN1_publish.py`, copied from `FCN1_publish.py` with the gates unchanged in logic (names,
the decision line, the decision file's name ending, the related identifier changed). Publishing needs Carl's typed
"publish", recorded as a committed decision file `closure_2026_12_10/CARLS_DECISION_YYYY-MM-DD_BHN1_ZENODO.md` (dated
on or after this kit's commit), carrying at column 0 the line `DECISION: publish the note BHN1 on Zenodo`, committed by
itself after this kit, free of refusal words. Then:

    python3 -B closure_2026_12_10/BHN1_black_hole_note_DRAFT/BHN1_publish.py --owner-permission-recorded <that file> --check
    python3 -B closure_2026_12_10/BHN1_black_hole_note_DRAFT/BHN1_publish.py --owner-permission-recorded <that file> --publish

kappa = 1/2 FITTED, 5.41 FITTED, L* FITTED. Footings never pooled. Adopts nothing; changes no gate word.
Cold dark energy is a gravitating field component.
