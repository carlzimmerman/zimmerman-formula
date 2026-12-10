# SPN1 kit: a machine-checked derivation spine for form B (research note, 2026-12-10)

Title: "A Machine-Checked Derivation Spine for a Dark-Energy-Scaled Acceleration Law: What Is Proved, What Is
Postulated, What Is Fitted". Built on Carl's decision (2026-12-10) to be told when the derivation-spine work is ready
to publish on Zenodo. **BUILD ONLY, NOT PUBLISHED.**

- **Pin:** origin `d81b1ee07f` (`SPN1_pin.txt`), origin/main when the kit was built. It carries HLZ1's RESULT and DRV1
  addenda A3-A5. DRV1 addendum A6 (the QUMOND assembly) had frozen criteria only (1b9d8744f6); the note says so.
- **Sources:** every number and word is a macro read by `SPN1_sources.py` from committed files at the pin (154 facts):
  DRV1 RESULT, SPINE (the 34 row words, read row by row) and POSTULATES; ELV1 RESULT and RESULT_A2; ELV2 RESULT; PNX1
  RESULT (incl. the covariant action and the alpha2 correction); HLZ1 RESULT; BST1 RESULT; Carl's decision 2026-12-10
  (5.41 read as free, G0b NO-GO, tally); FRZ1 closure sheet and freeze file (law, footings); the Lean toolchain and
  Mathlib commit; CLN1's published record (DOI) and Zenodo metadata (author, affiliation).
- **What the note says:** the action and the law derived from it; the spine table (34 rows: 26 PROVED, 5 PROVED
  (PARTIAL) with named residuals, 2 POSTULATE, 1 POSTULATE-FITTED); the 3-D variation (ELV1), uniqueness on boxes
  (ELV2) and QUMOND's solves (DRV1 A3-A5) with their scope; PN parameters from the action (PNX1), with the alpha2
  formula mismatch stated plainly; the curl term (HLZ1: cannot move G10c); the three fitted constants and BST1; the
  named open gaps; the gate record exactly as the decision file states it. No observational data of its own.

Order (from the repository root):

    nice -n 17 python3 -I -B closure_2026_12_10/SPN1_derivation_spine_note_DRAFT/SPN1_sources.py
    nice -n 17 python3 -I -B closure_2026_12_10/SPN1_derivation_spine_note_DRAFT/SPN1_build.py
    nice -n 17 python3 -I -B closure_2026_12_10/SPN1_derivation_spine_note_DRAFT/SPN1_audit.py
    nice -n 17 python3 -I -B closure_2026_12_10/SPN1_derivation_spine_note_DRAFT/SPN1_audit.py --twin

**State:** `SPN1_build.out` (BUILD: FINAL; tectonic with SOURCE_DATE_EPOCH 2026-12-10; PDF, 8 pages, and archive,
225 members incl. the four Lean libraries' sources, each built twice identical; 0 warnings) and `SPN1_audit.out`
(A1-A11 PASS: facts re-read, macros, typed numbers, inline-math integers, the equation against the record's law, build,
hygiene, words and tally in the PDF, commit ancestry, the Zenodo description, archive members equal to local HEAD's
copies, spine row words equal to the record's counts). Twin: `SPN1_audit_twin.out` (A1 catches a changed PROVED count).

**Publish kit (NOT RUN):**
- `SPN1_zenodo_metadata.json`: a NEW standalone record, no related identifiers. Unpublished.
- `SPN1_publish.py`: copied from HUDN1's, gates unchanged in logic (names, decision line, decision folder changed).
- A10 and the publish gate compare every archived record file with local HEAD. If a later lane (e.g. DRV1 A6) edits
  DRV1's files before publishing, re-pin and rebuild first.

Publishing needs Carl's typed "publish", recorded as a committed decision file
`closure_2026_12_10/CARLS_DECISION_YYYY-MM-DD_SPN1_ZENODO.md` (dated on or after this kit's commit), carrying at
column 0 the line `DECISION: publish the note SPN1 on Zenodo`, committed by itself after this kit. Pass the
repository-relative path, and keep the file free of refusal words (the gate reads the whole file). Then:

    python3 -B closure_2026_12_10/SPN1_derivation_spine_note_DRAFT/SPN1_publish.py --owner-permission-recorded <that file> --check
    python3 -B closure_2026_12_10/SPN1_derivation_spine_note_DRAFT/SPN1_publish.py --owner-permission-recorded <that file> --publish

kappa = 1/2 FITTED, 5.41 FITTED, L* FITTED. Footings never pooled. Cold dark energy is a gravitating field component.
Adopts nothing; changes no gate word.
