# BHN1 version 2 kit (corrected new version of BHN1; NOT PUBLISHED)

Built on Carl's decision (2026-12-11): **prepare a corrected new version of BHN1; publish nothing.** Publishing needs
Carl's go in the lead chat, and the lead runs it. This kit writes no decision file.

Version 1 (doi:10.5281/zenodo.25096659, concept doi:10.5281/zenodo.25096658; kit `../BHN1_black_hole_note_DRAFT/`,
left untouched) described its admissible variations as smooth, but the Lean class it pinned (`BHS1.A7.VarOK`, at
`ContDiff ℝ ⊤`, the analytic level in the pinned Mathlib) held only the zero variation (HIL1, NVA1, BHS1 A11). The
record's reading of the published notes against their Lean (PNF1) lists 22 of version 1's sentences as stronger than
the Lean. Version 2 replaces each of them, cites no premise (Hilbert's variation is proved, HIL1), and adds the wide
chart through the horizon (BHW1).

- **Pin:** `BHN1v2_pin.txt` (first word: an origin commit that carries BHS1 A11's repaired files, HIL1, FEQ1, BHW1, PNF1).
- **Lean, rebuilt from zero at the pin:** `BHN1v2_lean_build.py <empty folder outside the repository>` takes the pin's
  sources with `git archive`, compiles the import closure of `BHN1v2_Cited.lean` one module at a time with the record's
  own build folder off the search path, prints the axioms of every cited declaration by full name, and runs the twins
  (`BHS1_A7_MUTATE.lean`, `BHS1_A11_MUTATE.lean` from the pin; `lean_twins/BHN1v2_TWIN_value.lean`, the box's first item
  with derivative 1, and its control). Outputs: `BHN1v2_lean_build.out`, `BHN1v2_lean_axioms.out`,
  `BHN1v2_lean_twins.out`.
- **Sources:** every number and record word is a macro read by `BHN1v2_sources.py` from committed files at the pin;
  facts prefixed `k_` are read from the kit's Lean rebuild outputs.
- **Sentence map:** `BHN1v2_claims.json`, PNF1 entry -> version-2 sentence -> declarations and witnesses.
- **Zenodo metadata** (`BHN1v2_zenodo_metadata.json`), written by the build from the facts: version 2.0, a NEW VERSION of
  version 1's concept record; related identifiers FCN1's DOI (`continues`) and version 1's DOI (`isNewVersionOf`).

Order (from the repository root):

    nice -n 17 python3 -I -B closure_2026_12_10/BHN1_black_hole_note_v2/BHN1v2_lean_build.py <empty folder outside the repository>
    nice -n 17 python3 -I -B closure_2026_12_10/BHN1_black_hole_note_v2/BHN1v2_sources.py
    nice -n 17 python3 -I -B closure_2026_12_10/BHN1_black_hole_note_v2/BHN1v2_build.py
    nice -n 17 python3 -I -B closure_2026_12_10/BHN1_black_hole_note_v2/BHN1v2_audit.py
    nice -n 17 python3 -I -B closure_2026_12_10/BHN1_black_hole_note_v2/BHN1v2_audit.py --twin
    nice -n 17 python3 -I -B closure_2026_12_10/BHN1_black_hole_note_v2/BHN1v2_audit.py --twin-claims

**State:** see `BHN1v2_build.out`, `BHN1v2_audit.out`, `BHN1v2_audit_twin.out`, `BHN1v2_audit_twin_claims.out`,
`BHN1v2_lean_build.out` and `READERS.md` (two independent sentence-against-Lean readings of version 2 and what changed
after them).

**Publish kit (DRY-RUN ONLY):** `BHN1v2_publish.py` (adapted from version 1's; `DRY_RUN_ONLY = True`). `--dry-run` runs
every gate that needs no decision file and prints the Zenodo new-version plan without contacting Zenodo. Publishing
needs Carl's go in the lead chat, recorded as a committed decision file
`closure_2026_12_10/CARLS_DECISION_YYYY-MM-DD_BHN1_V2_ZENODO.md` carrying at column 0 the line
`DECISION: publish version 2 of the note BHN1 on Zenodo`, committed by itself after this kit; then the lead sets
`DRY_RUN_ONLY = False` in a commit of its own and runs `--check`, then `--publish`.

Carl's decision (2026-12-11). kappa = 1/2 FITTED, 5.41 FITTED, L* FITTED. Footings never pooled. Adopts nothing;
changes no gate word. Cold dark energy is a gravitating field component.
