# BHN1 version 2: a machine-checked stealth Schwarzschild-de Sitter solution of a khronon-flux action (research note)

This archive holds everything behind version 2 of the note. Version 1 (doi:10.5281/zenodo.25096659) stated the same
result, but the Lean class of variations it pinned held only the zero variation; the note's correction block says what
changed. Version 2 cites no premise: Hilbert's variation is proved in Lean on a chart.

- **The kit's Lean rebuild.** `BHN1v2_Cited.lean` lists every Lean declaration the note prints, by its full name, and
  prints its axioms. `BHN1v2_lean_build.py` rebuilt them from zero at the note's pin: the pin's sources taken from git,
  every module of the import closure compiled one at a time with the record's own build folder off the search path.
  Its outputs are `BHN1v2_lean_build.out` (one line per module), `BHN1v2_lean_axioms.out` (one line per cited
  declaration) and `BHN1v2_lean_twins.out` (twins that must fail to compile, and a control that must compile; the kit's
  twin is in `lean_twins/`).
- **The sentence map.** `BHN1v2_claims.json` lists each sentence of version 1 that the record's sentence-by-sentence
  reading (lane PNF1, folder `PNF1_published_note_fidelity/`) found stronger than the Lean, the version-2 sentence that
  replaces it, and the declarations, by full name, that carry it, with a declaration showing each class is not empty.
- **lean/**: the Lean sources of the library `BHS1` that the rebuild compiled (`BHS1/*.lean`; the repaired copies
  `BHS1/R/*.lean`, `BHS1/RH/*.lean`; the earlier wide-domain files `BHS1/H/*.lean`), the twins `BHS1_A7_MUTATE.lean` and
  `BHS1_A11_MUTATE.lean`, the axiom printers, the toolchain and `lake-manifest.json` (Mathlib's commit).
- **HIL1_hilbert_variation/**: Hilbert's variation in Lean (`HIL1.hilbert_variation`), the matter theorems on the smooth
  class (`HIL1_Matter.lean`), the stationarity of the hole with no premise (`HIL1.total_action_stationary`), the proof
  that version 1's class is the zero variation (`HIL1.varOK_trivial`); `VERDICT.md` is the lane's result.
- **FEQ1_field_equations/** and **BHW1_hole_wide_chart/**: the general first variation of (A) and the hole on the wide
  chart through the horizon (`BHW1.wide_total_stationary`).
- **BHS1_black_hole_solution/**: lane BHS1. `RESULT.md` is the base result; `RESULT_A5.md` to `RESULT_A11.md` are the
  addenda (A11: version 1's class, its repair and its witnesses); `FROZEN_CRITERIA*.md` were committed before each step;
  `DEPARTURES.md` lists departures (D52: where Carroll's equation numbers come from).
- **gravcert_src/, GCW1_gravity_certificate_witness/, FPC1_first_principles_chain/, BHR1_black_hole_relations/**: only the
  Lean sources that HIL1's certificate file imports, so that the rebuild's import closure is complete.
- **PNF1_published_note_fidelity/**: the reading of three published notes against their Lean; `PNF1_BHN1.md` and
  `PNF1_BHN1_PASS2.md` are version 1's entries.
- **BHN1_version_1/**: version 1's record, pin, TeX source, macros and audit output (not its PDF).
- **DRV1_derivation_spine/**, **decisions/**, **FRZ1_closure_sheet/**, **FCN1_published_note/**: the spine (A19 graded
  version 1; A22 is the latest at the pin), the decisions the note quotes, the closure sheet and the companion note's
  record.
- **The kit**: `BHN1v2_sources.py` reads every number and word at one git commit (`BHN1v2_pin.txt`), `BHN1v2_build.py`
  builds the note and this archive reproducibly, and `BHN1v2_audit.py` checks facts, macros, typed numbers and equations,
  commit hashes, hygiene, the Zenodo description, the Lean rebuild, every Lean name, the sentence map and the correction.

**The textbook statement.** Lean's Hilbert variation is the statement of eq. (4.66) of S. M. Carroll's Lecture Notes on
General Relativity (arXiv:gr-qc/9712019v1), on a chart, with a cosmological term and a factor 1/(4K). Carroll's notes are
cited for that textbook result only, as the source of the equation; Carroll has no connection to this work. The PDF of
the notes is not in this archive.

**Rebuilding.** A rebuild needs a Lean 4 project with Mathlib at the stated commit; in the repository,
`BHN1v2_lean_build.py <empty folder>` repeats the kit's rebuild at the pin.

**Not carried.** `lakefile.toml` and Mathlib itself; other Lean libraries and lanes; files in sub-folders of the lane
folders (the lanes' own twins among them), files that are not text, and text files above the size limit (listed in
`BHN1v2_build.out`). Some archived lane files mention working folders that are not part of the public record.

AI-assisted research programme; not peer reviewed. Carl's decision (2026-12-11). kappa = 1/2 FITTED, 5.41 FITTED,
L* FITTED. Footings never pooled. Cold dark energy is a gravitating field component. Adopts nothing; changes no gate
word.
