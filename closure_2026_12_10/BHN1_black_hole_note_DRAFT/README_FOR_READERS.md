# BHN1: a machine-checked stealth Schwarzschild-de Sitter solution of a khronon-flux action, modulo the Hilbert variation (research note)

This archive holds everything behind the note:
- **BHS1_black_hole_solution/**: lane BHS1, the static spherically symmetric black hole of action (A). `RESULT.md` is
  the base result (the hole is Schwarzschild-de Sitter on the Painleve-Gullstrand clock); `RESULT_A5.md` to
  `RESULT_A8.md` are the addenda the note reports (A5 explicit geometry, A6 matter variations, A7 the first variation
  of the action, A8 the equation-level locator of the cited premise); `FROZEN_CRITERIA*.md` were committed before each
  step; `DEPARTURES.md` lists every departure from them (D52: where the equation numbers come from); `BHS1_A*_PATCH.md`
  are the patches proposed to the derivation spine (not applied by the lane); the scripts and outputs (`bhs1_*.py`,
  `.out`, `.err`, `.json`) include the axiom check `bhs1_axioms.out`, the build logs and the MUTATE twins' outputs.
- **lean/**: the Lean sources of the library `BHS1` (`BHS1.lean`, `BHS1/*.lean`), the axiom printer
  `BHS1_Axioms.lean`, the MUTATE twins `BHS1_*_MUTATE.lean`, and the Lean toolchain (Mathlib's commit is named in the
  note). The main theorem is `BHS1.A7.stealth_action_stationary` in `BHS1/Stationary.lean`; the cited premise is
  `BHS1.A7.HilbertIntegrated` in the same file.
- **DRV1_derivation_spine/**: the spine's result (addendum A19 grades BHS1 A8 in two readings), its criteria for A19,
  the spine table and the postulate list.
- **decisions/**: the author's decision of 2026-12-10 that states the gate tally the note quotes.
- **FRZ1_closure_sheet/**: the closure sheet (the two footings of a0 and the fitted constants).
- **FCN1_published_note/**: the Zenodo record of the companion note FCN1.
- **The kit**: `BHN1_sources.py` reads every number and word from these files at one git commit (`BHN1_pin.txt`),
  `BHN1_build.py` builds the note and this archive reproducibly, and `BHN1_audit.py` checks facts, macros, typed
  numbers, the typed equations, commit hashes, Lean names, build, hygiene, counts, limits and the Zenodo description.

**The cited premise.** Lean proves everything in the note except Hilbert's variation of the Einstein-Hilbert action.
The note locates it at eq. (4.66) of S. M. Carroll's Lecture Notes on General Relativity (arXiv:gr-qc/9712019v1) and
compares it term by term. Carroll's notes are cited for that textbook result only; Carroll has no connection to this
work. The PDF of the notes is not in this archive.

**Reading, not rebuilding.** The archive is for reading the sources and outputs; a rebuild needs a Lean 4 project
with Mathlib at the stated commit. In the repository, `lake build BHS1` (in `fable_independent_2026/lean_2026/`)
rebuilds the library and `lake env lean BHS1_Axioms.lean` prints the axioms.

**Folder mapping** (archive folder -> repository folder): `BHS1_black_hole_solution/` and `DRV1_derivation_spine/`
-> the folders of the same name under `closure_2026_12_10/`; `decisions/` -> `closure_2026_12_10/`;
`FRZ1_closure_sheet/` -> `closure_2026_12_08/FRZ1_record_freeze/`; `FCN1_published_note/` ->
`closure_2026_12_10/FCN1_full_chain_note_DRAFT/`; `lean/` -> `fable_independent_2026/lean_2026/`; the kit ->
`closure_2026_12_10/BHN1_black_hole_note_DRAFT/`.

**Not carried.** The Lean project files (`lakefile.toml`, `lake-manifest.json`) and Mathlib itself; the repository's
other Lean libraries and lanes; files of BHS1 in sub-folders, files that are not text, and any text file above the size
limit (listed in `BHN1_build.out`); from the DRV1, FRZ1 and FCN1 folders, every file not listed above. Some archived
lane files mention working folders that are not part of the public record.

AI-assisted research programme; not peer reviewed. kappa = 1/2 FITTED, 5.41 FITTED, L* FITTED. Footings never pooled.
Cold dark energy is a gravitating field component. Adopts nothing; changes no gate word.
