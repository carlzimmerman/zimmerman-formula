# BHN2: a machine-checked stealth Schwarzschild-de Sitter solution of a khronon-flux action (research note, version 2)

Version 2 corrects version 1 (DOI 10.5281/zenodo.25096659). Version 1 described its admissible variations as smooth
with compact support; the Lean class it rested on asked the analytic level and held only the zero variation. Version 2
states each result on the smooth class, where it is now proved, and Hilbert's variation is a Lean theorem on the chart
rather than a cited premise. `CHANGES_FROM_V1.md` lists every changed sentence.

This archive holds everything behind the note:
- **BHS1_black_hole_solution/**: lane BHS1, the static spherically symmetric black hole of action (A). `RESULT.md` is
  the base result; `RESULT_A5.md` to `RESULT_A8.md` are the addenda version 1 reported; `RESULT_A11.md` shows that the
  class `VarOK` was the zero class and repairs it in copies; `FROZEN_CRITERIA*.md` were committed before each step;
  `DEPARTURES.md` lists every departure (D52: where the equation numbers come from); `BHS1_A*_PATCH.md` are patches
  proposed to the derivation spine (not applied); the scripts and outputs include the axiom checks.
- **HIL1_hilbert_variation/**: Hilbert's variation proved in Lean on a chart (`HIL1.hilbert_variation`), the
  smooth-class copy of A7's matter proofs (`HIL1_Matter.lean`), the total action on the hole
  (`HIL1.total_action_stationary`), and the proof that the old class is the zero class (`HIL1.varOK_trivial`).
- **FEQ1_field_equations/**: the field equations of the P = 0 sector from the action; the hole through the general
  formula (`FEQ1.hole_total_stationary`).
- **BHW1_hole_wide_chart/**: the hole on the wide chart r > 0, f < 1, through the horizon
  (`BHW1.wide_total_stationary`, `BHW1.wide_value_ne_zero`).
- **NVA1_nonvacuity_audit/**: the verdict, part D's file and the Lean file with `NVA1.D.varOKH_trivial` (the
  wide-domain copy of the class is the zero class).
- **PNF1_published_note_fidelity/**: the fidelity check that read version 1 against the Lean (verdict and the two
  readings of this note).
- **lean/**: the Lean sources of the library `BHS1` (`BHS1.lean`, `BHS1/*.lean`, the copies `BHS1/H`, `BHS1/R`,
  `BHS1/RH`), the axiom printers, the MUTATE twins, and the Lean toolchain.
- **DRV1_derivation_spine/**: the spine's result (A19-A22 on row S18), its criteria for A19, the spine table and the
  postulate list.
- **decisions/**, **FRZ1_closure_sheet/**, **FCN1_published_note/**: the gate tally, the footings and fitted
  constants, the companion note's record.
- **BHN1_version_1/**: version 1's Zenodo receipt and its TeX source.
- **The kit**: `BHN2_sources.py` reads every number and word from these files at one git commit (`BHN2_pin.txt`),
  `BHN2_build.py` builds the note and this archive reproducibly, and `BHN2_audit.py` checks facts, macros, typed
  numbers, the typed equations, commit hashes, Lean names, build, hygiene, counts, limits, the correction and the
  Zenodo description.

**The textbook formula.** Carroll's Lecture Notes on General Relativity (arXiv:gr-qc/9712019v1), eq. (4.66), is
cited for the textbook form of Hilbert's variation; it is no longer a premise of the Lean result. Carroll's notes are
cited for that textbook result only; Carroll has no connection to this work. The PDF of the notes is not in this
archive.

**Reading, not rebuilding.** The archive is for reading the sources and outputs; a rebuild needs a Lean 4 project
with Mathlib at the stated commit and the repository's lakefile (not carried). Each lane folder holds its build script
and its run-of-record logs.

**Folder mapping** (archive folder -> repository folder): `BHS1_black_hole_solution/`, `DRV1_derivation_spine/` ->
the folders of the same name under `closure_2026_12_10/`; `HIL1_hilbert_variation/`, `FEQ1_field_equations/`,
`BHW1_hole_wide_chart/`, `NVA1_nonvacuity_audit/`, `PNF1_published_note_fidelity/` -> the folders of the same name
under `closure_2026_12_11/`; `decisions/` -> `closure_2026_12_10/`; `FRZ1_closure_sheet/` ->
`closure_2026_12_08/FRZ1_record_freeze/`; `FCN1_published_note/` -> `closure_2026_12_10/FCN1_full_chain_note_DRAFT/`;
`BHN1_version_1/` -> `closure_2026_12_10/BHN1_black_hole_note_DRAFT/`; `lean/` -> `fable_independent_2026/lean_2026/`;
the kit -> `closure_2026_12_11/BHN2_black_hole_note_v2/`.

**Not carried.** The Lean project files (`lakefile.toml`, `lake-manifest.json`) and Mathlib itself; the repository's
other Lean libraries and lanes (the record modules the lanes import outside `BHS1` are not carried); files in
sub-folders of the lane folders (the twins), files that are not text, and any text file above the size limit (listed
in `BHN2_build.out`); from the DRV1, FRZ1, FCN1, NVA1, PNF1 and version-1 folders, every file not listed above. Some
archived lane files mention working folders that are not part of the public record.

AI-assisted research programme; not peer reviewed. kappa = 1/2 FITTED, 5.41 FITTED, L* FITTED. Footings never pooled.
Cold dark energy is a gravitating field component. Adopts nothing; changes no gate word.
