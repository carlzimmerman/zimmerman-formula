# FCN2 (version 2 of the FCN1 note): a machine-checked conditional chain for a dark-energy-scaled acceleration law, and the one-stiffness problem it leaves open (research note)

This archive holds everything behind version 2 of the note. What changed from version 1, entry by entry, is in
`CHANGES_FROM_V1.md`; the note's section "Changes from version 1" summarises it.

- **FPC1_first_principles_chain/**: the assembled chain. `FULL_CHAIN.md` is the reader's sheet of the master theorem
  `full_chain` (premise ledger, theorems, what stays a premise, the seam, what is outside the implication);
  `RESULT_FULL.md` and the earlier addenda's `RESULT_*.md` and `FROZEN_CRITERIA_*.md`; the Lean sources
  (`FPC1*.lean`) and the twins (`mutate/`); the build scripts (`build_*.sh`) and their outputs (`fpc1_*_axioms.out`,
  `fpc1_*_premises.out`, `fpc1_*_mutate.out`).
- **OSP1_.../, OSP2_.../, DJN1_dynamic_join/, CTS1_.../, SHL1_.../, TKS1_.../, FLK1_flat_expansion_keys/** (and
  **EGR1_expansion_gradient_regulator/** when the note's EGR1 row is printed): the mechanism lanes for the one-stiffness problem, each with its frozen
  criteria, its result or verdict file (where its words are read), its Lean files, scripts and outputs.
- **BHS1_black_hole_solution/, BHR1_black_hole_relations/**: the black-hole results the note cites (BHS1's addenda,
  BHR1's Lean module compiled by the chain's build).
- **HIL1_hilbert_variation/, FEQ1_field_equations/, BHW1_hole_wide_chart/, SRA1_static_reduction_from_action/,
  TPS1_two_potential_static/, NVA1_nonvacuity_audit/**: the later lanes whose Lean results version 2 uses where
  version 1 called a step cited or assumed (each with its criteria, verdict, Lean sources, build script and outputs;
  their twin folders are not carried).
- **PNF1_published_note_fidelity/**: the sentence-by-sentence check of the published notes against the Lean (criteria,
  verdict and the two readings of this note) that version 2 corrects.
- **SKY1_screen_from_the_action/**: the result of the lane whose computer algebra gives the screen's kernel.
- **RCM1_retained_cold_mass/, KHL1_kids_host_line/, FRS1_forest_row_split_law/**: the verdict files of the later lanes
  on the cold term's stiffness that the note lists by id and word.
- **FCN1_version1/**: the receipt of version 1 (its deposition id, DOI and concept DOI are read from it).
- **DRV1_derivation_spine/**: the spine's result, spine table and postulate list (the counts and words the note quotes).
- **RDR1_chain_reader/**: the longer reader's version of this note, with a source for every statement.
- **decisions/**: the author's decisions of 2026-12-10 that the note cites (the cold share read as free with the gate tally;
  the G11a erratum, which repeats the tally unchanged; P14 stays a postulate).
- **FRZ1_closure_sheet/, SPN1_published_note/**: the closure sheet (footings and fitted constants) and the companion
  note's Zenodo record.
- **lean/**: the Lean sources of the libraries the chain imports or cites (DRV1, ELV1, ELV2, PNX1, BHS1, SKY1), the Lean
  toolchain (Mathlib's commit is named in the note).
- **The kit**: `FCN2_sources.py` reads every number and word from these files at one git commit, `FCN2_build.py`
  builds the note and this archive reproducibly, and `FCN2_audit.py` checks facts, macros, typed numbers, commit
  hashes, Lean names, build, hygiene, the premise counts, the Zenodo description and the version-2 corrections.

**Reading, not rebuilding.** The archive is for reading the sources and outputs; a rebuild needs the repository's
layout and a Lean 4 project with Mathlib at the stated commit. In the repository, from its root,
`bash closure_2026_12_10/FPC1_first_principles_chain/build_full.sh <temp dir>` rebuilds the chain and writes the
axiom, premise and twin outputs.

**Folder mapping** (archive folder -> repository folder): `FPC1_first_principles_chain/`, `OSP1_...`, `OSP2_...`,
`DJN1_dynamic_join/`, `CTS1_...`, `SHL1_...`, `TKS1_...`, `FLK1_flat_expansion_keys/`, `EGR1_...`,
`BHS1_black_hole_solution/`, `BHR1_black_hole_relations/`, `DRV1_derivation_spine/`, `RDR1_chain_reader/`,
`SKY1_...`, `FRS1_...` -> the folder of the same name under `closure_2026_12_10/`; `HIL1_...`, `FEQ1_...`, `BHW1_...`,
`SRA1_...`, `TPS1_...`, `NVA1_...`, `PNF1_...`, `RCM1_...`, `KHL1_...` -> the folder of the same name under
`closure_2026_12_11/`; `FCN1_version1/` -> `closure_2026_12_10/FCN1_full_chain_note_DRAFT/`; `decisions/` -> `closure_2026_12_10/` (the decision files);
`FRZ1_closure_sheet/` -> `closure_2026_12_08/FRZ1_record_freeze/`; `SPN1_published_note/` ->
`closure_2026_12_10/SPN1_derivation_spine_note_DRAFT/`; `lean/` -> `fable_independent_2026/lean_2026/`; the kit ->
`closure_2026_12_11/FCN2_full_chain_note_v2/`.

**Not carried.** The Lean project files (`lakefile.toml`, `lake-manifest.json`) and Mathlib itself; the repository's
other Lean libraries and lanes; files of the lanes in sub-folders other than `mutate/`, files that are not text, and
any text file above the size limit (listed in `FCN2_build.out`); from the FRZ1, SPN1, FCN1, PNF1, SKY1, RCM1, KHL1 and FRS1
folders, every file but those named above. Some archived lane files mention working folders that are not part of the
public record.

AI-assisted research programme; not peer reviewed. kappa = 1/2 FITTED, 5.41 FITTED, L* FITTED. Footings never pooled.
Cold dark energy is a gravitating field component. Adopts nothing; changes no gate word.
