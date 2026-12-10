# SPN1: a machine-checked derivation spine for a dark-energy-scaled acceleration law (research note)

This archive holds everything behind the note:
- **DRV1_derivation_spine/**: the spine (`SPINE.md`: every step, its Lean theorems and its word), the postulate list
  (`POSTULATES.md`), the result with its addenda and patches (`RESULT.md`), the frozen criteria of each addendum, the
  mutation twins, regressions, axiom audits and the certificate inventory.
- **ELV1_variation_and_bianchi/, ELV2_3d_uniqueness/**: the Euler-Lagrange variation (spherical, then any bounded open
  region in three dimensions, field nulls included), the Bianchi step on flat FRW, and uniqueness of the
  three-dimensional field equation on boxes; criteria, results, spine patches, mutation twins and axiom audits.
- **PNX1_pn_from_action/**: the post-Newtonian field equations of the covariant action, derived by computer algebra
  (script and output), with its Lean check of the extracted coefficient equations.
- **HLZ1_helmholtz_curl_term/**: the size of the curl term (AQUAL against QUMOND) on the graded rows.
- **BST1_self_consistency_bootstrap/**: the self-consistency closures tried for the fitted constants.
- **decisions/**: Carl's decision of 2026-12-10 (the cold share read as a free initial condition; G0b recorded as a
  no-go) with the tally it sets.
- **FRZ1_closure_sheet/, CLN1_published_note/**: the gate table and the law as frozen, and the published closure
  note's record.
- **lean/**: the Lean sources of the four libraries (DRV1, ELV1, ELV2, PNX1) and the Lean toolchain. With Mathlib at
  the commit the note names and one `[[lean_lib]]` block per library (`name = "DRV1"`, and so on) in a Lake project,
  `lake build DRV1` (and ELV1, ELV2, PNX1) rebuilds them; the `*_Axioms.lean` files print each theorem's axioms.
- **The kit**: `SPN1_sources.py` reads every number and word from these files at one git commit, `SPN1_build.py`
  builds the note and this archive reproducibly, and `SPN1_audit.py` checks facts, macros, typed numbers, commit
  hashes, build, hygiene, the spine's counts and the Zenodo description.

AI-assisted research programme; not peer reviewed. kappa = 1/2, the cold share 5.41 and the screen length L* are
FITTED. Footings (two a0 values) are never pooled. Cold dark energy is a gravitating field component. This note adopts
nothing and changes no gate word.
