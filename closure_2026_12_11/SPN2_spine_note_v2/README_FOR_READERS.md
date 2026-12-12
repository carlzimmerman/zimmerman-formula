# SPN2: a machine-checked derivation spine for a dark-energy-scaled acceleration law (research note, version 2)

This is version 2 of the note. It corrects version 1 where a sentence said more than the Lean statement it names;
`CHANGES_FROM_V1.md` lists every change, and the note has a section "Changes from version 1".

This archive holds everything behind the note:
- **DRV1_derivation_spine/**: the spine (`SPINE.md`: every step, its Lean theorems, the word version 1 printed and
  the final table with the words the record gives the rows now), the postulate list (`POSTULATES.md`), the result
  with its addenda (`RESULT.md`), the frozen criteria of each addendum (A9's holds the rules of the six words), the
  mutation twins, regressions, axiom audits and the certificate inventory.
- **ELV1_variation_and_bianchi/, ELV2_3d_uniqueness/**: the Euler-Lagrange variation (spherical, then any bounded open
  region in three dimensions, field nulls included), the Bianchi step on flat FRW, uniqueness of the
  three-dimensional field equation on boxes, and ELV1's later addenda (the sixth: the galaxy medium on all of
  space).
- **PNX1_pn_from_action/**: the post-Newtonian field equations of the covariant action, derived by computer algebra,
  with its Lean check of the extracted coefficient equations.
- **HLZ1_helmholtz_curl_term/**, **BST1_self_consistency_bootstrap/**: the size of the curl term on the graded rows;
  the self-consistency closures tried for the fitted constants.
- **PNF1_published_note_fidelity/**: the check of version 1's sentences against the Lean, entry by entry.
- **NVA1_nonvacuity_audit/**: which hypothesis classes of the spine's Lean names are empty, degenerate or restricted
  (with its Lean files).
- **FPC1_interval_background/**: the full chain's background on an interval of time (Lean), cited beside row S9.
- **PNC1_published_note_corrections/**: the Lean behind the corrections of rows S9, S13a and S13c (the all-time
  classes hold no universe with dust and a non-negative cosmological constant; the members named in the note), its
  frozen criteria, its mutation twins and controls, and its run-of-record outputs (build, axioms, twins).
- **KM1_khronon_momentum/**: the computer-algebra script whose header gives the map from the clock's constants to the
  scalar sector's (eps, alpha), read in the note's S14b paragraph (computer algebra, not Lean).
- **HIL1/, FEQ1/, SRA1/, TPS1/, BHW1/, GCW1/, BHS1_A11/**: the verdicts of later lanes listed in the section "Since
  version 1".
- **SPN1_version1/**: version 1's text, pin and publication receipt; **FCN1_published_note/**: the full-chain note's
  receipt.
- **decisions/**, **FRZ1_closure_sheet/**, **CLN1_published_note/**: Carl's decision of 2026-12-10, the gate table and
  the law as frozen, and the published closure note's record.
- **lean/**: the Lean sources of the four libraries (DRV1, ELV1, ELV2, PNX1) and the Lean toolchain. With Mathlib at
  the commit the note names and one `[[lean_lib]]` block per library in a Lake project, `lake build DRV1` (and ELV1,
  ELV2, PNX1) rebuilds them; the `*_Axioms.lean` files print each theorem's axioms.
- **The kit**: `SPN2_sources.py` reads every number and word from these files at one git commit, `SPN2_build.py`
  builds the note, this archive and the Zenodo metadata reproducibly, and `SPN2_audit.py` checks facts, macros, typed
  numbers, commit hashes, build, hygiene, the spine's counts, the Lean names printed, the changes section and the
  Zenodo description.

AI-assisted research programme; not peer reviewed. A Lean theorem shows an implication from stated premises, not that
nature obeys them. kappa = 1/2, the cold share 5.41 and the screen length L* are FITTED. Footings (two a0 values) are
never pooled. Cold dark energy is a gravitating field component. This note adopts nothing and changes no gate word.
