# SPN2 kit: the spine note, version 2 (corrected; research note, 2026-12-11)

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

Title (unchanged from version 1): "A Machine-Checked Derivation Spine for a Dark-Energy-Scaled Acceleration Law: What
Is Proved, What Is Postulated, What Is Fitted". Version 2.0, a NEW VERSION of the published record (version 1:
deposition 25063948, DOI 10.5281/zenodo.25063948, concept DOI 10.5281/zenodo.25063947; kit
`closure_2026_12_10/SPN1_derivation_spine_note_DRAFT/`, which this kit copies and never edits).

**State: DRAFT, NOT PUBLISHED.** Publishing is the lead's step on Carl's decision; this kit has no publish script, no
decision file and no receipt.

- **Why version 2.** The fidelity check PNF1 (`closure_2026_12_11/PNF1_published_note_fidelity/`) read every
  Lean-backed sentence of version 1 against the Lean statement it names and found sentences that claim more than the
  Lean proves (11 distinct gaps) and two rows it could not decide. Version 2 rewrites each such sentence to say what
  the Lean says, names the declarations beside the claims, settles the two undecided rows from the Lean, withdraws
  "Every open gap is named", qualifies the PROVED count in the abstract, and carries a section "Changes from version
  1". `CHANGES_FROM_V1.md` is the full list of edits of version-1 sentences: every PNF1 entry that was not FAITHFUL
  with old sentence, new sentence, Lean names and why the new sentence is exact, the claims version 2 adds or narrows,
  and every other edit. A fix round after two independent readers of the first draft cites lane PNC1's Lean for the
  all-time classes (S9's Bianchi route, S13a's background statement, S13c's history), prints every hypothesis of the
  S12c and S14b declarations, and states, marked as the record's computer algebra and not Lean, that KM1's map and
  PNX1's reading of the action's constants put the action at eps = alpha = 0, outside the scalar-health range.
- **Pin:** origin `7630b2d277` (`SPN2_pin.txt`); the first draft was pinned at `236a6924cb`, and the commits
  between the two add only insertions and dated paragraphs (no spine file changed; every fact read at the first pin
  reads the same at the new one). Version 1's pin was `5c381e3395`. Between the two the spine's
  grading changed (DRV1 addenda A9-A22: one word per row with the words PROVED, PROVED-DISCRETE,
  COMPLETE-WITH-NUMERICS, POSTULATE, FITTED, OPEN; a new row S18); the note prints both version 1's word and the word
  at the pin for every row. Every other number and word read by version 1's rules is unchanged at the new pin.
- **Sources:** every number and word is a macro read by `SPN2_sources.py` from committed files at the pin (245
  facts): version 1's sources (DRV1 RESULT, SPINE section 1, POSTULATES; ELV1, ELV2, PNX1, HLZ1, BST1 results; Carl's
  decision of 2026-12-10; FRZ1; the Lean toolchain and Mathlib commit; CLN1's record and metadata), plus SPINE's
  final table and A22 counts, A9's rule for PROVED, P15 and P17, the residual words of the non-PROVED rows, the later
  lanes' words (PNF1, NVA1, ELV1 A5 and A6, HIL1, BHS1 A11, BHW1, FEQ1, SRA1, TPS1 with its tail, GCW1), PNC1's
  run-of-record lines (its result file is not at the pin, so its word is not printed), KM1's map and window lines,
  PNF1's tally for this note, and
  version 1's receipt (deposition id, DOI, concept DOI) and pin; FCN1's DOI.
- **Lean:** read at the pin, not recompiled. Between version 1's pin and the new pin the Lean of DRV1, ELV1, ELV2 and
  PNX1 gained only insertions (DRV1.lean and ELV1.lean gained import lines; no cited declaration changed). PNC1's Lean,
  its twins and controls and its run-of-record outputs are archived. Every Lean name printed in the note is checked
  by the audit to be declared in the archived sources; PNC1's seven names are also checked against its archived
  axiom output.

Order (from the repository root):

    nice -n 17 python3 -I -B closure_2026_12_11/SPN2_spine_note_v2/SPN2_sources.py
    nice -n 17 python3 -I -B closure_2026_12_11/SPN2_spine_note_v2/SPN2_build.py
    nice -n 17 python3 -I -B closure_2026_12_11/SPN2_spine_note_v2/SPN2_audit.py
    nice -n 17 python3 -I -B closure_2026_12_11/SPN2_spine_note_v2/SPN2_audit.py --twin

Outputs: `SPN2_facts.json`, `SPN2_facts_macros.tex`, `SPN2_spine_note_2026.pdf` (tectonic from its cache, built
twice identical, SOURCE_DATE_EPOCH 2026-12-11), `SPN2_archive_2026.zip` and `SPN2_archive_manifest.json` (built
twice identical; record members read from git at the pin), `SPN2_zenodo_metadata.json` (written by the build: NEW
VERSION of record 25063948, version "2.0", title, creators, license and keywords as version 1),
`SPN2_build.out` (ends BUILD: FINAL), `SPN2_audit.out` (ends AUDIT: PASS), `SPN2_audit_twin.out`.

Audit checks: A1-A11 as version 1 (A10 now compares archive members with the pin and with the working copy; A11
checks both sets of row words against the record's counts), plus A12 (every Lean name printed is declared in the
archived Lean sources, PNC1's names also in its axiom output on Lean's three axioms), A13 (the abstract's correction
sentence, the changes section with a row for every gap, the fixed line in this README and in CHANGES_FROM_V1.md), A14
(wording rules; the withdrawn sentence not asserted) and A15 (the fixed S14b sentences, the PNC1 citations in each
place, "Here k is the coupling", and no sentence saying the all-time argument "is not a Lean lemma"). A10 also checks
that the pin equals the commit `git show` reads and is an ancestor of origin/main. Twins: a changed PROVED count (A1);
version 1's withdrawn sentence restored with the changes section removed (A13, A14); the sentence "For this route that
argument is not a Lean lemma." inserted (A15).

kappa = 1/2 FITTED, 5.41 FITTED, L* FITTED. Footings never pooled. Cold dark energy is a gravitating field component.
A Lean proof shows an implication from stated premises, not that nature obeys them. Adopts nothing; changes no gate
word.

PUBLISHED 2026-12-11 as version 2.0: doi:10.5281/zenodo.25110474 (new version of doi:10.5281/zenodo.25063948; concept doi:10.5281/zenodo.25063947). Receipt: SPN2_record.json. Any wording above that calls this kit a draft or unpublished describes it before that date.
