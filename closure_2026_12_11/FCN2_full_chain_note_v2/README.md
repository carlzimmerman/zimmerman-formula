# FCN2 kit: version 2 of the full-chain note (FCN1), corrected against the Lean

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

**State: DRAFT, NOT PUBLISHED.** Publishing this as a new version of the Zenodo record of version 1 is the lead's
step on Carl's decision; this kit has no publish script, no decision file and no receipt.

Title (unchanged): "A Machine-Checked Conditional Chain for a Dark-Energy-Scaled Acceleration Law, and the
One-Stiffness Problem It Leaves Open". Version 2.0. Version 1: kit `closure_2026_12_10/FCN1_full_chain_note_DRAFT/`
(not edited), receipt `FCN1_record.json` (deposition id, DOI and concept DOI are read from it by the sources script).
Related identifier as version 1: the spine note's DOI, relation `continues`.

What version 2 corrects: lane PNF1 (`closure_2026_12_11/PNF1_published_note_fidelity/`) read every Lean-backed
sentence of version 1 against the Lean statement it names. Its verdict lists six distinct gaps for this note (the
Jeans carrier, the Jeans subtraction, the screen kernel, the independence models, Omega_Lambda, the hole's chart),
one NOT DECIDED entry (the abstract's Jeans mention) and one sentence to add (the Einstein premise, FEQ1's
`premise_link`). A later lane, PNC1, found one more gap (the static and seam conjuncts take their background slot
from A7's all-time class, which holds no universe with matter); version 2 states it. Version 2 rewrites each sentence to say what the Lean says, names the cited steps in every list of
cited steps, and states the later lanes' results (FEQ1, SRA1, TPS1, HIL1, BHW1, NVA1) where version 1 called a step
cited or assumed. `CHANGES_FROM_V1.md` gives every PNF1 entry that was not FAITHFUL with the old and new sentence;
the note's section "Changes from version 1" summarises it.

- **Pin:** `FCN2_pin.txt` (first word: the origin commit 236a6924cb). Everything is driven by it.
- **Sources:** `FCN2_sources.py`, FCN1's script with the same logic plus the facts version 2 needs (version 1's
  receipt; PNF1's word and gap count; the words and key sentences of HIL1, FEQ1, BHW1, SRA1, TPS1, NVA1 from their
  VERDICT.md files; the words of RCM1, KHL1, FRS1 stages 1 and 2; the spine's S18 readings A20 to A22 and A22's
  counts; the Jeans subtraction from `FPC1_A12.lean`'s header and the carrier's scope note from `FPC1_CLOSED.lean`;
  SKY1's word and its Lean file's computer-algebra sentence; the fix round adds TPS1's gauge sentence and its whole word
  line, the constant of SRA1's `Rem_bound` read from its statement, and version 1's pin, latest spine addendum and
  spine-file commit read from version 1's committed facts file, printed beside the new pin's). 222 facts.
- **Build:** `FCN2_build.py` (tectonic, SOURCE_DATE_EPOCH 2026-12-11, PDF and archive each built twice identical;
  writes `FCN2_zenodo_metadata.json`: a NEW VERSION of version 1's record, version 2.0, related identifier SPN1's DOI
  `continues`). The archive adds the later lanes' folders (text files at top level), PNF1's criteria, verdict and the
  two readings of this note, SKY1's result and Lean file, the three later stiffness lanes' verdicts, version 1's
  receipt and `CHANGES_FROM_V1.md`.
- **Audit:** `FCN2_audit.py`, FCN1's checks A1 to A14 (A10 requires the pin in `FCN2_pin.txt` to be an ancestor of
  origin/main and compares every archived record member with `git show <pin>:<path>`; differences from the working
  copy and from HEAD are printed as information only, since other sessions edit the working tree; A12 resolves dotted
  Lean names such as `FPC1FS.static_indep` through the archived files' namespaces) plus A15 (the abstract's correction sentence, the
  section "Changes from version 1" in TeX and PDF, the version-1 sentences PNF1 graded STRONGER IN PROSE absent, the
  Lean names of each gap typed, `CHANGES_FROM_V1.md` rows equal to PNF1's non-FAITHFUL entries, the fixed line here
  and there) and a version / new-version check on the metadata (A9v), and A16 (the phrase "every Jeans conjunct" absent from the
  TeX, the PDF text, the description and `CHANGES_FROM_V1.md`: only `jeans_derived` carries `hsub`). Twin
  (`FCN2_audit_twin.out`): a changed fact caught by A1, and the Jeans phrase put back into a copy of the TeX caught by
  A16. The build reads every record member from the pin with `git show`, never from the working tree.

Order (from the repository root):

    nice -n 17 python3 -I -B closure_2026_12_11/FCN2_full_chain_note_v2/FCN2_sources.py
    nice -n 17 python3 -I -B closure_2026_12_11/FCN2_full_chain_note_v2/FCN2_build.py
    nice -n 17 python3 -I -B closure_2026_12_11/FCN2_full_chain_note_v2/FCN2_audit.py
    nice -n 17 python3 -I -B closure_2026_12_11/FCN2_full_chain_note_v2/FCN2_audit.py --twin

Facts that read differently from version 1's pin (af8bf7031e): the spine's latest addendum (A16 -> A22) and its
result file's commit. Every other version-1 fact reads the same; the one-stiffness section is re-read, not rewritten.

kappa = 1/2 FITTED, 5.41 FITTED, L* FITTED. Footings never pooled. Adopts nothing; changes no gate word.
Cold dark energy is a gravitating field component.

PUBLISHED 2026-12-11 as version 2.0: doi:10.5281/zenodo.25110479 (new version of doi:10.5281/zenodo.25078451; concept doi:10.5281/zenodo.25078450). Receipt: FCN2_record.json. Any wording above that calls this kit a draft or unpublished describes it before that date.
