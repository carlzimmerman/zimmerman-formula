# PNF1 — FROZEN CRITERIA: do the three published notes say what the Lean says?

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

Committed alone, before any PNF1 table or result.

## Why

The published black-hole note says its stationarity theorem holds for every smooth variation with compact support.
The Lean class behind it asked the analytic level, so it held only the zero variation (HIL1, NVA1). The notes' own
audits check that printed words and numbers equal the record's files; they do not check that a sentence says what
the Lean statement says. NVA1 graded Lean theorems for non-vacuity; it did not read the notes. This lane reads the
notes.

## Input

The three notes as published, from their kits (source text at each kit's pin):

| note | DOI | kit folder | pin |
|---|---|---|---|
| SPN1 spine note | 10.5281/zenodo.25063948 | `closure_2026_12_10/SPN1_derivation_spine_note_DRAFT/` | 5c381e3395 |
| FCN1 full-chain note | 10.5281/zenodo.25078451 | `closure_2026_12_10/FCN1_full_chain_note_DRAFT/` | af8bf7031e |
| BHN1 black-hole note | 10.5281/zenodo.25096659 | `closure_2026_12_10/BHN1_black_hole_note_DRAFT/` | ea13aed406 |

## Method

One part per note. Every sentence, table row, abstract line or caption that asserts a mathematical statement as
proved, checked or derived in Lean (by naming a Lean declaration, a row word such as PROVED, or the phrase
"machine-checked" or equivalent) is one entry. For each entry:

1. the claim in the note's words, with its line in the source text;
2. the Lean declaration(s) it rests on, located in the record's source (through the note's facts file, the spine's
   row, or the named declaration);
3. the Lean statement, read from source: binders, hypothesis classes (opened up to their definitions), conclusion;
4. one verdict:
   - **FAITHFUL**: the Lean statement says what the sentence says, with the hypotheses the note states there or in
     the same section.
   - **STRONGER IN PROSE**: the sentence claims more than the Lean statement. The gap is named: a class that is
     narrower, empty or degenerate; a hypothesis the note does not state; a different object; a conclusion the Lean
     does not have.
   - **WEAKER IN PROSE**: the Lean proves more than the sentence says.
   - **NOT A LEAN CLAIM**: the entry asserts nothing about Lean (prose, data, a cited theorem stated as cited).
   - **NOT DECIDED**: could not be located or read within the part.
5. where the declaration is in NVA1's tables, NVA1's verdict beside it (DEGENERATE, the restricted background, and
   so on), and whether the note states the restriction.

Where the Lean has changed since the note's pin, the statement at the pin is the one compared (read with
`git show <pin>:<path>`); a later repair is noted beside the entry and does not change the verdict.

## Controls (known answers)

- BHN1's sentence that the action is stationary under every smooth variation with compact support in the chart must
  come out STRONGER IN PROSE.
- FCN1's sentence that the final assembly states the background on an open time interval must come out FAITHFUL.
- SPN1's rows S13a and S13c must come out STRONGER IN PROSE unless the note states that the background structure
  has no member with matter and non-negative rho_L (lead's reading before the freeze: it does not).

If a control comes out wrong the part is redone.

## Words

- **NO FURTHER MISMATCH FOUND**: beyond the controls, no entry is STRONGER IN PROSE, and NOT DECIDED is at most
  10 % of entries.
- **MISMATCHES FOUND: n**: n entries beyond the controls are STRONGER IN PROSE. Each is listed with note, line,
  sentence, Lean name and the gap.
- **CHECK INCOMPLETE**: NOT DECIDED above 10 %.

Per note, beside the word: whether the note's headline claim (title and abstract) is true as printed today, given
the record at origin, and through which theorem.

## Checks

- Every STRONGER IN PROSE entry is read by the lead against the note's text and the Lean source before the word is
  written.
- A seeded sample of 20 FAITHFUL entries (seed 20261211) is read by the lead the same way.
- The source texts read are the kits' files; their SHA-256 values are recorded.

## Limits (stated now)

- This compares sentences with Lean statements. It proves nothing new and judges no physics.
- Numbers, data comparisons and gate words in the notes are outside this lane (the notes' own audits cover them).
- No note, kit or Lean file is edited here. Whether a corrected version of any note is issued is Carl's decision.
