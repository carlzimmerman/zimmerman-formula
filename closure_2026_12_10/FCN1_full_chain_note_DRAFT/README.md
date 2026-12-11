# FCN1 kit: the machine-checked conditional chain of form B and the one-stiffness problem (research note, 2026-12-10)

Title: "A Machine-Checked Conditional Chain for a Dark-Energy-Scaled Acceleration Law, and the One-Stiffness Problem It
Leaves Open". A companion to SPN1 (the derivation spine, published; its DOI is read from `SPN1_record.json`). Built on
Carl's decision (2026-12-10). **PUBLISHED on Zenodo 2026-12-10: doi:10.5281/zenodo.25078451 (concept doi:10.5281/zenodo.25078450), a new standalone record; receipt `FCN1_record.json`; decision file `closure_2026_12_10/CARLS_DECISION_2026-12-10_FCN1_ZENODO.md`.**

- **Pin:** `FCN1_pin.txt` (first word: an origin commit). Everything is driven by it; nothing in the TeX is edited by
  hand when the pin moves.
- **Sources:** every number and record word is a macro read by `FCN1_sources.py` from committed files at the pin:
  FPC1's `FULL_CHAIN.md` (the word, the premise ledger, the fixed paragraph, the seam, the scope), its Lean outputs
  (`fpc1_full_axioms.out`, `fpc1_full_mutate.out`, `fpc1_full_premises.out`: declarations, axiom lines, sorryAx,
  twins, printed fields) and the addenda's words; BHS1 A1 / A4; DRV1's result (spine word and counts) and spine; the
  mechanism lanes' words (OSP1, OSP2, DJN1, DJN1 A1, CTS1, SHL1, TKS1, FLK1) and the last commit of each word file;
  Carl's decision 2026-12-10 (5.41 read as free, G0b NO-GO, the tally); FRZ1's law and footings; the Lean toolchain
  and Mathlib commit; SPN1's DOI and title; the author and affiliation from CLN1's Zenodo metadata (as SPN1's kit).
- **EGR1 is optional at the pin.** If `closure_2026_12_10/EGR1_expansion_gradient_regulator/VERDICT.md` exists at the
  pin, the sources set `egr_present = 1` and read from its `## Words` table the lane word (row `lane`: bold word plus
  its parenthesis), the two coefficient words and the one-line limit (plain text, no number), and its key from the
  title line; the build sets `\factEGR` to 1, the note's table gains an EGR1 row and one sentence (facts only), the
  description names EGR1 and the archive gains EGR1's folder. Otherwise all of that is absent. The audit (A13) checks
  that the PDF and the archive match the flag.
- **Zenodo metadata** (`FCN1_zenodo_metadata.json`) is written by the build from the facts: a NEW standalone record,
  version 1.0, related identifier SPN1's DOI with relation `continues`.

Order (from the repository root):

    nice -n 17 python3 -I -B closure_2026_12_10/FCN1_full_chain_note_DRAFT/FCN1_sources.py
    nice -n 17 python3 -I -B closure_2026_12_10/FCN1_full_chain_note_DRAFT/FCN1_build.py
    nice -n 17 python3 -I -B closure_2026_12_10/FCN1_full_chain_note_DRAFT/FCN1_audit.py
    nice -n 17 python3 -I -B closure_2026_12_10/FCN1_full_chain_note_DRAFT/FCN1_audit.py --twin

**State:** see `FCN1_build.out` (BUILD: FINAL; tectonic with SOURCE_DATE_EPOCH 2026-12-10; PDF and archive each built
twice identical; 0 warnings) and `FCN1_audit.out` (A1-A13: facts re-read, macros, typed numbers, inline and display
math integers, the law's equation against the record, build, hygiene, words and tally in the PDF, commit ancestry, the
Zenodo description and related identifier, archive members equal to local HEAD's copies, premise and spine counts,
Lean names declared in the archived sources, the EGR1 flag). Twin: `FCN1_audit_twin.out` (A1 catches a changed
premise count).

**Re-pin** (after a lane such as EGR1 lands on origin; no fetch is done by the kit):

    git rev-parse --short=10 origin/main          # read the new origin commit
    # write it as the first word of closure_2026_12_10/FCN1_full_chain_note_DRAFT/FCN1_pin.txt, then run the four
    # commands above in order. A10 and the publish gate compare archived files with local HEAD, so local HEAD must
    # carry the pinned files unchanged.

**Publish kit (run once, 2026-12-10; it refuses a second run while the receipt exists):** `FCN1_publish.py`, copied from `SPN1_publish.py` with the gates unchanged in logic (names,
the decision line, the decision file's name ending, the related identifier changed). Publishing needs Carl's typed
"publish", recorded as a committed decision file `closure_2026_12_10/CARLS_DECISION_YYYY-MM-DD_FCN1_ZENODO.md` (dated
on or after this kit's commit), carrying at column 0 the line `DECISION: publish the note FCN1 on Zenodo`, committed by
itself after this kit, free of refusal words. Then:

    python3 -B closure_2026_12_10/FCN1_full_chain_note_DRAFT/FCN1_publish.py --owner-permission-recorded <that file> --check
    python3 -B closure_2026_12_10/FCN1_full_chain_note_DRAFT/FCN1_publish.py --owner-permission-recorded <that file> --publish

kappa = 1/2 FITTED, 5.41 FITTED, L* FITTED. Footings never pooled. Adopts nothing; changes no gate word.
Cold dark energy is a gravitating field component.
