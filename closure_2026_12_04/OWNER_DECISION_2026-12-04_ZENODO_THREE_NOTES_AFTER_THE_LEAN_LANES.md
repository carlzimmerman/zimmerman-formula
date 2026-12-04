# Owner decision 2026-12-04: the three finished notes go to Zenodo once the three Lean lanes have landed

Recorded by the coordinating session, committed alone. Never edited; a change is a new dated file.

This file records the owner's words and the condition he set. It is NOT one of the three gate files: each kit's publish
script asks for its own decision file carrying its own decision line, committed by itself after the kit's last commit.
Those three files are written when the condition below is met, and each cites this file. This file carries none of the
three gate lines.

## The exchange (coordinating chat, 2026-12-04)

1. The owner, about 21:00 UTC: "push to zenodo when everything lands"
2. The coordinating session answered that the sentence did not name the records, and put this to him:
   - "Ready now: the Oort erratum, the KiDS isolation note and the wide-binary distance note. I checked all three kits
     just now: unchanged since they were built and reviewed, identical on the public branch, and no decision file exists
     for any of them."
   - "Oort form: the erratum can go out as version 2 of the August record or as a standalone record. I recommend
     version 2, so anyone landing on the August DOI is pointed to the correction."
   - "Still left for a person in each kit: your own read of the references, plus a few small items (for example the
     Heisler & Tremaine author list in the Oort erratum, and a DESI stellar-mass unit that two official pages give
     differently in the KiDS note)."
   - "The three new lanes: their results are not in any kit. Once they land I'll build a draft note and kit for them,
     which would need its own yes."
   - The question: "When the lanes have landed, do I deposit all three finished notes, with the Oort erratum as version 2
     of the August record?"
3. **The owner's answer, verbatim, about 21:05 UTC: "Yes, all three"**

## What this authorises

Three Zenodo deposits, each through its kit's own publish script and gates, after the condition is met:

| kit | folder | kit as reviewed (origin/main) | form |
|---|---|---|---|
| Oort erratum (OORT1E) | `closure_2026_12_03/OORT1E_oort_note_erratum_DRAFT/` | 8564db64a1 | version 2 of the August record (concept DOI 10.5281/zenodo.21966645; version 1 is 10.5281/zenodo.21966646), keeping version 1's four files |
| KiDS isolation note (KIL1) | `closure_2026_12_04/KIL1_kids_isolation_leakage_note_DRAFT/` | 3fde5b9782 | a new standalone record |
| wide-binary distance note (WBD1) | `closure_2026_12_04/WBD1_wide_binary_distance_note_DRAFT/` | 38874a476b | a new standalone record |

**The condition ("when the lanes have landed").** The three lanes launched from the coordinating chat on 2026-12-04 at
about 20:50 UTC have each returned their final report, and the coordinating session has checked each lane's commits and
put them on origin/main:

- `closure_2026_12_04/GTL1_gate_table_in_lean/`
- `closure_2026_12_04/KLP1_kernel_linear_programme/`
- `closure_2026_12_04/H2N1_h2_nonradial_pi6_at_p9/`

A lane that ends with NO WORD, or with a result against the form, has landed. The condition is about the lanes being
finished and on the record, whatever they read.

## What it does not authorise

- Any other deposit. A note built from the three Lean lanes needs its own question and its own answer.
- The Oort erratum as a standalone record.
- A change to the text or numbers of any of the three notes. Each kit is deposited as reviewed. If a kit's own gates
  (build, audit, Lean, committed files) do not pass on the day, that kit stays undeposited and the question returns to the
  owner; the other two are not held for it.
- Reading, printing or storing the Zenodo token by the session. The publish scripts read it where the owner keeps it.

## What the owner had been told about each kit before deciding

- All three: the references have been read by look-up lanes and a second independent check, not by a person.
- OORT1E: the Heisler & Tremaine 1986 author list, three one-page summaries, and two classical papers not read.
- KIL1: the journal text of two quoted sentences of Brouwer et al. 2021 was read from the preprint; the DESI stellar-mass
  column's unit is given differently on two official pages.
- WBD1: Gaia DR4 has no data DOI cited; the repository is not named in the note.

## What it does not change

- No registered Gaia DR4 word changes. Form B stays the adopted form, with rule 6 and the stiffness P9. Nothing is
  adopted. The three notes say what their kits say and nothing more.
- kappa = 1/2 and 5.41 FITTED. Footings never pooled.
