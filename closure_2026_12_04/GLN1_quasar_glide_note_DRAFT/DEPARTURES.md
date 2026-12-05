# GLN1 departures (DRAFT, NOT PUBLISHED; append-only)

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## D1 (2026-12-04, committed alone before any revised kit file): revision after the independent review and the second reference check

Inputs: `REVIEW_INDEPENDENT.md` (origin b7e1302c13; 4 MUST FIX, 13 SHOULD FIX, 10 OPTIONAL) and
`closure_2026_12_04/GLN1C_reference_check/REFCHECK.md` (origin f96a77570a; PROVISIONAL), and the coordinating session's
correction of its own brief. Nothing is published; Zenodo is not contacted; no token is read.

**Statements of FROZEN_CRITERIA.md that change.**
- Section 3 item 1 and section 3 wording ("never says that the data favour or disfavour any theory"): the coordinating
  session corrected its brief. The note now carries a short disclosure section, as plain facts with their source files
  and no adjective: QAC1's frozen labels exactly as QAC1 prints them (the project's adopted form, form B, EXCLUDED on the
  glide taken as V_c^2/R0, the predicted halo CONSISTENT, like for like PREDICTED HALO PREFERRED, A1 LEVEL), and DR4MJ1's
  own statements on how the glide moves its joint word. It says the authors' framework is affected by which reading
  holds and that the note decides between none. The note's own prose still grades nothing (finding 1).
- Section 2 (sources) and the pin: the pin moves from 38e43279fa to origin/main b7e1302c13, which holds REFCHECK.md
  (added at f96a77570a) and the review. Every source that existed at 38e43279fa must be byte-equal at the new pin (checked
  by `GLN1_sources.py`). New sources: REFCHECK.md; DR4MWV1 `BLIND_RERUN.md` (the record's earlier V_c(R0) = 229.15 +-
  9.80 km/s and why its error bars come from a mixture); QAC1 `RED_TEAM.md` (its 3.2 / 2.7 sigma for that value); MWD1
  `DEPARTURES.md` (D4: how the 3.44 km/s systematic is built).
- Section 4 (error treatments): S is kept only in the table, labelled "statistical only; omits MWD1's systematic", and is
  no longer quoted in the summary, abstract or metadata (finding 3). A second record row uses the earlier error 9.80 km/s
  for the same self-built V_c(R0) (finding 2). A stated row says what no treatment contains: a large-scale astrometric
  systematic of the glide, sized only by the release-to-release shifts the sources give (DR4 minus DR3 on the same
  sources; EDR3 to DR4 in the Collaboration's paper) (finding 3). The text no longer says the treatments were fixed
  before the numbers (finding 12).
- Section 3 item 2 (summary): it leads with the per cent difference and the range of sigma over M and F and the two
  circular-speed errors, with the DR4-minus-DR3 statement in the same sentence (coordinating session, item 4).
- Section 3 item 6: QAC2 is quoted as its frozen word NO WORD, with 4 of 17 comparisons powered and which kinds of split
  had power and which were not available; no sentence turns it into a finding (finding 4).
- Section 3 item 4: each expectation's solar frame is printed beside it (v_y or Theta0 + V_sun, the Sgr A* proper motion,
  the peculiar speed), with how much of the gap between the two expectations each accounts for; reading (c) is corrected
  and the Julian-year item dropped (findings 5, 16).
- Section 3 item 8 and the reference list: each earlier paper's own verdict as the look-up gives it, the EDR3 paper's
  agreement statement included; no paper is presented as stating an excess unless the look-up shows it (findings 6, 8).
  Labels now come from REFCHECK.md's verdicts ("read on two pages", "read on two pages, both arXiv", "read on one page"
  for the fields not read twice), with QAC4's first label beside them; the one DIFFERS is applied ("may reflect", the
  LMC named); the minus sign of the Sgr A* proper motion and the author diacritics REFCHECK.md shows are restored; the six
  NOT READ fields are listed in the README. References in the text are grouped as inputs, context and companion papers;
  [15] says what its label refers to (finding 10).
- New comparisons in the note, all arithmetic on quoted numbers: the printed expected X range (finding 7), Akhmetov et
  al.'s amplitude beside the X components (finding 11), the non-radial components beside the printed Y and Z ranges
  (finding 18), the DR3-alone and DR4-alone shares (finding 20), the fit-degree statement split by l_max (finding 17).
- Wording: contamination sentence limited to the three toy populations (13); the Collaboration's EDR3 statement in full
  (8); "Sect. 4 of" against "Sects. 3.1-3.5" put to a person (9); V_c values with their R0 (19); selection sentence (21);
  quoted fragments rewritten and "in print" narrowed to the pages read (22); "the record" defined (27); MWD1's own word
  and its 0.39 km/s distance bracket at R0 (24); lanes table cites the commit whose blob was read (26).
- Section 5 (audit): every value read from a markdown file has a second route (a table in the audit of the verbatim
  source context with the value marked, checked against the blob at the pin); every json value is re-read by the audit's
  own key map; every value must be covered by one of the two (finding 14). New checks: the reference list against both
  look-up files (QAC4 and REFCHECK.md); the disclosure labels verbatim. New twins: the wrong v_y half-range (HNU's read
  for v_y), (alpha, delta) read as (l, b), a reference label not REFCHECK's verdict, a dropped disclosure label, "attributed"
  restored, a dropped minus sign.
- Lean: theorems for every new number; the contamination theorem renamed to a neutral name (23).
- Refusal test: the "another question" cases use a committed owner decision inside `closure_2026_12_04/`, so they reach
  the line check; the README states that the guards watch this process only (finding 15).
- Page limit: up to 6 pages (coordinating session, item 11).

**Declined, with reasons (also in REVIEW_RESPONSE.md):** O25 (a `git fetch` inside the audit): the publish gate and the
refusal test run the audit, and a fetch there would contact the remote during the refusal test; the README asks the
owner to fetch before the pre-publication audit, and the audit output records the origin/main commit it compared with.

## D2 (2026-12-04, committed alone before any kit file changes): the Zenodo metadata description, corrected

The first revision (D1) missed the metadata description: `desc` in `GLN1_build.py`, written to `GLN1.zenodo.json`, kept
pre-review wording. Found by the coordinating session reading the metadata before the publish step. Metadata only; the
note's text stays as reviewed (its PDF text must be identical to the copy at origin/main eac440939e).
- MUST FIX 4: the sentence "Splits of the quasar sample show no part that carries the excess, at low power" is replaced by
  QAC2's word as the note gives it (NO WORD; 4 of 17 comparisons had power, none a latitude band or hemisphere; no split
  differs by more than |z| = 1.84).
- MUST FIX 3: the sigma range is said to be over two treatments (M and F) and the record's two circular-speed errors, not
  "three stated error treatments (statistical only; ...)"; the same sentence as the note's summary adds that the DR4 minus
  DR3 shift is 50 per cent of the first difference and that no treatment contains a large-scale astrometric systematic.
- MUST FIX 1: "The note compares no theory of gravity" is replaced by a short disclosure pointing to section 1, with QAC1's
  frozen labels and its post hoc red-team reading from the same facts keys section 1 uses.
- Audit: a new check A18 on the description and two new twins (the old sentence restored; the disclosure dropped).

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
