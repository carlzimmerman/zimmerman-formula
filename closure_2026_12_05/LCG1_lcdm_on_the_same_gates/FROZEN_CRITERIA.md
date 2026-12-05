# LCG1 — FROZEN CRITERIA: LCDM on the same sixteen gates as form B

> **Information only.** This lane changes no gate word of form B, relabels nothing and adopts nothing. Form B's words
> are copied from the record (the frozen table and the owner's G8 decision of 2026-12-04), never re-graded here.
> kappa = 1/2 and the share 5.41 FITTED; footings never pooled; rule 6 and P9 stay ADOPTED. The registered Gaia DR4
> wide-binary label is UNDECIDED on both footings; nothing here reads it as a pass or a fail of any theory.

Committed alone, before any checker, table cell or count exists.

## 1. The question

The owner's question, verbatim: "how acdm does on all the same gates total".

LCDM here means general relativity + a cosmological constant + cold dark matter, with its globally fitted parameters
(Omega_c, Omega_b, H0, A_s, n_s, tau; sigma_8 derived) and, where the record uses one, a halo per object (predicted
from published relations, or fitted to that object). The gates are G0 to G15 of
`closure_2026_12_03/ARA3_action_search_all_gates/FROZEN_CRITERIA.md` section 3, with H1-H3 of
`closure_2026_12_03/ARA2_bare_law_relativistic_action/FROZEN_CRITERIA.md`, in their fixed order.

## 2. Pin

Every cited line is read at origin/main **5929acfd1b8c96b606cc4cc92f8cae911c257e5e** (`git rev-parse origin/main` at
the start of this lane) with `git show <pin>:<path>`. Nothing on the working tree is cited.

## 3. Rules of engagement (binding)

1. **Same rules for both sides.** A number fitted to a dataset is a fit on both sides. LCDM's Omega_c, sigma_8, a halo
   mass and concentration per object, feedback recipes and halo-mass relations are fits exactly as kappa and 5.41 are.
   A fit that passes is written PASSES with its tag FIT; it is never called trivial on one side only.
2. **Prediction against prediction.** Every gate carries, for each side, a word and a tag. Where a fit passes and the
   record holds a prediction-against-prediction reading, that reading is printed beside it.
3. **Sources.** The record's own rows only, each cell with `path:line` and a verbatim excerpt of at most 20 words. Where
   the record holds nothing for LCDM on a gate, the cell reads NOT IN THE RECORD, optionally followed by ONE sentence
   labelled **GENERAL KNOWLEDGE, UNVERIFIED HERE**. No web, no download, no new number from LCDM-calibrated machinery
   (HMcode, hydro feedback fits, halo mass functions); numbers the record already holds from such machinery may be
   quoted, labelled **externally calibrated**.
4. **The letter.** Each gate is applied to LCDM by its letter (section 5). Where the letter was written for a
   no-particle theory or for Arm A's boost, that is said in the row.
5. **No side is favoured.** Level is level. The words "confirms", "supports", "rules out", "closes", "proves" are not
   used; nothing says the data favour either side.
6. **Footings** (canonical, alt) belong to form B only and are never pooled; LCDM has one column.

## 4. Words, tags, which LCDM is used

**Word column (each side):** PASSES / FAILS / NOT DECIDED / NOT EVALUATED / NOT IN THE RECORD, and no others. Form B's
word may be written `X / Y` (canonical / alt) where its footings differ. Notes (G8's light-cone line, limits) go in a
separate column, never in the word column.

- PASSES, FAILS, NOT DECIDED: as the record's own lane words map them (section 6).
- NOT EVALUATED: the record has the gate's grader but never ran it for this side (or this side has no object the
  grader takes, e.g. no static law).
- NOT IN THE RECORD: the record holds no line grading or stating this side's value on that gate.

**Tags:** PREDICTION (no parameter fitted to the data the gate uses); FIT (say how many parameters, per object or
global, fitted to that same data); BY DEFINITION (the gate's letter decides the word whatever the data);
INHERITED (the word comes from general relativity or Newton, which both sides contain). A cell may carry two tags
(e.g. PREDICTION, externally calibrated).

**Which LCDM a cell uses**, named in the cell:
- (P) a halo **predicted** from published relations, with no parameter fitted to the data graded (e.g. LFL1's predicted
  halo; KRR1's unfitted Moster + Duffy halo; LNG1's and LCU1's recipes). The relations are externally calibrated.
- (F) a halo **fitted** to that object.
- (R) **the reference** of the scorecard: a cold component at the CMB-fitted share in the record's own layout. It is
  the record's LCDM-like comparison, not LCDM with a halo mass function; every cell that uses it says REFERENCE.
- (G) general relativity + Lambda, or Newton with baryons only where LCDM expects no dark matter to matter (the Solar
  System; globular clusters). Where that expectation is not stated in the record it is labelled GENERAL KNOWLEDGE.

## 5. How each gate's letter is applied to LCDM

| gate | applied to LCDM |
|---|---|
| G0 | PASSES iff the record writes LCDM's action and derives its static weak-field limit; otherwise NOT IN THE RECORD. |
| G1 | Tests GR alone (Solar-System quadrupole). PASSES (INHERITED) iff the record computes or states Q2 for GR / Newton within the line. |
| G2 | The letter asks for Arm A's band (gamma_v 1.1614-1.1814 / 1.1917-1.2267). LCDM predicts Newton, 1.000; it is graded by the letter (FAILS iff outside the band) and flagged: the letter asks for a boost that neither LCDM nor form B predicts. |
| G3 | Tests GR alone (PPN gamma, beta; planetary anomaly). PASSES (INHERITED) iff the record states GR's values for both parts; a part with no line is NOT IN THE RECORD. |
| G4 | Tests GR alone. PASSES (INHERITED) iff the record states c_T = c for GR + Lambda. |
| G5 | Tests GR alone. PASSES (INHERITED) iff the record states that in GR light and matter see one potential. |
| G6 | D10's row: Newton with the record's EFE treatment and no dark matter in the clusters; PASSES iff the record's row does not exclude Newton. LCDM's expectation of no dark matter in these clusters is labelled where the record does not state it. |
| G7 | Written for a no-particle theory: LCDM's cold dark matter is a particle species, so LCDM reads FAILS, BY DEFINITION. |
| G8 | Tests the health of GR + Lambda + matter (H1-H3 are written for "every new field"). PASSES (INHERITED) only on a record line; otherwise NOT IN THE RECORD. Form B's G8 is shown as the owner's decision of 2026-12-04 reads it, with the light-cone FAILS printed beside it and the choice marked as made after grading. |
| G9 | Tests GR alone (alpha1, alpha2). As G8. |
| G10 | Form B's sub-rows a-d. For LCDM: G10a is "the record's grader for the family's static law"; LCDM has no static law, so NOT EVALUATED unless the record ran that grader on an LCDM curve; the record's LCDM RAR lane (LNG1) and fitted-halo look-ups are printed beside as information rows. G10b-d from the record's lines that grade LCDM / a halo / Newton on the same objects. |
| G11 | Form B's sub-rows a-c. G11a from the record's KiDS lane that grades an LCDM halo on the same raw profile (KRR1, cited by JCL1). G11b is form B's rule-6 layout rows; for LCDM only a line grading LCDM on rows 12 / 13 counts. G11c: a record line on LCDM's lensing-to-dynamics ratio. |
| G12 | The letter with the rival = form B: PASSES iff no MWB1 row reads EXCLUDED and LFL1 does not prefer form B. LCDM's model is LFL1's predicted halo (P); MWB1's fitted NFW (F) is printed beside. |
| G13 | Form B's sub-rows a-d, from the record's lines grading the reference (R) or an LCDM halo on the same statistic. |
| G14 | The record's CMB rows (CSA1 via BCS1) for LCDM's content. |
| G15 | The registered label. LCDM predicts Newton, as form B's sealed prediction does. NOT DECIDED while the label is UNDECIDED; the survival words belong to Arm A, so for a Newton-predicting theory PASSES would need its own prediction excluded. Flagged as Arm A's gate. |

## 6. Mapping a lane's words, and rolling sub-rows up

- Lane words map as in form B's table: PASSES, PASSES TRIVIALLY, EQUALS THE LAW, CONSISTENT, FITS -> PASSES;
  DEPENDS ON AN UNTESTED ASSUMPTION, NO POWER, NO VERDICT, NOT EVALUABLE -> NOT DECIDED; FAILS, FAILS LOW / HIGH,
  STILL FAILS, EXCLUDED -> FAILS. G12 is the exception set by its letter: MWB1's NOT DIAGNOSTIC is "no row reads
  EXCLUDED", and LFL1's LEVEL is "does not prefer the rival". LNG1's words: "TENSION (consistent)" (z_glob below 2) -> PASSES with the tension printed; TENSION (2 to 3) ->
  NOT DECIDED; STRONG TENSION or NO-GO -> FAILS.
- **Roll-up (each side, each footing):** a gate reads FAILS if any sub-row reads FAILS; else NOT IN THE RECORD if any
  sub-row reads NOT IN THE RECORD; else NOT EVALUATED if any sub-row reads NOT EVALUATED; else NOT DECIDED if any
  sub-row reads NOT DECIDED; else PASSES. Form B's gate words are the record's (they follow the same FAILS-first rule)
  and are not recomputed by this lane.
- **Information rows** (rows of the record that are not one of form B's sub-rows, e.g. LNG1) are printed beside a gate
  for both sides where the record holds both, and are rolled up in neither column.

## 7. Counts

Reported for each side (form B per footing):
1. all sixteen gates;
2. without the gates whose letter decides LCDM by definition or asks for Arm A's boost (G2, G7, G15);
3. the gates that test GR alone (G1, G3, G4, G5, G8, G9) named, both sides inheriting them, and the count over the
   remaining gates (G0, G2, G6, G7, G10-G15) beside it.
A line may state what the GR-only cells would read if credited from general knowledge; it is labelled GENERAL
KNOWLEDGE, UNVERIFIED HERE, and is not a word.

## 8. Required sections and outputs

- `TABLE.md`: sixteen gates, sub-rows where form B's table has them; columns: id, gate, LCDM word, LCDM tag and which
  LCDM, LCDM source, form B word, form B tag, form B source, note.
- "Stress rows the sixteen gates do not contain": two lists at equal strength, the reference / LCDM failing or in
  tension, form B failing or in tension, from the record's own rows with `path:line`.
- "What the two columns share": which gates split the two theories and, for each, what LCDM uses against what form B
  uses, stated as fact.
- `RESULT.md`: counts (section 7); a plain summary in at most 12 short sentences; what could not be graded and what
  calculation or data would grade it.
- `check_lcg1.py`: re-reads every `path:line` "excerpt" in TABLE.md and RESULT.md at the pin, checks each excerpt is
  at most 20 words and is a substring of that line, checks every word cell is in the word set, recomputes each gate's
  LCDM roll-up from its sub-rows and the counts; output `check_lcg1.out`. A planted-error twin (one excerpt altered,
  one roll-up altered, on a copy) must FAIL: `check_lcg1_TWIN.out`.

## 9. Order and departures

FROZEN_CRITERIA.md alone first; then the checker and its twin; then TABLE.md and RESULT.md. Any change after this commit
goes in an append-only `DEPARTURES.md`, each committed alone before it is used. Commits name explicit paths only.
Nothing is pushed.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
