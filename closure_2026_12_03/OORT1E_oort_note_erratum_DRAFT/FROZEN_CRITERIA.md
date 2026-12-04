# OORT1E deposit kit, frozen criteria (DRAFT, NOT FILED)

Frozen 2026-12-04, committed alone, before the facts file is built. Later changes go only in the append-only
`DEPARTURES.md` of this folder. The kit was built at the owner's request of 2026-12-04, so that it is ready for his separate
word to file it. Nothing is deposited, Zenodo is never contacted, no token is read, no network is used.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## 1. What is corrected, and the content

- Record corrected: "The Oort Cloud as an External-Field-Effect Instrument: a Conditional Joint Signature with Gaia DR4",
  version v1 (2026-08-16), DOI 10.5281/zenodo.21966646, concept DOI 10.5281/zenodo.21966645. Source in this repository:
  `opus_48_extended_research/papers/OORT_CLOUD_EFE_INSTRUMENT.md`.
- Content: the erratum text of `ERRATUM_DRAFT.md` (this folder; the draft file stays as it is): summary; three withdrawn
  statements; the answered power analysis with all four comet runs (JPL proxy, J/MNRAS/472/4634, CODE v3.4.0, the
  first-observation run OORT4) and both readings of the control at equal strength; the updated kappa input; what stands
  from version 1; limits. Basis line: lanes OORT1 (with amendments A1, A2, A3), OORT3D (design, transfer only) and OORT4.
- Title: "Erratum to `The Oort Cloud as an External-Field-Effect Instrument: a Conditional Joint Signature with Gaia
  DR4'". PDF of 3 to 4 pages. Author block and licence copied exactly from KIL1
  (`closure_2026_12_04/KIL1_kids_isolation_leakage_note_DRAFT/KIL1.zenodo.json`: creators, licence; the PDF's author line
  as in `KIL1_note_body.tex`). No other personal detail.

## 2. What the erratum will say, and will not say

Will:
- Withdraw (1) the 7 % and 17 % directional modulation and the sentence that constant-a0 MOND predicts a fixed 17 %;
  (2) the near-cancellation of a uniform boost; (3) the 16.7 % / 12.1 % table and the computable-ratio reading, as
  numbers; state that the relativistic completion of section 5 is not the record's adopted form and that form B is
  screened at these distances.
- Answer the owed power analysis: forecast; the three catalogue runs with each frozen word first, per footing; the
  control and the two readings at equal strength (each with what speaks for it and what speaks against it); the fourth
  run (OORT4) with its frozen word first and its section-6 transfer labelled information only and model-dependent.
- Update the quoted kappa: version 1's "measured 0.551 +- 0.043" is superseded; give the H0-consistent value and the
  record's current combined value as `STANDING.md` gives them. kappa = 1/2 FITTED, not derived.
- State what stands from version 1 and the limits.

Rules:
- Every lane word exact (as the lane prints it) and frozen words first, before any departure- or model-conditioned
  reading; for CODE the word in force is A2's (fixed before the catalogue was read); the original criteria's word on V
  alone is given after it, as information.
- POST HOC, information-only and not-blind labels wherever the lanes carry them (the JPL and A1 looks after NO POWER; A2's
  selection caveat; OORT4 section 6; OORT3D's transfer; not blind for all runs).
- The selection-bias caveat on the comet measurement wherever its distance from the unscreened value is quoted.
- Never "confirms", "supports", "rules out", "closes", "proves", "favours"; nothing adopted; kappa = 1/2 and 5.41 FITTED;
  the two footings never pooled and both given wherever a number depends on the footing; cold dark energy never called a
  particle or cold dark matter (the erratum does not need the term).
- References: only the catalogues as `closure_2026_12_03/OORT1_oort_cloud_efe_test/FETCH_LOG.md` records them; no citation
  field from memory. README says the references need a person's check.
- No new measurement. A number not in the lanes' files is left out and listed in the README.

## 3. Numbers the erratum carries, and their files

Sources are read at the pinned commit **PIN = 90e9f2b914** (`git show PIN:path`), repository-relative, sha256 of each
recorded; json by key, md / out by regular expression. Where `ERRATUM_DRAFT.md` and a lane file disagree, the lane file
governs and the difference goes into `DEPARTURES.md`.

| numbers | file (at PIN) |
|---|---|
| v1's tensor 1.4732 / 1.2598, 7 %, 17 %, 1.169, G_eff^(1/7) about 6 %, 16.7 % / 12.1 %, r_M 7,960 / 7,250 AU, 0.551 +- 0.043 | `opus_48_extended_research/papers/OORT_CLOUD_EFE_INSTRUMENT.md` |
| reproduced tensor 1.47322 / 1.25984 (canonical), 1.58535 / 1.33433 (alt); delta 0.2687 / 0.2916; tangential force 0.20-0.21 of the Newtonian pull at 20,000-60,000 AU; about 30 times the vertical tide at a = 30,000 AU; -9.6e-5 AU^-1; tide constants; reservoir; r_c about 7,500 AU; form B's Q2 6e-9 of the unscreened value | `closure_2026_12_03/OORT1_oort_cloud_efe_test/FROZEN_CRITERIA.md` |
| V on an unselected sky (Newton +0.103, form B +0.100, unscreened +0.006 / +0.005, slight boost +0.009 / +0.012); forecast (0.10-0.18, 0.58-0.77, 1.00; N about 230; false alarm 0.00); words of the three runs; information-only word on V alone; second-reading word | the same folder, `RESULT.md` |
| JPL run: N 81, power 0.091 / 0.102, word | `oort1_data_result.json` |
| A1 run: N 87, power 0.121 / 0.120, word | `oort1_data_orig_result.json` |
| CODE run: N 261, power 0.620 / 0.618, V, sigma, V_N, floor, U per footing, control N 51, V_ctrl, sigma_ctrl, B, V - B, distances, words; second reading N 180, power 0.380 / 0.361, word | `oort1_data_code_result.json` |
| 46 % / 59 % of new comets on Newtonian-hyperbolic original orbits; Newton 0 % | `oort1_fwd_summary.json` |
| unscreened V +0.0057 with no selection and +0.0385 with 30 % lost at \|b\| < 15 deg (A2's worst case) | `oort1_a2_forecast.out`, section D |
| frozen word NO WORD; largest class-N mean +0.024; largest class-O mean +0.054 | `closure_2026_12_03/OORT3D_comet_selection_design/RESULT.md` |
| OORT4: O 65, E 106.13, T2, sigma, d from E_b, E_b, E_a per footing, word per footing; B_T 0.026, V - B_T, d from unscreened per footing, d from floor | `closure_2026_12_03/OORT4_first_observation_selection_test/oort4_result.json` (words also in its `RESULT.md`) |
| kappa: 0.58 +- 0.18 (H0-consistent), 0.417 +- 0.095 (current combined, CFG493) | `STANDING.md`, correction of 2026-10-19 |
| v1 deposit: DOI, concept DOI, deposition id, the four file names, md5 and sizes | `closure_2026_12_02/DR4FRZ_freeze_proof/zenodo_records.json` (anonymous read of 2026-12-02) |
| v1 metadata (title, keywords, description) | `opus_48_extended_research/papers/OORT_CLOUD_EFE_INSTRUMENT.zenodo.json` |
| catalogue descriptions for the reference list | `closure_2026_12_03/OORT1_oort_cloud_efe_test/FETCH_LOG.md` |

Derived in the build (and recomputed by the audit's own code): B_par / B_perp at v1's and at the reproduced values; its
3/7 power; 1.4732^(1/7); delta = 1 - (B_perp / B_par)^2 per footing; the CODE distances (V - V_N) / sigma, (V - floor) /
sigma, (V - U) / sigma per footing; B = V_ctrl + 2 sigma_ctrl and V - B; the A2 word's three conditions; OORT4's
T2 = (O - E) / E, the deficit in per cent and its sigma, (T2 - E_b) / sigma, the word conditions per footing, V - B_T and
its distances per footing; the forward-route fractions in per cent.

## 4. Audit checks (`OORT1E_audit.py`, output committed)

A1 build ends BUILD: FINAL. A2 facts re-read in a fresh process equal the facts file. A3 each source's sha256: facts =
blob at PIN; lane files and the August note also equal to HEAD; record-wide files (`STANDING.md`, `RETRACTIONS.md`,
`zenodo_records.json`) must still hold the quoted text at HEAD. A4 every lane word verbatim in its lane file. A5 derived
values recomputed by independent code. A6 printed needles re-format from the facts and appear in the PDF text. A7 Lean
literals equal facts and printed roundings; certificate compiles with no error and no sorry; the mutant fails on every
theorem. A8 page one: title naming the August note and its DOI, frozen words of all four runs, information only, not
blind, FITTED, never pooled, adopts nothing. A9 no forbidden word in the erratum's own prose, PDF text or metadata (lane
words removed first), no home path anywhere in the archive. A10 archive = manifest; files quoting the owner's chat words
cited by path and commit, not archived; no `_external_data/` file archived; both metadata files carry KIL1's creators and
licence. A11 placement: the generated TeX equals the body re-filled by the audit's own formatting; placement rules (an
alt key needs its canonical twin earlier in the line; a +- pair uses the value's own sigma; a table row's label fixes the
run and footing of its keys). A12 second extraction route: json values re-read by the audit's own key map, md values by
its own patterns. A13 every decimal and every integer of 3+ digits in the PDF text is a printed needle, a fact text, or on
a short typed list with reasons. A14 references: only catalogue descriptions found verbatim in `FETCH_LOG.md`. A15
version-2 plan: the inherited files equal the v1 record's four files (names, md5, sizes) and the local copies, the new
files' names differ from them, the v2 metadata keeps v1's title and says version 2, the standalone metadata relates to
the August DOI.

**Planted-error twins** (each must make the audit fail): a number changed; a word changed; a sign flipped in the PDF
text; a source hash changed; a value read from the wrong json key (facts and fresh re-read agreeing); two values swapped
in the TeX; an alt value in a canonical slot of the body; a forbidden word in the prose; a stray number in the PDF text;
a Lean literal moved off its fact; a version-1 file dropped from the version-2 plan; an owner-quoting file archived.

## 5. Lean certificate (`OORT1E.lean`; mutant `OORT1E_MUTATE.lean`, every theorem negated, must fail on every one)

Compiled as KIL1's `compile.txt` records (`lake env lean` in `fable_independent_2026/lean_2026`, network denied); no
shared Lean project file is edited. Statements (rationals only; powers by bounds, never floating point):
1. v1's ratio 1.4732 / 1.2598 rounds to 1.169; the reproduced canonical ratio also rounds to 1.169.
2. (B_par / B_perp)^(3/7) in (1.0685, 1.0695): 1.0685^7 < r^3 < 1.0695^7 with r = 1.4732 / 1.2598.
3. 1.4732^(1/7) in (1.055, 1.065): 1.055^7 < 1.4732 < 1.065^7 ("about 6 %").
4. delta = 1 - (B_perp / B_par)^2 rounds to 0.2687 (canonical) and 0.2916 (alt).
5. Power gates: 0.091, 0.102, 0.121, 0.120, 0.380, 0.361 < 0.5 <= 0.620, 0.618.
6. CODE distances per footing as printed; B = V_ctrl + 2 sigma_ctrl; V - B < U < V on each footing (the interval contains
   the unscreened value); the A2 word's conditions (not AP, not NN, not SD) hold, so UNDECIDED; V_ctrl > V.
7. OORT4: (O - E) / E as printed; deficit 39 % +- 7 % as printed; (T2 - E_b) / sigma as printed; T2 <= E_b - 3 sigma and
   not T2 >= E_a + 3 sigma on each footing (word 3); V - B_T and its distances per footing as printed; both within 2.
8. Forward route: 46 % and 59 % as printed; A2's +0.0057 and +0.0385 round to +0.006 and about +0.04.

## 6. Filing modes and the publish gate (`OORT1E_publish.py`)

The script runs only if a dated owner decision file (`OWNER_DECISION_YYYY-MM-DD...md`), committed by itself after the
kit, dated not before the kit's commit, carries exactly one of these lines, with no negation of filing or publishing in
the file:

    DECISION: file the Oort erratum as version 2 of 10.5281/zenodo.21966645
    DECISION: publish the Oort erratum as a standalone record

- **Version-2 mode** follows the repository's new-version flow (`closure_2026_12_02/DR4RES1_results_deposit/DR4RES1_publish.py`:
  POST actions/newversion on the v1 deposition, the draft's inherited files checked by md5, new files uploaded, the draft
  read back as exactly inherited plus new, metadata, publish, read back). It never deletes or replaces a version-1 file.
- **Standalone mode** creates a new record whose metadata relate it to 10.5281/zenodo.21966646.
- Gates before any helper import or token read: the decision gate; build FINAL; a fresh audit PASS; the PDF and archive
  are the files the build made; every deposit file committed at HEAD; no receipt yet.
- Refusal test (`OORT1E_publish_refusal_test.py`, output committed): no decision file; a file that names the erratum
  without the line; a "do not file" file; both lines present; a decision dated before the kit; a positive control for each
  line that passes the decision gate alone with nothing else run. Zero network calls, zero token or helper opens (audit
  hook on "open", which covers importlib's loader, and a guard on spec_from_file_location). A real publish is never run.

## 7. Order

This file alone -> the kit (sources, body, build, outputs, metadata, archive, README, DEPARTURES, audit and publish
scripts) -> the audit, Lean and refusal-test outputs. Each commit message says DRAFT, NOT FILED.
