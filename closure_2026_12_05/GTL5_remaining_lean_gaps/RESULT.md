# GTL5 RESULT: GTL4's leftovers certified (row 36's NGC 147 and IC 1613; G11b row 13 on alt; the HUD sub-claim), and one checked index: per footing 18 CERTIFIED, 11 UNDER STATED HYPOTHESES, 3 CITED, 4 WAIT ON AN OWNER LINE, 0 NOT CERTIFIED

> kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Cold dark energy is a gravitating
> field component, never a particle. This lane changes no gate word, relabels nothing and adopts nothing. A lemma is
> proved in Lean; no theory is derived or closed here. A certificate checks the step from the quoted numbers to the
> word. It does not check the numbers, the physics, the data or the code that produced them.

Counts for form B by decision (the owner's G8 package, 2026-12-04): **10 PASSES / 5 FAILS / 1 NOT DECIDED** on each
footing. G8 and G8c read PASSES by that decision; **criterion A (the light cone) reads FAILS for G8c**, printed beside
it; criterion B was chosen after grading. The frozen TABLE.md reads 9 / 6 / 1.

**Record.** Criteria committed alone first; sources at the pin 16c4c51361. Departures D1 (the alt HUD counterpart is
-0.686, not CDT1 RESULT's -0.68, which is a different median), D2 (RGK1's committed `rgk1_one1.out` is written by its
`rgk1_one1_frozen_record.py`; check (i) used that script, run unchanged in `work/`).

## MISMATCH (reported first)

None. Every quoted word checked here follows from its quoted numbers under its quoted line: row 36 FAILS (all four
objects LOW and TIDES CANNOT REACH, both footings), HIW1's NO VERDICT (both footings), RGK1's row 13 NO VERDICT
(canonical as committed; alt now computed). GTL4's reading-dependent MISMATCH at FBR1 A3 (beside G0b) stands, untouched.

## The three leftovers

1. **Row 36, NGC 147 and IC 1613: CERTIFIED UNDER STATED HYPOTHESES, both footings.** The uncertainties were printed:
   RB2's committed `rb2.json` (per-system rows) gives Delta, sd, k_i, s_i, s_strong. Canonical: NGC 147 -0.5596 + 2 x
   0.1101 = -0.339; IC 1613 -0.5367 + 2 x 0.1131 = -0.310. Alt: -0.373, -0.355. All < 0 at the isolated and at the
   strong edge (`R36_NGC147_*`, `R36_IC1613_*`); s_i equals RB2's frozen sqrt(sd^2 + (0.15 k_i)^2) to 1e-12
   (`*_s_formula`); the whole row per footing (`R36_row_canonical`, `R36_row_alt`). Hypotheses: IC 1613 has no host
   (strong-edge residual = isolated); NGC 147's strong edge is RB2's projected / SE2 reading with r_J / r_1/2 5.10 /
   5.33 > 1 (certified); the shared estimator, M/L 2, no gas term are untested. Smallest margin: IC 1613 canonical,
   0.310 dex inside the line (2.7 of its s_i).
2. **G11b row 13 on alt: run, then CERTIFIED (UNDER STATED HYPOTHESES at the row).** RGK1's frozen run had stopped
   after canonical (compute budget). This lane resumed `rgk1_one1.py` unchanged from its own checkpoint (byte-identical
   copies run from this folder, since the script resolves the repository two folders up; data on disk; 1,870 CPU-s,
   peak 3.3 GB, one process). Canonical lines reproduce the committed file character for character. Alt: KA-O1, KA-O2
   PASS; **KA-N 54 of 300 outside the frozen line -> FROZEN READING NO VERDICT (KA-N failed)**
   (`G11b_row13_label_alt`; canonical 62 -> NO VERDICT, `G11b_row13_label_canonical`). The gate status PASS printed
   at A_c / A_m / A_p sets no word (a known answer failed); k = 1 fails on alt in all three. NO VERDICT -> NO POWER ->
   NOT DECIDED is the owner's placement of 2026-11-29 (hypothesis, as GTL4).
3. **G10c, the HUD sub-claim.** CERTIFIED: HIW1's frozen word is NO VERDICT on both footings from hiw1.out's printed
   upper ends (central HUD -0.517 / -0.556 < -0.10, so not EXPLAINED; corner FRIDA -0.038 / -0.076 >= -0.10, so not
   STANDS) (`G10c_HUD_word_canonical`, `_alt`; HIW1 makes alt "reported"). The alt counterpart of TABLE's -0.65 exists:
   -0.686 (hiw1.out, cdt1.out); `G10c_HUD_table_number`. **NOT CERTIFIED: the HUD medians as deciding numbers** — no
   frozen line maps them to FAIL; G10c's FAILS rests on AGC 114905 (Newtonian reading of the field) and Malin 1 (GTL4).
   FRAGILE is not certified (variants printed for canonical only).

## The index (`GTL5_INDEX.md`, checked by `gtl5_index_check.py`)

36 rows per footing (32 of TABLE.md and R25, R21, R36, RKZ), each with its word, theorems (`file:name`), twins and
status. The check found every one of 187 theorem and 134 twin references, compiled 29 Lean files today (every
certificate, cited and PROPOSED file exit 0, no sorry, standard axioms; every twin file fails inside each named twin;
GTL5's 15 twins all fail, no stray error), matched every word to TABLE.md at the pin and the G8 decision, and counts the
16 gates by decision 10 / 5 / 1: **INDEX CHECK PASSES**; its MUTATE copy catches 5 of 5 planted errors.

| status | canonical | alt |
|---|---|---|
| CERTIFIED | 18: G1, G2, G3, G4, G5, G6, G10, G10a, G10b, G10d, G11, G11a, G11c, G12, G13, G13a, G15, R21 | 18 (same) |
| CERTIFIED UNDER STATED HYPOTHESES | 11: G0a, G8a, G9, G10c, G11b, G13b, G13c, G13d, R25, R36, RKZ | 11 (same) |
| CITED | 3: G0, G0b, G8c (criterion B; criterion A's FAILS under stated hypotheses) | 3 (same) |
| WAITS ON AN OWNER LINE | 4: G7 (P7), G8 and G8b (whether H2N5's discretised certificate counts), G14 (P14a / P14b) | 4 (same) |
| NOT CERTIFIED | 0 rows | 0 rows |

## What is not certified, or waits, one line each

- **G7:** no frozen line; GTL3's PROPOSED P7 (field list) waits on the owner.
- **G8b (and so G8's word):** H2N5 certifies the chain on the discretised operators with the code link checked
  numerically, continuum under hypotheses H-W, H-R, H-T; whether that counts is the owner's line. Note: GTL3 wrote
  "one of these is needed" of three routes; H2N5 meets its items 2 and 3, not item 1.
- **G14:** PASSES BY CONSTRUCTION without a line; P14a reads PASSES, P14b reads not PASSES; the owner's choice decides.
- **G5's mass ratio (sub-claim):** no frozen line; waits on P5r (G5's slip, which GTL3 counted, is certified).
- **G0b at P9 (FBR1 A3, beside G0b):** waits on GTL4's P1 and P2; TABLE's G0b word does not rest on it.
- **G0, G0b, G8c criterion B:** CITED (logic in NOGO1 / JCL1 / SV2; their hypotheses are lane results, not Lean).
- **The HUD medians (-0.65 / -0.686) as deciding G10c:** NOT CERTIFIED, no frozen FAIL line.
- **HIW1's FRAGILE:** not certified.

## Compute

One run: 1,880 s wall, 1,870 CPU-s, peak 3.3 GB (RGK1 resume, nice 17). Lean: 29 compiles at 4-27 s each, one at a
time, memory free 91-94 % before each.

## Files

`FROZEN_CRITERIA.md`, `DEPARTURES.md`, `gtl5_sources.py` -> `gtl5_facts.json`, `gtl5_run_compare.py` ->
`gtl5_run_compare.out` / `gtl5_run_facts.json`, `rgk1_one1.out` / `.json` (the resumed run), `work/` (record output,
run log and times, copies' sha256), `gtl5_build_lean.py` -> `GTL5.lean` / `GTL5_MUTATE.lean`, `gtl5_audit.py` ->
`gtl5_audit.out` / `gtl5_audit_MUTATE.out`, `gtl5_index_build.py` -> `GTL5_INDEX.md`, `gtl5_index_check.py` ->
`gtl5_index_check.out` / `_MUTATE.out`, `compile/*.out` (each begins with the sha256 of the file compiled).

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
