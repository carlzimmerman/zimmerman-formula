# RGE2 RESULT: scorecard row 40, RGE1's G7 bound re-graded on the right column

2026-12-07. Criteria a31df2693c (local) / 922f1ef853 (origin), committed and pushed alone before any script or new
number. No amendment. TEST lane, NOT blind: RGE1's post hoc numbers were read first (criteria section 0). It adopts
nothing, relabels nothing and changes no gate or scorecard word; the words are this lane's, for the owner to place.
Footings canonical / alt, never pooled. Cold dark energy is a gravitating field component, never a particle. Kappa =
1/2 and the share 5.41 are FITTED. Nothing here says the data favour the framework or the standard model.

## The words

| | canonical (a0 9.3603e-11) | alt (a0 1.1312e-10) |
|---|---|---|
| **G7** bound on LNJ1's band (10^0.25 x M_star) | **BOUND: CANNOT CHANGE THE READING** (max \|move\| 0.0028 against 0.02) | **BOUND: CANNOT CHANGE THE READING** (0.0020 against 0.02) |
| **G7b** LNJ1's own gate on the adopted flags | **NO SWITCH, READING UNCHANGED, ROBUST** (dfrac_at1 hi +0.0325 against 0.10) | **NO SWITCH, READING UNCHANGED, ROBUST** (hi -0.0447) |
| **Row 40** (RGE1's row rule) | **ROW READING UNCHANGED UNDER THE ADOPTED RULE, FRAGILE** (inherited from LNJ1's committed word) | **ROW READING UNCHANGED UNDER THE ADOPTED RULE, FRAGILE** (inherited) |
| MUTATE (old column restored) | BOUND: COULD CHANGE (0.208); ROW READING OPEN; exit 1 | BOUND: COULD CHANGE (0.184); ROW READING OPEN; exit 1 |

In plain words. RGE1 left row 40 open because its bound compared each lens with the law at 1 x M_star instead of
LNJ1's band at 1.78 x M_star. On the right band the adopted layout lifts the slow lenses' band by a median +0.0022 /
+0.0018 dex. That moves 11 / 9 lenses out of "above the band" (none in) and the fraction above the band below v* from
0.0582 to 0.0564 / 0.0515 to 0.0501. LNJ1's own switch statistic stays far from its line, so its NO SWITCH stands on
every bracket. Row 40's frozen reading is now UNCHANGED; the FRAGILE is LNJ1's own (its measured-speed rule and AGEL
draws), not the layout's. The wide lenses still break the ceiling (G4, RGE1).

## 1. Numbers (`rge2_run.out`)

| footing | mode | class changes (in / out) | f above band below v* | above v* | move | band shift median / max (dex) | G7b dfrac_at1 d [lo, hi] |
|---|---|---|---|---|---|---|---|
| canonical | adopted | 11 (0 / 11) | 0.0582 -> 0.0564 | 0.0463 -> 0.0463 | +0.00181 | +0.0022 / +0.0220 | -0.0101 [-0.0470, +0.0325] |
| canonical | Mm | 7 (0 / 7) | -> 0.0570 | 0.0463 | +0.00115 | +0.0014 / +0.0161 | -0.0108 [-0.0473, +0.0318] |
| canonical | Mp | 17 (0 / 17) | -> 0.0554 | 0.0463 | +0.00280 | +0.0032 / +0.0295 | -0.0091 [-0.0460, +0.0333] |
| alt | adopted | 9 (0 / 9) | 0.0515 -> 0.0501 | 0.0000 -> 0.0000 | +0.00146 | +0.0018 / +0.0248 | -0.0501 [-0.0558, -0.0447] |
| alt | Mm | 5 (0 / 5) | -> 0.0507 | 0.0000 | +0.00081 | +0.0011 / +0.0183 | -0.0507 [-0.0563, -0.0452] |
| alt | Mp | 12 (0 / 12) | -> 0.0496 | 0.0000 | +0.00195 | +0.0027 / +0.0330 | -0.0496 [-0.0553, -0.0442] |

G7b in every mode: N above / below v* 108 / 6,065 (canonical), 22 / 6,151 (alt); no real break (df_lo 0.000 against
0.20). The move is toward the 0.10 line (positive) in every mode, and at most 0.0028.

Reported, no word: on RGE1's fast branch (reference layout at every radius) the fast lenses' band rises by a median
+0.117 / +0.130 dex, and the fraction above the band above v* goes 0.0463 -> 0.0000 (canonical; alt stays 0.0000).
That moves the difference away from the switch line.

Against RGE1's post hoc (seen before): the same numbers except alt Mp, 12 class changes here against 13 there; RGE1's
post hoc used 1.78 x M_star, this lane LNJ1's exact 10^0.25 = 1.7783.

## 2. Checks

| check | canonical | alt |
|---|---|---|
| KA1 band reproduces LNJ1's above_band flags | PASS 6,173 / 6,173 | PASS 6,173 / 6,173 |
| KA2 wrong twin reproduces RGE1's defect | PASS: column check fails; flips 1,271 / 1,290 / 1,254; max move 0.0383; COULD CHANGE | PASS: 1,124 / 1,138 / 1,100; 0.0949; COULD CHANGE |
| KA3 LNJ1 replica on committed flags | PASS: dev 0 on dfrac_at1 and fractions; break not real; NO SWITCH | PASS: same |
| KA4 null (layout x 0) | PASS: 0 changes, move 0, band dev 0 | PASS |
| KA5 direct projector, 12 slow lenses | PASS: 3.9e-6 of the law band mass (line 1e-4) | PASS: 6.4e-6 |
| MUTATE `--mutate` (old column) | word flips to COULD CHANGE (0.2084), row OPEN | flips (0.1840), row OPEN; exit 1 |
| Lean `RGE2.lean` | exit 0 | |
| Lean `RGE2_MUTATE.lean` (twin's numbers) | exit 1 (`decide`: 20841 <= 2000 and 18404 <= 2000 false; flip bounds 1264/6065, 1132/6151 > 0.02) | |

Lean also gives an independent bound: with the fast flags kept, |move| <= flips / N_slow, and 17 / 6,065 = 0.0028 and
12 / 6,151 = 0.0020 are under 0.02 on their own (`move_le_flips`, `g7_flip_bound_*`).

## 3. Expectations against outcome

- G7 CANNOT CHANGE, M 0.0028 / 0.0021: outcome 0.0028 / 0.0020. Right.
- G7b NO SWITCH, hi about +0.033 / -0.045: outcome +0.0325 (Mp +0.0333) / -0.0447. Right.
- Row 40 UNCHANGED, FRAGILE (inherited): right. Twin reproduces RGE1's flips: right.

## 4. Limits

- Not blind: the bound's outcome was readable from RGE1's post hoc lines. What is new is a frozen word on the right
  column, LNJ1's own statistic re-run on the adopted flags, the twin, and Lean.
- Fast lenses keep their committed flags in the word (RGE1's frozen scope); their fast-branch re-read is reported and
  moves away from the switch.
- Membership (s_model) is not re-solved under the layout. G4, G5 and G6 are RGE1's, not re-run.
- LNJ1's FRAGILE (measured-speed rule NO POWER; AGEL draws JOINT UNDER-PREDICTS ABOVE THE BOUNDARY) is untouched.
- SWA1's draft word for row 40 (DEPENDS ON AN UNTESTED ASSUMPTION) is not changed here; placing this reading is the
  owner's decision.

## 5. Files and compute

`rge2_run.py`, `rge2_run.out` / `.json`, `rge2_run_MUTATE.out` / `.json`, `RGE2.lean`, `RGE2_MUTATE.lean`,
`compile.txt`, `compile_MUTATE.txt`. RGE1's table cache rebuilt (110 s) and not committed. Primary run 112 s wall,
twin 27 s, one process at nice 15. Inputs read-only: RGE1's `rge1_layout.py`, EUC1's engine and frozen-hash catalogue
(hashes match), EUC20's LNJ1 per-lens file and `lnj1.json`, LNJ1's statistics executed from its source text (sha256 in
`rge2_run.json`).

Kappa = 1/2 and 5.41 FITTED. Rule 5 and rule 6 are rules, not solutions of the action. Not a derived closure.
Adopts nothing.
