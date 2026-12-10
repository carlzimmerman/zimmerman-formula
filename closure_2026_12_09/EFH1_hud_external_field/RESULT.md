# EFH1 RESULT (2026-12-09): the external field does not explain the HUD deficit

**Verdict in plain words: NO on both footings and both field readings.** The HUDs sit in *weaker* large-scale fields
than the SPARC galaxies, not stronger ones. On the record's own 2M++ + MCXC estimator, run the same way for both samples,
the median HUD would need about 150 times its own field (actual-field reading) or about 8 times (most generous
reading) to reach the -0.10 line. Applying the EFE to every galaxy moves the HUD median by **+0.000 dex** (reading A) and
**+0.023 / +0.024 dex** (reading B). SPARC keeps its fit (G10a PASSES in every cell). G10c is untouched.

| footing | reading | HUD median [95 %] | shift | RHC1 median | G10a rms / median U | G10a | G10b t | **word** |
|---|---|---|---|---|---|---|---|---|
| canonical | A (actual field) | -0.506 [-0.579, -0.432] | +0.000 | -0.788 | 0.0563 / 0.58 | PASSES | +0.180 (form B +0.170) | **NO** |
| canonical | B (baryons-only source) | -0.483 [-0.572, -0.391] | +0.023 | -0.769 | 0.0555 / 0.58 | PASSES | +0.230 | **NO** |
| alt | A | -0.545 [-0.616, -0.470] | +0.000 | -0.827 | 0.0558 / 0.52 | PASSES | +0.090 | **NO** |
| alt | B | -0.521 [-0.611, -0.428] | +0.024 | -0.809 | 0.0545 / 0.52 | PASSES | +0.150 (at the line) | **NO** |

What this lane is:
- TEST lane, not blind.
- Criteria `FROZEN_CRITERIA.md` were committed alone before any code (local e664a0496f, 23:17:34; it reached origin only later, see D5). `AMENDMENT_A1.md` was
  committed alone after step 0 and before any per-galaxy field (origin 72910fbb1a). Code was committed before each
  first run.
- Four departures, in `DEPARTURES.md`. D3 was found after the first step-2 numbers were seen; it is said openly there,
  and both runs give NO in every cell.
- Adopts nothing and changes no gate word (that is Carl's decision). kappa = 1/2 and 5.41 FITTED. Footings and readings
  are never pooled. Cold dark energy is a gravitating field component, never a particle.
- Carl's decision, 2026-12-09: lane opened.

## A correction to the premise

**The adopted form B has no EFE.** PAPER72 says "There is no external field effect", as EFR1 records, and
FORM_B_SIX_RULES.md has no EFE rule. Carl's 11-12 actual-field convention governs how a field enters a kernel solve; it
does not add an EFE.

So this lane graded **form B's law plus the EFE its action's static limit forces**: exact AQUAL with mu = x / (1 + x)
in a uniform external field, which is EFR1's rule R1. EFR1 already found that R1 breaks row 35 (MW ultra-faints, bright
M31 dwarfs) and row 37 (Coma UDGs) by 0.5-1.3 dex. That cost stands beside everything here.

## Step 0: the bound (disk only)

An external field can lower a galaxy at most to Newton on its baryons. Per row, from EFR1's exact D10 AQUAL + EFE
solver (`efh1.out`):

| sample | n | median Delta_law | median Delta_N | reachable at -0.10 | median x_need(-0.10), a0 | median x_need(0) |
|---|---|---|---|---|---|---|
| raw HUDs (RAW10) | 91 | -0.507 / -0.545 | +0.294 | 0.90 | **0.51** | 0.77 |
| FRIDA | 9 | -0.346 / -0.384 | +0.471 | 1.00 | 0.25 | 0.37-0.38 |
| RHC1 resolved | 9 | -0.788 / -0.827 | +0.140 | 0.89 | 1.0 | 1.9 |
| SPARC R5 | 153 | -0.003 / -0.040 | +0.614 | 1.00 | 0 | 0.05 / 0.14 |

- The bound itself leaves room. Most HUDs sit above Newton (median +0.29), so a large enough field could in principle
  remove nearly all of the deficit.
- **But "large enough" is cluster-like.** The median HUD needs an actual external field of 0.51 a0. The record's
  2M++ estimator gives WALLABY field galaxies a median of 0.004 a0 (reading A) or 0.067 a0 (reading B), with a p95 of
  0.045 / 0.235.
- **AGC 114905.** The LAW2 row (C+D cube, Leisman-recipe baryons) sits *below* Newton (Delta_N -0.207), so no field
  of any strength reaches the line. Gault's cube sits at Newton (-0.042), and reaching -0.10 would need 4.9 a0 there,
  which is a cluster-core field. A galaxy at or below Newton on its baryons is out of reach of every external-field
  mechanism, because the EFE only removes boost and cannot remove baryon gravity.
- **AGC 248937** (RHC1, Delta_N -0.595) is out of reach too.
- **Frozen word: ROOM / ROOM.** K-b holds: only 44 % / 41 % of HUDs are reachable even at the reference maximum. K-a
  fails, but only under reading B (ratio 2.2 / 2.4 against the frozen 3; under reading A it is 11 / 14). The rule
  therefore sent the lane to the data.

## Steps 1-2: per-galaxy fields, like for like (no network)

No fetch was needed. The record's all-sky estimator and its inputs are on disk:
- `gext_vectors_2026/`: Chae 2021 Sec. 3.1, 2M++ + MCXC, GATE-A r 0.889 against Chae's Table 3, verdict UPHELD;
- its gated primary mode ks115 (D3);
- maxclu weighting (completeness and the x8 all-baryon factor);
- the identical call at all 92 HUD positions (RAW10 samples) and all 175 SPARC positions.

K-S reproduces the stored SPARC vectors to the CSV's rounding.

| field (actual, a0; median / p95) | HUDs (n 92) | SPARC (n 175) |
|---|---|---|
| canonical, reading A | 0.0030 / 0.0091 | 0.0042 / 0.0098 |
| canonical, reading B | 0.056 / 0.100 | 0.067 / 0.104 |
| alt, reading A | 0.0025 / 0.0075 | 0.0035 / 0.0081 |
| alt, reading B | 0.051 / 0.091 | 0.061 / 0.094 |

- **The HUDs are in weaker fields than SPARC.** A uniform field strong enough to fix them would hit SPARC harder:
  step 0's like-for-like line has SPARC R5 rising from -0.003 to +0.228 at 0.51 a0.
- **Per HUD:** x_need / own field has a median of 146 / 176 (A) and 7.5 / 8.2 (B). The only HUDs whose own field
  "reaches" are the 9-10 that already sit above -0.10 with no field.
- **Sweeps** (Chae's +0.1 dex scale offset; noclu weighting) move the HUD median by at most +0.032 (B, +0.1 dex), and
  G10a passes in every sweep.
- **G10b:** the field tilts the Upsilon trend the wrong way:
  - canonical t: 0.170 -> 0.180 (A) and 0.230 (B), worse than form B's own FAIL;
  - alt B: 0.090 -> 0.150, at the line.
- **G10d:** median Upsilon is unchanged on the grid (dU 0.000 dex). Not regraded (A1).
- **FRIDA:** NOT GRADED in step 2, because no positions are on disk. Its step-0 need is 0.25 a0, still 4-5 times any
  reading-B field above.
- **The first run in "full" mode** (`efh1_grade_fullmode.out`) gives the same four NOs, with shifts within 0.001.

**MUTATE (fields x 100, reading A, about 0.3 a0):** the HUD median rises to -0.194 / -0.235, still short of the line,
and G10a breaks (rms 0.0885 / 0.0786, median U 0.80 / 0.68). Fields far beyond anything measured would still fail, and
they would take SPARC down with them.

## Controls

| check | result |
|---|---|
| K0(i) RAW10 HUD medians recomputed | -0.5066 / -0.5449 (record -0.507 / -0.545) PASS |
| K0(ii) isolated solve vs the algebraic law at r* | 0.00013 dex PASS |
| K0(iii) S -> 1 as x_e -> 0 | 1e-5 dex PASS |
| K0 step 2: x_e = 0 gives the PD1 G10a rms | 0.05627 / 0.05583 (record 0.05627 / 0.05583), PASSES |
| K1 planted EFE rows (6), x_e recovered | max 0.027 dex PASS |
| K-twin vectorised vs step-0 interpolant | 1e-16 PASS |
| K-S SPARC fields vs gext_vectors.csv | 5.0e-6 dex over 175 (the CSV's rounding; D4) PASS |
| MUTATE step 0 (reference x 1000) | ROOM (the gate can say room) |
| MUTATE step 2 (fields x 100) | HUD moves +0.31 / +0.31: the grade sees a field |
| cross-check: algebraic QUMOND vs exact AQUAL at x_need | +0.015 / +0.016 dex median |
| Lean | `EFH1.lean`: 10 theorems, exit 0. `EFH1_MUTATE.lean`: canonical / A median set to reach, word theorem false, exit 1 |
| peak RSS | 0.40 GB |

## By-hand guesses against results

- **Step 0.** I guessed a median x_need of 0.3-1 a0: HIT (0.51). I guessed the word would be NO (bound): **WRONG**. It
  read ROOM, because reading B's reference fields reach 0.2-0.4 a0.
- **AGC 114905** out of reach or needing several a0: HIT (inf / 4.9).
- **A1.** I guessed the HUD fields would look like WALLABY's (0.004 / 0.06): HIT (0.003 / 0.056). I guessed NO on A
  and NO or a bare MOVES on B: HIT (NO, NO). I guessed a B shift of 0.05-0.10: too high (+0.023). I did not foresee
  that the HUDs sit in weaker fields than SPARC.

## Reading

- External fields close no part of G10c that matters. The variable LAW2 could not test is now tested with the record's
  own field estimator, and it is the wrong sign: HUDs are more isolated than SPARC galaxies.
- The bound shows why any environment mechanism struggles. Undoing a 0.5 dex deficit by suppressing the boost needs
  internal boosts near 2-3 instead of 6-8, i.e. fields of order 0.5 a0. Those occur in groups and cluster outskirts,
  not where ALFALFA's HUDs live.
- AGC 114905 at or below Newton is beyond every boost-removing mechanism (external field, screening, finite response).
  It needs either less baryonic mass than assumed, a different tilt, or extra (non-boost) gravity *removed*, which no
  member of this family does.
- Forcing the EFE back into form B costs rows 35 and 37 (EFR1) and buys nothing here.
- A per-galaxy field from a different method (Cosmicflows-4 or 2M++ density reconstructions, or Desmond et al.'s maps)
  would need a fetch and Carl's typed GO. Since the HUD-SPARC field ordering comes from the same catalogue under every
  weighting tried, a factor-of-8-to-150 reversal is not expected.

## Files

| file | content |
|---|---|
| `FROZEN_CRITERIA.md`, `AMENDMENT_A1.md`, `DEPARTURES.md` | spec, amendment, D1-D4 |
| `efh1.py` -> `efh1.out / .json`, `efh1_MUTATE.out / .json` | step 0 (bound, x_need, reference) |
| `efh1_grade.py` -> `efh1_grade.out / .json`, `_MUTATE`, `_fullmode` | steps 1-2 (fields, G10c, G10a, G10b) |
| `efh1_lean.py`, `EFH1.lean`, `EFH1_MUTATE.lean`, `*_lean.out` | Lean certificate |

Run commands:
- `OMP_NUM_THREADS=1 nice -n 15 python3 -I -B efh1.py [MUTATE]`
- `... efh1_grade.py [MUTATE] [full]`
- `python3 -I -B efh1_lean.py; lean EFH1.lean; lean EFH1_MUTATE.lean`

Read only: EFR1's D10 solver, LAW2 / RAW10 / RHC1 tables, SRF2's PD1 capture, the sibling `gext_vectors_2026/` tree.

kappa = 1/2 and 5.41 FITTED. Adopts nothing; changes no gate word.
