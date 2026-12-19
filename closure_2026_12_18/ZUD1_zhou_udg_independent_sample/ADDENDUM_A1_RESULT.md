# ZUD1 ADDENDUM A1 RESULT (2026-12-18): LCDM on the paper's 48 low-surface-brightness comparison rows

**Chain P (the record's recipe): SHARED LOW.** Form B reads FAILS LOW on both footings (-0.563 canonical, -0.600 alt)
and LCDM reads FAILS LOW in all eight combinations (-0.393 to -0.676). Under LCDM the ultra-diffuse rows are NOT
DISTINCT from the comparison rows in any of the eight (differences -0.008 to -0.151, every interval holds zero).
In the record's recipe the whole table reads low under both models, and the low is not specific to the ultra-diffuse
class under either.

**Chain Z (the paper's convention): SPLIT.** LCDM FITS the comparison rows in six combinations and reads FAILS HIGH in
two (R2 + DC14 +0.186, R3 + DC14 +0.159). Form B reads NO VERDICT on both footings: +0.122 with p_low 0.9984
(canonical; the FAILS HIGH line is 0.99865) and +0.082 with p_low 0.9798 (alt). It does not FIT on either footing,
so on these rows six LCDM combinations do better than the law. MOND at 1.2e-10 FITS (+0.070). Under LCDM the
ultra-diffuse rows are DISTINCT from the comparison rows in six of eight combinations (-0.151 to -0.240) and NOT
DISTINCT in the two R1 combinations (-0.101, -0.134).

**Joined with ZUD1's chain Z on the ultra-diffuse rows (a reading of two frozen results, made after both were seen):**
in the paper's convention no model holds both classes.

| model | 112 ultra-diffuse rows (ZUD1) | 48 comparison rows (A1) |
|---|---|---|
| form B canonical | -0.170, FAILS LOW | +0.122, NO VERDICT (p_low 0.9984) |
| form B alt | -0.209, FAILS LOW | +0.082, NO VERDICT (p_low 0.9798) |
| LCDM R1 + NFW | -0.176, FAILS LOW | -0.075, FITS |
| LCDM R1 + DC14 | -0.150, FAILS LOW | -0.016, FITS |
| LCDM R2 + NFW | -0.101, FAILS LOW | +0.087, FITS |
| LCDM R2 + DC14 | -0.051, NO VERDICT | +0.186, FAILS HIGH |
| LCDM R3 + NFW | -0.112, FAILS LOW | +0.073, FITS |
| LCDM R3 + DC14 | -0.081, NO VERDICT | +0.159, FAILS HIGH |
| LCDM R4 + NFW | -0.223, FAILS LOW | -0.065, FITS |
| LCDM R4 + DC14 | -0.159, FAILS LOW | -0.007, FITS |

Each of the eight LCDM combinations FAILS exactly one class: six the ultra-diffuse rows, low, and two the comparison
rows, high. The two that stopped failing on the ultra-diffuse rows are the two that over-shoot on the comparison rows.
One of the six is marginal: R2 + NFW reads FAILS LOW on the ultra-diffuse rows with a median of -0.101 against the
-0.10 line.
The law fails the ultra-diffuse rows low and reads the comparison rows high without reaching a FAILS word. This is
the outcome the criteria named in advance for a FAILS HIGH: the convention that shrinks the ultra-diffuse low costs
that side elsewhere in the same table.

Information only. Adopts nothing; no gate word moves (G10c stays as it is; changing it is Carl's decision). The ZUD1
lane word (NO VERDICT) is not re-opened. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Cold dark energy is a
gravitating field component, never a particle. Nothing here says the data favour the framework.

## What was done

- Criteria: `ADDENDUM_A1_CRITERIA.md` (9f6794370e), committed alone before the script. Code committed before its
  first run (2950aa88aa). No departure from the addendum's criteria.
- Run: `python3 -I -B zud1_a1.py` (193 s, one process, 0.75 GB), then `python3 -I -B zud1_a1.py --mutate`.
- No new download. Same pinned table; `zud1.py` executed unedited up to its main block, LCU1's machinery inside it.
- 48 comparison rows graded in both chains; no Leisman match.

## The 48 comparison rows, LCU1's graded statistic

| model | chain P median | word | chain Z median | p_low | word |
|---|---|---|---|---|---|
| form B canonical | -0.563 | FAILS LOW | +0.122 | 0.9984 | NO VERDICT |
| form B alt | -0.600 | FAILS LOW | +0.082 | 0.9798 | NO VERDICT |
| MOND 1.2e-10 | -0.612 | FAILS LOW | +0.070 | 0.9595 | FITS |
| Newton | +0.432 | FAILS HIGH | +1.064 | 1 | FAILS HIGH |
| LCDM R1 + NFW | -0.676 | FAILS LOW | -0.075 | 0.0502 | FITS |
| LCDM R1 + DC14 | -0.594 | FAILS LOW | -0.016 | 0.3943 | FITS |
| LCDM R2 + NFW | -0.473 | FAILS LOW | +0.087 | 0.9721 | FITS |
| LCDM R2 + DC14 | -0.393 | FAILS LOW | +0.186 | 0.9998 | FAILS HIGH |
| LCDM R3 + NFW | -0.483 | FAILS LOW | +0.073 | 0.9423 | FITS |
| LCDM R3 + DC14 | -0.419 | FAILS LOW | +0.159 | 0.9994 | FAILS HIGH |
| LCDM R4 + NFW | -0.629 | FAILS LOW | -0.065 | 0.0759 | FITS |
| LCDM R4 + DC14 | -0.530 | FAILS LOW | -0.007 | 0.4411 | FITS |

In chain P every p_low is 0 for the law, MOND and LCDM. LCDM class word: chain P FAILS LOW; chain Z NO VERDICT
(six FITS, two FAILS HIGH). Rows low by two of their own errors under LCDM R1 + NFW: chain P 52 %, none high;
chain Z 17 % low, 6 % high.

## Class contrast under LCDM: ultra-diffuse minus comparison rows (95 % interval)

| combination | chain P | | chain Z | |
|---|---|---|---|---|
| R1 + NFW | -0.008 [-0.164, +0.196] | NOT DISTINCT | -0.101 [-0.231, +0.090] | NOT DISTINCT |
| R1 + DC14 | -0.030 [-0.230, +0.141] | NOT DISTINCT | -0.134 [-0.289, +0.042] | NOT DISTINCT |
| R2 + NFW | -0.129 [-0.295, +0.069] | NOT DISTINCT | -0.188 [-0.366, -0.031] | DISTINCT |
| R2 + DC14 | -0.151 [-0.348, +0.023] | NOT DISTINCT | -0.237 [-0.419, -0.069] | DISTINCT |
| R3 + NFW | -0.131 [-0.300, +0.069] | NOT DISTINCT | -0.186 [-0.368, -0.033] | DISTINCT |
| R3 + DC14 | -0.149 [-0.351, +0.021] | NOT DISTINCT | -0.240 [-0.422, -0.070] | DISTINCT |
| R4 + NFW | -0.061 [-0.281, +0.088] | NOT DISTINCT | -0.158 [-0.325, -0.001] | DISTINCT |
| R4 + DC14 | -0.092 [-0.320, +0.058] | NOT DISTINCT | -0.151 [-0.364, -0.027] | DISTINCT |
| count DISTINCT | 0 of 8 | | 6 of 8 | |
| the law (ZUD1 P3) | -0.065 [-0.335, +0.036] | | -0.292 [-0.406, -0.061] | |

R4 + NFW in chain Z is DISTINCT by 0.001 dex at the upper end of its interval. In chain Z the contrast under LCDM is
a third to four fifths of the contrast under the law.

## Controls

- KA1 PASS: the sixteen LCDM class medians on the 112 ultra-diffuse rows equal `zud1.json` (worst difference 0).
- KA2 PASS: the law's class medians on the 48 equal `zud1.json` (worst difference 0).
- KA3 PASS: the array form of the contrast equals `zud1.json`'s P3, difference and both interval ends (worst 0).
- KA4 PASS: one comparison row by hand in SI, Newton residual +0.1334758 against the module's +0.1334758.
- KA5 PASS: 100 planted skies on the 48, chain P, R1 + NFW. Planted LCDM reads FAILS LOW in 1 % of skies (96 FITS,
  3 NO VERDICT, 1 FAILS LOW), class median -0.027 [-0.121, +0.057]. Planted Newton reads FAILS LOW in all 100
  (class median -1.169).
- MUTATE PASS: with the halo mass set to zero LCDM equals Newton on every comparison row to 1.6e-15 in both chains,
  and the chain P R1 + NFW class median moves from -0.676 to +0.432.

## Reported, no word

- **By survey (the 19 FASHI comparison rows carry r = g, AVAILABILITY A-4).** Chain P: FASHI rows read less low than
  ALFALFA rows under every model, the law included (-0.401 against -0.582 canonical) and R4 included, which takes
  the halo mass from the HI mass and not from the stellar mass (-0.525 against -0.670 with NFW). LCDM ranges: FASHI
  -0.296 to -0.564, ALFALFA -0.501 to -0.755. Both subsets read low under every model, so the chain P word does not
  rest on the 19 rows. Chain Z: FASHI +0.150 / ALFALFA +0.044 under the law (canonical); LCDM -0.064 to +0.256
  (FASHI) and -0.095 to +0.181 (ALFALFA). The two FAILS HIGH combinations read high in both subsets.
- **The comparison rows are not matched to the ultra-diffuse rows.** Medians, comparison against ultra-diffuse:
  log M_b 7.94 against 9.03 (a factor 12 in baryonic mass), log M* 6.99 against 8.10, log M_HI 7.72 against 8.84,
  W50 31 against 54 km/s, outer radius 2.8 against 9.4 kpc, chain P speed 18 against 31 km/s.

## A limit seen in the ranges (post hoc, not tested here)

A line broadened by a 10 km/s gas dispersion alone has W50 = 23.5 km/s and W20 = 35.9 km/s. The comparison rows'
median widths are 30.7 and 49.1 km/s, about 1.3 times that; the ultra-diffuse rows' are 54.1 and 73.0 km/s, about
2.0 to 2.3 times (from `zud1_a1_table.csv` and `zud1_table.csv`). 27 % of the comparison rows have W50 at or below
24 km/s, against 10 % of the ultra-diffuse rows. So in the comparison rows much of the width is gas pressure and not
rotation, and chain Z, which takes W20 with nothing removed, counts that pressure as rotation most strongly in
exactly these rows. Part of the chain Z contrast between the two classes, and part of the two FAILS HIGH words, may
come from that and not from the galaxies. This addendum does not test it; a width with the pressure term removed
on both classes would.

## What this addendum does and does not say

- It says: in the record's recipe the low of G10c is shared by LCDM on ordinary faint gas-rich rows too, and under
  neither model is it an ultra-diffuse effect inside this table.
- It says: in the paper's convention LCDM fits the comparison rows in six of eight combinations where the law does
  not fit on either footing, and no combination of either model holds both classes.
- It does not say which convention is right. The comparison rows are ten times lighter than the ultra-diffuse rows
  and their widths sit near the pressure floor, so they are a weak control for the ultra-diffuse rows in either
  chain. Only resolved maps place the speeds.

## Files

`ADDENDUM_A1_CRITERIA.md`, `zud1_a1.py` with `zud1_a1.out`, `zud1_a1.json`, `zud1_a1_table.csv` (the 48 rows, every
model's residual in both chains), `zud1_a1_MUTATE.out`, `zud1_a1_MUTATE.json`. No Lean certificate: nothing here goes
into a deposit.
