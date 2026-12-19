# ZUD1 RESULT (2026-12-18): gate G10c on the 112 HI-detected ultra-diffuse galaxies of Zhou et al. 2026, a sample that excludes the Leisman sources

**Lane word, by the frozen letter: NO VERDICT.** The alt footing reads REPLICATES, ROBUST. The canonical footing
misses that word by 0.024 dex: in the paper's own convention (chain Z) the upper end of its interval is -0.076
against the -0.10 line. The frozen rule needs both footings.

**In the record's own recipe the low repeats, at the same size, and LCDM shares it.** Chain P, which is UDP1's recipe
for the 105 applied unchanged to 112 other galaxies, reads -0.627 [-0.758, -0.516] (canonical) and -0.666
[-0.797, -0.554] (alt), dex in g. The record's Leisman rows read -0.698 / -0.735 through the same code. Difference
+0.071 [-0.098, +0.233]: SAME SIZE. LCDM like for like FAILS LOW in all eight combinations (-0.544 to -0.690).

**In the paper's convention the low is about a quarter of that.** Chain Z (W20 with nothing removed, each galaxy tilted
by its optical b/a as a thin disc) reads -0.170 [-0.264, -0.076] / -0.209 [-0.303, -0.114]. It is still below zero
on both footings, and LCU1's graded statistic still calls it FAILS LOW (p_low 0). LCDM in this chain reads -0.051 to
-0.223: six combinations FAIL LOW and two (R2 + DC14, R3 + DC14) are NO VERDICT, so its class word is NO VERDICT.
Read plainly, in chain Z the law sits at the low end of LCDM's range and two LCDM recipes do better than the law.

Information only. Adopts nothing; no gate word moves (G10c stays FAILS; changing it is Carl's decision).
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Cold dark energy is a gravitating field component, never a
particle. Nothing here says the data favour the framework.

## What was done

- Criteria: `FROZEN_CRITERIA.md` (eb251217d2), committed alone before any download. Column map: `AVAILABILITY.md`
  (e9d21330bf), committed before any residual. Code committed before its first run (371e633e29). `DEPARTURES.md`
  (867fde7d4f), committed before the graded run.
- Data: the machine-readable Table 2 of Zhou et al. 2026 (ApJ 1009, 5; arXiv 2608.24225), 160 rows, 57 kB, fetched
  on Carl's GO. 112 ultra-diffuse rows (67 from FAST's FASHI survey, 45 from ALFALFA) and 48 low-surface-brightness
  comparison rows. Hashes in `MANIFEST.sha256`; the table is read by its own byte ranges and never executed.
- Run: `python3 -I -B zud1.py` (112 s, one process, 0.46 GB), then `python3 -I -B zud1.py --mutate`.
- The LCDM side and the graded statistic are LCU1's, executed unedited up to its main block.

## Words

| footing | chain P (record's recipe) | chain Z (paper's convention) | corners C1 to C10 | word |
|---|---|---|---|---|
| canonical | -0.627 [-0.758, -0.516] | -0.170 [-0.264, **-0.076**] | none reaches -0.10 | **NO VERDICT** |
| alt | -0.666 [-0.797, -0.554] | -0.209 [-0.303, -0.114] | none reaches -0.10 | **REPLICATES, ROBUST** |

## Chains and corners (class median, 95 % interval, canonical / alt)

| chain | what changes | canonical | alt | n |
|---|---|---|---|---|
| P | W50, sin i = 0.866 for all | -0.627 [-0.758, -0.516] | -0.666 [-0.797, -0.554] | 112 |
| Z | W20, cos i = b/a | -0.170 [-0.264, -0.076] | -0.209 [-0.303, -0.114] | 111 |
| C1 | W20 as published | -0.353 [-0.474, -0.256] | -0.391 [-0.512, -0.294] | 111 |
| C2 | W20 with 38 km/s removed | -0.429 [-0.577, -0.322] | -0.468 [-0.616, -0.360] | 100 |
| C3 | b/a tilt, i >= 30 | -0.447 [-0.546, -0.338] | -0.486 [-0.584, -0.376] | 100 |
| C4 | b/a tilt with q0 0.3, i >= 30 | -0.488 [-0.592, -0.382] | -0.527 [-0.630, -0.421] | 102 |
| C5 | +0.05 (HIW1 central conversion) | -0.577 [-0.708, -0.466] | -0.616 [-0.747, -0.504] | 112 |
| C6 | +0.228 (HIW1 most favourable corner) | -0.399 [-0.530, -0.288] | -0.438 [-0.569, -0.326] | 112 |
| C7 / C8 | M* x 2 / x 0.5 | -0.670 / -0.603 | -0.708 / -0.642 | 112 |
| C9 / C10 | H0 67 / 74 | -0.646 / -0.603 | -0.685 / -0.642 | 112 |

Twins in chain P: Newton +0.280, MOND at 1.2e-10 -0.678. In chain Z: Newton +0.750, MOND -0.221.
Half of the rows are low by two of their own errors in chain P and none is high; in chain Z, 26 % low and 3 % high.

Where the difference between P and Z comes from: the width alone is worth +0.27 (C1), the per-galaxy tilt alone
+0.20 (post hoc P2: -0.430 / -0.468 on every row). Both steps of the paper's convention raise the speed. W20 with
nothing removed is the widest reading of a narrow line, and a thin-disc tilt from an optical axis ratio is the
lowest tilt that ratio allows.

## LCDM like for like (LCU1's eight combinations)

| chain | R1+NFW | R1+DC14 | R2+NFW | R2+DC14 | R3+NFW | R3+DC14 | R4+NFW | R4+DC14 | class word |
|---|---|---|---|---|---|---|---|---|---|
| P | -0.685 | -0.624 | -0.602 | -0.544 | -0.613 | -0.568 | -0.690 | -0.622 | **FAILS LOW** (all eight) |
| Z | -0.176 | -0.150 | -0.101 | -0.051 | -0.112 | -0.081 | -0.223 | -0.159 | **NO VERDICT** (six FAIL LOW, two NO VERDICT) |

## Controls (all pass)

| control | result |
|---|---|
| K1 | chain P code on the record's 105 Leisman rows: -0.698 / -0.735, UDP1's values |
| K2 | executed LCU1 machinery on the 105, R1 + NFW: -0.661027946, equal to `lcu1.json` to nine places |
| K3 | one row by hand in SI: -0.4306079 against the module's -0.4306079 |
| K4 | no row matches a Leisman source by AGC number or within 1 arcmin; the nearest is 11.4 arcmin away. One row is in the paper's own Table 1 for a different earlier study; it is graded and flagged (D1); dropping it moves the medians by 0.002 (chain P) and 0.005 (chain Z) |
| K5 | planted law, 200 skies: -0.003 [-0.058, +0.037]; planted Newton -0.936 with every upper end below -0.85 |
| MUTATE | nu -> 1 moves the chain P median by +0.907 / +0.946 and flips its reading; LCDM with no halo equals Newton to 1.6e-15 |

## Reported, no word

- **By telescope, chain P:** FAST rows -0.594 [-0.773, -0.486] (n 67), ALFALFA rows -0.699 [-0.853, -0.442] (n 45).
  Chain Z: -0.183 and -0.142. The low is not a property of one telescope.
- **Tilt-safe subsets:** W50 with the b/a tilt, i >= 45: -0.482 (n 61); i >= 60: -0.563 (n 23). W20 with the b/a
  tilt, i >= 45: -0.210.
- **Tilt needed to remove it:** one tilt of 25 degrees for every galaxy with W50, 35 degrees with W20. The optical
  tilts have a median of 46 degrees (16 to 84 %: 31 to 62); twelve rows are under 30.
- **Matched SPARC control (CDT1's matching, 107 of 112 rows matched to 80 galaxies):** matched discs +0.029 / -0.008
  under the law and -0.008 under LCDM R1 + NFW. Ultra-diffuse minus matched discs: -0.65 for both.
- **The paper's own 48 low-surface-brightness rows:** chain P -0.563 [-0.634, -0.341] / -0.600; chain Z +0.122
  [-0.076, +0.212] / +0.082.

## Post hoc (declared in DEPARTURES.md before the graded run; no word)

- P3. Ultra-diffuse minus the paper's low-surface-brightness rows: chain P -0.065 [-0.335, +0.036]; chain Z -0.292
  [-0.406, -0.061].
- P4. Share of rows with b/a above 0.7: 0.46 for the ultra-diffuse rows and 0.46 for the comparison rows, against
  0.34 for the record's Leisman rows with SDSS shapes and 0.30 for randomly oriented thin discs.
- P5. The record's Leisman rows put through the paper's convention (W20 taken as W50 + 19 km/s, SDSS b/a): -0.291
  [-0.387, -0.211] / -0.329. Zhou's chain Z minus that: +0.121 [+0.000, +0.256].

## Two readings, at equal strength

**The low is real and wider than the ultra-diffuse label.**
- In the recipe the record has always used, 112 galaxies that are not Leisman's, 67 of them from a different
  telescope, read as low as the 105 did.
- Matched normal discs sit on the law to 0.03 dex, as CDT1 found.
- LCDM with its own ingredients fails the same rows by the same amount.
- No frozen corner of chain P reaches the line, the most favourable conversion corner included (-0.399 / -0.438).
- Even the paper's convention leaves a low that excludes zero on both footings.

**Most of the size is the recipe.**
- The paper's convention cuts the low to about a quarter, and it does the same to the record's own 105 (P5: -0.698
  to -0.291). The size of G10c's number depends more on how a width becomes a speed than on which galaxies are used.
- The paper's low-surface-brightness rows, which are not ultra-diffuse, read -0.563 in chain P, as low as the
  ultra-diffuse rows (P3). So chain P does not single out ultra-diffuse galaxies inside this sample. Either small
  faint gas-rich dwarfs share the low, or chain P reads this whole kind of single-dish sample low.
- These galaxies look rounder than random thin discs (P4), so a flat sin i = 0.866 for all may under-correct them.
  FMX1 found the same direction on resolved galaxies (tilts of 19 to 38 degrees for nine of eleven).
- In chain Z two LCDM recipes are no longer failing while the law still is.

## What this lane cannot say

Both chains use single-dish widths and optical shapes. Neither is a rotation curve. Chain Z's two choices both push
the speed up (W20 keeps the turbulent broadening that C2 removes; the thin-disc tilt is a lower bound on the tilt of
a thick galaxy), so chain Z is closer to a favourable bound for the law than to a central estimate. Chain P's flat
tilt may be too high for galaxies this round. The truth for this sample plausibly lies between -0.17 and -0.63, and
only resolved maps place it. Independence here is of objects and of telescope, not of method.

## Notes on the data (see AVAILABILITY.md)

- The arXiv version's printed table carries a damaged W50 column in five of its eight rows (a series rising by exactly
  1.00 km/s); the journal's machine-readable table does not. Use the journal table.
- All 19 low-surface-brightness FASHI rows have an r magnitude identical to the g magnitude.
- One ultra-diffuse row has no W20.

## Files

`FROZEN_CRITERIA.md`, `AVAILABILITY.md`, `DEPARTURES.md`, `MANIFEST.sha256`, `zud1_table.py` with
`zud1_availability.out`, `zud1.py` with `zud1.out`, `zud1.json`, `zud1_table.csv` (per-galaxy rows),
`zud1_MUTATE.out`, `zud1_MUTATE.json`, and the first run kept as `zud1_run1.out`, `zud1_run1.json`.
No Lean certificate: nothing here goes into a deposit.

## Addendum A1 (added later on 2026-12-18): LCDM on the 48 comparison rows

`ADDENDUM_A1_RESULT.md`, criteria `ADDENDUM_A1_CRITERIA.md` committed alone first. Nothing above is changed by it.
- Chain P: SHARED LOW. LCDM reads the 48 comparison rows FAILS LOW in all eight combinations (-0.393 to -0.676), as
  the law does (-0.563 / -0.600), and under LCDM the ultra-diffuse rows are NOT DISTINCT from them in any of the
  eight. So the second reading above holds for LCDM too: chain P reads this whole table low under both models.
- Chain Z: SPLIT. LCDM FITS the comparison rows in six combinations and FAILS HIGH in two (the two that were
  NO VERDICT on the ultra-diffuse rows). The law reads +0.122 / +0.082, NO VERDICT on both footings. No combination
  of either model holds both classes in chain Z.
- The comparison rows are a factor 12 lighter than the ultra-diffuse rows and their widths sit near the pressure
  floor (median W50 31 km/s), so they are a weak control in either chain.
