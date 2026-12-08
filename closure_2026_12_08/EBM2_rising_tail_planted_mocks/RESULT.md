# EBM2 result: a Newtonian mock with a tail that rises with separation, through both estimators

Written 2026-12-08 18:47 UTC. Criteria `EBM2_CRITERIA.md` (committed alone first) and `EBM2_DEPARTURE_D1.md` (stratified
draws, committed alone before any graded mock). Post hoc with respect to EBM1; not blind. No new fetch. One graded
run, 23 fits, plus 3 mutant fits. Information only: adopts nothing, changes no gate word; G2 stays FAILS for form B
as adopted and G15 stays NOT DECIDED. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Mocks are not a
measurement of gravity.

## 1. Frozen words

| | canonical | alt |
|---|---|---|
| **Primary** | **A RISING TAIL ACCOUNTS FOR PART OF IT** | **A RISING TAIL ACCOUNTS FOR PART OF IT** |
| OURS | TAIL CARRIES PART OF OUR READING | TAIL CARRIES PART OF OUR READING |
| HIS | HIS STATISTIC STAYS PUT | HIS STATISTIC STAYS PUT |
| Flag | S1 SHAPE NOT HIS (K3 failed) | S1 SHAPE NOT HIS (K3 failed) |
| T_o: our estimator on Newton plus his published tail (A = 1, shape S1) | 1.0300 +- 0.0029 | 1.0325 +- 0.0038 |
| target: ours on his in-domain pairs (DLC1 row D1) | 1.1700 +- 0.0500 | 1.1625 +- 0.0525 |
| T_h: his statistic on the same mock | 1.0069 +- 0.0030 | 1.0067 +- 0.0030 |
| target: his statistic on his Tier 1 (EBM1 row I1) | 1.0188 +- 0.0334 | 1.0183 +- 0.0325 |
| share of our excess the tail carries, D_o / (R_o - 1) | 0.176 | 0.200 |
| share of the gap between the estimators it carries | 0.153 | 0.179 |
| mean kappa at A = 1 | 0.9988 (inside the window) | 0.9999 (inside the window) |

Because of the flag, criteria section 6 says to read row I2 beside the word: with his tail's own speed distribution
and nothing below v~ 1.5, **T_o is 1.0213 (canonical) / 1.0250 (alt) and T_h is 1.0000.**

## 2. The scan (truth Newton, shape S1, three seeds, paired differences against A = 0)

| A (multiples of his published tail) | T_o canonical | T_o alt | kappa (can / alt) | T_h canonical | T_h alt |
|---|---|---|---|---|---|
| 0.5 | 1.0133 +- 0.0025 | 1.0150 +- 0.0025 | 0.9984 / 0.9995 | 1.0031 | 1.0030 |
| **1.0** | **1.0300 +- 0.0029** | **1.0325 +- 0.0038** | 0.9988 / 0.9999 | 1.0069 | 1.0067 |
| 1.5 | 1.0458 +- 0.0025 | 1.0492 +- 0.0030 | 0.9999 / 1.0006 | 1.0100 | 1.0097 |
| 2.0 | 1.0642 +- 0.0058 | 1.0650 +- 0.0052 | 1.0002 / 1.0018 | 1.0139 | 1.0135 |

Errors on T_h are at the floor, 0.0030. The paired shifts of ours at A = 1 over the three seeds are 0.035, 0.030,
0.025 (canonical) and 0.035, 0.0375, 0.025 (alt). A* (the amplitude at which T_o reaches the target) is **BEYOND
THE SCAN** on both footings; the scan is close to linear at about 0.032 per unit A, which by extrapolation (not run)
puts it near five times his published tail.

Unlike hidden companions (EBM1), this tail is **not** absorbed by kappa: it sits in the wide bins and not in the
anchor bins, so kappa stays between 0.998 and 1.002 and the shift goes into gamma.

## 3. Information rows (no word)

| row | canonical | alt |
|---|---|---|
| I2 shape S2 (his tail's own shape, tail only; 709-713 added pairs) | T_o 1.0213, T_h 1.0000, kappa 1.0027 | T_o 1.0250, T_h 1.0000, kappa 1.0032 |
| I3 shape S3 (flat in v~; 1,447-1,456 added pairs) | T_o 1.0325, T_h 1.0090, kappa 1.0019 | T_o 1.0363, T_h 1.0088, kappa 1.0019 |
| I4 the same tail on a planted boost (one seed) | ours 1.1350 -> 1.1750 (+0.040; sigma_fit 0.0175); C_wide 1.0854 -> 1.0905 | ours 1.1600 -> 1.1950 (+0.035); C_wide 1.0980 -> 1.1026 |

- **I1, the tail on the pairs our estimator read.** DLC1's D1 rows (4,132 pairs), bins from 2 kAU: tail 0.0067,
  0.0130, 0.0081, 0.0278, 0.0366 (N 1,338, 1,003, 744, 576, 464) beside his Tier 1 0.0088, 0.0145, 0.0125, 0.0269,
  0.0376. Pooled 5-30 kAU: 0.0219 against 0.0235, so the amplitude that matches D1 is A = 0.93. A = 1 is the right
  cell for D1.
- **I5, his per-bin profile in the four widest bins.** Real: 1.0019, 1.0044, 1.0093, 1.0882. Mock at A = 1: 1.0016,
  1.0043, 1.0040, 0.9961 (+- 0.003 to 0.006), chi2 6.8 over 4 bins; at A = 0: 0.9989, 1.0030, 0.9988, 0.9892, chi2
  8.0. The tail does not make the step in his widest bin: that bin stays 2.6 sigma above the mock.

## 4. Post hoc reading (written after the numbers were seen; no word; `ebm2_posthoc.py`)

Where the excess sits in his in-domain pairs (D1), median v~ per bin:

| bin (AU) | N | N(1.5 <= v~ < 3) | N(v~ >= 3) | median, all | median, v~ < 1.5 | his Tier 1 core median | his Newtonian model median | his C |
|---|---|---|---|---|---|---|---|---|
| 2,000-3,200 | 1,338 | 9 | 0 | 0.5421 | 0.5402 +- 0.0095 | 0.5399 | 0.5026 | 1.0120 |
| 3,200-5,000 | 1,004 | 13 | 1 | 0.5378 | 0.5324 +- 0.0137 | 0.5381 | 0.5056 | 1.0025 |
| 5,000-8,000 | 747 | 6 | 3 | 0.5371 | 0.5329 +- 0.0140 | 0.5414 | 0.5075 | 1.0051 |
| 8,000-14,000 | 579 | 16 | 3 | 0.5672 | 0.5471 +- 0.0172 | 0.5475 | 0.5107 | 1.0101 |
| 14,000-30,000 | 464 | 17 | 0 | 0.6011 | 0.5946 +- 0.0190 | 0.5954 | 0.5151 | 1.0890 |

- Clipping the fast pairs moves the medians by 0.002 to 0.020. The rise is in the bulk of the distribution, and it
  is in one bin: the D1 core median is 0.5363 +- 0.0063 at 2-8 kAU and 0.5946 +- 0.0175 at 14-30 kAU, a ratio of
  1.109 +- 0.035, of which his Newtonian model expects about 1.02.
- So both estimators are looking at the same thing: a profile that is flat to 14 kAU and then about 9 % high in
  median v~ in the widest bin (447 core pairs in D1, 692 in his Tier 1). His summary pools 5-30 kAU and reads 1.02.
  Our fit takes the shape gamma(y) to its asymptote and reads 1.17. This is a reading of why the two numbers
  differ; it is not a graded test.
- A boost of the registered size planted in EBM1's mock gives his C a steady rise from 3.2 kAU (1.05, 1.06, 1.09,
  1.13). The real profile does not have that rise in its three inner wide bins.

## 5. The two readings, at equal strength

**Law reading.** A tail of non-orbital pairs of the size he published carries about a fifth of what our estimator
reads on his pairs. Four fifths of it is not the tail, under any of the three shapes tried, and it would take about
five times his tail to carry it all. The excess is in the bulk of the widest bin, where pairs move about 9 % faster
than the Newtonian model.

**Data reading.** The tail is only the visible edge of whatever population is there. Members below v~ 1.5 cannot be
counted, and his tail's own shape falls with speed (54 / 26 / 20 % in the three speed bands, against S1's rising
26 / 33 / 41 %), which is what a population with most of its members inside the core would show. The excess sits in
one bin of a few hundred pairs at 14-30 kAU, where non-orbital pairs are expected to be most common, at about 2.5
sigma; and the profile lacks the steady rise from 3 kAU that a boost of the registered size would give.

Neither reading is preferred by this lane.

## 6. What this does not show

- It does not say what the tail is, and it tests three assumed shapes for it. A population with a large share of
  its members at v~ between the median and 1.5 was **not** tested; it would move both estimators more than S1 does.
- It does not show a boost, and it does not show the sky is Newtonian.
- It does not touch the registered 7,416 pairs or their fit, and tests only his published binned statistic, not
  his alpha_grav.
- It bears on PRX1's row D15, which reads G15 and G2 from the frozen estimator's label on a future sample: under a
  non-orbital tail of this size the frozen estimator shifts by about +0.03 and kappa does not absorb it. Whether
  that tie stands is Carl's decision; EBM2 changes nothing there.

## 7. Controls

| control | result |
|---|---|
| K0 construction: mock tail at A = 1 within 0.002 of his in all ten bins, every seed | PASS (largest miss 0.00012 / 0.00013 / 0.00022) |
| K1 ours at A = 0, three-seed mean within max(3 s, 0.03) of 1 | PASS: canonical 1.0050 (1.0000, 0.9875, 1.0275; s 0.0118), alt 1.0008 (1.0000, 0.9800, 1.0225; s 0.0123) |
| K2 his at A = 0, mean C within 0.02 of 1 in the seven bins above 850 AU | PASS (0.9963, 0.9910, 0.9933, 0.9989, 1.0030, 0.9988, 0.9892) |
| K3 is S1's shape his tail's shape? | **FAIL**: his 109 Tier 1 pairs at >= 2 kAU with 1.5 <= v~ < 3 split 59 / 28 / 22 against S1's 28.3 / 36.3 / 44.4; chi2 46.7 on 2 dof. Sets the flag; row I2 is read beside the word |
| MUTATE (added pairs with bound-like v~, no tail, same counts) | reads as required on both footings: D_o -0.0017 / -0.0000 (+- 0.0025), D_h -0.0010 (+- 0.0030); TAIL DOES NOT MOVE OURS, HIS STATISTIC STAYS PUT |
| Lean `EBM2.lean` (6 theorems on integer twins x 1e5) | exit 0 |
| Lean mutant `EBM2_MUTATE.lean` (first OURS test reversed) | exit 1 |

## 8. Run notes

- **Departure D1** (before any graded mock): stratified draws, so the mock's tail equals his to rounding. Found on
  the throwaway seed, where independent draws missed by up to 0.0018 against K0's 0.002 line.
- **A wrong statement in the criteria:** section 2 says v~ < 3 is "the cut the D1 pairs carry". D1's rows go to
  v~ 3.5; 7 of the 4,132 pairs lie at v~ >= 3 (bins: 0, 1, 3, 3, 0). The mock rows were cut at 3 as frozen. Those 7
  pairs sit above the median like any tail pair; the effect is within the A = 0.93 to 1 difference of row I1.
- By-hand guesses: T_o - 1 guessed +0.03 to +0.08, came out +0.030 / +0.0325 (the low edge); D_h guessed +0.005 to
  +0.02, came out +0.007; kappa guessed to move by less than 0.01, did; A* guessed 2 to 4, came out beyond the scan
  (about 5 by extrapolation): wrong.
- Mock CSVs and pipeline logs (72 MB) are not committed; the per-row fit summaries are, with paths written `<repo>`.
- Opened on Carl's words "keep all lanes cranking i need closure asap".
