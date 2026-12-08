# EBM1 result: both wide-binary estimators on one planted mock with unresolved companions

Written 2026-12-08 18:21 UTC (the first committed copy said 18:25, an estimate; corrected from the clock). Criteria: `EBM1_CRITERIA.md` (sha256 b48732ba4663..., committed alone before any
script or mock). Not blind. No new fetch. One graded run, 25 fits. Information only: adopts nothing, changes no gate
word, G2 stays FAILS for form B as adopted and G15 stays NOT DECIDED. kappa = 1/2 and 5.41 FITTED. Footings never
pooled. Mocks are not a measurement of gravity.

"Ours" is the frozen pipeline (sha256 7c884e0e0a4c...), run through the same child fit DLC1 used. "His" is the
binned core-median statistic published in Devine's Zenodo deposit 24903799 (median of v~ among v~ < 1.5 per
separation bin, over a Newtonian model median, over the same ratio at 200-850 AU), rebuilt here from his table.
It is NOT his headline alpha_grav, whose definition is not in the deposit and which is not tested here.

## 1. Frozen words

| | canonical | alt |
|---|---|---|
| f_match (hidden-companion fraction whose mock tail is nearest his Tier 1 tail) | 0.10, not at an edge | 0.10, not at an edge |
| OURS, frozen word | **NOT EVALUABLE (K1)** | **NOT EVALUABLE (K1)** |
| OURS, as computed at f_match (not a word) | RECOVERS BOTH TRUTHS | RECOVERS BOTH TRUTHS |
| MIMICS THE REGISTERED EXCESS (an OURS word, so also under K1) | as computed: DOES NOT MIMIC (1.0175) | as computed: DOES NOT MIMIC (1.0150) |
| HIS, frozen word | **BIASED ON NEWTON (LOW)** | **BIASED ON BOTH (Newton LOW, boost LOW)** |
| MASKS A PLANTED BOOST | **DOES NOT MASK** (1.1244 against a line near 1.023) | **DOES NOT MASK** (1.1098 against a line near 1.024) |
| MUTATE (kick amplitude 0, f_h label kept) on HIS | still BIASED ON NEWTON (LOW): **does not bite** | BIASED ON THE BOOST (LOW): Newton cell flips, boost cell does not |

Two things make these words weaker than they look, and both are stated in full below:

- **K1 failed.** With no hidden companions our estimator read 1.0375 / 1.0350 on planted Newton and 1.1725 on the
  planted canonical boost, over K1's line by 0.0075 (Newton, canonical fit), 0.0024 (Newton, alt fit) and 0.0050 (canonical boost); the alt boost cell (1.1625) is inside. A second seed read 1.0100 / 1.0075. K1's line
  max(2 sigma, 0.03) is a 2-sigma test on several cells, so one 2.5-sigma draw fails it; I designed it too tight. The
  frozen word stands as NOT EVALUABLE (K1).
- **MUTATE did not bite on HIS.** With the kicks switched off his reading on planted Newton is still 0.9694 +- 0.0110
  (canonical; over the line by 0.0006) and 0.9702 +- 0.0108 (alt; inside by 0.0002). So the frozen HIS words are not
  shown to be the companions' doing. The cause found after the run: the zero point C_N0 = 1.0098 comes from one mock
  seed and its error (0.0070) is not in the criteria's error; a second seed gives 0.9911.

## 2. The graded table

Planted truths: N = Newton (1.0000), B_can = 1.1375 on canonical a0, B_alt = 1.1575 on alt a0. Rows hold
29,170-29,848 in-domain pairs. His gamma-equivalent g_his = 1 + (C_wide - C_N0)/S with S 0.5969 (canonical),
0.6126 (alt).

**Canonical**

| cell | ours | kappa | word | his | word | mock tail in the four widest bins |
|---|---|---|---|---|---|---|
| N, f_h 0 | 1.0375 +- 0.0150 | 0.9910 | BIASED HIGH | 1.0000 +- 0.0117 | RECOVERS | 0, 0, 0, 0 |
| N, 0.10 | 1.0175 +- 0.0150 | 1.0433 | RECOVERS | 0.9546 +- 0.0123 | BIASED LOW | 0.037, 0.038, 0.035, 0.031 |
| N, 0.20 | 1.0250 +- 0.0150 | 1.1165 | RECOVERS | 0.9480 +- 0.0101 | BIASED LOW | 0.074, 0.082, 0.080, 0.075 |
| N, 0.30 | 1.0350 +- 0.0187 | 1.1949 | RECOVERS | 0.9414 +- 0.0130 | BIASED LOW | 0.119, 0.126, 0.126, 0.100 |
| N, 0.40 | 1.1100 +- 0.0163 | 1.2741 | BIASED HIGH | 0.9570 +- 0.0114 | BIASED LOW | 0.156, 0.177, 0.184, 0.154 |
| B_can, 0 | 1.1725 +- 0.0150 | 0.9825 | BIASED HIGH | 1.1375 +- 0.0101 | RECOVERS | 0 |
| B_can, 0.10 | 1.1625 +- 0.0175 | 1.0489 | RECOVERS | 1.1244 +- 0.0116 | RECOVERS | 0.037, 0.044, 0.033, 0.030 |
| B_can, 0.20 | 1.1750 +- 0.0187 | 1.1027 | RECOVERS | 1.0939 +- 0.0112 | BIASED LOW | 0.075, 0.082, 0.086, 0.067 |
| B_can, 0.30 | 1.1750 +- 0.0187 | 1.1928 | RECOVERS | 1.1015 +- 0.0133 | BIASED LOW | 0.117, 0.129, 0.124, 0.112 |
| B_can, 0.40 | 1.2950 +- 0.0262 | 1.2415 | BIASED HIGH | 1.0947 +- 0.0145 | BIASED LOW | 0.150, 0.174, 0.171, 0.142 |

**Alt**

| cell | ours | kappa | word | his | word |
|---|---|---|---|---|---|
| N, f_h 0 | 1.0350 +- 0.0163 | 0.9911 | BIASED HIGH | 1.0000 +- 0.0114 | RECOVERS |
| N, 0.10 | 1.0150 +- 0.0150 | 1.0444 | RECOVERS | 0.9557 +- 0.0120 | BIASED LOW |
| N, 0.20 | 1.0225 +- 0.0150 | 1.1179 | RECOVERS | 0.9493 +- 0.0098 | BIASED LOW |
| N, 0.30 | 1.0350 +- 0.0175 | 1.1934 | RECOVERS | 0.9429 +- 0.0127 | BIASED LOW |
| N, 0.40 | 1.1100 +- 0.0163 | 1.2773 | BIASED HIGH | 0.9581 +- 0.0111 | BIASED LOW |
| B_alt, 0 | 1.1625 +- 0.0150 | 1.0016 | RECOVERS | 1.1575 +- 0.0098 | RECOVERS |
| B_alt, 0.10 | 1.1375 +- 0.0175 | 1.0615 | RECOVERS | 1.1098 +- 0.0118 | BIASED LOW |
| B_alt, 0.20 | 1.1950 +- 0.0175 | 1.1058 | BIASED HIGH | 1.1192 +- 0.0116 | BIASED LOW |
| B_alt, 0.30 | 1.2275 +- 0.0187 | 1.1757 | BIASED HIGH | 1.1191 +- 0.0128 | BIASED LOW |
| B_alt, 0.40 | 1.2450 +- 0.0213 | 1.2673 | BIASED HIGH | 1.0955 +- 0.0129 | BIASED LOW |

His Tier 1 tail in the same four bins: 0.0145, 0.0125, 0.0269, 0.0376. It **rises** with separation. The mock tail at
every f_h is **flat**. The kick model does not reproduce that trend, under either planted truth.

## 3. What the table shows, within this kick model

1. **Our estimator's nuisance absorbs the companions.** From f_h 0 to 0.30 our reading on planted Newton stays
   between 1.0150 and 1.0375 while kappa climbs from 0.99 to 1.19. It reads 1.11 only at f_h 0.40, where kappa is
   1.27. The frozen kappa window is 0.95-1.05 and the real fits sit at 0.97, so that corner is not the real sky's.
   My by-hand guess in the criteria (ours high by up to 0.15 from f_h 0.10-0.20) was wrong.
2. **His statistic moves down with companions, by 0.01 to 0.06 in gamma-equivalent,** on both truths.
3. **His statistic does not hide a boost of the registered size.** At f_match it reads 1.1244 / 1.1098 on the planted
   boost, nine to eleven of its own errors above 1.
4. **Neither estimator moves by the amount the two disagree on the real sky.** On the real pairs ours reads
   1.1700 +- 0.0500 / 1.1625 +- 0.0525 (DLC1) and his statistic reads 1.0188 +- 0.0334 / 1.0183 +- 0.0325 (row I1,
   his full Tier 1: N_ctrl 5,443, N_wide 2,782, C_wide 1.0210 +- 0.0199). That is a gap near 0.15. The largest gap
   between the two estimators on any mock cell out to f_h 0.30 is 0.09 to 0.11, and at f_match it is 0.03 to 0.06.
   Only at f_h 0.40 does the mock gap reach 0.15 to 0.20, and there kappa is 1.24 to 1.28 and the mock tail is four
   to ten times his. Unresolved companions of this kind, at a level the real kappa and tail allow, do not account
   for the disagreement. Its cause is **not resolved here**.

## 4. Information rows (no word)

| row | ours canonical / alt | his | note |
|---|---|---|---|
| I1 his statistic on his real Tier 1 | 1.1700 +- 0.0500 / 1.1625 +- 0.0525 (ours on D1, from DLC1) | 1.0188 +- 0.0334 / 1.0183 +- 0.0325 | not the same pair set: ours is 2-30 kAU, abs(b) > 15, G < 17 (4,132 pairs) |
| I2 semi-major axes to 300 kAU, f_h 0 | 0.9950 / 0.9950 | 0.9878 / 0.9881 | population mismatch: small |
| I2 same, f_h 0.20 | 1.0450 / 1.0325 | 0.9523 / 0.9535 | |
| I3 eccentricities e^1.3, f_h 0 | 1.0200 / 1.0250 (kappa 0.967 / 0.964) | 0.9942 / 0.9943 | |
| I4 softer kicks, f_h 0.20 | 1.0575 / 1.0625 | 0.9966 / 0.9967 | |
| K3 second seed, N, f_h 0 | 1.0100 +- 0.0138 / 1.0075 +- 0.0125 | 0.9686 / 0.9694 | |
| I5 ours with a v~ < 3 pre-cut, N, f_h 0, 0.10, 0.20, 0.30, 0.40 | 1.0375, 0.9875, 0.9550, 0.9400, 0.9425 / 1.0350, 0.9850, 0.9525, 0.9350, 0.9475 | | kappa 0.991 to 1.30 |

I5 matters for reading DLC1: his catalogue keeps only v~ < 3.5 and Tier 1 only v~ < 3. With that cut applied
before our estimator, companions push our reading on a Newtonian mock **down**, not up.

## 5. Post hoc readings (written after the numbers were seen; no word; `ebm1_posthoc.py`)

- **P1, two-seed zero point.** Averaging the two no-companion Newton seeds gives C_N0 1.0005 +- 0.0049 (S 0.6649 /
  0.6720). His reading on planted Newton becomes 0.9733, 0.9674, 0.9615, 0.9755 (+- 0.012 to 0.014) for f_h 0.10 to
  0.40 and 0.9866 +- 0.0124 with the kicks off; on the planted boost at f_match 1.1258 +- 0.0128 (canonical) and
  1.1140 +- 0.0130 (alt). Under this zero point the frozen line at f_match would read RECOVERS on Newton,
  RECOVERS on the canonical boost and BIASED LOW on the alt boost. His real Tier 1 becomes 1.0310 +- 0.0309.
- **P2, scatter of ours.** Over the seven no-kick cells per footing our readings deviate from the planted value by
  mean +0.0154, sd 0.0162 (canonical) and mean +0.0036, sd 0.0255 (alt), against a mean quoted sigma_fit of 0.015.
  On the alt footing the seed-to-seed scatter is 1.8 times the quoted error. Seven cells; weak.
- **P3, his real profile against each planted truth,** his four widest bins (3.2-30 kAU), his table's errors:
  real C = 1.0019, 1.0044, 1.0093, 1.0882.

  | mock | C in the four widest bins | chi2 over 4 bins | pulls |
  |---|---|---|---|
  | Newton, f_h 0 | 0.994, 1.007, 1.010, 1.015 | 4.2 | +0.4, -0.1, 0.0, +2.0 |
  | Newton, 0.10 | 1.002, 0.987, 0.983, 0.974 | 11.3 | 0.0, +0.7, +1.1, +3.1 |
  | Newton, 0.20 | 1.003, 0.996, 0.966, 0.965 | 14.6 | -0.1, +0.3, +1.9, +3.3 |
  | canonical boost, 0 | 1.047, 1.062, 1.094, 1.131 | 24.8 | -2.1, -2.3, -3.7, -1.2 |
  | canonical boost, 0.10 | 1.043, 1.083, 1.086, 1.084 | 24.4 | -1.9, -3.1, -3.3, +0.1 |
  | canonical boost, 0.20 | 1.039, 1.053, 1.057, 1.089 | 10.4 | -1.7, -1.9, -2.0, 0.0 |
  | alt boost, 0 | 1.052, 1.086, 1.108, 1.135 | 36.6 | -2.3, -3.4, -4.3, -1.3 |
  | alt boost, 0.10 | 1.045, 1.059, 1.084, 1.094 | 17.9 | -2.0, -2.2, -3.0, -0.2 |
  | alt boost, 0.20 | 1.044, 1.055, 1.110, 1.092 | 26.0 | -2.0, -2.0, -4.3, -0.1 |

  His real profile is flat to 14 kAU and then steps up in the widest bin. A planted boost of the registered size
  gives a steady rise from 3.2 kAU. Neither truth fits all four bins once companions are in: Newton misses the widest
  bin by 3 sigma, the boost misses the three inner bins by 2 to 4 sigma. One seed per cell, so the mock columns carry
  their own noise.
- **P4, the real pairs against the mock cells at f_match, frozen zero point.** Through his statistic his real Tier 1
  sits +1.8 sigma above the Newton mock and -3.0 (canonical) / -2.7 (alt) sigma below the boost mock. Through our
  estimator his real in-domain pairs sit +2.9 / +2.7 sigma above the Newton mock and +0.1 / +0.5 sigma from the
  boost mock. The two statistics pull opposite ways on overlapping pairs from one catalogue.
- **Solver check.** The frozen model's Kepler iteration (60 Newton steps from E = M) does not converge for 0.046 %
  of thermal orbits; negligible. The mock uses its own solver with a 1e-9 residual check.

## 6. The two readings, at equal strength

**Law reading (a boost of the registered size is on the sky).** On the canonical footing our estimator reads within
its line of a planted boost for f_h 0.10 to 0.30 (on alt it reads high at 0.20 and 0.30), and it does not manufacture
a boost from a Newtonian mock in the real kappa range. On Devine's own pairs it
reads what the boost mock reads. His statistic, though biased low by companions, would still show the boost, so on
this reading his three flat bins at 3.2-14 kAU are the problem to explain.

**Data reading (the sky is Newtonian and the excess is not gravity).** His statistic on his pairs sits 1.8 sigma
from the Newton mock and near 3 sigma from the boost mock, and his real profile has no steady rise. The real tail
fraction rises with separation, which the mock does not have under either truth: there is a separation-dependent
population in the real pairs that this lane did not model. Our estimator takes its median over the whole v~ range
it is given, his clips at 1.5, so a tail that grows with separation enters ours and not his. Whether that tail can
carry 0.15 is not tested here.

Neither reading is preferred by this lane.

## 7. What this does not show

- It is one kick model (circular inner orbits, uniform mass ratio, photocentre factor from l = q^3.5), one seed per
  cell, and f_match is tied to one observable whose separation trend the model fails to reproduce.
- It does not test his likelihood headline (alpha_grav +0.076 +- 0.055), only his published binned statistic.
- It does not test chance alignments, unbound pairs, flybys or any contaminant whose share grows with separation.
- It does not say which estimator is right on the real sky. It says companions of this kind are not the reason
  they differ.
- It is not a judgment on Devine's work. 62 % of his pairs lie outside our model population's separation range.

## 8. Controls

| control | result |
|---|---|
| K0 his statistic rebuilt from his catalogue reproduces his published table | PASS: 10 of 10 bins (counts exact, core medians within 0.0001, C within 0.0008 in the 7 bins above 850 AU; 17,241 Tier 1 rows; v~ recomputed agrees with his column to 0.012 %) |
| K1 ours at f_h 0 recovers every planted truth | **FAIL** on both footings (section 1) |
| K2 his statistic on the no-companion Newton mock: C within 2 bootstrap errors of 1 in each of the 7 bins above 850 AU | PASS (0.9952, 1.0005, 0.9990, 0.9940, 1.0070, 1.0096, 1.0147) |
| K3 second seed within 3 sigma_fit | PASS |
| MUTATE kick amplitude 0 | OURS: canonical RECOVERS BOTH TRUTHS (1.0075, 1.1400), alt BIASED ON THE BOOST (LOW) (1.0025, 1.1125 against 1.1575). HIS: does not bite on Newton (canonical), section 1 |
| Lean `EBM1.lean` (16 theorems on integer twins x 1e5) | exit 0 |
| Lean mutant `EBM1_MUTATE.lean` (recovery inequality reversed) | exit 1 |

## 9. Run notes

- N_DRAW was set to 265,000 from a throwaway timing mock (11.3 % of draws land in domain) before the graded run;
  the timing mock's fit was never read and its files were deleted.
- All information rows use the baseline no-companion reference, set before any run.
- The word, MIMIC and MASK tests use integer twins (x 1e5) because grid values can sit exactly on a line; that
  edit was written before any graded number was seen.
- Departures from the criteria: none in the graded run. Section 5 is post hoc and labelled so.
- Mock CSVs and pipeline logs (75 MB) are not committed; the per-row fit summaries are, with paths written `<repo>`.
- Opened on Carl's words "keep all lanes cranking i need closure asap", at the request of the chat that ran DLC1.
