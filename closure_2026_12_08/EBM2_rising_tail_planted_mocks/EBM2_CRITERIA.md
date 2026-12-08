# EBM2 frozen criteria: a Newtonian mock with a tail that rises with separation, through both estimators

Written 2026-12-08 18:27 UTC, before any EBM2 script, mock or number. Committed alone. Post hoc with respect to EBM1 (its
result is what opens this lane); not blind. No new fetch: the only outside data are Devine's Zenodo 24903799 tables
already on disk under Carl's earlier GO (sha256 pinned in `ebm1.py`). Information only: adopts nothing, changes no
gate word, whatever EBM2 finds. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Mocks are not a measurement of
gravity. Opened on Carl's words "keep all lanes cranking i need closure asap".

## 1. Question

EBM1 (origin fcbf23e81e) found that unresolved companions do not account for the gap between the two estimators on
Devine's pairs: ours reads 1.1700 +- 0.0500 (canonical) / 1.1625 +- 0.0525 (alt) on his in-domain Tier 1 pairs
(DLC1 row D1), his published binned core-median statistic reads 1.0188 +- 0.0334 / 1.0183 +- 0.0325 on his Tier 1.
It also found that his Tier 1 tail fraction f_tail = N(1.5 <= v~ < 3) / N(v~ < 3) rises with separation in his
ten bins (200 AU to 30 kAU): 0.0000, 0.0010, 0.0023, 0.0036, 0.0058, 0.0088, 0.0145, 0.0125, 0.0269, 0.0376, while
the companion mocks' tail is flat. Our median takes every v~ it is given; his clips at 1.5.

**Does a Newtonian sky, plus a population whose share rises with separation and is matched bin by bin to that
published tail, read what the real pairs read through each estimator?**

## 2. The mock

- **Bound base.** `ebm1.make_mock(P, seed, "N", 0.0)`, imported unchanged after a sha256 check of `ebm1.py`
  (13c2ac782714...). Seeds 3101, 3102, 3103. Reference for his statistic: EBM1's reference mock (seed 7).
- **Added population U, amplitude A.** For each of his ten bins b, with N_b bound mock pairs at v~ < 3 of which t_b
  have v~ >= 1.5, and f_b his published tail fraction: n_U(b) = round(max(0, (A f_b N_b - t_b) / (q - A f_b))),
  where q is the share of U's members at v~ >= 1.5. So at A = 1 the mock's tail equals his in every bin. Each U pair
  copies separation, masses and distance from a bound mock pair drawn with replacement from the same bin; its v~ is
  drawn from the shape; its sky speed is v~ times the copied pair's own circular speed. At fixed seed the U lists
  are nested in A (the first n_U of one ordered list per bin), so differences in A are paired.
- **Shapes.** S1 (graded): p(v~) proportional to v~ on [0, 3), q = 0.75: pairs whose relative sky velocity is
  unrelated to an orbit, with a locally flat density in the velocity plane. S2 (information): v~ resampled from his
  real Tier 1 pairs with 1.5 <= v~ < 3 at separations >= 2000 AU, q = 1, nothing below 1.5: the smallest population
  that reproduces his tail, with his tail's own shape. S3 (information): flat p(v~) on [0, 3), q = 0.5.
- **Through the estimators.** Ours: the union, in domain as `ebm1.write_row` (2-30 kAU, mass window), with v~ < 3
  (his Tier 1's own cut, the cut the D1 pairs carry), through the same child fit as DLC1 and EBM1. His:
  `ebm1.his_stat` on the union.

## 3. Cells

Graded scan: truth N, shape S1, A = 0, 0.5, 1, 1.5, 2, three seeds (15 fits). **The graded cell is A = 1.**
Information: S2 at A = 1 and S3 at A = 1 (seeds 3101, 3102); planted boosts B_can and B_alt as bound base with S1 at
A = 0 and A = 1 (seed 3101). MUTATE: three fits. About 26 fits, one thread, niced.

## 4. Statistics, per footing

- Ours. D_o = mean over the three seeds of [gamma-hat(A = 1) - gamma-hat(A = 0)], error s_Do = sd of the three
  paired differences / sqrt(3), floored at 0.0025 (the fit grid step). **T_o = 1 + D_o** is the reading a Newtonian
  sky with the tail gives; the absolute mean G_1 is printed beside it. Mean kappa at A = 1 is printed.
- His. D_h = mean over seeds of [C_wide(A = 1) - C_wide(A = 0)] / S, with S EBM1's frozen slope (0.5969 canonical,
  0.6126 alt); error s_Dh = sd of the paired values / sqrt(3), floored at 0.003. **T_h = 1 + D_h.**
- Targets (numbers already on the record): R_o = 1.1700, sigma 0.0500 (canonical); 1.1625, 0.0525 (alt).
  R_h = 1.0188, 0.0334; 1.0183, 0.0325.

## 5. Words, per footing, read at A = 1, shape S1

**OURS:** TAIL REPRODUCES OUR READING if T_o >= R_o - sigma_Ro (1.1200 canonical, 1.1100 alt). TAIL DOES NOT MOVE
OURS if D_o <= max(2 s_Do, 0.02). Otherwise TAIL CARRIES PART OF OUR READING, with the share D_o / (R_o - 1) printed.

**HIS:** HIS STATISTIC STAYS PUT if abs(D_h) <= max(2 s_Dh, 0.02); otherwise HIS MOVES UP or HIS MOVES DOWN.

**Primary:**
- **A RISING TAIL ACCOUNTS FOR THE DISAGREEMENT** if OURS reads TAIL REPRODUCES OUR READING and
  T_h <= R_h + 2 sigma_Rh (1.0856 canonical, 1.0833 alt).
- **A RISING TAIL DOES NOT ACCOUNT FOR IT** if OURS reads TAIL DOES NOT MOVE OURS.
- **A RISING TAIL ACCOUNTS FOR PART OF IT** otherwise, with the gap share (D_o - D_h) / (R_o - R_h) printed.

Flags beside the word, which do not change it: KAPPA OUTSIDE THE FROZEN WINDOW if the mean kappa at A = 1 leaves
(0.95, 1.05); S1 SHAPE NOT HIS if K3 fails.

All comparisons are made on integer twins (values x 1e5).

## 6. Controls

- **K0 (construction).** At A = 1, S1, every seed: the mock's tail fraction is within 0.002 of his published value in
  each of the ten bins. If it fails the run is a bug and no word is read.
- **K1 (ours at A = 0).** The mean of the three seeds is within max(3 s, 0.03) of 1.0000 on both fits, s =
  max(sd over seeds, mean sigma_fit) / sqrt(3). If it fails, every OURS and primary word reads NOT EVALUABLE (K1);
  the numbers are still printed. (EBM1's K1 was a 2-sigma test on one seed and failed on seed noise; this is the
  repaired form.)
- **K2 (his at A = 0).** The mean over seeds of C(bin) is within 0.02 of 1 in each of the seven bins above 850 AU.
  If it fails, every HIS and primary word reads NOT EVALUABLE (K2).
- **K3 (is S1's shape his?).** His real Tier 1 pairs at separations >= 2000 AU with 1.5 <= v~ < 3, counted in
  [1.5, 2), [2, 2.5), [2.5, 3), against S1's 0.2593, 0.3333, 0.4074; chi2 on 2 degrees of freedom. Fails at
  p < 0.01, which sets the flag S1 SHAPE NOT HIS; row I2 (his own shape) is then the one to read beside the word.
- **MUTATE.** U members take the v~ of another bound pair from the same bin (more bound-like pairs, no tail), same
  counts as A = 1. It must read TAIL DOES NOT MOVE OURS and HIS STATISTIC STAYS PUT; if it does not, the words are
  not shown to be the tail's doing, and the result says so.
- **Lean.** The word inequalities on integer twins, exit 0; a planted-false twin, exit 1.

## 7. Information rows (no word)

- I1: the tail fraction per separation bin on DLC1's D1 rows (the in-domain pairs our estimator read), beside his
  Tier 1 values, and the amplitude A_D1 that would match D1's pooled 5-30 kAU tail.
- I2, I3: T_o, T_h and kappa for shapes S2 and S3 at A = 1.
- I4: on the planted boosts, gamma-hat and C_wide at A = 0 and A = 1 (does the same tail on a boosted sky overshoot?).
- I5: his per-bin C in the four widest bins at A = 1 against his real 1.0019, 1.0044, 1.0093, 1.0882 (his errors).
- I6: T_o, T_h, kappa at A = 0.5, 1.5, 2, and the amplitude A* at which T_o reaches R_o by linear interpolation
  (BEYOND THE SCAN if it is not reached by A = 2).

## 8. What EBM2 does not do

- It does not say what the tail is: chance alignments, unbound or dissolving pairs, flybys, triples, or something
  real. It only asks what a tail of the published size does to each statistic if it is not orbital motion.
- A Newtonian mock that reproduces a reading does not show the sky is Newtonian; a mock that fails to does not show
  a boost. Both readings are given at equal strength in the result.
- It does not touch the registered 7,416 pairs or their fit, registers no screen on them, and tests only his
  published binned statistic, not his alpha_grav.
- One population model per shape; S1's shape below v~ 1.5 is an assumption no observable here can check.

## 9. By-hand guesses, written before any number

- T_o - 1 between +0.03 and +0.08 at A = 1 under S1 (a share of about 0.2 to 0.5): TAIL CARRIES PART. Reasoning: the
  extra share in the widest bins over the anchor bins is about 3 %, nearly all above the median, which lifts the
  median v~ by about 2.4 % and gamma there by about 5 %.
- D_h between +0.005 and +0.02: HIS STATISTIC STAYS PUT. kappa moves by less than 0.01.
- A* between 2 and 4: at the scan's edge or beyond it.
- I have no guess for K3.
