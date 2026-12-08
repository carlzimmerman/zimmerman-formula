# EBM4 frozen criteria: EBM2's rising-tail test, graded with his own tail shape

Written 2026-12-08, before any EBM4 script, mock or number. Committed alone. Opened on Carl's words "test it with his
own tail shape". Information only: adopts nothing, changes no gate word (G2 stays FAILS, G15 stays CANNOT BE DECIDED).
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Mocks are not a measurement of gravity. No new fetch: the only
outside data are Devine's Zenodo 24903799 tables already on disk (sha256 pinned in `ebm1.py`).

**Not blind.** Already seen:
- EBM2's result (origin 0325d80bfc). Its graded shape S1 failed K3 (his real tail is not S1's shape). Its information
  row S2, his own shape at A = 1 on seeds 3101 and 3102, read T_o 1.02125 / 1.025 and T_h 1.0000.
- EBM3's result (origin f88eeea582).

EBM4 grades that S2 shape properly: three new seeds, a wider amplitude scan, its own controls, and two variants of
his shape.

## 1. Question

**Does a Newtonian sky, plus added pairs whose v~ follows his own real tail shape (matched bin by bin to his published
Tier 1 tail fraction), read what the real pairs read through our estimator and through his statistic?**

## 2. Construction (reused unchanged)

`closure_2026_12_08/EBM2_rising_tail_planted_mocks/ebm2.py` is imported unchanged after a sha256 check
(a9936c3541d0f9aeec38072ca956c154b5cc8411e99e3446dbc0fd11d23fc865). Through it, `ebm1.py` is imported unchanged too
(its own sha check).

Used as they are:
- `his_inputs` (his ten published tail fractions f_b and his Tier 1 pairs);
- `k3` (whose second return is his shape sample: his Tier 1 v~ with 1.5 <= v~ < 3 at s >= 2000 AU);
- `build_lists`, `union`, `stat_cell`, `paired`, `ours_word`, `his_word`, `primary`;
- EBM1's `make_mock`, `his_stat`, `write_row` (v~ < 3 for our estimator), `fit_one`, `read_fit`, the reference mock
  (seed 7) and S.

Bound base: Newtonian, no companions. Each bin b gets n_U = (A f_b N_b - t_b) / (q - A f_b) added pairs. These copy
separation, masses and distance from a bound pair in the same bin. Their sky speed is v~ times the copied pair's
circular speed.

## 3. Shapes

- **S2 (graded):** EBM2's S2, unchanged. v~ resampled from his shape sample; q = 1, so nothing is added below 1.5.
  This is the smallest population that gives his tail, with his tail's own shape.
- **S2b (information): per bin.** In each bin, v~ is resampled from his Tier 1 pairs in that same separation bin
  with 1.5 <= v~ < 3, again with q = 1. Bins whose published tail is 0 get nothing.
- **S2c (information): his shape continued below 1.5.** Above 1.5 the shape is S2. Below 1.5, p(v~) is proportional
  to v~, normalised so the density at 1.5 equals his shape sample's density in [1.5, 2). This gives a q below 1,
  computed by the script from the counts. The below-1.5 members are placed stratified in list order (as EBM2's
  departure D1 did), so the tail at A = 1 is exact.

## 4. Cells

- Graded scan: truth N, shape S2, A = 0, 1, 2, 3, 4, seeds 3401, 3402, 3403 (15 fits). **The graded cell is A = 1**,
  his tail as published. A above 1 is information (I4).
- Information:
  - S2b and S2c at A = 1, the same three seeds (6 fits);
  - planted boosts B_can and B_alt with S2 at A = 0 and 1, seed 3401 (4 fits).
- MUTATE: 3 fits.
- 28 fits in all, one thread, niced, run with no other heavy job.

## 5. Statistics and words (EBM2's section 4 and 5, unchanged in form)

Per footing:
- **D_o** = the paired mean over seeds of gamma-hat(A = 1) - gamma-hat(A = 0); error the sd / sqrt(3), floored at
  0.0025. **T_o = 1 + D_o.**
- **D_h** = the paired mean of [C_wide(A = 1) - C_wide(A = 0)] / S; error floored at 0.003. **T_h = 1 + D_h.**
- Targets:
  - R_o = 1.1700 +- 0.0500 (canonical), 1.1625 +- 0.0525 (alt): ours on DLC1's D1;
  - R_h = 1.0188 +- 0.0334, 1.0183 +- 0.0325: his statistic on his Tier 1, EBM1 row I1.

Words, at A = 1, shape S2, through EBM2's functions:
- **OURS:**
  - TAIL REPRODUCES OUR READING if T_o >= R_o - sigma_Ro;
  - TAIL DOES NOT MOVE OURS if D_o <= max(2 s_Do, 0.02);
  - otherwise TAIL CARRIES PART OF OUR READING.
- **HIS:** HIS STATISTIC STAYS PUT if |D_h| <= max(2 s_Dh, 0.02); otherwise HIS MOVES UP or HIS MOVES DOWN.
- **PRIMARY:**
  - A RISING TAIL ACCOUNTS FOR THE DISAGREEMENT if OURS reproduces and T_h <= R_h + 2 sigma_Rh;
  - A RISING TAIL DOES NOT ACCOUNT FOR IT if OURS does not move;
  - otherwise A RISING TAIL ACCOUNTS FOR PART OF IT, with the share of our excess D_o / (R_o - 1) and the share of
    the gap (D_o - D_h) / (R_o - R_h) printed.

Flag beside the word, which does not change it: KAPPA OUTSIDE THE FROZEN WINDOW, if the mean kappa at A = 1 leaves
(0.95, 1.05). The comparisons use integer twins (x 1e5).

## 6. Controls

- **K0 (construction).** At A = 1, S2, every seed: the mock's tail fraction is within 0.002 of his published value in
  each of the ten bins. If it fails, the run is a bug and no word is read.
- **K1 (ours at A = 0).** The three-seed mean is within max(3 s, 0.03) of 1.0000 on both fits, with
  s = max(sd over seeds, mean sigma_fit) / sqrt(3). If it fails, OURS and PRIMARY read NOT EVALUABLE (K1).
- **K2 (his at A = 0).** The seed mean of C(bin) is within 0.02 of 1 in each of the seven bins above 850 AU. If it
  fails, HIS and PRIMARY read NOT EVALUABLE (K2).
- **K4 (the import reproduces EBM2).** Rebuilding EBM2's cell N_S2_A10_s3101 through the imported functions gives
  EBM2's recorded C_wide and n_U exactly. If it fails, every word reads NOT EVALUABLE (K4).
- **MUTATE.** The added pairs take the v~ of another bound pair from the same bin, at S2's counts for A = 1. This
  gives more bound-like pairs and no tail. It must read TAIL DOES NOT MOVE OURS and HIS STATISTIC STAYS PUT;
  otherwise the result says the words are not shown to be the tail's doing.
- **Lean.** `EBM4.lean` re-derives the three words per footing on integer twins and must exit 0. `EBM4_MUTATE.lean`
  claims the next word code and must exit 1.

## 7. Information rows (no word)

- I1: S2b (per bin) and S2c (continued below 1.5): T_o, T_h and kappa at A = 1, with the paired errors.
- I2: planted boosts with S2: gamma-hat and C_wide at A = 0 and A = 1. Does his tail on a boosted sky still read
  like the real pairs through ours?
- I3: his per-bin C in the four widest bins at A = 1 (S2), against his real 1.0019, 1.0044, 1.0093, 1.0882 and their
  errors, with chi2.
- I4: T_o, T_h and kappa at A = 2, 3 and 4. A* is where T_o reaches R_o, by linear interpolation, or BEYOND THE SCAN.

## 8. What EBM4 does not do

- It does not say what the tail is. It asks only what a tail of his published size and his own shape does to each
  statistic if it is not orbital motion.
- S2 adds nothing below v~ 1.5. A real contaminant would add some there, and S2c is the one guess at that. No
  observable here pins it.
- It does not touch the registered 7,416 pairs or their fit, and it tests only his binned statistic, not his
  alpha_grav.
- A Newtonian mock that reproduces a reading does not show the sky is Newtonian. One that fails to does not show a
  boost.

## 9. By-hand guess, written before any EBM4 number

From EBM2's two-seed S2 row:
- T_o near 1.02-1.03 at A = 1: TAIL CARRIES PART, a share near 0.15.
- T_h near 1.000: HIS STATISTIC STAYS PUT.
- A* beyond 4.
- S2c a little above S2.
- S2b close to S2.
