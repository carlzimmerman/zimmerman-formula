# K3B1 RESULT: does KO2's instrument recover planted signals correctly? (rule-6 check 3, row 12)

Criteria 586f6f44e1 (CRITERIA.md sha256 1138f6acff...), committed alone before any script or number. Amendment A1
96210bdb50, POST HOC, committed alone before the diagnostics P1-P3 were computed. TEST lane. Not pushed.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.

## The frozen words

| | canonical | alt |
|---|---|---|
| **instrument label** | **NO VERDICT** (known answer KA-K5a failed) | **NO VERDICT** (the same) |
| row 12 early types | **nothing changes**: RGK1's reading (LAYOUT MISSES, data above) stands, instrument still unchecked | the same |
| failures beneath the label | KA-K5a (1.09e-4 vs 1e-4); C1 on B1 / G1 / early-high ext (+0.156 vs 0.15); (ii-b) 155 / 173 of 13,000 column entries outside KO2's line | the same |

- The label order in CRITERIA section 7 puts a failed known answer first, so the label is NO VERDICT. Without KA-K5a, the C1
  failure and the (ii-b) failure would each have given **INSTRUMENT FAILS**, and row 12 early would read NO VERDICT
  (instrument fails K3B1).
- Either way the frozen record does not turn the early-type miss into a word. KO2's own frozen label (NO VERDICT, KA-3b) is
  not touched.
- The frozen d_cal values were computed and are printed below, but under NO VERDICT they carry no word.

## What passed (frozen)

- **Known answers:** KA-K1 (copied build reproduces ko2.json, 3e-14), KA-K2 (KA-3b's 3.1068 reproduced, giant ext),
  KA-K3 (plant = plant + noise fit, 3e-14 of s), KA-K4a-d, KA-K5b, KA-K5c, KA-K6. **Failed:** only KA-K5a.
- **Route (i), 500 realisations per generator, primary and B1, both footings:**
  - C2: every pull sd is within [0.80, 1.20]. Amplitudes run 0.95-1.08. R_ext for every type and plant runs 0.97-1.04.
  - C3: P(max |z| > 3 over 15) is 0.052-0.062, under the 0.12 line.
  - C4: the measured WX's 3.1068 sits below G1's 99th percentile (3.506). 4.6 % of the sign-flip realisations reach it.
    KA-3b's failure was an ordinary maximum of 15.
  - C1 on R_ext: every |bias| is at most 0.012, far inside 0.2 s.
  - C1 on amplitudes: one failure, early-high ext under B1 / G1, mean pull +0.156.
- **Route (ii-a):** the independent second build (enclosed-mass own columns, 64-node ln R, per-patch QR) agrees with
  `ko2.json` to 4e-15. That covers R, s_jk and every amplitude, primary and B1, both types, both footings (tolerance 1e-4).
- **Twins all bite:** TW1 (pull sd 6.7-7.6), TW2 (mean z 15.7), TW3 (dR 0.094), TW4 (10,419 outside).
- **d_cal, computed but not a word** (R_A from RKB1's rkb1_ko2B_A_c.json; s = sqrt((kappa s_jk)^2 + 0.05^2)):

| footing | design | early: R_data, R_A, kappa, b, d_cal | late: d_cal |
|---|---|---|---|
| canonical | primary | 0.4867, 0.1388, 1.022, +0.0040 -> **+4.81** (uncalibrated +4.92) | +0.75 |
| canonical | B1 | 0.5653, 0.2810, 1.034, +0.0082 -> **+3.56** (+3.73) | +1.66 |
| alt | primary | 0.4867, 0.1387, 1.023, +0.0036 -> **+4.81** (+4.92) | +0.75 |
| alt | B1 | 0.5653, 0.2820, 1.035, +0.0074 -> **+3.55** (+3.72) | +1.66 |

Under layout-A-level plants (PL2), no realisation out of 500 reaches the early types' data value in the primary design.
In B1, at most 2 of 500 do under G1 and G2, and at most 4 under the reported G3 and GR.

## POST HOC (AMENDMENTS A1; reported, never graded)

- **KA-K5a was mis-specified.**
  - P1: the deviation does not move at 48 x 48 nodes (outer band 1.09e-4).
  - An undeclared scratch scan shows it scales exactly with delta: 1.1e-4, 1.1e-5 and 1.1e-6 at delta = 1e-4, 1e-5 and
    1e-6. The worst cell is the one whose edge coincides with the outer band's edge.
  - So this is the physical O(delta) offset of the off-centre kernel, not an error. A 1e-4 line at delta = 1e-4 cannot
    separate the two. KO2 used delta = 1e-3 with 0.5 %.
- **The C1 failure was sampling.**
  - By the exact sign symmetry, every amplitude's mean pull is zero in expectation.
  - P2: 2,000 fresh seeds give means within [-0.040, +0.029] on every amplitude, design and footing. Early-high ext comes out
    +0.006 (primary) and +0.008 (B1). Pull sd is 0.98-1.05.
  - The 0.15 line, applied to 60 amplitude means, was itself a multiple-comparison gate.
- **(ii-b) found a real, small defect in KO2's columns.**
  - The pair selection is identical. KO2's own table kernel, applied to the independent pairs, reproduces the cache to 4.5e-8.
  - The differences are KO2's bilinear interpolation of J(r, delta) when the neighbour sits near a band edge and the lens
    radius is small, which affects the inner bins.
  - A third adaptive-quadrature kernel agrees with the independent one (1.7e-4) and not with KO2's tables (up to 5.7e-2 of
    a pair's band maximum).
  - **P3 (400 further lenses, scaled by type, bootstrap):**
    - The exact kernel moves R_ext(early) by +0.0001 +- 0.0002 (primary) and -0.0001 +- 0.0002 (B1) on both footings.
    - It moves R_ext(late) by -0.0009 +- 0.0006 and -0.0010 +- 0.0005.
    - The largest amplitude shift is 0.0012.
    - The miss margins are 0.207 (primary) and 0.133 (B1).
- **Post hoc reading (A1's rule, no frozen word attached):** row 12 early types: **LAYOUT MISSES (data above), instrument
  checked post hoc**.
  - d_cal is +4.81 primary and +3.55 / +3.56 under B1, on both footings.
  - The statistics machinery is calibrated, the estimator is reproduced by a second build, and KO2's kernel error is about
    1000 times too small to move the word.
  - Lean: `p3_primary_inside`, `p3_B1_inside`, `p2_within`.

## Limits

- L1: sign-flipped WX keeps each lens's shape-noise level. G1 and G2 drop the correlation between lenses that share
  sources, and the tangential cosmic-variance term. G3 and GR, which partly restore them, read the same.
- L2: P3 moves only R_data. Layout A's planted sums were fitted with the same columns, so R_A would shift too. That shift is
  not rebuilt; it is bounded only by the same tiny column change.
- L3: PL2 stands in for layout A inside KO2's design.
- L4: AMENDMENT_A4's design question is untouched. M3 did not bite, and the tied design may not measure late types' own
  field. K3B1 checks the instrument, not that choice.
- L5: the 0.05 systematic in s_tot is KO2's.
- Route (ii-b) covers 40 + 400 lenses of 181,477.

## Lean

`K3B1.lean` compiles with exit 0 (`compile.txt`). It certifies:
- the word rule and s_tot >= 0.05;
- calibration monotonicity;
- 1 - 0.9973^15 < 0.12;
- the frozen gate outcomes;
- every d_cal as a conservatively rounded rational inequality;
- the post hoc P2 / P3 margins.

`K3B1_MUTATE.lean` (the wrong words) fails with 7 errors, exit 1 (`compile_MUTATE.txt`).

## Priors against outcome

- Instrument PASSES, 60 %: no. NO VERDICT, 5 %: yes, through a mis-specified known answer.
- C1 / C2 early pass, 85 %: C2 passed, but C1 failed on sampling.
- (ii-a) pass, 85 %: it passed.
- (ii-b) pass, 70 %: it failed, on KO2's kernel, at a size that does not matter for R.
- Early d_cal near +4.9 / +3.7: it came out +4.81 / +3.56.

## Compute

- Route (i): 52 s, peak about 1 GB footprint (2.5 GB RSS).
- Route (ii-a): 36 s.
- Route (ii-b): 61 s; twin 40 s.
- P2: 27 s.
- P3: 622 s, 1.7 GB.
- Never more than 2 processes at once.
- Logs are in `logs/`. They use RKB1's KO2 cache (outside the repo, read-only).

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
