# CSC1 frozen criteria: G13a's justified corners, applied jointly through ZN4's grader (2026-12-08)

Committed ALONE, before any code of this lane and before any combined number. Carl's words of 2026-12-08: "keep going
ultrathink", "i want all gates passed"; Carl's decision 2026-12-08c asks for a final word on every gate. This lane gives
G13a a robustness word. It changes no gate word and adopts nothing. Any word change is Carl's dated decision.
kappa = 1/2 and 5.41 FITTED. Footings (canonical a0 9.3603e-11, alt 1.1312e-10) are read side by side, never pooled.
Cold dark energy is a gravitating field component, never a particle.

## 0. Question and method

Does G13a's miss survive when the justified corrections are COMBINED at their justified edges and pushed jointly through
ZN4's own grader? RTG13 (`closure_2026_12_03/RTG13_red_team_cluster_shear/RESULT.md`) moved each carrier by its stated
size and combined them IN QUADRATURE: generous SHIFT +2.69 / +2.65 in the headline cell (f* 0.034, h 0.672) and
+2.18 / +2.15 in the easiest cell (f* 0.0615, h 0.686). Quadrature is the single cheapest direction; it is not the
corner. This lane takes P4R1's method (`closure_2026_12_08/P4R1_pal4_robustness/RESULT.md`, the justified corner made
Pal 4's rejection NOT ROBUST): every carrier at its justified edge at once, applied as the physical change it stands for,
plus the measured one-sided shifts that RAISE the miss at their measured values. The corner's distance from the central
values is printed so Carl can judge how far it sits.

**Not blind.** Known before this file: ZN4 (+4.408 / +4.074 / +4.130 / +3.809), RTG13 (all of it), M3A1 (each class I
effect's Z, its net +3.99 to +3.55, its Z_tot), DR6, GS4, LFX1's G13a (LCDM -1.09 / -1.30, HSE variant -5.08), OTA1.
**By-hand expectation, on record:** summing RTG13's generous sizes linearly (about 4.5 in Z in the headline cell) and
adding C1a (+0.23) and C4c (+0.79) gives about +0.9 to +1.3: generous corner REACHES THE LINE; strict corner about +3.8:
it does not. LCDM at the same corner is pushed far below -2 (data down, model up).

## 1. The statistic and the line (unchanged from ZN4)

G-OUT-M3: the OUTER band (1.42-2.06, 2.06-3 Mpc physical) of the heaviest catalogue-MGAS500 tercile (109 eRASS1
clusters), KiDS-1000 shear. Z = (A - pred) / s; s is X7's calibrated sigma, scaled with A as ZN1's `cells()` scales it.
Line (ZN1 / ZN3 / ZN4, one-sided as RTG13 D1 read it): the miss reaches the line at a graded f* (0.034 or 0.0615) when
Z <= 2 in BOTH h cells (0.672, 0.686).

## 2. Carriers: edge, source, sign, overlap

Sizes are RTG13's (its table, section 3), each applied as the change it represents, not as a Z shift. "Lowering" = the
direction that lowers Z. k = the carrier's position in units of its stated size (1 = at its edge).

| # | carrier | central | edge taken (lowering) | justified by | set | enters as |
|---|---|---|---|---|---|---|
| 1 | X-ray gas-mass calibration | GS4 +0.005 dex | +0.022 dex (+1 sigma) | GS4 `README.md`: median d +0.005 +- 0.017 (45 clusters) | S | grader: per-cluster gas factor 10^0.017 on top of ZN4's +0.005 |
| 2 | gas slope beyond R500 | OG1 central | pred + RTG13's A-size (0.007 headline) | M3A1 `README.md:28` slope 0.007 (OG1 range) | S | pred + size (exists only as an A amplitude) |
| 3 | zoom seed | ZN4 median | pred + RTG13's A-size (0.009) | ZN4 bootstrap 16-84 via M3A1 | S | pred + size (A amplitude) |
| 4 | shear calibration m | as applied | A x 0.98 | M3A1 2 % ceiling; KiDS-1000 per-bin sigma_m 0.010-0.017 (vdB+22, via RTG13 [WF]) | S | data: A x (1 - 0.02) |
| 5 | n(z), SOM dz | C4c SOM n(z) (row R2) | SOM dz +1 sigma per tomographic bin | M3A1 `m3a1.out:57` F(z_l) "n(z) up 1 sigma" | S | data: per-cluster n x F_up(z_l) in place of F(z_l) |
| 6 | PSF leakage | per-patch leakP | per-tile leakT | M3A1 C4e, X7's stored per-tile stack | S | data: per-cluster D - leakT in place of D - leakP |
| 7 | cross-shear, R-R excess | 0 | 0 | M3A1 `m3a1.out:6` | S | inside s already |
| 8 | miscentring | offsets x 1 | offsets x 0 (MC0) | M3A1 bracket x 0 / x 2 | G | grader: off_deg x 0 |
| 9 | boost / member dilution | B0 per bin (all 326) | B = 2 B0 - 1 (the B = 1 bracket mirrored) | RTG13 row 9: applied B about 0.95 taken +- (1 - B0) | G | data: per-bin weight B |
| 10 | two-halo term | none in pred | pred x 1.11 | DR6 `README.md:22`: 3-11 %, upper end | G | pred x 1.11 (exists only as an amplitude) |
| 11 | triaxiality / projection / hydro WL bias | none | pred x 1.0605 | Kleinebreil+24 Tab. 4 delta_b1,2 + 2 % floor (RTG13 row 11, [WF] provisional) | G | VARIANT ONLY, see overlap rule O2 |
| 12 | random subtraction | F1's 5-6 randoms | M3A1's 6,499 extended randoms | M3A1 C4d | G | data: Draw - Rt in place of D |

**Measured one-sided shifts that RAISE the miss, applied at their measured values in every corner (k = 0, central
corrections, not stretches):**
- **R1, Eddington bias on catalogue MGAS500** (M3A1 C1a, +0.23 in Z alone): M3A1's per-cluster Tweedie factors
  `m3a1_factor_C1a_M3.json` (M3 only), multiplied into the gas factor of row 1.
- **R2, SOM-bin n(z) in Sigma_crit** (M3A1 C4c, "data up 11 %", +0.79 in Z alone): per-cluster n x F(z_l). F1 calls it a
  bound; it enters as measured, as Carl's brief requires. The corner without R2 is printed beside, information only.

F(z_l) is taken from M3A1's printed table (`m3a1.out:57`, three decimals; the KiDS column cache it was computed from is
not read here). F is independent of h (both lensing kernels scale as 1/h), so one table serves both h cells.

**Overlap rules (double counting forbidden):**
- **O1, leakage (6) with random subtraction (12):** both are substitutions of terms the pipeline already subtracts; they
  are applied together, per cluster, in one reduction (D_corner = Draw - Rt - leakT). The per-cluster correlation (about
  +0.2, M3A1) is then carried by the data, not added twice. Reported beside: the corner with only the larger of the two.
- **O2, two-halo (10) with triaxiality / projection (11):** the hydro-simulation WL-bias scatter includes projected
  correlated matter, so the two overlap by an unknown amount. The primary corner takes only the larger, row 10 (0.11 of
  pred against 0.0605). The corner with both is printed as a double-counting upper bound, no word.
- **O3, gas (1) with pointed gas in M3's window (C2a, +0.016 +- 0.007):** the same carrier; C2a's window is cut on
  eRASS1 gas, so it also embeds the selection R1 models. Primary: row 1 with R1. Variant (no word): C2a at +1 sigma
  (`m3a1_factor_C2a_plus.json`) in place of row 1 AND R1.
- **O4, boost:** M3's own B (M3A1 C4a2) is the same carrier as row 9 and is not added.
- **O5, f* and h:** graded as cells, never as a sigma.

**Named and left out (no stated size, or unmeasured):** magnification (percent level, no number); intrinsic gas-fraction
scatter at fixed gas (would add to R1, raising); PSF size leakage and the reduced-shear forward model (untested).

## 3. The corners

- **STRICT corner:** rows 1-7 at their edges, R1 and R2, overlap rules applied.
- **GENEROUS corner (the word is read here):** STRICT plus rows 8, 9, 10, 12.
- Order of application: data side first (rows 4, 5, 6, 9, 12, R2) per cluster and bin in M3A1's estimator, then A over
  M3's OUTER bins against the job's own template sums; pred side from one grader job (rows 1, 8, R1), then x 1.11
  (row 10), then + rows 2 and 3.
- **s:** additive data changes (6, 12) keep the grader's absolute s; multiplicative ones (4, 5, 9, R2) keep its
  fractional s (M3A1 limit 4): s_corner = s_job x A_mult / A_job, A_mult = A with only the multiplicative changes.
- Each footing reads its own grader job and its own template (A and pred differ by footing); rows 2 and 3 keep RTG13's
  canonical A-sizes on alt (as RTG13 did).

## 4. Joint size of the corner

With each carrier's stated size as 1 sigma (RTG13's convention), the corner sits at k_i = 1 for every carrier taken and
k = 0 for R1, R2. Printed per corner:
- **D_M**, the Mahalanobis distance from the central values (independent carriers; no covariance is stated):
  sqrt(sum k_i^2). STRICT sqrt(6), GENEROUS sqrt(10).
- **p_M = Phi(-D_M)**, the equivalent one-sided Gaussian probability (primary number for Carl).
- Context, no word: the chi-square tail P(chi2_n >= D_M^2); D_M counting C4d and C4e as central (they are M3A1 class I
  replacements, not stretches); the linearised projection n_proj = sum_i |dZ_i| / sqrt(sum_i dZ_i^2) from one-at-a-time
  moves and Phi(-n_proj); and D_min = (Z_R - 2) / sqrt(sum_i dZ_i^2), the smallest Mahalanobis distance at which the line
  is reached in the linear approximation (Z_R = Z with R1, R2 only), with Phi(-D_min).

## 5. Words per footing

- **NOT EVALUABLE** if any control in section 7 fails.
- **REACHES THE LINE** if the GENEROUS corner has Z <= 2 in both h cells at f* 0.034 or at f* 0.0615.
- **STANDS** otherwise.
The STRICT corner's reading is printed with the same rule, beside, without a word.

## 6. LCDM at the same corner (like for like)

LFX1's G13a chain (`lfx1_g13a.py`, LCDM's NFW halo from the measured gas via Lovisari+2015, c-D, r_t = 2 R200c,
(1 - b) = 1, injected as LFX1 injects it), driven through the same corner: the same data side; the same grader inputs
(rows 1, 8, R1); x 1.11 (row 10). Rows 2 and 3 are not applied to LCDM: its total mass inside r_t is the NFW, so the gas
slope does not move it, and it has no zooms. Line as LFX1: |Z| <= 2 in both h cells at a graded f*. Printed, no word of
this lane.

## 7. Controls (each must pass, or NOT EVALUABLE)

- **K0a:** this lane's BASE job reproduces ZN4's G-OUT-M3 +4.408 / +4.074 / +4.130 / +3.809 (canonical) to 1e-9, and the
  per-cluster dump sums reproduce the job's A and pred to 1e-6 on both footings.
- **K0b:** RTG13's quadrature numbers recomputed from `rtg13_carry.json`: SHIFT generous +2.69 / +2.65 (headline),
  +2.18 / +2.15 (easiest), to 0.005.
- **K0c:** the factor route (10^0.017 on every cluster) reproduces RTG13's GASP job (`cache_jobs/GASP_*.json`) to 1e-6 in
  Z, both f*, both footings.
- **K0d:** R1 alone through this lane's route reproduces M3A1's C1a_M3 Z +4.641 / +4.295 (f* 0.034) to 1e-3.
- **K0e:** data-side singles reproduce M3A1 (canonical): C4d, C4e, C4a1 (B = 1) to 1e-6 in Z; C4c from the printed F
  table to 0.02 in Z.
- **K0f:** LCDM BASE reproduces LFX1's -1.092 / -1.302 / -1.092 / -1.301 (canonical) to 1e-3.
- **Planted model at the line:** pred set so that Z = 2 exactly in every cell must read REACHES; pred set so that Z = 2.01
  must read STANDS.
- **MUTATE:** the generous corner with every carrier's sign reversed (gas -1 sigma, offsets x 2, B = 1, m x 1.02, n(z)
  dz -1 sigma, leakage 2 leakP - leakT, randoms mirrored 2 D - (Draw - Rt), pred x 0.89, rows 2 and 3 subtracted; R1, R2
  kept) must RAISE Z above BASE in every cell, and its REACHES check must fail (word STANDS).
- **Lean:** `CSC1.lean` re-derives each footing's word by `decide` from Z x 1000 (integers) per cell, exit 0;
  `CSC1_MUTATE.lean` with one word flipped must exit 1.

## 8. Running

ZN1's `zn1_grade.py` text (sha256 29bec3863a2476b3...), ZN4's `zn4_shapes.json` (3f979d4fe532998e...), M3A1's driver
hook pattern (`m3a1_grade.py` 946ab4b8127652c2..., dump extended to both footings), M3A1's factor files (C1a_M3
26c6e3e454ec1003..., C2a_plus 0198dd2040644e06...), `m3a1_randoms.npz` (43925a4a91c11fd2...), X7's per-cluster npz
(016dd7ccc967767c...), RTG13's `rtg13_carry.json` (625b410215382b1b...) and LFX1's `lfx1_g13a.py` (b834e98d8be4a9dd...,
its injection text extracted read-only) are read only, sha256 checked at start. One job at a time, one thread,
`nice -n 15`; TMPDIR and caches inside this folder only. Nothing outside this folder is written.

## 9. Outputs

`csc1.py` (driver and report), `csc1.out`, `csc1.json`, `cache_jobs/`, `CSC1.lean`, `CSC1_MUTATE.lean` and their
`_lean.out`, `RESULT.md` (word per footing first). Departures, if any, dated in `DEPARTURES.md`.
