# K3B1 CRITERIA: does KO2's instrument recover planted signals correctly? (rule-6 check 3: row 12, KiDS stacks by type)

Frozen 2026-11-30, committed alone before any script or number of this lane exists. Never edited; any change is a new dated
section in AMENDMENTS.md, marked "before any graded number" or POST HOC. TEST lane. Adopts nothing, relabels nothing outside
the row-12 early-type reading defined in section 7. Rule 6 stays ADOPTED whatever this finds. Footings canonical
(a0 = 9.3603e-11 m/s^2) and alt (1.1312e-10), graded separately, never pooled. Cold dark energy is a gravitating field
component, never a particle. Nothing here says the data favour the framework or the standard model.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.

## 1. The question

Row 12 (KiDS lensing stacks by galaxy type; lane KO2, `closure_2026_11_09/KO2_kids_own_field_by_type/`) carries RGK1's
reading for early types: LAYOUT MISSES (data above), d = (R_data - R_A) / s_tot = +4.92 (primary design, both footings) and
+3.73 / +3.72 under KO2's B1 bracket (RKB1). Its instrument, KO2's estimator (`ko2.py`), failed its own known answer KA-3b
(frozen label NO VERDICT). The record's handoff: row 12 needs KO2's instrument to pass its own known answer, or a second
build, before the early types' miss can be a word.

KA-3b as frozen (KO2 FROZEN_CRITERIA, "KA-3 (b)") planted the model at chosen amplitudes, added the measured cross-shear sums
WX as noise, and asked every one of 15 recovered amplitudes to sit within 3 jackknife sigma of the planted value. The fit is
linear and the plant is built from the fit's own columns, so the recovered amplitudes are exactly planted + (the WX fit): the
test was 15 null amplitudes from one noise realisation at 3 sigma each, a multiple-comparison test, and it cannot test the
columns themselves (AMENDMENT_A4, D1: the 3.11 is the giant class's ext amplitude).

K3B1 replaces it with two routes, both graded:

- **Route (i), calibration.** Many independent noise realisations built from the measured cross-shear (sign flips), graded
  by bias, pull width and a familywise rate fixed below, for the primary design and the B1 bracket.
- **Route (ii), second build.** An independently coded estimator: own columns by a different derivation and quadrature, the
  weighted least squares by a different solver (QR on whitened rows, combined per patch), the jackknife and ratio recoded;
  compared to `ko2.py`'s committed readings within a frozen tolerance, primary and B1, both types, both footings. Plus
  (ii-b) an independent build of the neighbour columns themselves (independent pair search and an independent off-centre
  kernel by direct quadrature about the lens) for a random lens subsample, compared to the cached columns.

## 2. What has been seen before freezing (disclosure)

- KO2 in full as text: FROZEN_CRITERIA.md, AMENDMENT_A1-A4, RESULT.md, and ko2.py (read). Every number in KO2's RESULT,
  including KA-3b's max pull 3.11 in all four plants, D1 (giant ext; 2 of 15 above 2 sigma, 1 above 3), the data readings
  (primary early 0.487 +- 0.071 s_tot, s_jk 0.0500; B1 early 0.565, s_jk 0.0574), and the plants' R values with WX noise.
- RGK1 RESULT (row 12 table, every d) and RKB1 RESULT (row 12 B1 / B2 table, every d), and the keys and values of
  `rkb1_ko2B_A_c.json` (layout-A noiseless R and per-class R; the WX-noise plants).
- No number of this lane. No noise realisation, second-build value or subsample column has been computed.

**Consequence.** The single measured-WX realisation's pulls are known (max 3.11). The familywise threshold below is set from
the pulls' expected distribution, not from 3.11; the graded calibration tests use only new realisations (seeds below). C4
uses 3.11 against the new distribution and is labelled as known in advance.

## 3. Inputs and the reused instrument

- Staged, git-ignored inputs as KO2 (`real_research/data/lensing_rar/`): `lr_lenses.npz`, `cfg110_perlens.npz` (WG, WW,
  edges), `cfg116_perlens.npz` (WX), `cfg96_stack.npz` (patch), the KiDS bright sample and its LePhare file (route ii-b only).
- KO2's neighbour columns as cached by RKB1 (outside the repo, read-only): window 230 Mpc (`ko2_X230_<f>.f32`, float32) and
  115 Mpc (`ko2_X115_<f>.f64`). No neighbour pass is re-run for routes (i) and (ii); route (ii-b) builds its own.
- KO2's own columns, class rule, design, solve, jackknife and ratio are copied from `ko2.py` (route i). Route (ii) re-codes
  them from the definitions in KO2's FROZEN_CRITERIA, without copying ko2.py's functions.
- Layout A's predictions are RGK1's / RKB1's, read from `rkb1_ko2B_A_c.json` (KA-W0 there equals RGK1's record to 0.0):
  primary `foot/<f>/primary/noiseless` (type R and per-class R) and `foot/<f>/B1 window 115/noiseless` (type R). Not
  re-derived. Data readings R_data and s_jk from KO2's `ko2.json` (primary and "B1 window 115").

## 4. Route (i): calibration with independent noise realisations

Per footing f and design D in {primary (230 Mpc columns), B1 (115 Mpc columns)}; 15 amplitudes (5 classes x centre /
inner / ext); jackknife over KO2's 50 patches; ratio R_ext(t) with KO2's class weights.

**Noise generators** (noise replaces the data vector; 4 G WX_ib per lens i and bin b, cells with WW > 0):

- **G1 (gated):** per-lens sign flips: n_ib = s_i WX_ib, s_i = +-1, all 13 bins of a lens flipped together. K = 500
  realisations, seeds 310000 + k (numpy default_rng, one generator per realisation, lenses in KO2's order).
- **G2 (gated):** per-(lens, bin) sign flips: n_ib = s_ib WX_ib. K = 500, seeds 320000 + k.
- **G3 (reported):** per-patch sign flips (all lenses of a patch together; keeps the correlation between lenses inside a
  patch). K = 500, seeds 330000 + k.
- **GR (reported):** per-lens sign flips of the tangential residual of the data fit in design D, r_ib = 4 G WG_ib -
  WW_ib (x_ib . T a_data). K = 500, seeds 340000 + k.

**Plants** (the recovered vector is plant + noise fit; section 6 KA-K3 checks that identity):

- **PL1** every amplitude 1 (the law), R = 1.
- **PL2** layout-A level: centre and inner 1; ext of each lens class = layout A's noiseless per-class R of that class
  (primary; for B1, which has no per-class record, the type's R for both classes); giant ext = the early type's R. The
  plant's weighted R per type is then R_A of that type (to the class weights; printed).
- **PL3** KO2's late truncated plant (late ext 0, all else 1).

**Pulls.** Amplitude k: z_k = (a_k - A_k) / s_jk,k. Ratio: z_R(t) = (R_rec(t) - R_pl(t)) / s_jk(R(t)), s_jk from the
per-realisation jackknife of the ratio, as KO2.

**Gates (each per footing, per design, per gated generator G1 and G2):**

- **C1 bias.** Each of the 15 amplitudes: |mean z_k| <= 0.15 over the K realisations. Each type's R_ext under each plant:
  |mean(R_rec - R_pl)| <= 0.20 x median s_jk(R) over the realisations.
- **C2 calibration.** Standard deviation of z over the K realisations in [0.80, 1.20] for each of the 15 amplitudes and for
  R_ext of each type under each plant.
- **C3 familywise rate.** The fraction of realisations in which max_k |z_k| over the 15 amplitudes exceeds 3 is at most
  **0.12**. (Expected for 15 independent unit normals: 1 - 0.9973^15 = 0.040; with 49 jackknife degrees of freedom about
  0.06; correlated amplitudes lower it. 0.12 is twice the larger value.)
- **C4 (known in advance; G1, primary only).** KO2's measured-WX realisation (KA-3b's max |z| = 3.1067, reproduced in
  KA-K2) lies at or below the 99th percentile of G1's max_k |z_k| distribution. If it lies above, the measured cross-shear
  is itself anomalous against symmetric noise (a systematic in WX), which is a different finding from a broken instrument.

## 5. Route (ii): the second build

**(ii-a) Independent estimator.** Re-coded from KO2's FROZEN_CRITERIA definitions:

- The law's mean-density function Q(g) coded afresh and checked against direct numerical integration of nu (KA-K4a).
- Own band columns by the enclosed-mass form: with m(R) = R^2 Q(G Mgal / R^2) (4 G / pi times the projected mass inside R),
  band [R_in, R_out): 4 G DeltaSigma_B(R) = (m(clip(R, R_in, R_out)) - m(R_in)) / R^2 - [R_in <= R < R_out] S(g), S = Q - D;
  centre point m(R_13) / R^2 outside R_13. Cell average over [R_lo, R_hi] (cap 3 Mpc) by 64-node Gauss-Legendre in ln R,
  area-weighted (KO2 uses 24 nodes in R^2).
- Neighbour columns read from the same cache (float32 230 Mpc, float64 115 Mpc); the design mapped by explicit class and band
  names; class thresholds recomputed from the stated tie rule.
- Weighted least squares by Householder QR of the whitened rows sqrt(WW_ib) x_ib T (target 4 G WG_ib / WW_ib), one QR per
  patch, the full and the 50 delete-one solutions by QR of the stacked per-patch R factors (no normal matrix is formed).
- Class weights W_tm from the independent law cells; R_ext and its jackknife recoded.

**Tolerance (frozen):** for primary and B1, each footing: every one of the 15 amplitudes |Delta a| <= 1e-4 max(1, |a|);
R_ext of each type |Delta R| <= 1e-4; s_jk(R) of each type |Delta s| <= 1e-4; against `ko2.json`'s fits ("primary",
"B1 window 115": a, R, s_jk). Reported: s of each amplitude.

**(ii-b) Independent neighbour columns on a subsample.** 40 lenses (20 late, 20 early; `default_rng(7301)`, drawn without
replacement within type). Independent code: the pool rebuilt from the catalogue by KO2's stated cuts; comoving distances by
adaptive quadrature of 1/E(z); separations by the haversine formula; pairs by brute force over the whole pool (no tree);
KO2's stated window (230 and 115 Mpc), reach R_h + 2 Mpc, 5 kpc guard, self and borrowed-position exclusion; the five
shuffles by KO2's stated permutation definition (default_rng(52 + s).permutation over lens order). Kernel: the band's projected
mass inside a circle about the lens, integrated in lens-centred polar coordinates with the band edges solved exactly in the
azimuth and the radial integral split at every edge crossing (|delta - x| and delta + x for each band edge) with a
cosine-mapped Gauss-Legendre rule; the cell value from the mass function by integration by parts; the centre point in
closed form. Compared with the cached columns of those 40 lenses, every (bin, class, band) entry, both windows, both footings:
**|X_indep - X_cache| <= 0.01 S + 0.003 max_b S**, with S the sum of the absolute pair kernels (real pairs plus the mean of
the five shuffles' absolute sums) of that entry from the independent build and max_b its largest value over the 13 bins of
that (lens, class, band) (KO2's kernel line, KA-2b, carried to sums). Reported: the largest deviation in units of S.

## 6. Known answers (all must pass, else the instrument label is NO VERDICT)

- **KA-K1** the copied route-(i) build reproduces `ko2.json`'s data fits (primary and B1: a, s, R, s_jk of both types) to
  1e-9 relative, both footings.
- **KA-K2** KO2's KA-3b re-run (PL1 and PL3, measured WX): max pull 3.1067 reproduced to 1e-4 absolute in all four plants.
- **KA-K3** linearity: for three G1 seeds and each plant, the explicit plant-and-recover fit (model vector built from the
  columns) equals plant + the noise-only fit to 1e-10 of s, amplitudes and jackknife samples.
- **KA-K4** (a) Q(g) coded in route (ii) against numerical integration of nu at 50 values of g per footing, 1e-10
  relative; (b) the independent own bands at amplitude 1 sum to the independent law cells to 1e-10 relative; (c) the
  independent law cells equal KO2's own-column sum to 1e-7 relative in every cell with WW > 0; (d) the independent class
  thresholds equal ko2.json's (10.49265, 10.73435) to 1e-9.
- **KA-K5** route (ii-b) kernel: (a) at delta = 1e-4 (units l) each band's cell value equals the concentric closed form to
  1e-4 relative; (b) the mass inside a circle of radius 50 l about a neighbour at delta = 0.3 l equals the band's total
  mass from Q to 1e-6 relative; (c) the centre-point cell value against a direct numerical integration, 1e-8.
- **KA-K6** route (ii-b) the 40 lenses' pool rows found by position with equal log M* and type (as KO2 KA-0a).

## 7. Labels

**Instrument verdict, per footing:**

| condition, in order | label |
|---|---|
| a known answer fails | **NO VERDICT** |
| C1 or C2 fails for R_ext(early) or for an early-class amplitude (any gated generator, plant, design), or (ii-a) fails for an early-type quantity or any amplitude, or (ii-b) fails | **INSTRUMENT FAILS** |
| everything passes | **INSTRUMENT PASSES** |
| anything else fails (C1 / C2 on late or giant quantities only, C3, C4) | **INSTRUMENT MIXED** |

**Row 12 early-type reading, per footing** (the same rule is applied to late types and reported):

- Calibration factors from the gated generators under PL2, design D: kappa_D = max(1, sd z_R(early) under G1, under G2);
  b_D = max(0, mean(R_rec - R_pl)(early) under G1, under G2) (only an upward bias can explain data above the prediction).
- d_cal,D = (R_data,D - R_A,D - b_D) / sqrt((kappa_D s_jk,D)^2 + 0.05^2), for D = primary and B1.
- **INSTRUMENT PASSES:** word on d_cal,primary by RGK1's rule (> 2 LAYOUT MISSES (data above); < -2 MISSES (data below);
  else LAYOUT CONSISTENT), suffixed **INSTRUMENT CHECKED (K3B1)**. If B1's word differs, add **FRAGILE (B1)**. Against the
  record (RGK1: MISSES (data above)): READING UNCHANGED or READING CHANGED.
- **INSTRUMENT MIXED:** the same computation is printed with the suffix **PROVISIONAL (instrument mixed)**; it is not a word,
  and row 12 early keeps RGK1's reading with the instrument still unchecked.
- **INSTRUMENT FAILS:** row 12 early reads **NO VERDICT (instrument fails K3B1)**; RGK1's miss cannot be a word.
- **NO VERDICT** (known answer): nothing changes; the reason is printed.

KO2's own frozen label (NO VERDICT, KA-3b) is a label of KO2's lane and is not changed by K3B1. K3B1 is a separate known answer
for the instrument; it does not rewrite KA-3b.

## 8. Wrong twins (each must fail; separate outputs `_MUTATE`)

- **TW1 (C2 must fail):** the jackknife without the (N - 1) factor, s = sqrt(sum (x - xbar)^2 / N); pulls about 7 times too
  wide. Run on G1, primary, canonical.
- **TW2 (C1 must fail):** noise = the data WG plus G1's flipped WX (signal left in the "noise"). G1 seeds, primary,
  canonical.
- **TW3 ((ii-a) must fail):** the second build with the neighbours' far band left out of every ext column. Primary,
  canonical.
- **TW4 ((ii-b) must fail):** the subsample columns with the separation in comoving rather than physical units (theta chi
  in place of theta chi / (1 + z)). Both windows, canonical.

## 9. Priors (mine, before any number)

- Route (i): C1 and C2 pass for early quantities, 85 %; C3 passes, 80 %; C4 passes, 85 % (3.11 is a high but ordinary max
  of 15).
- Route (ii-a): passes, 85 % (the risk is a convention I re-derive differently, e.g. the 3 Mpc cap or the class rule).
- Route (ii-b): passes, 70 % (pair-selection conventions).
- Instrument PASSES on both footings, 60 %; MIXED 25 %; FAILS 10 %; NO VERDICT 5 %.
- Row 12 early word: kappa near 1, bias near 0, so d_cal near +4.9 (primary) and +3.7 (B1): LAYOUT MISSES (data above),
  INSTRUMENT CHECKED, 55 %.

## 10. Lean and outputs

`K3B1.lean` (compiled in `fable_independent_2026/lean_2026` with `lake env lean`; the lakefile is not touched) certifies: the
word rule on d_cal; s_tot >= 0.05; that kappa >= 1 and b >= 0 can only lower d_cal (monotonicity); the familywise expectation
1 - 0.9973^15 < 0.12; and each graded d_cal as a rational inequality from the printed numbers. `K3B1_MUTATE.lean` states the
wrong words and must fail. Logs `compile.txt`, `compile_MUTATE.txt`. Outputs `k3b1_*.json` / `.out`; twins `_MUTATE`.
RESULT.md: frozen words first, post hoc apart, limits, compute.

## 11. Limits known before running

L1 sign-flipped WX keeps each lens's shape-noise level but not the correlation between lenses that share sources (G1, G2)
nor the tangential cosmic-variance term; G3 keeps correlation inside a patch; GR uses the tangential residual. L2 route (ii-a)
reads the same cached neighbour columns as KO2; only route (ii-b) checks them, on 40 lenses. L3 PL2 stands in for layout A
inside KO2's design; layout A's own planted sums are RGK1's and are not rebuilt. L4 K3B1 checks the instrument, not KO2's
design choices: AMENDMENT_A4's point that the tied design may not measure late types' own field (M3 did not bite) is outside
this lane. L5 the 0.05 systematic in s_tot is kept as frozen by KO2.

## 12. Compute

Routes (i) and (ii-a): one or two threads, under 2 GB, minutes per footing. Route (ii-b): one thread, under 1 GB, tens of
minutes. At most two heavy processes at once.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
