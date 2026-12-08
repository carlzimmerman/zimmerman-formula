# SFR1 addendum A5 frozen criteria: advective gain of form B's bounded lobe mode (information only)

2026-12-08. Committed alone, before any A5 script or number. No new fetch: the record and A4's outputs only. No word
of form B changes. kappa = 1/2, 5.41, L* and ell FITTED. Footings never pooled.

**Not blind.** The author has A4's numbers (`sfr1_a4.out`, `sfr1_a4_ext.out`) and made rough by-hand gains before this
file (section 5).

## 1. Group velocity (derivation, sympy)

Start from H2N1's root Omega^2 = rho_tau (k^2/chi - K), with:
- chi = k.(H + G k k^T)^-1.k / k^2 ... written per unit |k|^2 as chi = k^2 m(k^) / K + mu^2 / K;
- m = k^.M^-1.k^ and H = K M.

In the lobe G = 0. Steps:
- Derive Omega^2(k, k^) exactly.
- Derive the group velocity d Omega / d k (radial and angular parts).
- Expand at large k: the leading term, and the next order in mu^2/k^2.
- Expectation: Omega depends only on direction at mu = 0, so v_g is O(Gamma / k), and the mu correction is
  O(Gamma mu^2 / k^3). A packet with k R >> 1 then moves much less than R in one growth time.

## 2. The khronon's frame in the lobe

This is stated from the record. The khronon's background is cosmic time (H2N1 B2, FRW). The static weak-field
solutions the record holds (B3-B5, GMA1, TWA1) take xi-dot = 0 for a body at rest in that frame. No khronon solution
co-moving with a galaxy is on record.

So v is the galaxy's speed relative to the cosmic frame. The record has no measured per-case frame speed, so the bands
of (3) are used as given.

## 3. Gain

Gain is exp(Gamma L / v), with Gamma from A4. L = 2 R_t is the longest chord across the lobe shell (an upper bound).
Cases, on both footings:

| case | A4 cell | v band (km/s) |
|---|---|---|
| cluster member | 1e11 galaxy, 1e14 host, 1 a0 (E1) | 500-1500 |
| satellite of a 1e12 host | dwarf, 0.1 a0 and 1 a0 (E1) | 100-400 |
| field galaxy in a 0.1 a0 large-scale field | 1e11, uniform field | 300-600 |
| slow dwarf | dwarf, 1e12 host, 0.1 a0 and 1 a0 (E1) | 50-100 |

For the field galaxy A4 found rho_tau > 0, but only by the dust bound outside R_3. A5 also prints the rho_d = 0 worst
case, with L = 2 x (2 r_e). The gain is printed at the slow end of each band, which gives the largest gain.

## 4. Words

- **ORDER-ONE GAIN IN EVERY OCCUPIED CASE**: every case with a negative band has Gamma L / v <= 10 at the slow end.
- **GAIN > 10 E-FOLDS IN <cases>**: the cases listed exceed 10 e-folds.
- **NOT EVALUABLE**: a control fails.

## Controls

- **KV:** sympy reproduces H2N1's G = 0 root. At G = 0 and mu = 0, Omega^2 must be independent of |k|.
- **KP (planted):** with a k-dependent term (G = 1) the group velocity no longer falls as 1/k.
- **MUTATE:** v divided by 10. The word must change, or the lane says it cannot see v.
- **Lean:** word logic on the e-folds scaled by 100. `SFR1_A5.lean` exits 0; the mutant exits 1.

## 5. By-hand estimates made before this file (not results)

| case | e-folds |
|---|---|
| cluster member at 500 km/s | about 0.6 |
| satellite dwarf at 100 km/s | 1-4 |
| slow dwarf at 50 km/s, 0.1 a0 | about 8 (canonical) and about 12 (alt) |
| field galaxy with rho_d = 0 at 300 km/s | about 7 |

Expected word: **GAIN > 10 E-FOLDS IN the slow dwarf at 0.1 a0 (alt)**, near the line, and under the chord upper bound.
