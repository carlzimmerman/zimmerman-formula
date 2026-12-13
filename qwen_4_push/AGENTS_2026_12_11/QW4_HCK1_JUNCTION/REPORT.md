# QW4 HCK1 JUNCTION — the HCK1 A5 junction above eta = 1000, settled with exact enclosures

Criteria `FROZEN_CRITERIA.md` in this folder (committed alone, origin `5bb5e36a80`), before any script or number.
Information only: adopts nothing, changes no gate word, applies no spine patch. kappa = 1/2, 5.41 and L* FITTED;
footings never pooled. Every number below is dimensionless linear-analysis output of the record's frozen-coefficient
model (`closure_2026_12_10/HCK1_held_clock_p18/hck1_a5.py`, commit `3c9a137423`); no footing enters any of them.

## Verdict

| Item | Word | Where |
|---|---|---|
| Q1 exact root counting above eta 1000 | **EXACT COUNT PASS** at eta = 100, 1000, 2000, 3000, 5000, 10000: `N_- = 3 = nd` at all 5,580 C1 points, 512 C2 points, 32 C3 points; Methods A and B agree everywhere | §2, below |
| Q2 KL past eta 1000 | **KL HOLDS** at every eta in {100, 1000, 1250, 1500, 1750, 2000, 2500, 3000, 4000, 5000, 7500, 10000}; minimum ratio `min abs(Delta) / median = 0.9982 ... 0.9999998` against the 1e-06 zero line. **JUNCTION PRESERVED** | §3, below |
| Q3 class J | **J SURVIVES (graded rows)**: junction preserved, R-S1 BOUNDED 512/512, R-ghost positive on 129 grid states, Row L 2.190e-12 (line 1e-08) with both mutants biting, Row S e = 1.962e-08, Row F A = 0; MUTATE M1g/M2/M3 bite | §4, below |
| A5's caveat "the junction above eta 1000 is FRAGILE" | **REFUTED as a statement about the model** (scope: the frozen scan and the ladder): it is a floating-point artefact of the A5 `lop` stable-subspace construction. The certified path has ratio 1.0 and the QZ path is quantitatively wrong at **all 82** QZ-valid points (worst 437x) with 22 of 104 count mismatches at eta = 1000 | §2.2, below |

## 1. What was done

The record's L2, pencil `M = M0 + lam M1 + lam^2 M2`, boundary rows `Rext` / `rows_int`, the frozen parameter grid,
the frozen 8 x 13 `s-hat` scan and the 1e-06 zero rule are re-instantiated exactly (sympy build, 7-13 s) and then
evaluated in **exact Gaussian-rational arithmetic**:

- parameters, `s` and `eta` are substituted as exact rationals; `det M(lambda)` is an exact polynomial of degree
  6 (theta = 1) or 4 (theta = 0) with Gaussian-rational coefficients — no binary float enters a count;
- **Method A**: every root certified by Rouché with the linear part in exact rational interval arithmetic
  (`abs(p(z0)) < r abs(p'(z0))` and `r abs(p') - abs(p(z0)) > (1/2) M2 r^2` with M2 an exact upper bound for
  `abs(p'')` on the disc), Newton-polished seeds; multiple roots handled by the exact recursion
  `p = q gcd(p,p')`, `N_-(p) = N_-(q) + N_-(g)`;
- **Method B**: exact Schur-Cohn count on the Möbius image `lambda = (w+1)/(w-1)` of `Re lambda < 0 -> abs(w) < 1`,
  with an exact ±eps strip certificate (`eps = 1e-8 ... 1e-32`; equality of `N_-(Re<-eps)` and `N_-(Re<+eps)`
  certifies no root in the strip). Departure D1 explains why this replaces exact Routh (Routh is computed and is
  degenerate at every junction point: the norm polynomial has exact ± root pairs);
- **Delta** is the A5 object: the boundary rows `[b0 | b1]` applied to an orthonormal basis of the stable
  invariant subspace in the 8-dim state `(v; lambda v)`, rows normalised by their 2-norms, `abs(det)` — the
  construction `lop` builds, reproduced at 60 and 100 digits (checked against A5 at eta = 100: certified 2.283477762e-3 vs A5's printed 2.283478e-3, relative 1.04e-07;
  the A5 `lop` QZ path reproduced here gives min/median 0.998185 against A5's 0.9981845291749781, relative
  7.7e-11; the exact polynomial against the float `det M` at moderate scales: worst relative 1.137e-13; and
  `abs(Delta)` is invariant under a reordering and a fixed unitary mix of the stable basis: worst relative 1.75e-75
  against a 1e-20 threshold — all four in `qw4_verify.py` / `qw4_verify.out`, checks V1-V4).

## 2. Q1 — exact root counting (graded)

### 2.1 The graded sets

| Set | Points | nd | Result | Word |
|---|---|---|---|---|
| C1, S* = (e 0.2, a 0.5, H_l 2, H_t 1, gamma 2, P0 0.7, A0 0, Q0 0.8, theta 1), lead window 8 x 13 = 930, eta in {100, 1000, 2000, 3000, 5000, 10000} | 5,580 | 3 | `nB != nd`: 0; uncertified: 0; failures: 0 at every eta | **EXACT COUNT PASS** (each eta) |
| C2, 64 corner states of (a, H_l, H_t, gamma, P0, A0, Q0), eta in {1000, 3000}, 4 s-corners | 512 | 3 | failing states: 0; every point `nA = nB = 3`, certified | **C2 EXACT COUNT PASS** |
| C3, 8 theta = 0 states (a, H_l, gamma), eta = 3000, 4 s-corners | 32 | 2 | failing states: 0; every point `nA = nB = 2`, certified | **C3 EXACT COUNT PASS** |
| M4 control, 3 synthetic polynomials of known count (incl. a double root, a triple+double root, an axis pair) | 3 | — | all PASS; the axis pair is reported as 2 ambiguous roots, not counted | **M4 PASS** |
| M5 count-claim (planted `N_- = nd+1 = 4`) | 6 eta | — | rejected by both exact methods at every eta | **BITES** |

Measured count at every graded point is exactly the number of boundary conditions: 3 for theta = 1, 2 for
theta = 0. The A5 "root counting fails on most points" is a property of the float QZ, not of the pencil.

### 2.2 The float QZ path against the certified path (beside, not graded)

At eta = 1000, S*, on the frozen 104-point scan (`qw4_kl.out`, `qz_compare`):

| Quantity | Measured | Note |
|---|---|---|
| QZ count mismatches (`sdim != 3`) | **22 of 104** | A5's run had 456 mismatches over its 512-state x 2-eta grid |
| Among the 82 QZ-valid points: relative difference from the certified Delta above 1e-02 | **82 of 82** | i.e. every QZ-valid value is wrong at eta = 1000 |
| Worst relative difference | **4.371e+02** | the QZ determinant can be off by hundreds of times |

So the A5 thinnest margin 1.06e-6, and the lead's 1.7e-6 / 3.7e-7 / 1.6e-7 at 1000 / 2000 / 3000, are values of
an inaccurate stable subspace. The reason the QZ degrades with eta is visible in the exact pencil: the clock's
spatial root `-sqrt(H_l/H_t) eta` and the metric root `-sqrt(s^2+eta^2)` come close without touching (an avoided
crossing), so the eigenvector basis conditioning worsens as eta grows (A4-D2(ii) met the same object at low eta).

## 3. Q2 — the KL ladder past eta 1000 (graded)

S*, the frozen 8 x 13 scan, Delta at 60 digits; "zero" iff `min abs(Delta) < 1e-06 x median` (the frozen rule);
refinement of the minimiser inside the frozen box found no smaller value at any eta.

| eta | min abs(Delta) | median abs(Delta) | ratio (line 1e-06) | eta x min |
|---|---|---|---|---|
| 100 (calibration) | 2.281015e-03 | 2.285164e-03 | 0.9982 | 0.2281 |
| 1000 | 2.404590e-04 | 2.404634e-04 | 0.999982 | 0.2405 |
| 1250 | 1.926099e-04 | 1.926122e-04 | 0.999988 | 0.2408 |
| 1500 | 1.606437e-04 | 1.606450e-04 | 0.999992 | 0.2410 |
| 1750 | 1.377777e-04 | 1.377785e-04 | 0.999994 | 0.2411 |
| 2000 | 1.206101e-04 | 1.206106e-04 | 0.999995 | 0.2412 |
| 2500 | 9.654936e-05 | 9.654964e-05 | 0.999997 | 0.2414 |
| 3000 | 8.049191e-05 | 8.049208e-05 | 0.999998 | 0.2415 |
| 4000 | 6.040097e-05 | 6.040104e-05 | 0.999999 | 0.2416 |
| 5000 | 4.833618e-05 | 4.833621e-05 | 0.999999 | 0.2417 |
| 7500 | 3.223782e-05 | 3.223783e-05 | 0.9999997 | 0.2418 |
| 10000 | 2.418351e-05 | 2.418352e-05 | 0.9999998 | 0.2418 |

`Delta` is smooth in `eta` and scales as `eta x Delta -> 0.2418` (0.2281 at eta = 100); the scan is flat in
`s-hat` to better than 2e-5 at eta >= 1000, so the minimum sits on the box corner `s-hat = (1.000, -1.50)`, not at
a dip. **KL HOLDS at every eta** with a margin about 1e6 times the zero line.

Precision: Delta(60 digits) and Delta(100 digits) agree to 0.0e+00 relative at every graded minimiser (line 1e-25);
the relative residual `abs(M(lambda_i) v_i)/(abs(M) abs(v_i))` at the certified stable roots is <= 1e-74
(line 1e-40). `N_- = 3` and the roots are certified at every ladder point.

**Coalescence.** The criteria anticipated a double root at `lambda0 = -sqrt(H_l/H_t) eta` and a generalized
determinant. Exact evaluation in `Q(sqrt 2)` gives `p(lambda0) != 0`, `p'(lambda0) != 0` and `deg gcd(p,p') = 0`
at every eta: the A4-D2(ii) "coalescence" is an **avoided crossing**, not a degeneracy, in the exact pencil. The
standard determinant at the locus is `abs(Delta)/median = 0.99926 ... 0.9999999`, i.e. non-zero with the same
margin (the deviation 7.4e-4 at eta = 100 reflects the real `s-hat`-dependence there; at eta >= 1000 it is
`1 - 7e-6` or closer).

**Beside (not graded): the four (P0, A0) corners**, theta = 1, Q0 = 0.8, at eta in {1000, 3000, 10000}:

| (P0, A0) | ratio at 1000 / 3000 / 10000 |
|---|---|
| (0, 0) | 0.3614 / 0.3614 / 0.3614 |
| (0, 0.3) | 0.9999 / 1.0000 / 1.0000 |
| (0.7, 0) | 1.0000 / 1.0000 / 1.0000 |
| (0.7, 0.3) | 1.0000 / 1.0000 / 1.0000 |

The smallest ratio anywhere in this sweep is 0.3614, still 3.6e5 times the zero line, and it is eta-independent
(consistent with `Delta ∝ 1/eta`). The absolute value of Delta can be small (4.8e-09 at (P0, A0) = (0, 0),
eta = 1000) but the rule is a ratio rule and the median is comparably small.

**Q2 word: JUNCTION PRESERVED** (KL HOLDS at every ladder eta, counts exact at every ladder eta, precision stable,
the locus determinant above the line).

## 4. Q3 — class J regrade

| A5 row | Threshold | Measured here | Result |
|---|---|---|---|
| R-S1 bulk growth, A5 grid (512 states, e in {0.05, 0.2}) | every state BOUNDED | 512/512 BOUNDED (G(1e3) 1.131, G(1e4) 1.131) | PASS |
| R-ghost, A5 clock-block leading coefficient on 129 grid states | > 0 | 3.522812e+03; diagonal s^2 coefficients [-1, 0, 0, -0.125] one sign; failing states 0 | PASS |
| Row L compensated static law | <= 1e-08 | **2.190e-12**; convex True | PASS |
| Row L mutant L1 (uncompensated) | >= 1e-03 | **4.906e-02** | BITES |
| Row L mutant L2 (eps = 4/(K(1+100)^2)) | >= 1e-03 or non-convex | **not convex** | BITES |
| Row S static response outside the screen | e with rel <= 1e-06 | **e = 1.962e-08** (A5's printed 1.96e-08) | PASS |
| Row F FRW | A = 0 | spatial components of A are [0, 0, 0] | PASS |
| Junction (Q2) | KL HOLDS at every ladder eta | ratio 0.9982 ... 0.9999998 | PASS |

**J SURVIVES (graded rows).** Scope stated in the same breath: linear, frozen coefficients, dimensionless, at
e in {0.05, 0.2}, on the frozen scan `Re s-hat in [0.05, 1]`, `Im s-hat in [-1.5, 1.5]`; uniformity in e is a
named open step and is not part of this grade. The A5 word **REPAIR TERM FOUND (new assumption; rows graded)** is
unchanged and remains a NEW ASSUMPTION, not adopted. What moves is only the caveat: the junction is not fragile,
so "REPAIR TERM FOUND ... **Junction FRAGILE**" reads, on this lane's evidence, "REPAIR TERM FOUND ... junction
preserved on the frozen scan and ladder". This lane writes no gate word and supersedes nothing in the record.

## 5. MUTATE (summary; full table in `MUTATE.md`)

| Twin | Catcher | Measured | Threshold | Result |
|---|---|---|---|---|
| M1t, transverse `W` sign (frozen) | A5 R-ghost / R-S1 / KL | kin 3.5228e+03, diag unchanged, KL 1.000 | > 0 / flips | **NO BITE** (criteria wrong: `u_y` has no time kinetic term — D3) |
| M1l, longitudinal `W` sign (added) | same | kin 3.4397e+03, diag unchanged, KL 1.000 | — | **NO BITE** (same reason) |
| M1g, metric-proxy kinetic sign (added) | kinetic sign + KL | diag h -0.125 -> **+0.125**; KL ratio **6.221e-07** | sign flip; 1e-06 | **BITES** (twice) |
| M2, superluminal `c_h = 2` | spectral speed | v_max **2.000000** (healthy 1.000000); KL ratio 0.8578, rel 14.2% | <= 1 | **BITES** (speed); KL moved, verdict not flipped by design (D4) |
| M3, eps beyond convexity | convexity | K0_eps **not convex**; L1 4.906e-02 | convex; 1e-03 | **BITES** |
| M4 control | exact counter | 3/3 synthetic polynomials | exact | **PASS** |
| M5 count-claim `N_- = nd+1` | both exact methods | rejected at every eta | exact | **BITES** |

## 6. What the DRV1 patch would change (nothing applied)

The DRV1 patch written by A5 (`HCK1_A5_S12D_PATCH.md`, commit `3c9a137423`, NOT APPLIED) would add to the
"S12d: candidate P18M" health list a bullet whose last sentence reads *"The junction is FRAGILE: KL holds at the
frozen frequencies, and above them it is not settled."* If a later DRV1 addendum with its own frozen criteria
applied it, the sentence this lane's evidence supports is:

> - The junction is **not** fragile on the frozen scan: `KL HOLDS` at every eta in [100, 10000] of the exact
>   ladder (ratio `min abs(Delta)/median` between 0.9982 and 0.9999998 against the 1e-06 zero line, Delta ∝ 1/eta
>   with `eta x Delta -> 0.2418`), with exact certified root counts (`N_- = 3 = nd`) at all 6,124 graded points.
>   The A5 caveat and the lead's above-1000 probe are floating-point artefacts of the QZ stable subspace at high
>   eta (all 82 QZ-valid points at eta = 1000 differ from the certified determinant by > 1e-02, worst 437x; 22 of
>   104 count mismatches); the exact pencil has an avoided crossing, not a double root, at `s-hat = 1`.

That is a change of one sentence in one health bullet; it changes no DRV1 row word, no count, and no gate word, and
it is **not applied**. S12d remains OPEN under A9 (`closure_2026_10/.../SPINE.md`, `d1ed594f3e`; S12d files read in
the worktree, uncommitted).

## 7. Files (summary; the git tree is the list)

- `FROZEN_CRITERIA.md` (committed alone, `5bb5e36a80`), `REPORT.md`, `MUTATE.md`, `DEPARTURES.md` (D1-D8), `SOURCES.md`
- `qw4_core.py` (exact Gaussian rationals, Schur-Cohn, Routh, certified isolation), `qw4_pencil.py` (the record's L2 and pencil)
- `qw4_counts.py` / `qw4_counts.out` / `qw4_counts.json`; `qw4_counts_MUTATE.out` / `qw4_counts_MUTATE.json`
- `qw4_kl.py` / `qw4_kl.out` / `qw4_kl.json`
- `qw4_mutate.py` / `qw4_mutate.out` / `qw4_mutate.json`
- `qw4_verify.py` / `qw4_verify.out` / `qw4_verify.json` (the re-instantiation checks V1-V3)
- `qw4_assemble.py`, `QW4_HCK1_JUNCTION_results.json`

## 8. Limits and the remaining open steps (what the next wave picks up)

- **Linear, frozen coefficients, scalar proxy, dimensionless.** The ladder is the record's linear junction test; it
  says nothing about the nonlinear theory, and nothing about nature.
- **Scan scope.** The KL word is about the frozen window `Re s-hat in [0.05, 1]`, `Im s-hat in [-1.5, 1.5]`. No
  attempt is made to prove that Delta has no zero outside it; the exact parameter continuation of Delta beyond the
  window is **OPEN (step: certified determinant continuation in s)**.
- **e-uniformity.** The ladder is at e = 0.2 (and the rows at e in {0.05, 0.2}); a KL ladder for every e in
  (0, 1.96e-8] is **OPEN (step: e-ladder of the certified determinant)**.
- **States.** The graded ladder is S* (A5's thinnest state); the four (P0, A0) corners are beside. A full
  512-state x ladder sweep at 60 digits is **OPEN (step: grid ladder)** (it is ~30x this run's cost).
- **theta = 0 junction.** Only counts are graded for theta = 0 (C3); its `nb = 3` determinant is computed but not
  laddered. **OPEN (step: theta = 0 KL ladder)**.
- **The continuum/Einstein limit.** No curved-space, no matching to FRW, no nonlinear source; the record's own
  limits (A5 Limits) stand unchanged.
- **The DRV1 patch.** Written, not applied; applying it needs a DRV1 addendum with its own frozen criteria.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
