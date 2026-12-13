# QW5_CARRIER_NONHELD · REPORT

Lane QW5_CARRIER_NONHELD, qwen_4_push wave 2026-12-12. Frozen criteria: `FROZEN_CRITERIA.md`, commit `ffea781f25`
(committed alone, before any script, number, Lean file or build output existed in this folder). Branch main;
pathspec commits only; footings never pooled: canonical a0 = 9.3603e-11 m/s^2, alt a0 = 1.1312e-10 m/s^2.

**Question (WAVE5_STATUS.md open list; WAVE4_CLOSE.md item 2).** QW5_CARRIER_DYN (`9a2f96ec72`) closed the HELD
(a_c = 0) static class with a scoped NO-GO. The named open door is the non-held (a_c != 0) carrier via
THEORY.md's F[C,Q] variational split. Does that family contain a carrier that carries the record - positivity,
endpoint behaviour, matched donors, the two-radius nondecreasing-carrier test, the six W1 CENTRAL controls, the
held-equation audit - or is it excluded too?

## 1 · Verdict

**NO-GO (scoped) for the named origin-regular family; PROVED MODULO the inner matching for the record-annulus
member.** Two exact results, both new:

1. **The origin-regular non-held family with the record's charge is EMPTY.** The record's fitted enclosed clock
   charge has the cusp `Q = Mph(u) = sqrt(1/4+u^2) - 1/2 = u^2 - u^4 + 2u^6 - ...`, i.e. `q2 = 1` exactly
   (the MOND-critical cusp: `g_bar = a0` at the centre, `|p| -> 1`). For that charge:
   - a `C^2` solution with `C(0) = C'(0) = 0` and `|p| < 1` **does not exist at all**. The order-`u^0` balance
     of `C'' - 2C'/u = -eta^2 (Q-C)/(1-|p|)` has no root: with `1 - p = -(q4-c4)u^2 + O(u^3)` the right-hand
     side tends to `eta^2/(q4-c4)`, a finite NONZERO constant, while the left-hand side tends to 0;
   - for every **softened** cusp `0 < q2 < 1` the same balance forces `c2 = 0` and
     `c4 = -eta^2 q2/(4(1-q2)) < 0`, so the carrier density `rho = C_u/(4 pi u^2) = c4 u/pi + O(u^2)` is
     NEGATIVE in a neighbourhood of the origin, for every `eta > 0` and every `q3`;
   - `q2 > 1` is excluded by `|p| < 1` at the origin; only `q2 <= 0` (a hole or a negative central charge
     density) admits a positive cusp.
   The explicit inequality is `c4 = -eta^2 q2/(4(1-q2)) < 0` (for the record's `q2 = 1`: no member), which
   holds for every member of the named family and does not use the held lane's ratio window.

2. **On the record's own lensing annulus the non-held member EXISTS and passes the frozen tests.** For each of
   the six cells at log10 M_b = 10.75, z = 0.3 the unique stationary point of `F[C,Q]` on
   `[0.12 x_ta, 3.5 x_ta]` with `C = 0` at both faces and the record's fitted charge as source is a positive,
   matched, non-held carrier: it reproduces the stored pair exactly (`T = 1+Q = A, B`), passes the two-radius
   nondecreasing-carrier test FIRST and positivity on `(0.12 x_ta, x_ta]` on both footings, and its carrier is
   `C/Q = 0.9966` at `0.8 x_ta`, `0.9994` at `x_ta` - the clock acceleration is nonzero everywhere, with
   `f = 0.9967` at `0.8 x_ta` and `0.9994` at `x_ta` (both above the record's `99/100` premise). The
   obstruction is LOCAL at the centre, not in the outer structure.

Because the frozen word rule gives the origin-regular sub-family priority, the lane word is **NO-GO (scoped)**;
the annulus member is reported as PROVED MODULO the inner matching and is NOT claimed as NON-HELD CARRIER PROVED.

Not claimed: any formation history, any time evolution, any spatial donor allocation, any change to the six
fitted scores AS EVIDENCE (they stay controls), any gate word, any statement below `0.12 x_ta` or below
`0.12 x_ta` of the record's grid, and any statement at a stiffness below the benchmark. Nothing here is adopted.

## 2 · A0 - the non-held system, DERIVED (sympy literal zeros; `QW5NH_DERIVE.out`)

From THEORY.md's three assumed local equations (`p = (Q-C)/x^2`, `|p| < 1`; `S_r = a_c + g = a0 p/(1-|p|)`;
`C_r = 4 pi r^2 rho/M`) and `T = 1 + Q`, with `K = 4 pi G`, `r_M^2 = G M_b/a0`, `eta = mu r_M`:

    (N1)  p = (Q-C)/u^2,   |p| < 1
    (N2)  a_c/a0 = p/(1-|p|) - T/u^2
    (N3)  rho = C_u/(4 pi u^2)
    (N4)  C_uu - 2 C_u/u = -eta^2 (Q-C)/(1-|p|)
    (N5)  (C_u/(eta^2 u^2))_u = -W'(p) = -p/(1-|p|)        [the F[C,Q] Euler equation]

Every step is a literal zero in `scripts/qw5nh_derive.py` (sympy 1.13.1): `rho_r = (M/(4 pi r^2))(C_rr - 2C_r/r)`;
the bracket `C_rr - 2C_r/r` reduces to `-mu^2 u^2 p/(1-p)` and `r_M^2` times it to `-eta^2 u^2 p/(1-p)`; `u^2 p =
Q - C`; the F[C,Q] Euler equation `(C_u/(eta^2 u^2))_u = -W'(p)` is `(N4)` after `(C_u/u^2)_u = (C_uu -
2C_u/u)/u^2`; the forward law `Q = C + u^2 p`; the held equivalence `a_c = 0 <=> p/(1-|p|) = T/u^2`, with the
held carrier `C = T^2/(T+u^2) - 1` and `(N4)` reducing to the held `C_uu - 2C_u/u = -eta^2 T` (the held lane's
(E5)). A nonzero residual anywhere would be STATEMENT FALSE; all are zero.

The second variation at fixed Q and fixed endpoints is `int[(k')^2/eta^2 + W''(p)k^2] du/u^2` with
`W'' = 1/(1-|p|)^2 > 0`: strictly positive for nonzero `k`, so at most one smooth interior stationary split
exists for given data. Positivity is checked AFTER solving, never imposed (THEORY.md's own instruction).

## 3 · A1 - the origin lemma (the no-go; `QW5NH_SOLVE.out`)

The record charge is `Q = Mph(u) = sqrt(1/4+u^2) - 1/2`, so `q2 = 1`, `q3 = 0`, `q4 = -1` exactly. With
`C = c2 u^2 + c3 u^3 + c4 u^4 + ...` the cleared equation gives, order by order (literal zeros in
`scripts/qw5nh_solve.py`, printed):

| order | balance | consequence |
|---|---|---|
| `u^0` | `-2 c2 = 0` | `c2 = 0` (a `c2 < 0` would give `|p| > 1` at the origin) |
| `u^1` | `0 = 0` | `c3 = q3 = 0` |
| `u^2` | `4 c4 = -eta^2 q2/(1-q2)` | `c4 = -eta^2 q2/(4(1-q2)) < 0` for `0 < q2 < 1` |

For `q2 = 1` the denominator vanishes: `1 - p = -(q4-c4)u^2 + O(u^3)`, the right-hand side tends to
`eta^2/(q4-c4)` (finite, nonzero) while `C'' - 2C'/u -> 0`, and the order-`u^0` balance `0 = eta^2/(q4-c4)` has
no finite root. **No `C^2` regular solution exists for the record's charge at any `eta > 0`.**

Numerical witness (canonical c node, benchmark `eta = 1.812092`), starting `C = C' = 0` at `u0`:

| u0 | p = Q/u0^2 | 1-\|p\| | RHS `-eta^2(Q-C)/(1-\|p\|)` | `C''-2C'/u` at C=0 |
|---|---|---|---|---|
| 1e-4 | 0.999999994 | 6.077e-09 | -5.403033 | 0.000000 |
| 1e-3 | 0.999999000 | 1.000e-06 | -3.283477 | 0.000000 |
| 1e-2 | 0.999900020 | 9.998e-05 | -3.284006 | 0.000000 |

The mismatch is structural (finite right-hand side, zero left-hand side), not numerical. For a softened cusp the
same balance gives, at the canonical `eta`, `c4 = -0.205230` (`q2 = 0.2`), `-0.820919` (`q2 = 0.5`),
`-3.283678` (`q2 = 0.8`): `rho = c4 u/pi + O(u^2) < 0` near the origin in every case.

**A1 verdict: the origin-regular non-held family with the record's charge is EMPTY**, for every `eta > 0` and
both footings (the argument is independent of `a0` beyond `eta = mu r_M`). No member exists to carry positivity
on `(0, x_ta]`.

## 4 · A2-A5, A7 - the record-annulus member (F-annulus), six cells, footings separate

`F[C,Q]` on `[u1, u2] = [0.12 x_ta, 3.5 x_ta]` with `C(u1) = C(u2) = 0`, `Q` the record's fitted charge
(`M3` from the committed adopted layout + the record's compensated table for the 10.75 bin, `w = 0.2, 0.2, 0.2,
0.0, 0.4` of `X`, uniform in volume between 0.12/0.20/0.30/0.42/0.60/0.80 `x_ta`, minus the record's matched
debit uniform in volume between 1.0 and 3.5 `x_ta`), `eta = mu r_M` at `mu = 198/Mpc` (MKV1).
`scripts/qw5nh_solve.py` solves the Euler equation by collocation (`solve_bvp`, tol 1e-10); the solution is
unique because `F` is strictly convex in `C` (Lean `second_variation`).

| cell | eta | b = eta x_ta | C(0.8x) | C(x) | ratio | Cmax (argmax) | C(3.5x) | rho_min (u1,x] | x_z/x | max\|p\| | \|a_c\|/a0 max |
|---|---|---|---|---|---|---|---|---|---|---|---|
| c\|canonical | 1.812092 | 203.18 | +113.069459 | +118.899446 | 0.950967 | 118.924885 (1.0062x) | -3.9e-18 | +5.932e-07 | 1.0062 | 0.079432 | 7.894e-02 |
| m\|canonical | 1.812092 | 203.18 | +113.123930 | +118.900061 | 0.951420 | 118.925065 (1.0062x) | -6.7e-18 | +5.862e-07 | 1.0062 | 0.081890 | 8.061e-02 |
| p\|canonical | 1.812092 | 203.18 | +113.012086 | +118.898799 | 0.950490 | 118.924695 (1.0062x) | -6.7e-18 | +6.007e-07 | 1.0062 | 0.076844 | 7.720e-02 |
| c\|alt | 1.648373 | 203.20 | +113.189555 | +118.933882 | 0.951702 | 118.958621 (1.0062x) | +2.4e-18 | +4.380e-07 | 1.0062 | 0.069029 | 6.756e-02 |
| m\|alt | 1.648373 | 203.20 | +113.228985 | +118.934327 | 0.952029 | 118.958753 (1.0061x) | +2.4e-18 | +4.341e-07 | 1.0061 | 0.070500 | 6.856e-02 |
| p\|alt | 1.648373 | 203.20 | +113.150814 | +118.933445 | 0.951379 | 118.958493 (1.0062x) | +2.4e-18 | +4.417e-07 | 1.0062 | 0.067583 | 6.657e-02 |

- **A2 (two-radius nondecreasing-carrier test, applied FIRST): PASS 6/6.** `C(x_ta) >= C(0.8 x_ta)` and
  `rho > 0` on `[0.8 x_ta, x_ta]` (dense, between knots included; `rho_min = +5.93e-07` canonical c). The
  measured ratios 0.950490 to 0.952029 sit INSIDE the held window `[64/125, 1]`; that is a diagnostic only:
  the window is a consequence of the held (E6) monotonicity and is not a non-held criterion (the non-held
  monotonicity statement is `(C_u/u^2)_u = -eta^2 p/(1-|p|)`, which changes sign with `p`).
- **A3 positivity: PASS 6/6.** `rho >= -1e-15 max|rho|` on `(0.12 x_ta, x_ta]`, 20001 nodes, between knots
  included; worst `+4.341e-07` (positive everywhere on that interval). The field minimum `-5.603e-05`
  (canonical) / `-4.217e-05` (alt) lies in the debit region `(x_z, 3.5 x_ta]` with `x_z = 1.0062 x_ta`: that
  is the record's matched debit OUTSIDE turnaround, not a positivity failure (A3's interval is `(0, x_ta]`).
- **A4 endpoint behaviour: PASS 6/6.** `C(u1) = 0` (|C| <= 4e-28), `C(3.5 x_ta) = 0` (|C| <= 7e-18), `|p| < 1`
  everywhere (max 0.0819).
- **A5 matched donors: PASS 6/6.** `|C(3.5 x_ta)| <= 1e-9 max(1, Cmax)` and the first zero of `C_u` after the
  maximum is `x_z = 112.824` (canonical, 1.0062 `x_ta`) / `124.021-124.041` (alt, 1.0061-1.0062 `x_ta`):
  the debit `rho < 0` is confined outside turnaround, the record's own convention ("the debit starts at 1").
- **The member's shape.** `C/u^2` versus `Q/u^2`: `C/Q = 0.996629` at `0.8 x_ta` and `0.999388` at `x_ta`
  (canonical c). The non-held carrier carries almost the WHOLE clock charge; the polarization is small
  (`p = +4.70e-05` at `0.8 x_ta`, `+3.9e-04` at `x_ta`, `+0.079` at the inner edge `0.12 x_ta`). This is the
  physical difference from the held branch, where the carrier is `T^2/(T+u^2)-1 ~ 0.6` and the polarization
  carries the rest.

## 5 · A6 - the six W1 CENTRAL controls, both footings separately (`QW5NH_SCORE.out`)

`astra_63_push/population.py` and `response.py` were run UNCHANGED into a fresh scratch directory outside the
repository (`<scratch>/score2`, rebuilt in this run); nothing re-implements the surveys.

- **Machinery control: PASS 12/12.** Rebuilt base chi2 equals `variants.json` base chi2 to relative
  5.28e-15 .. 5.48e-15 (max group-z difference 6.13e-14); the committed `shells.json` table at m = 0.9 and 1.0
  reproduces the committed polynomial chi2 to relative 0.00e+00 .. 2.49e-15.
- **The member's per-body lensing prediction: PASS 6/6, both footings.** The non-held forward law is `T = 1+Q`,
  so the member's apparent-mass perturbation relative to the record's base `1 + M3` is exactly the charge
  perturbation `added - debit` by mass row. Scored through the record's own machinery:

| row | chi2 | ONE_SHOT | p | max\|z\| | verdict |
|---|---|---|---|---|---|
| c\|canonical | 70.5911 | 70.591 | 1.853e-02 | 1.6747 | PASS |
| c\|alt | 68.4094 | 68.409 | 2.803e-02 | 0.6552 | PASS |
| m\|canonical | 72.3518 | 72.352 | 1.310e-02 | 1.0509 | PASS |
| m\|alt | 71.8533 | 71.853 | 1.447e-02 | 0.5934 | PASS |
| p\|canonical | 72.9159 | 72.916 | 1.169e-02 | 1.8779 | PASS |
| p\|alt | 68.4512 | 68.451 | 2.781e-02 | 0.7209 | PASS |

  These are the record's own six compensated scores reproduced exactly (all six ONE_SHOT.md values MATCH to
  <= 5e-4 and all six rows PASS the frozen line: chi2 <= 73.68263852 and all five group |z| <= 2). They are
  controls, not evidence, and in the non-held family they cannot test the derived carrier at all: the apparent
  mass IS the input charge.
- **Diagnostic, NOT the prediction: the frozen-node uniform projection** (the QW5_CARRIER_DYN D5 convention, one
  mass row applied to every body): the charge perturbation gives chi2 162.31-170.41 with max|z| 6.11-6.89 (FAIL);
  the derived carrier's own shell increments give chi2 953.35-1026.79 with max|z| 20.47-21.97 (FAIL). Both are
  bookkeeping artifacts of applying one mass row's profile to a population spanning 9-12 in log10 M_b, and
  neither is the member's lensing prediction; reported because the previous lane's frozen convention used it.

## 6 · A7 - the held-equation audit

The member is NON-HELD on all six cells: `|a_c|/a0 > 1e-6` at 100.0% of the nodes on
`(0.12 x_ta, x_ta]`, median 1.72e-02 .. 2.08e-02 and maximum 6.66e-02 .. 8.06e-02 (canonical/alt, all
variants). The held lock `p/(1-|p|) = T/u^2` is violated wherever `a_c != 0`; the held lane's argument, which
needed `a_c = 0` at every step, does not apply to this member. The member's `a_c` changes sign inside the
annulus (outward at the inner edge, inward at `0.8 x_ta`), so it is not a "uniformly infalling" state either.

The acceleration fraction `f = -a_c/g` (diagnostic, not gated): `f(0.8 x_ta) = 0.99670`, `f(x_ta) = 0.99940`,
`f(3.5 x_ta) = 0.01615` (canonical; alt 0.99670 / 0.99940 / 0.01621). At the certificate's radius the member
satisfies THEORY.md's `f >= 99/100` premise with room: at `x_ta` the shortfall branch is not even taken
(`C(x_ta) = 118.899446` exceeds `q = Q(0.96 x_ta) = 117.954969`, so `q - C = -0.944477 < 0` and the retention
bound is trivial), and the certificate's own algebra `(1-f) T (1-|p|) = T-1-C = 0.072801` gives
`f = 0.999397`, which is the measured value to five digits. The certificate's other local premises hold too
(`q = 117.954969 <= 120`, `T = 119.972247 >= 119`, `T-1-q = 1.016854 <= 1.04`, `x = 112.124742 >= 112`,
`b = eta x_ta = 203.18 >= 200`, `|p(x_ta)| = 5.8e-06 < 1`). What the certificate needs and this lane does not
supply is the moving solution's inputs (velocity, stress, charge current, boundary conditions); the member is a
fixed-time snapshot.

## 7 · A8 - Lean layer (`QW5CarrierNonheld.lean`, `qw5nh_lean.out`, `qw5nh_axioms.out`, `qw5nh_twins.out`)

10 theorems, 0 errors, 0 sorry, axioms exactly `[propext, Classical.choice, Quot.sound]`, non-standard **0**
(`AUDIT QW5CarrierNonheld: theorems 10, non-standard 0`): `euler_cleared` (the F[C,Q] Euler form, cleared),
`forward_law` (`Q = C + x^2 p`), `held_lock` (`a_c = 0 <=> p/(1-p) = T/x^2`), `held_carrier`
(`Q - p x^2 = T^2/(T+x^2)-1`), `q2_excluded` (`q2 > 1` excluded by `|p| < 1`), `origin_balance`
(`c4 = -eta^2 q2/(4(1-q2)) < 0` for `0 < q2 < 1`), `origin_no_root` (`0 = eta^2/(q4-c4)` has no root),
`density_negative` (`c4 x/pi < 0`), `second_variation` (strictly positive for `k != 0`), `f_law`.
Twins 3/3 FAIL on content (`forward_sign_bad`, `c4_sign_bad`, `origin_root_bad`); controls 3/3 COMPILE.
Build: `python3 scripts/build_qw5nh.py <empty folder outside the repository>`, from source, LEAN_PATH without
the record lake build folder, Lean 4.34.0-rc2, Mathlib 85e3a25e006c, `QW5_CARRIER_NONHELD BUILD OK`; driver
peak RSS 15.27 MB.

Scope: the algebra of the reduction only. The reduction is analytic (A0), existence and shape are numerical
(A1/A2-A5). No Lean file claims either.

## 8 · Compute, files, hypotheses

Run: `scripts/qw5nh_derive.py` (sympy, <1 s); `scripts/qw5nh_solve.py` **7.93 s wall, peak RSS 385.89 MB**
(six BVP solves + four robustness runs); `scripts/qw5nh_score.py` 32.8 s (includes the fresh
population.py+response.py rebuild); `scripts/build_qw5nh.py` Lean build, driver peak RSS 15.27 MB. numpy 1.26.4,
scipy 1.14.1, sympy 1.13.1, Python 3.13.9. No network. Scratch (`_scratch/`, plus the outside-repo score
directory) is NOT committed.

Files: `FROZEN_CRITERIA.md`, `REPORT.md`, `DEPARTURES.md`, `SOURCES.md`, `scripts/qw5nh_derive.py`,
`scripts/qw5nh_solve.py`, `scripts/qw5nh_score.py`, `scripts/build_qw5nh.py`, `QW5NH_DERIVE.out`,
`QW5NH_SOLVE.out`, `QW5NH_SCORE.out`, `QW5_CARRIER_NONHELD_results.json`, `QW5_SCORE_results.json`,
`QW5CarrierNonheld.lean`, `qw5nh_lean.out`, `qw5nh_axioms.out`, `qw5nh_twins.out`, `twins/*.lean`,
`twins/controls/*.lean`.

Hypotheses actually used: THEORY.md's local non-held system and the F[C,Q] split (read-only, `fbb4b0d5be`);
the point-baryon split and the six stored `static` records at log10 M_b = 10.75, z = 0.3
(`compensated_results.json`, `74fbabafbb`); the record's compensated shell table and matched-donor convention
(`compensated.json`, `certify.py` `static`, `ONE_SHOT.md`, `74fbabafbb`); the MKV1 conditional benchmark
`mu = 198/Mpc`; the committed RGK1 node machinery (`2b49fa87e9`); the frozen projection machinery, run
unchanged. Both footings reported separately everywhere; nothing pooled.

## 9 · Open steps (named for the next wave)

1. **The inner matching below `0.12 x_ta`.** This is the exact step the annulus member leaves open: a
   dynamically consistent carrier below the record's first lensing edge, or a central charge profile with
   `q2 <= 0` (a hole or a negative central charge density), which is the only class whose non-held cusp has a
   positive density near the origin (`c4 >= 0`). The record's own cusp `q2 = 1` has no member; softening it to
   `0 < q2 < 1` makes the density negative at the origin. A central charge profile is therefore a data input
   the record does not supply, not a parameter to fit.
2. **A non-held member below the benchmark stiffness.** The origin lemma is uniform in `eta` for `q2 = 1`
   (no member at any `eta`) and negative-cusp for `0 < q2 < 1` at every `eta`; but the annulus member was
   solved only at `mu = 198/Mpc`. The `mu` ladder (198 .. 0.00198 /Mpc) is untouched here.
3. **The full moving solution.** `a_c != 0` at one instant is not a moving spacetime solution; the velocity,
   stress, charge current and boundary conditions (CLOSURE.md step 2) are not specified here. The fixed-time
   member is a snapshot, not a formation history.
4. **The certificate's branch.** THEORY.md's `f >= 99/100` retention bound needs `z'(0) >= z(0) > 0`; the
   member found here has `z' < 0` at the outer edge. Whether a non-held member with positive density at the
   edge can satisfy the certificate's premise, or whether the premise selects the held-like branch, is open.
5. **The six fitted scores stay controls.** Nothing here regrades them; the member reproduces them because
   `T = 1+Q` is the record's own charge, which is a consistency check and not evidence, and PRX1's new-data
   rule still applies.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
