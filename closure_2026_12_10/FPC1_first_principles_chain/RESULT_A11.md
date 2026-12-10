**FPC1 A11 (LOCK) word: HELD-CLOCK CLASS STATEMENT PROVED. L1 PROVED (C1 = 13). L6 PROVED.**

# FPC1 addendum A11 RESULT: the held clock's cold term for any f(Q), and the composite as a bound

2026-12-10. Carl's decision (2026-12-10). Criteria `FROZEN_CRITERIA_A11.md`, committed alone first (fe8bb6d827).
Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* stay FITTED. No footing is used.
The cold component is cold dark energy. Lean only; no data, no solver, no network.

Files: `FPC1_A11.lean` (namespace FPC1A11, standalone, targeted Mathlib imports; 52 declarations, exit 0, no errors
or warnings); `fpc1_a11_axioms.out` (every declaration [propext, Classical.choice, Quot.sound], 0 sorryAx, no sorry /
axiom / native_decide in the source); `mutate/FPC1_A11_MUTATE_M1/M2/M3.lean` (each exit 1 on its planted claim,
`fpc1_a11_mutate.out`); `build_a11.sh <temp dir>` rebuilds everything from source.

## Conventions

c = 1. Metric of `fpc1_a6_expand.py` Part A in 1+1, ds^2 = -(1 + 2 Phi) dt^2 + (1 - 2 Psi) dx^2, taken at Psi = Phi
(the script keeps Psi separate; at Psi = Phi its Q2 is exactly `Q2` below). Held clock tau = C t, C > 0; in the
exponential weak-field form its rate seen by static observers is Q(r) = C exp(-Phi(r)) (`Qh`). Cold term f(Q); the
charge density is `dens f C Phi r := deriv f (Qh C Phi r)`, i.e. n = f'(Q) read off f itself, never set to a target.

## What is proved

- L1 `L1_composite`: for |a| <= 1/8, |b| <= 1/8, c^2 <= 1/8, with Q2(a,b,c) = (1+b)^2/(1+2a) - c^2/(1-2a):
  `L1_Q2_pos` Q2 > 0, and |-(1/2) log Q2 - (a - b + c^2/2)| <= 13 (a^2 + b^2 + c^4). In words: the covariant clock
  scalar gives -ln Q = Phi - xi_t + xi_x^2/2 up to 13 (Phi^2 + xi_t^2 + xi_x^4); the cross terms (Phi xi_t, Phi xi_x^2,
  xi_t xi_x^2) are absorbed, no extra mixed term is needed. Method: log x <= x - 1 and 1 - 1/x <= log x, then two
  polynomial remainders bounded on the box (`L1_P1` <= 10 E, `L1_P2` >= -10 E, N >= 2/5, D >= 15/16). The A6 sympy
  step is now a theorem with an explicit constant (a grid check of the two remainders gives about 6.6 E, so 13 is
  about a factor 2 loose).
- L2 `L2_lock`: f' = f1, f1' = f2 on Q > 0, C > 0, HasDerivAt Phi dPhi r: n has derivative -(Q f''(Q)) Phi'(r).
  The cold density's gradient is minus (Q f'') times the field the law reads. `L2_lock_cs2`: where f'(Q) != 0 and
  f''(Q) != 0, with c_s^2 := f'/(Q f'') (`cs2`), n' = -(n/c_s^2) Phi'.
- L3 `L3_absent_iff_flat_mono` / `_anti`: Phi continuous and strictly increasing (decreasing) on [r1, r2], r1 < r2:
  n = 0 on [r1, r2] iff f' = 0 on [Q(r2), Q(r1)] ([Q(r1), Q(r2)]); the endpoint ratio is exp(|Phi(r2) - Phi(r1)|) > 1.
  `L3_image_mono` / `_anti` (Phi only continuous and monotone): Q([r1, r2]) is exactly that closed interval
  (intermediate value theorem). In words: on a held region with non-zero field the cold term is absent iff f' is flat
  on the whole, non-degenerate, range of clock rates the region spans.
- L4 `L4_dense_side`: f' non-decreasing on Q > 0, Phi(r) <= Phi(r_e) => n(r) >= n(r_e); `L4_dense_side_of_f2` the same
  from f'' >= 0 (mean value theorem, `monotone_of_f2`). (i) `L4_edge_positive`: n(r_e) > 0 => n(r) > 0. (ii)
  `OneSided f Qd` (f' = 0 on 0 < Q <= Qd, f' > 0 above): `L4_one_sided` n(r) = 0 iff Q(r_e) exp(D) <= Qd,
  D = Phi(r_e) - Phi(r); `L4_one_sided_edge` with D >= 0: Q(r_e) <= Qd exp(-D) <= Qd. A well is on the dense side;
  an empty held well needs its edge below the dust threshold by the full depth of the well.
- L5 `fq` = mu^2 (Q-1)^2/(2K); `fq_deriv`, `fq'_deriv` compute f' = mu^2 (Q-1)/K and f'' = mu^2/K (K != 0).
  `L5_lock_quadratic`: n' = -(mu^2/K) Q Phi'. `L5_absent_iff_mu_zero`: Phi strictly monotone on [r1, r2], r1 < r2:
  n = 0 there iff mu = 0. `L5_linear_A5` restates A5's `L5_cold_iff_muK_zero` for its linear term mu_K^2 (Phi + C)
  on the same region (standalone `coldLinear`). The quadratic's f' vanishes at the single rate Q = 1, never on an
  interval, so L3 forces mu = 0; A5's linear term is its first-order form (Q - 1 ~ ln C - Phi), not proved equal here.
- L6 `Q2join` is built from the computed partials of tau = C(x) t (`tau_dt`, `tau_dx`); `L6_Q2join_eq`
  Q2 = C^2/(1+2Phi) - t^2 C'^2/(1-2Phi). For |Phi| < 1/2 and C'(x) != 0: `L6_strictAnti` strictly decreasing on
  t >= 0; `L6_zero` zero at t* = C sqrt((1-2Phi)/(1+2Phi))/|C'| (`tstar`); with C > 0, `L6_pos_before` Q2 > 0 for
  0 <= t < t*, `L6_neg_after` Q2 < 0 for t > t*: the joined clock stops being a time function at finite t*.
  `L6_layer`: C' = delta/w gives t* = C sqrt(..) w/delta. `L6_layer_instance`: Phi = 0, C = 1, delta = 1e-6:
  t* = 1e6 w. `L6_age_instance`: t* > T iff w > T/1e6. `L6_age_numeric`: T = 1.38e10 yr (w in light-years) iff
  w > 13800 light-years.

## Twins (`fpc1_a11_mutate.out`, each imports the built FPC1_A11 olean; the import succeeds)

- L-M1 L2 with the opposite sign: exit 1, `ring` leaves -(Q f'' Phi') = Q f'' Phi'.
- L-M2 one-sided f, edge on the dust branch (Q(r_e) > Qd), zero density deeper: exit 1, linarith fails after the
  main file's L4 (ii) criterion.
- L-M3 Q2 static in t for C' != 0: exit 1, the t^2 C'^2/(1-2Phi) term remains.

## Scope

These are statements about a held clock of uniform rate and a cold term that is a function of Q alone. They do not
cover a cold term depending on a second variable, a clock that is not static, or a phase change. They say nothing
about which state a forming galaxy reaches. Rule 6 stays an input. L6 is a statement about the clock scalar of
tau = C(x) t in a static weak-field metric; it does not say what a join evolves into.

## Departures

- `FROZEN_CRITERIA_A11.md` is 51 lines, one over the 50-line limit set for it; committed as is (no amend).
- The file is standalone: it restates Q2 (A6 Part A at Psi = Phi) and A5's linear cold term (`coldLinear`) instead of
  importing FPC1_A5 / FPC1_A6. `L5_linear_A5` is a restatement on [r1, r2], not A5's theorem re-exported.
- L1 is proved at Psi = Phi only (as the task's Q2 specifies); a separate Psi is not covered.
- L4 takes monotonicity of f' on Q > 0 (or f'' >= 0 there); `OneSided` requires its flat branch only for Q > 0.
- L5 uses K != 0 (weaker than K > 0). L6's numeric instance uses Phi = 0 and C = 1 exactly; for C = 1 + O(1e-6)
  the stated t* = 1e6 w holds to that relative order (not proved as a bound).
- No other lane file was edited; CHAIN.md, CLOSED_CHAIN.md and DEPARTURES.md are left to the lead to merge.
