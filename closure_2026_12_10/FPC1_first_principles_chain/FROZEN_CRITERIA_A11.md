# FPC1 addendum A11 (LOCK) — the held clock's cold term for any f(Q), and the composite as a bound (FROZEN CRITERIA)

Lane FPC1, addendum A11, 2026-12-10. Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate
word. kappa = 1/2, 5.41 and L* stay FITTED. No footing is used. The cold component is cold dark energy. Committed alone,
before any A11 Lean file, script or number exists.

## Conventions

c = 1. Metric as in `fpc1_a6_expand.py` Part A (1+1): ds^2 = -(1 + 2 Phi) dt^2 + (1 - 2 Psi) dx^2, taken at Psi = Phi.
Clock tau, Q = sqrt(-g^{mn} d_m tau d_n tau). Cold term f(Q), charge density n = f'(Q). Held clock tau = C t, C > 0;
in the exponential weak-field form its rate seen by static observers is Q(r) = C exp(-Phi(r)) (used in L2-L5).

## Lean targets (`FPC1_A11.lean`, namespace FPC1A11, standalone, targeted Mathlib imports)

- L1 composite as a bound: Q2(a,b,c) = (1+b)^2/(1+2a) - c^2/(1-2a); on |a| <= 1/8, |b| <= 1/8, c^2 <= 1/8:
  Q2 > 0 and |-(1/2) log Q2 - (a - b + c^2/2)| <= C1 (a^2 + b^2 + c^4), explicit numerical C1. If only a bound
  with extra mixed terms is provable, it is stated as such (PARTIAL), never weakened silently.
- L2 lock identity: f' differentiable with derivative f'', Phi differentiable: n = f'(Q) has derivative
  -Q f''(Q) Phi'; with c_s^2 := f'/(Q f'') (f', f'' non-zero there): n' = -(n/c_s^2) Phi'.
- L3 absent iff flat: Phi continuous and strictly monotone on [r1, r2], r1 < r2: n = 0 on [r1, r2] iff f' = 0 on
  Q([r1, r2]); that image is a closed interval whose endpoint ratio is exp(|Phi(r2) - Phi(r1)|) > 1.
- L4 a well is on the dense side: f' monotone non-decreasing (or f'' >= 0), Phi(r) <= Phi(r_e) => n(r) >= n(r_e);
  (i) n(r_e) > 0 => n(r) > 0; (ii) one-sided f (f' = 0 for Q <= Qd, f' > 0 above): n(r) = 0 at depth
  D = Phi(r_e) - Phi(r) >= 0 forces Q(r_e) exp(D) <= Qd.
- L5 quadratic f = mu^2 (Q-1)^2/(2K) (derivatives proved, not assumed): n' = -(mu^2/K) Q Phi'; n = 0 on a region
  with strictly monotone Phi iff mu = 0; A5's linear form mu_K^2 (Phi + C) restated alongside.
- L6 no static join: tau = C(x) t, Q2 = C^2/(1+2Phi) - t^2 C'^2/(1-2Phi) (partials of tau proved); C' != 0 =>
  Q2 strictly decreasing for t >= 0, zero at t* = C sqrt((1-2Phi)/(1+2Phi))/|C'|; rate difference delta across
  width w (C' = delta/w): t* = C sqrt(..) w/delta; Phi = 0, C = 1, delta = 1e-6: t* = 1e6 w, t* > age iff w > age/1e6.
- MUTATE twins (must FAIL on the planted claim, importing the built main file): L-M1 L2 with the opposite sign;
  L-M2 one-sided f, edge on the dust branch Q(r_e) > Qd, zero density deeper; L-M3 Q2 static in t for C' != 0.
  Output `fpc1_a11_mutate.out`.
- `#print axioms` of every declaration into `fpc1_a11_axioms.out`: only propext, Classical.choice, Quot.sound;
  sorryAx = NOT PROVED; no sorry, axiom, native_decide. `build_a11.sh <temp dir>` rebuilds from source.

## The word

HELD-CLOCK CLASS STATEMENT PROVED iff L2, L3, L4, L5 hold with standard axioms, 0 sorryAx, and all three twins fail;
otherwise HELD-CLOCK CLASS STATEMENT NOT PROVED (naming the failing item). L1 and L6 are reported separately as
PROVED / PARTIAL / NOT PROVED with their exact statements.

## Scope (stated in the result whatever the word)

These are statements about a held clock of uniform rate and a cold term that is a function of Q alone. They do not
cover a cold term depending on a second variable, a clock that is not static, or a phase change. They say nothing
about which state a forming galaxy reaches. Rule 6 stays an input.

## Files

Only: this file, `FPC1_A11.lean`, `mutate/FPC1_A11_MUTATE_M1/M2/M3.lean`, `fpc1_a11_axioms.out`,
`fpc1_a11_mutate.out`, `build_a11.sh`, `RESULT_A11.md`. No other file of the lane or repo is edited.
