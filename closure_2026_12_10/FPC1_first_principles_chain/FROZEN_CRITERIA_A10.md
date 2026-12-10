# FPC1 addendum A10 (FRW) — frozen criteria (committed alone, before any Lean)

Lane FPC1, 2026-12-10. Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* stay FITTED. Footings never pooled. The cold component is cold dark energy.

## Question
The closed chain carries two CITED steps on flat FRW: (i) the non-Lambda sector is conserved separately
(`EinsteinFRW.matter_conserved`); (ii) the clock sector's stress on FRW is that of dust (folded into `efe`'s
right-hand side). Derive both for the clock's cold sector from its own homogeneous reduced action, in Lean.

## Setting (c = 1)
Flat FRW, lapse N(t), scale factor a(t), homogeneous clock tau(t), Q = tau'/N. Reduced Lagrangian
L = N a^3 f(tau'/N), f twice differentiable; the record's f(Q) = mu^2 (Q - 1)^2/(2K), K = 4 pi G, mu > 0, K > 0.
Euler-Lagrange expressions are built from jet-slot partials (`deriv` along one slot, A6's discipline); no
Euler-Lagrange expression, energy, pressure or charge is defined as its target.

## Targets
- F1: the tau equation of L at N = 1 is d/dt[a^3 f'(Q)] = 0; n := (1/a^3) dL/dtau' = f'(Q); d(a^3 n)/dt = 0
  and a^3 n is constant on an interval.
- F2: eps := -(1/a^3) dL/dN at N = 1 equals Q f' - f; p := (1/(3 a^2)) dL/da at N = 1 equals f;
  continuity d eps/dt + 3 (a'/a)(eps + p) = 0 follows from F1's equation (smoothness hypotheses stated).
- F3: for the record's f: n = mu^2 (Q - 1)/K, eps = n + K n^2/(2 mu^2), p = K n^2/(2 mu^2); with n a^3 = N0:
  eps = N0/a^3 + K N0^2/(2 mu^2 a^6), |eps a^3 - N0| = K N0^2/(2 mu^2 a^3); w = K n/(2 mu^2 + K n) for n > 0.
- F4: the law's F: F(0) = 0 and its derivative at 0 is 0 (one-sided or two-sided, whichever is true; say which);
  a stress built from F(A^2), F'(A^2) and A A vanishes at A = 0. The law sector's stress form itself is CITED.
- F5: with baryons conserved dust (n_b a^3 = B0 > 0, PREMISE) and F1, X(t) = n/n_b = N0/B0 is constant; the
  total non-Lambda density is (1 + X) n_b + K N0^2/(2 mu^2 a^6) (remainder stated, not hidden); A1's
  `matter_conserved` for the dust part as a theorem; an `EinsteinFRW` built with the stiff remainder dropped,
  listing which of its fields are now theorems.
- F6: the stiff-to-dust ratio K n/(2 mu^2) < 1e-20 today at the adopted point, for a stated bracket (1/Mpc^2,
  c = 1) with its source file; otherwise F6 stated symbolically and the number skipped.
- MUTATE (each must FAIL on the planted claim): F-M1 n a^2 conserved; F-M2 p = 0 exactly for the quadratic f at
  Q != 1; F-M3 continuity with 2 (a'/a) in place of 3 (a'/a). Output `fpc1_a10_mutate.out`.
- `#print axioms` of every declaration into `fpc1_a10_axioms.out` (propext, Classical.choice, Quot.sound only).

## The word
CLOCK ON FRW DERIVED (minisuperspace) iff F1, F2, F3, F5 hold with standard axioms, 0 sorryAx, no `sorry` /
`axiom` / `native_decide`, and all three twins fail. Otherwise PARTIAL with the exact list.
The result must say: homogeneous reduced action (minisuperspace), not a covariant derivation of the clock's stress
tensor; Einstein's equation stays a premise; baryon conservation stays a premise; the reduction of the covariant
action to L = N a^3 f(tau'/N) is CITED; 5.41 is not derived (X constant in time; its value is an initial
condition) and stays FITTED.
