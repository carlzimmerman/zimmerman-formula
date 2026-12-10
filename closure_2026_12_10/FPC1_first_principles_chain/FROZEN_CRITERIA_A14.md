# FPC1 addendum A14 (FRW-I) — frozen criteria (committed alone, before any Lean)

Lane FPC1, 2026-12-10. Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* stay FITTED. Footings never pooled. The cold component is cold dark energy.

## Question
A10 (`FPC1_A10.lean`) derives the clock's charge, energy, pressure, continuity and constant share on flat FRW from
the reduced action L = N a^3 f(tau'/N), with every hypothesis at EVERY time. A universe with matter has a big bang,
so a > 0 holds only on an interval of time. Localise A10's results to an open connected set I of times (a port:
A10's proofs, quantifiers changed). A10's definitions (`Lred`, `pdF`, `jetF`, `ELtau`, `nF`, `epsF`, `pF`, `fq`)
are reused; nothing new is defined for the physics.

## Setting
I : Set R with `IsOpen I` and `IsPreconnected I` (connectedness used only where needed). Hypotheses on the
background and the clock are `forall t in I`: a > 0, a' = da/dt, tau' = v, v' = dv/dt; f, f', f'' are functions of
Q and stay global. Outside I, a and tau are arbitrary.

## Targets (`FPC1_A14.lean`, namespace `FPC1A14`, imports `FPC1_A10` + specific Mathlib modules)
- G1 at t in I: n = f'(Q), eps = Q f' - f, p = f; the tau equation's explicit form
  -(3 a^2 a' f'(Q) + a^3 f''(Q) Q'); on shell at t: d eps/dt + 3 (a'/a)(eps + p) = 0.
- G2: if the tau equation holds on I (I open, preconnected), a t^3 n t = a s^3 n s for t, s in I.
- G3 (record's f = mu^2 (Q-1)^2/(2K), mu, K > 0) at t in I: n, eps, p formulas; with a^3 n = N0 on I:
  eps = N0/a^3 + K N0^2/(2 mu^2 a^6), p = K N0^2/(2 mu^2 a^6).
- G4: with n_b a^3 = B0 > 0 on I (PREMISE): n/n_b = N0/B0 on I; along a tau solution on I the share at t equals
  that at s (t, s in I); the total density / pressure split and the exact-content remainder at t in I.
- G5: ELV1's `divT` (pointwise `deriv` along coordinate lines through x) of the dust part vanishes at every x with
  x 0 in I, and of baryons + the full clock sector along a tau solution on I. ELV1's connection lemmas, which take
  global hypotheses, are re-proved at a point; the dependence of `divT` at x on the data near x 0 only is checked.
- G6: at I = Set.univ, representative corollaries give back A10's global statements.
- MUTATE (each must FAIL on the planted claim, not on an import error), output `fpc1_a14_mutate.out`:
  G-M1 charge constancy on Ioo 0 1 union Ioo 2 3 without connectedness; G-M2 continuity on I with 2 (a'/a) for
  3 (a'/a); G-M3 the share constant on I without the baryon premise.
- `#print axioms` of every declaration into `fpc1_a14_axioms.out`.

## The word
CLOCK ON FRW LOCALISED iff G1 to G5 hold with axioms propext / Classical.choice / Quot.sound only, 0 sorryAx, no
`sorry` / `axiom` / `native_decide`, and all three twins fail. Otherwise PARTIAL with the exact list.
The result must repeat A10's limits: minisuperspace, not a covariant derivation of the clock's stress tensor;
Einstein's equation and baryon conservation stay premises; the reduction to L = N a^3 f(tau'/N) is CITED; the
share's value is an initial condition and 5.41 stays FITTED.
