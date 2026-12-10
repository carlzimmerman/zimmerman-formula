# FPC1 addendum A13 (INT) — the background on an interval, with a matter witness (FROZEN CRITERIA)

Lane FPC1, addendum A13, 2026-12-10. Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate
word. kappa = 1/2, 5.41 and L* stay FITTED. The cold component is cold dark energy. Committed alone, before any A13
Lean file exists. No existing file is edited.

## The gap

`FPC1.EinsteinFRW` (FPC1_A1.lean) asks for a > 0 and Einstein's equation at EVERY real time. A flat universe with
positive matter density has a big bang, so for a universe with matter that premise cannot be met; the only witness in
the lane (`EinsteinFRW.consistent`) is de Sitter with n = 0.

## Lean targets (`FPC1_A13.lean`, namespace FPC1A13, imports FPC1_A1 and named Mathlib modules only)

- I1 (the defect): for every `E : FPC1.EinsteinFRW G H0 X`, `¬ (0 < E.n 0)`. Both signs of rho_L are attempted
  (rho_L >= 0: a' keeps one sign and |a'| is bounded below on one half-line; rho_L < 0: a'' < 0 everywhere). If only
  one sign closes, the theorem carries that hypothesis and the other case is reported NOT PROVED (argument NOT IN LEAN).
- I2 `EinsteinFRWOn I G H0 X`: A1's fields with every `∀ t` restricted to `t ∈ I`, `efe` and `matter_conserved` for
  every point y with `y 0 ∈ I`, plus `IsOpen I`, `IsPreconnected I`, `0 ∈ I`. `Set.Ioi tb` (tb < 0) instantiates it.
- I3 A1's theorems on I: matter derivative, `rhoL_const` (t ∈ I), `rhoL_deriv_zero`, `conserved`, `friedmann`,
  n t = n 0 / a t^3, `a0_const`, `rhoCrit_total`; a Prop `T8BackgroundOn` with exactly the background conjuncts of
  `T8Holds` and the two background lines of `T6Holds`, each `∀ t ∈ I`, proved from `EinsteinFRWOn`. ELV1's
  Christoffel / Ricci / Einstein / Bianchi computations are localised to I (they use only the germ of a at y 0);
  the global `Background` is not used for a universe with matter.
- I4 `consistentOn_matter`: G > 0, X >= 0, rho > 0, m > 0 give tb < 0 and `E : EinsteinFRWOn (Set.Ioi tb) G H0 X`
  with `E.n 0 = m`, `E.ρL 0 = rho`; a^3 = (M/rho) sinh^2(beta (t - tb)), M = (1+X) m, beta = sqrt(6 pi G rho),
  a(0) = 1; Einstein's equation verified in ELV1's form, all sixteen components. Fallback (pure dust, rho_L = 0) only
  if this fails, reported plainly, with the Lambda case NOT PROVED.
- I5 every global `EinsteinFRW` restricts to `EinsteinFRWOn Set.univ`.
- MUTATE twins (each must FAIL on the planted claim, not on an import error): I-M1 a global `EinsteinFRW` with
  n 0 = 1 claimed to exist (inside the proved rho_L case if I1 is partial); I-M2 rho_L claimed constant on a
  non-connected open set without the connectedness field; I-M3 the I4 witness with a^3 proportional to sinh (not
  sinh^2) claimed to satisfy Einstein's equation. Output `fpc1_a13_mutate.out`.
- `#print axioms` of every declaration into `fpc1_a13_axioms.out`: only propext, Classical.choice, Quot.sound;
  sorryAx = NOT PROVED; no sorry, axiom, native_decide. `build_a13.sh <temp dir>` rebuilds from source.

## The word

BACKGROUND ON AN INTERVAL PROVED (with a matter witness) iff I2, I3, I4 (dust + Lambda) and I5 hold with standard
axioms, 0 sorryAx, and all three twins fail; I1 is reported beside it as PROVED / PROVED for rho_L >= 0 only / NOT
PROVED. Otherwise PARTIAL, with the exact list of what failed.

## Stated in the result whatever the word

The earlier master theorem's background premise is met only by a universe with no positive matter density; nothing it
proved is false, but for a universe with matter it was empty; the interval form replaces it. kappa = 1/2, 5.41 and
L* stay FITTED.
