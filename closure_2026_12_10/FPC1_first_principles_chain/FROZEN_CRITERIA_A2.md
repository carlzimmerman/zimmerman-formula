# FPC1 addendum A2 — the screen as a Yukawa-subtracted response (FROZEN CRITERIA)

Lane FPC1, addendum A2, 2026-12-10. Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate
word. kappa = 1/2, 5.41 and L* stay FITTED on the gate card. Footings never pooled. The cold component is cold dark
energy. Committed alone, before `FPC1_A2.lean` exists.

## Question

Test the reading "the screen is a Yukawa form" against SKY1's linear kernel chi/rho = m/(1 - m + q^2 m/2), q = k L*
(SKY1 `kernel_q0`, `pole_iff`, `lam_par`, `lam_perp`), and where it holds, put it beside DRV1's `P14Screen` (the radius
step, a stand-in) in the first-principles chain. The reading: chi(k) = chi0/(1 + lam^2 k^2), chi0 = m/(1 - m),
lam^2 = L*^2 m/(2(1 - m)); a Lorentzian in k is a Yukawa in space; for a point mass with one fixed isotropic m the
extra potential is -G M chi0 (1 - exp(-r/lam))/r and the extra field is
g_x(r) = (G M chi0/r^2)(1 - (1 + r/lam) exp(-r/lam)): G M/L*^2 at r -> 0 (SKY1's hedgehog), the unscreened linear
response at r -> infinity. The Yukawa is SUBTRACTED from 1/r: the suppression is inside lam, not beyond it.

Scope, stated in every file: m depends on direction relative to the host field (SKY1: 1/(1+x0)^2 along, 1/(1+x0)
across), so the isotropic 3-D formula is a model statement for one fixed m, not the full anisotropic kernel. The
per-direction factorisation and the 1-D (planar) kernel exp(-|x|/lam)/(2 lam) are exact for SKY1's kernel. Linear
regime only (host field dominates the body's own field).

## Targets (Lean, `FPC1_A2.lean`; each PROVED or NOT PROVED)

- Y1 `kernel_lorentzian`: 0 < m < 1, L > 0, all real k: m/(1 - m + (L^2 m/2) k^2) = chi0/(1 + lam^2 k^2) with
  lam = L sqrt(m/(2(1 - m))), lam^2 = L^2 m/(2(1 - m)); with m = 1/(1+x)^2 and 1/(1+x) (SKY1's values, re-verified from
  SKY1.lean) lam^2 = L^2/(2 x (x + 2)) and L^2/(2 x).
- Y2 (1-D, exact): s(x) = exp(-|x|/lam)/(2 lam): s > 0; s - lam^2 s'' = 0 for x != 0; integral 1 over R, or (if the
  integral does not go through cleanly) the one-sided limits of s' at 0 differ by -1/lam^2.
- Y3 (3-D radial, isotropic m): u(r) = (1 - exp(-r/lam))/r, r > 0: (a) HasDerivAt u (-(1 - (1 + r/lam) exp(-r/lam))/r^2) r;
  (b) u'' + 2 u'/r = -exp(-r/lam)/(lam^2 r); y(r) = exp(-r/lam)/r satisfies y'' + 2 y'/r = y/lam^2.
- Y4 gx(r) := A/r^2 (1 - (1 + r/lam) exp(-r/lam)), A > 0: (a) 0 < gx r < A/r^2 for r > 0; (b) gx r <= A/(2 lam^2)
  for r > 0 and gx -> A/(2 lam^2) as r -> 0+; chi0/(2 lam^2) = 1/L^2 (so with A = G M chi0 the bound is G M/L^2);
  (c) 1 - gx r r^2/A = (1 + r/lam) exp(-r/lam), <= (1 + N) exp(-N) for r >= N lam, N >= 0, and -> 0 as r -> infinity.
- Y5 `structure YukawaScreen` (Lstar > 0, 0 < m < 1; lam, chi0 defined) and one theorem against `DRV1.P14Screen`'s step
  for the linear excess A/r^2: inside (every r > 0) the Yukawa excess is <= G M/L*^2 where the step says 0; outside
  (r >= N lam) it is within the fraction (1 + N) exp(-N) of A/r^2 where the step says equal. The step is not claimed
  exact.
- Y6: for every L' > 0 a YukawaScreen with Lstar = L' exists (L* free); lam -> m_Y = hbar/(lam c) is a bijection of
  (0, inf) onto (0, inf) for fixed hbar, c > 0: naming a mass renames L*, it does not fix it.

Every theorem: `#print axioms` into `fpc1_a2_axioms.out`; only propext, Classical.choice, Quot.sound; any sorryAx =
NOT PROVED. No `sorry`, `axiom`, `native_decide`. Imports: targeted Mathlib analysis modules and `DRV1.Rules`; never
ChainCert, never bare Mathlib.

## MUTATE (`mutate/FPC1_A2_MUTATE_M1..M3.lean`, compiled separately, each must FAIL; `fpc1_a2_mutate.out`)

- A2-M1: the inner limit claimed to be A/lam^2.
- A2-M2: u with exp(+r/lam) claimed to satisfy Y3(b).
- A2-M3: the mass-term sign: A/r^2 (1 + r/lam) exp(-r/lam) (a Yukawa-cut force) claimed bounded by A/(2 lam^2) near 0.

## Record check

Before results: `git grep -il yukawa -- '*.md'`; hits on the screen or L* listed in RESULT_A2.md. If the real-space
statement is already in Lean, cite it and wire it in. Any error in the reading (factor, sign, SKY1's m) is proved
correctly and recorded as a departure.
