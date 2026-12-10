# FPC1 addendum A2 RESULT — the screen as a Yukawa-subtracted response

Lane FPC1, addendum A2, 2026-12-10. Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate
word. kappa = 1/2, 5.41 and L* stay FITTED on the gate card. Footings never pooled. The cold component is cold dark
energy. Criteria: FROZEN_CRITERIA_A2.md (committed alone first).

**Scope (binding on every statement below).** m depends on direction relative to the host field (SKY1:
m = 1/(1+x0)^2 along, 1/(1+x0) across), so the isotropic 3-D formulas (Y3, Y4, Y5) are a model statement for one fixed
m, not the full anisotropic kernel. The per-direction factorisation (Y1) and the 1-D planar kernel exp(-|x|/lam)/(2 lam)
(Y2) are exact for SKY1's kernel. Linear regime only (host field dominates the body's own field; where it does not,
e.g. Pal 4 in a low host field, D10's nonlinear solve governs, SKY1).

## Words

| target | word | theorems |
|---|---|---|
| Y1 kernel is a Lorentzian | PROVED | `kernel_lorentzian`, `lam_sq`, `lam_pos`, `chi0_pos`, `lam_par_sq`, `lam_perp_sq` |
| Y2 planar Yukawa kernel | PROVED (positivity, ODE for x != 0, unit integral) | `planar_pos`, `planar_ode`, `planar_integral` |
| Y3 radial identities | PROVED | `u_hasDerivAt`, `up_hasDerivAt`, `deriv_u`, `u_radial_laplacian`, `yk_hasDerivAt`, `ykp_hasDerivAt`, `yk_radial` |
| Y4 screened excess field | PROVED | `gx_pos_lt`, `gx_le_inner`, `gx_ge_inner`, `gx_inner_limit`, `chi0_over_two_lam_sq`, `gx_inner_value`, `gx_deficit`, `gx_deficit_le`, `gx_deficit_tendsto` (helpers `f_bounds`, `f_le_half_sq`, `f_ge`, `tail_antitone`) |
| Y5 step as idealisation | PROVED (the two bounds; the step is not claimed exact) | `YukawaScreen`, `YukawaScreen.vs_step`, `lam_eq_Lstar_iff`; wired: `chainYukawa`, `chain_screen_yukawa` |
| Y6 what Yukawa does not do | PROVED | `Lstar_free`, `mass_bij`, `mass_renames_Lstar` |

The reading checked out: no factor, sign or m value in it was wrong. SKY1's m values were re-verified from SKY1.lean
(`lam_par` uses m = 1/(1+x)^2, `lam_perp` uses m = 1/(1+x)) and re-proved here as `lam_par_sq`
(lam^2 = L*^2/(2 x (x + 2))) and `lam_perp_sq` (lam^2 = L*^2/(2 x)).

What each says:
- Y1: m/(1 - m + (L^2 m/2) k^2) = chi0/(1 + lam^2 k^2), chi0 = m/(1 - m), lam = L sqrt(m/(2(1 - m))), for every k.
- Y2: s(x) = exp(-|x|/lam)/(2 lam) > 0, s - lam^2 s'' = 0 for x != 0, and the integral of s over R is 1.
- Y3: for u(r) = (1 - exp(-r/lam))/r, u'(r) = -(1 - (1 + r/lam) exp(-r/lam))/r^2 (r != 0), and for r > 0
  u'' + 2u'/r = -exp(-r/lam)/(lam^2 r); y(r) = exp(-r/lam)/r has y'' + 2y'/r = y/lam^2.
- Y4: with gx(r) = A/r^2 (1 - (1 + r/lam) exp(-r/lam)), A > 0: 0 < gx < A/r^2; gx <= A/(2 lam^2) at every r > 0 and
  gx -> A/(2 lam^2) as r -> 0+; chi0/(2 lam^2) = 1/L^2, so with A = G M chi0 the inner value is G M/L*^2 (SKY1's
  hedgehog); 1 - gx r^2/A = (1 + r/lam) exp(-r/lam), at most (1 + N) exp(-N) for r >= N lam (N >= 0) and -> 0 as
  r -> infinity.
- Y5: for a YukawaScreen (L* > 0, 0 < m < 1) and its step `toP14` (DRV1's P14Screen at the same L*): inside, at every
  r > 0, 0 < excess <= G M/L*^2, where the step says 0 for r < L*; outside, for r >= N lam,
  0 <= A/r^2 - excess <= (1 + N) exp(-N) A/r^2, where the step says the law for r >= L*. `lam_eq_Lstar_iff`: the
  Yukawa range equals the step radius only at m = 2/3; at the Sun lam is about 0.21-0.49 L* (SKY1's table), so the
  step's edge is not at the curve's range. `chain_screen_yukawa`: for any `FPC1.FirstPrinciples` FP and host m, the
  Yukawa screen at FP's L* has `toP14 = FP.screen` (the step T6 item (10) uses) and both bounds hold with FP's G.
- Y6: every L' > 0 carries a YukawaScreen; lam -> hbar/(lam c) is a bijection of (0, inf) onto itself; for fixed m
  each mass m_Y > 0 corresponds to exactly one L* > 0.

## Counts and axioms

`FPC1_A2.lean` compiles, exit 0 (3.3 s, peak RSS 3.0 GB). 37 theorems + 2 definitions with proof content (`toP14`,
`chainYukawa`) = 39 `#print axioms` lines, every one [propext, Classical.choice, Quot.sound]; 0 sorryAx
(`fpc1_a2_axioms.out`). Also 1 structure (`YukawaScreen`), 12 plain definitions, and 7 private helper lemmas (their axioms are covered by
the printed theorems that use them). No `sorry`, `axiom` or
`native_decide`; no ChainCert, no bare Mathlib. The compile prints one info-level "Try this: ring_nf" suggestion (a
`ring` closed by its normal-form fallback); no error, no warning. `FPC1.lean`, `FPC1_A1.lean`, `lakefile.toml`
unchanged.

## MUTATE (`fpc1_a2_mutate.out`, each file compiled separately against the scratch FPC1_A2 olean)

- A2-M1 (inner limit A/lam^2): FAILS, exit 1; the residual goal is 2 = 1.
- A2-M2 (u with exp(+r/lam) claimed to satisfy Y3(b)): FAILS, exit 1; the true derivative lemmas compile, the final
  identity leaves exp(r/lam) = exp(-r/lam).
- A2-M3 (Yukawa-cut force A/r^2 (1 + r/lam) e^{-r/lam} bounded by A/(2 lam^2) near 0): FAILS, exit 1; linarith cannot
  turn 1 - (1+t)e^{-t} <= t^2/2 into (1+t)e^{-t} <= t^2/2.
3/3 fail at the planted step.

## What the record already said about Yukawa (screen / L* hits of `git grep -il yukawa -- '*.md'`)

- SSG1 (closure_2026_11_30): the same kernel; screening "moves" each star's phantom into a cloud of size lambda that
  carries the law's total; Lean `yukawa_total` is the algebraic identity (2/L^2) lam^2 = nu/mu only. No real-space ODE,
  limit or bound in Lean before this addendum; Y2-Y5 are new.
- SKY1 / C6 (closure_2026_12_10): large-q limit 2/q^2 = the isotropic hedgehog G M/L*^2; lam = L* sqrt(m/(2(1-m))).
- ESM1 RECORD_CHECK (citing KT2): a gradient term gives a Yukawa kernel (1 - l^2 lap)^-1. ARA3: (1 - ell^2 grad^2)^n
  psi = Phi_N, n = 1 Yukawa, ell free and scanned. AZ9 / AZ10: Yukawa resolvent at Cassini (n = 1 NO VERDICT).
- RGR1 RECORD_CHECK: a Poisson factor (1 + l^2 k^2) gives phi = -(GM/r)(1 - e^{-r/l}), a Yukawa with alpha_Y = -1
  (another member, the Newtonian potential itself; lab bound l <= 38.6 um). Same subtracted form, different object.
- SFA1: the single-Yukawa (hedgehog) shape at ell = 0.09 pc exceeds the Mars line by 1,838 / 2,245.
- Mass-type Yukawas (a force cut beyond 1/mu): LSM1 M1 (L* = 1/mu_K, FORCED-BREAKS), DRV1 A7's khronon solve
  lap Phi - mu_K^2 Phi = 4 pi G rho_b (sign erratum recorded in deepseek_push FINISH), HSK1's "non-absorbable Yukawa
  part" at Mars, the DeepSeek MUT2 / MULTICOMB "yukawa" profile family and G13a's derived Yukawa ESD. These are the
  opposite sign of the screen's (MUTATE A2-M3).
- Hits on Standard-Model Yukawa couplings skipped.

**Record items that do not match this reading, flagged not resolved:** SSG1's RESULT gives a star's hedgehog as
G M/(nu L*^2), while SKY1/C6 and Y4 here give G M/L*^2 for the phantom excess. The factor 1/nu likely comes from
SSG1's variables (the star's field in units of the patch's own response); not reconciled here.

## The screen in one paragraph

In the linear regime the screen's FORM is a Yukawa-subtracted response, and it follows from the action's stiffness
term gamma_L F(Pi): SKY1's kernel is a Lorentzian in k, so the phantom source is chi0 times the baryon density smeared by
a Yukawa kernel of range lam, and a point mass's excess field rises from G M/L*^2 at the centre to the unscreened
G M chi0/r^2 far out. The radius step P14 is this curve's idealisation within the two bounds of Y5, not an exact
statement, and its edge (L*) is not the curve's range (lam). The LENGTH L* is still a measured coupling: nothing in the
form fixes it (`Lstar_free`, `T7b_X_Lstar_free`). Naming a Yukawa mass hbar/(lam c) renames L*, it does not fix it
(`mass_bij`, `mass_renames_Lstar`). The khronon-mass reading of L* (L* = 1/mu_K) is excluded by LSM1 M1 on the record's
mu_K bounds, and a mass term has the opposite sign anyway: it cuts a force beyond its range, while the screen
suppresses the excess inside it.

## Build commands (placeholders: <lean> = fable_independent_2026/lean_2026, <lane> = this folder, <scratch> = a
directory outside the repo)

From <lean>:
`LEAN_NUM_THREADS=2 lake env lean --root=<lane> -o <scratch>/FPC1.olean -i <scratch>/FPC1.ilean <lane>/FPC1.lean`
`LEAN_NUM_THREADS=2 LEAN_PATH=<scratch>:$(lake env printenv LEAN_PATH) lake env lean <lane>/FPC1_A2.lean`
`LEAN_NUM_THREADS=2 LEAN_PATH=<scratch>:... lake env lean --root=<lane> -o <scratch>/FPC1_A2.olean <lane>/FPC1_A2.lean`
`LEAN_NUM_THREADS=2 LEAN_PATH=<scratch>:... lake env lean <lane>/mutate/FPC1_A2_MUTATE_M<i>.lean` (i = 1, 2, 3).

## Departures

See DEPARTURES.md, section "Addendum A2" (DA2-1 to DA2-7; none weakens a target).
