# BHS1 addendum A3 — the static spherical vacuum with gamma_L F(Pi) kept (frozen criteria)

Committed ALONE, before any A3 script, Lean module or number. Carl's decision (2026-12-10): open addendum A3 to BHS1.
Information only: adopts nothing, changes no gate word, does not edit DRV1 or SKY1 files (a patch for DRV1's row S18 is
written instead). kappa = 1/2, 5.41 and L* stay POSTULATE-FITTED. Both footings; footings never pooled. Cold dark
energy is a gravitating field component.

## 1. The term (read from SKY1, not reinvented)

SKY1 `FROZEN_CRITERIA.md` section 2 (= QX17 RESULT.md:21, form (A)):

    S = Int sqrt(-g) { [R - 2 Lambda + 2 mu_K^2 (Q-1)^2]/(4K) + P.A - W(K|P|) - gamma_L F(Pi) + lambda n.P } + S_m
    Pi = D_m P^m (leafwise divergence) = nabla_m P^m - P.A  (SKY1 `sky1_derive.py`: Pi = divP - PA),
    gamma_L = K L*^2/2,  F = Pi_+^2/2 (raw), adopted blend F = b^2 f(Pi/b), b = rho_DE, f = A6 q^6 for q <= 1/2,
    q^2/2 for q >= 1, C^4 convex (decision of 2026-11-07, commit 71e4014cd5; LSB1).

BHS1's base reduction (origin d6ea60508f) and A1/A2 left gamma_L out.

## 2. Questions

- **S (stealth).** Is Schwarzschild-de Sitter on the Painleve-Gullstrand clock (Q = 1, A = 0, P = 0, charge 0) an exact
  solution of the full (A) with gamma_L != 0, for every L*, under both F forms?
- **E / H.** Do photon sphere / shadow (EHT CONSISTENT) and health (HEALTHY, c_0 = 0) survive?
- **J1.** Does the term change A1's NO JOINED SOLUTION (falling core, held law zone outside)?
- **J2.** Does it change A2's results (class-(W) shell family with free R; Lambda branch; moving body)?
- **S18.** Does DRV1 row S18's OPEN reason change?

## 3. Method

- **Sympy reduction.** BHS1's static ansatz (metric e^{2A}, e^{2B}, clock tau = q t + h(r), H = h') with P kept as a
  field: P^m = p(r) e^m, e the unit radial vector orthogonal to n. Reduced Lagrangian
  r^2 e^{A+B} [R/(4K) - Lambda/(2K) + mu_K^2 (Q-1)^2/(2K) + p sigma - W(p) - gamma_L F(Pi)], with
  Pi = (r^2 e^{A+B} p e^r)'/(r^2 e^{A+B}) - p sigma, W = w2 p^2 + w3 p^3, F = f2 Pi^2 + f3 Pi^3 + f6 Pi^6 (covers the
  raw branch and the blend's q^6 branch; F(0) = F'(0) = 0). EL in A, B, H, p. Substitute the stealth solution (both
  Painleve signs, symbolic M, Lambda, K, mu_K, gamma_L, w_i, f_i). Visibility: the gamma_L parts of the EL equations
  must be nonzero at p = eps p1(r) (the test can see the term), with the eps-scaling read off.
- **Numeric covariant re-check (40 digits).** In Painleve coordinates, compute Pi = h^{mn} nabla_m P_n covariantly for a
  test field p(r) on SdS and compare with the reduced Pi; on P = 0 it is 0.
- **Covariant argument (by hand).** Every EL contribution of sqrt(-g) gamma_L F(Pi) is a sum of F(Pi) times a tensor
  and derivatives of F'(Pi) times tensors (delta Pi is linear in the field variations). On P = 0, Pi = 0 everywhere.
- **Health.** The quadratic action about the stealth background gains gamma_L F''(0) (delta Pi)^2/2 with
  delta Pi = D.(delta P), independent of delta tau; cite SKY1 M1(i) (fallen-clock dispersion, omega = 0 double).
- **J1 (weak field, spherical).** Weak-field Lagrangian with P kept: |grad Phi|^2/(2K) + rho Phi + W - P.grad E +
  gamma_L F(Pi), Pi = div P - P.grad E. Sympy EL (Phi, psi, P). Then a sign argument at the interface (F' >= 0, F' = 0
  for Pi <= 0, F' continuous across the interface) and a numerical illustration.
- **J2.** Action cost of a class-(W) shell (upward jump of r^2 P) under F: integral of F(Pi) for a jump smoothed over
  width eps (expect ~ 1/eps); Lambda-branch window and moving-body (C) form re-read with the term.
- Lean module `BHS1/Stiff.lean`: algebra only (blend F'(0) = 0, the shell's 1/eps cost, the interface sign step, the
  f1 coupling rescale identity); MUTATE twin.

## 4. Controls

- **K0:** gamma_L = 0 gives back BHS1's reduced equations (same stealth residuals 0).
- **MUTATE:**
  - M-a: F with a constant term f0 != 0 (F(0) != 0): stealth with the same Lambda must fail (the test bites);
  - M-b: Lean twin `BHS1_A3_MUTATE.lean` with wrong statements (e.g. wrong-sign stiffness F' <= 0 passing the
    interface step) must exit 1.

## 5. Words

- S: **STEALTH SURVIVES** (for which gamma_L, which F) / **STEALTH BROKEN** (corrected solution X, perturbative or
  exact) / **NOT DECIDED**.
- E: EHT CONSISTENT / TENSION. H: HEALTHY / UNHEALTHY / UNDETERMINED.
- J1: **NO JOIN STANDS** / **JOIN OPENED**. J2: **SHELLS SURVIVE** / **SHELLS REMOVED**; Lambda branch PERSISTS /
  CHANGED / NOT RECOMPUTED; moving body UNCHANGED / CHANGED.
- Per item DERIVED / PROVED (Lean) / NUMERICAL / CITED / OPEN. S18: OPEN REASON CHANGES / UNCHANGED.

## 6. By-hand guess (before any code)

- **STEALTH SURVIVES for every gamma_L >= 0 (every L*), raw and blend.** P = 0 gives Pi = 0, and F(0) = F'(0) = 0, so
  every EL contribution of the term vanishes. A linear term f1 Pi would not break it either (its divergence part is a
  total derivative; its P.A part only rescales P.A, which is 0 here). Only a constant F(0) != 0 (a Lambda shift) does.
- E: unchanged (metric unchanged): EHT CONSISTENT. H: delta Pi involves delta P only, not delta tau, so c_0 = 0 is
  unchanged; the blend has F''(0) = 0 (no new quadratic term), the raw form adds a one-sided nonnegative term:
  HEALTHY (same qualifiers).
- J1: **NO JOIN STANDS.** A regular falling core has zero charge, so P = 0 and F'(Pi) = 0 there. F'(Pi) must be
  continuous at the interface (its derivative is bounded), so F' = 0 there; on the held side with P = 0 the P equation
  gives (F')' = -2 g_N < 0, which F' >= 0 forbids. Upward jumps of P are excluded (infinite F action), downward jumps
  lead to the same contradiction. But the A1 statement "held everywhere carries the law to the centre" changes: with
  gamma_L > 0 the held-everywhere solution is screened inside about L* (QX17C, LSB1) — the screen is the stiffness, not a
  join.
- J2: **SHELLS REMOVED** for gamma_L > 0 (an upward shell has Pi = +delta, F action ~ 1/eps -> infinity). Lambda branch
  PERSISTS in structure (gamma_L inactive where Pi <= 0: the window r_j >= r_pk has rho_ph < 0 and the exterior has
  Pi = 0), but its numbers are NOT RECOMPUTED (the held interior is stiffened inside about L*). Moving body UNCHANGED
  ((C) keeps its form with rho_ph = div[(1 + gamma_L F') P]; the deep tail k = 2 is the law).
- S18: OPEN REASON UNCHANGED (still a CAS step with no named postulate), with gamma_L now included; one open item
  narrowed (the weak-class free radius is gone for gamma_L > 0).
