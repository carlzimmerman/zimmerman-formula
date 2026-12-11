# SOB1 addendum A7: frozen criteria (existence for S2b on R^3, the renormalised route)

Carl's decision (2026-12-11). This file is committed alone, before any A7 Lean.
- Information only: it adopts nothing, changes no gate word, and edits no DRV1 / ELV1 / ELV2 file.
- kappa = 1/2, X = 5.41 and L* stay FITTED.
- Inputs are treated as data: Neon's proposal (as pasted) and DeepSeek SPINE3 (0a081dc8fc). Every statement below is
  proved here, not taken from them.

## Pre-analysis, by hand, before any Lean

- **Exact identity.** For any radial flux A(p) = h(|p|) p on a real inner-product space, with x = |a| and y = |a+b|:

      <A(a+b) - A(a), b> = (h(x) + h(y)) |b|^2 / 2 + (h(y) - h(x)) (y^2 - x^2) / 2.

  Consequence: if h >= 0 is nondecreasing, the left side is at least (h(x) + h(y)) |b|^2 / 2. This needs no
  integral in t.
- **Neon's 1/10 inequality.** Take h = id: (|a+b|(a+b) - |a|a).b >= (x + y)|b|^2/2 >= (|a| + |b|)|b|^2/4, because
  x + y >= max(x, |b|). So the 1/10 claim is TRUE with 1/4.
  - Neon's intermediate claim int_0^1 |a + t b| dt >= (|a| + |b|)/10 is also true: a random search finds a minimum
    ratio of about 0.16. It is not needed and not formalised.
  - The sharp constant in the inequality is about 0.325 (numerical, not claimed).
- **SPINE3.** For A = 2|p|p the identity gives <A(a+b) - A(a), b> >= |b|^3, attained at a = -b/2. SPINE3's
  `strong_monotone` coefficient is 2(2 - sqrt2) Phi3 = 0.781 |b|^3. That is true but not sharp for monotonicity.
  SPINE3's sharp claim concerns the Bregman divergence, which is not checked here.
- **Form B** has h(s) = s/(a0 + s) (`gB`). The identity gives
  <gB(a+b) - gB(a), b> >= (1/2) h((|a| + |b|)/4) |b|^2 >= (1/2) min((|a| + |b|)/(8 a0), 1/2) |b|^2.
  So the coercive modulus is cubic, |b|^3/a0, at small gradient and quadratic, |b|^2, at large gradient.
  - Neon's |grad u|^3 term does NOT survive at high gradient: <gB(b), b> = |b|^3/(a0 + |b|) <= |b|^2.
  - Form B's natural space is the Orlicz-Sobolev space of fB (cubic near 0, quadratic at infinity), not Neon's W.
- **Monopole weight.** |grad Phi_0| = k r/(R0^2 + r^2) with k = sqrt(G M a0). This vanishes at the origin, so the
  weighted term Neon writes as int |grad u|^2/<r> is not supplied pointwise near r = 0. Locally the gradient term
  (cubic or quadratic) still controls the region, but only through Hoelder on a bounded set, not pointwise.
- **Hardy and Poincare.**
  - In t = ln r, the l = 0 mode needs int_0^T v^2/(1+t)^2 <= 4 int_0^T v'^2 for v(0) = 0. This is 1-D Hardy with
    the log weight; it matches the source condition's (1 + ln_+).
  - The l >= 1 modes need the S^2 gap l(l+1) >= 2. These bound the source functional on the space; they are not
    needed for the coercivity itself.

## Words

Sub-claims, each CONFIRMED / REFUTED:
- N1: the 1/10 inequality.
- N2: Neon's W, with its |grad u|^3 term, as form B's space.
- N3: the pointwise 1/<r> weight from Phi_0.
- S1: SPINE3's strong monotonicity coefficient (true or false).

Overall word for S2b existence on R^3:
- EXISTENCE ON R^3 MODULO <named theorem>, only if every step other than one named classical theorem is proved
  here;
- OPEN (which step);
- REFUTED (which claim), if the route itself is false.

The lead expects OPEN (function-space step): W as a reflexive Banach space carrying form B's operator, plus the
source bound. These need Sobolev / Orlicz spaces on R^3 and completeness of spherical harmonics, none of which are
in Mathlib. Browder-Minty is named as one Prop with its locator, marked UNREAD unless a copy is read.

## Targets (Lean module `SOB1/Renorm.lean`, namespace `SOB1.RN`)

- **R1 `radial_identity`**: the exact identity above, on any real inner-product space.
- **R2 `radial_lower`**: h >= 0 and nondecreasing on [0, inf) give the lower bound (h(x) + h(y)) |b|^2/2.
- **R3 `neon_ineq`**: the bound (1/4)(|a| + |b|)|b|^2. Corollary `neon_tenth`: the 1/10 form.
- **R4 `deepMOND_strong`**: <2|a+b|(a+b) - 2|a|a, b> >= |b|^3. Plus `deepMOND_sharp`: equality at a = -b/2.
- **R5 `formB_lower`**: <gB(a+b) - gB(a), b> >= (1/2) min((|a| + |b|)/(8 a0), 1/2) |b|^2.
- **R6 `formB_quadratic`**: <gB b, b> <= |b|^2. Plus `formB_no_cubic`: for every kappa > 0 there is b in E3 with
  <gB b, b> < kappa |b|^3.
- **R7 `monopole_grad`**: Phi_0(x) = (k/2) log(R0^2 + |x|^2) has |fderiv Phi_0 x| = k|x|/(R0^2 + |x|^2), which is 0
  at x = 0.
- **R8 `hardy_1d`**: v differentiable with continuous v', v(0) = 0, T >= 0 give
  int_0^T v^2/(1+t)^2 <= 4 int_0^T v'^2.
- **R9 `sphere_gap`**: sum over l in s, l >= 1, of l(l+1) c_l >= 2 sum c_l, for c >= 0. This is the eigenvalue step
  only; the spherical-harmonic expansion itself is not in Mathlib.
- **R10 `coercive_integral`**: integrated R5 on E3, for integrable fields.
- **Prop `BrowderMinty`**: on a reflexive real Banach space, a monotone, hemicontinuous, coercive T : X -> X* is
  onto. Intended locator: Zeidler, Nonlinear Functional Analysis and its Applications II/B (1990), Theorem 26.A
  (Browder-Minty). UNREAD. It is NOT used to claim existence on R^3, because the function-space step is not built.

## Hygiene and MUTATE

- Lean: zero sorry, standard axioms only.
- Build: `LEAN_NUM_THREADS=2 lake build SOB1`, peak RSS <= 6 GB. The lakefile is not edited.
- MUTATE twins:
  - **M-neon**: 1/4 -> 1/2 (false: a = -b/2).
  - **M-formB**: 8 a0 -> a0/8 (false: a = 0, small b).
  - **M-hardy**: 4 -> 3 (the proof is expected to fail; the statement is false for large T by the sharpness of the
    Hardy constant, which is not proved here).
  - **M-mono**: R2 without monotonicity (the proof is expected to fail).
- The DRV1 patch goes in `SOB1_SPINE_PATCH.md` (section A7) and is not applied.
