# CNG2 — extending the conditional no-go from one scalar (CNG1) to every local, Lorentz-invariant scalar realisation of the law: N fields, Galileon terms, and vector fields in the decoupling limit

Lane `closure_2026_12_19/CNG2_lorentz_invariant_nogo`. Charter written **before** this lane's
scripts, Lean files, outputs or note, and committed alone. Information only; adopts nothing;
changes no gate word; **frozen v3s κ = 1/2 FITTED unchanged; footings never pooled; no
existing/tracked file edited.** Follows CNG1 (`closure_2026_12_19/CNG1_conditional_nogo_scalar`,
doi 10.5281/zenodo.25423011). CNG1 proved that every single-scalar realisation (class S) is
superluminal somewhere and named four escapes inside Lorentz invariance: multi-field,
Galileon / higher-derivative, vector, and bimetric. CNG2 tries to close the first three. It
reports any escape it finds rather than hiding it.

Working assumption (record convention): the law holds. Its deep regime g = √(g_N a0) holds for
every mass. The question is which relativistic fields can carry it.

## Part M — N scalars, first derivatives (class L_N)

**Class.** Real scalars φ_1..φ_N, L = −F(Y), Y_ab = ∇φ_a·∇φ_b − φ̇_aφ̇_b/c² (symmetric N×N),
F smooth on the cone where backgrounds live. Matter couples to one combination ψ = Σ c_a φ_a,
c ≠ 0, possibly alongside the metric's Newtonian part. **Healthy:** the time-kinetic matrix
A_ab = ∂F/∂Y_ab is positive definite on every background used (no ghost).

**Claims (mathematics).**

- **M1 (trial-mode dispersion).** Take a static background with spatial gradients
  ∇φ̄_a = g n_a r̂ (all gradients radial, as in a spherical solution; |n| = 1, g > 0). Take
  the trial polarisation δφ_a = n_a δ with propagation along r̂. Its dispersion is
  c²_trial = 1 + 2Y f''(Y)/f'(Y), Y = g², where f(Y) := F(Y·nnᵀ) is F restricted to the ray
  through the background in field space. Derived symbolically (sympy) from L for general F
  with N = 2, and for N = 3 on a random polynomial F.
- **M2 (trial bound).** With A positive definite, the largest squared speed of the coupled
  modes along r̂ is at least c²_trial, by the Rayleigh quotient of the generalised eigenproblem
  B v = c² A v. So c²_trial > 1 implies some mode is superluminal. Lean: if
  vᵀ(B − A)v > 0 for some v, then B ≤ A (all modes subluminal) fails. Finite-dimensional, no
  eigen-theory needed.
- **M3 (the deep regime forces growth along the ray).** If backgrounds realise a segment
  Y ∈ (0, Y₁) of the ray (premise P-U below), then the field equation plus the deep law give
  f'(Y) → 0 as Y → 0⁺, with f' > 0. Hence f' increases somewhere on (0, Y₁) (mean value
  theorem), f'' > 0 there, c²_trial > 1, and by M2 some mode is superluminal. Lean, for
  arbitrary f. The script also derives f'(Y) ∝ √Y·(1 + o(1)) from the field equation and the
  deep law, so c²_trial → 2 in the deep regime.

**Premise P-U (stated, tested, not assumed silently).** In the deep regime of a static
spherical solution, the field-space direction n of the gradients stays fixed along a segment of
the ray. Motivation: the deep law is scale-covariant (x → λx, g → g/λ), and a unique solution
then keeps n fixed. **Test:** solve the static spherical equations numerically for 2-field
families that realise the law (decoupled-sum, mixed-invariant, and det/trace forms; at least
6 families with matter coupled to φ_1 + φ_2). Report the rotation of n over the deep regime.
Also run an adversarial search (at least 200 random healthy 2-field F built to realise the law,
seed fixed) for a case where n rotates **and** every mode stays subluminal (max over radius of
the largest eigenvalue of A⁻¹B ≤ 1). One such case is a Part-M escape.

## Part G — Galileon and higher-derivative terms

**Class.** L = P(X) + Σ_{k=3..5} c_k L_k^Gal(φ), X = −½(∂φ)², with the standard cubic, quartic
and quintic Galileons (Nicolis, Rattazzi & Trincherini, PRD 79 (2009) 064036), constant c_k.

- **G1 (Galileons cannot carry the deep law).** On a static spherical background, each
  Galileon term enters the integrated field equation with a different power of r and of
  φ'. Insert the deep law φ' = √(GMa0)/r and require the equation for every M and r. Then each
  Galileon contribution has an (M, r) scaling distinct from the source term, so it must vanish
  or be asymptotically subdominant: the deep regime is carried by P(X), as in class S. Done
  symbolically.
- **G2 (fluctuation speeds with Galileons present).** On the deep background, compute the
  radial and angular fluctuation speeds of P(X) + Galileons from the quadratic action (sympy;
  cross-checked against the NRT 2009 static-spherical perturbation formulas). Claim to be
  tested: c_r² → 2 at large r, because the Galileon corrections fall off relative to P(X).
  Report c_r², c_Ω² against r for c_3, c_4, c_5 ∈ {−1, −0.1, 0, 0.1, 1} (units of the
  deep-regime scale). Any healthy grid point that stays subluminal at every r is a Part-G
  escape.

## Part V — vector fields (decoupling limit)

Generalised Proca (Heisenberg 2014; Allys, Peter & Rodríguez 2016) in the decoupling limit
A_μ → A_μ + ∂_μπ/m. The longitudinal mode π carries a P(X) + Galileon Lagrangian, so Part G
applies to it. One superluminal mode is enough (M2). **Premise P-DL:** the decoupling limit
captures the static deep regime. If the full Proca solution departs from the decoupling limit
in that regime, Part V is NOT EVALUABLE.

**Bimetric (BIMOND)** is not reduced in this lane. It is recorded as **NOT EVALUABLE / remaining
escape** unless its static scalar sector maps exactly onto class L_N. The lane does not claim to
close it.

## The premise for the no-go (same as CNG1)

**P-AADNR** (Adams, Arkani-Hamed, Dubovsky, Nicolis, Rattazzi, JHEP 10 (2006) 014): a
Lorentz-invariant effective theory whose fluctuations propagate superluminally around some
background cannot be the low-energy limit of a UV theory with the canonical analyticity
properties, perturbative string theory included. It is a hypothesis of the Lean theorem, never
an axiom. The objections are restated with equal weight: Drummond–Hathrell / Hollowood–Shore,
Babichev–Mukhanov–Vikman, and non-analyticity at Y = 0. Galileon-specific: Galileon
superluminality is itself the subject of the same debate (de Rham & Tolley and others argue
for resolutions). The result says so.

## Verdict words

- **CNG2-LORENTZ-NOGO**: M1–M3 hold, P-U holds on every tested family and the adversarial
  search finds no escape, G1 holds and G2 gives superluminality somewhere on every healthy grid
  point, and Part V reduces to G. Allowed statement: "Under P-AADNR (and P-U, P-DL), no local
  Lorentz-invariant realisation of the law by scalars (any number, Galileon terms included) or
  by a generalised Proca vector has a UV completion with an analytic S-matrix, perturbative
  string theory included." Always with the premises and the remaining escapes named
  (Lorentz-violating, media, non-local, BIMOND), never shortened to "string theory is
  excluded".
- **CNG2-PARTIAL**: Part M holds but G or V is NOT EVALUABLE or P-U fails on some family
  without a found escape. State exactly which classes are covered.
- **CNG2-ESCAPE**: a healthy covered realisation of the law is found that stays subluminal
  everywhere. Report it in full. It weakens the CNG1 statement's reach and is published as such.
- **NOT EVALUABLE**: M1 cannot be derived symbolically.

## Deliverables

- `cng2_lorentz_nogo.py`: M1 (sympy, N = 2 general and N = 3 random), the M3 asymptotics, the
  P-U family solves and adversarial search (seed fixed), G1, G2 grid, the V reduction;
  `cng2_results.json`; exit 0 only if every registered check runs. The word is computed, not
  hard-coded.
- **Mutation** (`CNG2_MUTATE=1`, separate outputs): replace the deep law by φ' ∝ r⁰ (no deep
  regime, f' → const) for Part M, and flip c_3's sign convention in Part G's speed formula. The
  M3 bite line (some c²_trial > 1 on the deep segment) must fail; exit 1.
- `LorentzNoGo.lean`: M2 (trial bound, finite-dimensional quadratic forms), M3 for arbitrary f
  (f' > 0, f' → 0 at 0⁺ ⇒ ∃ξ, f''(ξ) > 0), the trial-speed identity, and the conditional theorem
  with P_AADNR and P_U as explicit hypotheses. No `axiom` declarations; `#print axioms` captured.
  `LorentzNoGo_MUTATE.lean` (M3 without f' → 0; the no-go without the premise) must fail to
  build.
- `CNG2_RESULT.md`.
