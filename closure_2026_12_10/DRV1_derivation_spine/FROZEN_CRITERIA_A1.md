# DRV1 addendum A1 — formalize the four numerical gaps (frozen criteria, 2026-12-10)

Committed ALONE, before any A1 Lean module, script or number. Base: `FROZEN_CRITERIA.md` (origin ad4a23c102) and DRV1's
result (origin a637abd069). A1's departures go in `DEPARTURES.md` under the heading "A1".

Opened on Carl's decision (2026-12-10): formalize the four steps the record does numerically. Information only;
adopts nothing; changes no gate word. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Cold dark energy is a
gravitating field component.

## 1. Read before this file (not blind)

The record's material for each step was read before freezing:
- GTL3 (`GTL3.lean`, `gtl3_sympy_g8a.*`), H2N5 (`RESULT.md`), SV2 (`SV2_causality.lean`);
- KM (`KM_khronon_momentum.lean`) and KM3 (`KM3_chk_one_pn.*`);
- CO1 (`co1_linear.py`, `co1_linear.out`: CLASS at the B2 best fit, omega_d 0.1209, omega_b 0.02236 / 0.02234).

No A1 number exists.

## 2. Scope and words per step

Each step gets exactly one word:
- **PROVED**;
- **PROVED (PARTIAL: <the exact residual>)**;
- **NOT FORMALIZED (<the precise Mathlib gap>)**.

New Lean goes in the `DRV1` library as new modules, appended to the existing linear import chain. Same hygiene as
DRV1:
- `lake build DRV1` passes, peak RSS under 6 GB;
- `#print axioms` shows only Lean's three axioms;
- no `sorry`, no `native_decide`, no physics `axiom`;
- MUTATE twins with failure sets predicted before the run;
- Python regressions of the record's numerics against every new closed form, at 1e-12 where a closed form exists.

### S14b — khronon / light-cone health (G8)

**Target:**
- G8a: the FRW scalar kinetic matrix on the beta = 0 route (entries non-negative; sigma eliminated; the effective
  coefficient positive), K'' = 2 mu_K^2 >= 0, and the Minkowski tensor sector (positive kinetic term,
  omega^2 = k^2);
- G8c: criterion B's causal ordering (tau advances along future causal displacements; chains cannot close) and
  criterion A's FAILS content;
- G8b: a discretised positivity chain in the H2N5 sense, as far as it is re-proved here.

**Residual expected:**
- G8b's continuum hypotheses (H2N5's H-W, H-R, H-T). Mathlib has no Sobolev spaces with boundary conditions, no
  closed quadratic forms, and no Friedrichs extension.
- The Minkowski scalar sector and non-FRW backgrounds (C5's WKB numerics).

**Regression:** GTL3's sympy strings (KinB, Gy, Vss, the effective coefficient, the tensor coefficients) against the
Lean closed forms on a random grid, at 1e-12.

**MUTATE:** flip K'' = 2 mu_K^2 to -2 mu_K^2, i.e. the K(Q) sign. Predicted to fail exactly the theorems that use
the sign of K''.

### S12d — PPN gamma and beta at post-Newtonian order (G3)

**Target:**
- the static linear solution phi = psi = 8 pi G rho / (k^2 (alpha_c - 2)), so gamma = 1 and G_N = G / (1 - alpha_c/2);
- beta = 1 from KM3's O(m^2/r^2) static equations, with the gamma = 2 control giving beta = 3/2;
- the PPN read-off: g_00 = -(1 - 2U + 2 (1 + b) U^2) gives beta = 1 + b;
- the BPS-form alpha_2 = alpha_c (alpha_c - c_2)/(2 c_2), and its difference from the FJ form;
- Nordtvedt eta_N and Mercury's (2 + 2 gamma - beta)/3 = 1;
- the law sector inside the screen contributes exactly 0 to gamma - 1 and beta - 1 (Newton exactly), and outside
  at most a0/g_N.

**Residual expected:** deriving the 1PN and 2PN static field equations from the action (tensor calculus and
symbolic variation; KM3's sympy), unless DRV1 can state them. Mathlib has no Lorentzian-metric curvature calculus
usable for this.

**Regression:**
- KM3's stored alpha_1, alpha_2, eta_N rows against the Lean closed forms, at 1e-12 relative;
- KM3's printed O(e^2) equations against the Lean hypotheses, symbolically at random points, at 1e-12.

**MUTATE:** gamma = 2 exterior, i.e. replace the c1 = 1 instance by c1 = 2. Predicted to fail exactly the beta = 1
theorem(s).

### S10c — the non-spherical (disc) field equation (G10, G11, G12, G16)

**Target (the strongest honest lemmas):**
- (a) Planar slab: the exact QUMOND solution of the 1-D problem is the algebraic law g = nu(g_N/a0) g_N, under the
  symmetric boundary condition. This is the vertical field near a disc; G16 uses it.
- (b) Infinite cylinder: the exact solution is the law, under axis regularity.
- (c) The general 3-D pointwise phantom identity: div[(nu - 1) g_N] = (nu - 1) div g_N + grad nu . g_N. Stated with
  the derivatives as hypotheses, together with the condition under which the disc phantom can be negative.
- (d) The QUMOND field as the L^2 orthogonal projection of nu g_N onto gradient fields:
  - ||g|| <= ||nu g_N||;
  - <g, nu g_N> = ||g||^2;
  - the curl part is orthogonal.

  This is proved in an abstract Hilbert space, given the Helmholtz projection as a hypothesis.

**Residual expected:** existence and uniqueness of the 3-D QUMOND Poisson problem for a general axisymmetric disc,
and the identification of the curl field. Mathlib has no Newtonian potential, no Poisson theory on R^3, and no
Helmholtz-Hodge decomposition on L^2(R^3).

**Regression:** the slab and cylinder closed forms against the graders' law (already T1), and an exact 1-D slab
check, at 1e-12 where exact.

**MUTATE:** drop the symmetric boundary condition (g(0) = g_N(0) = 0) in the slab. Predicted to fail exactly the
slab theorem.

### S13d — CMB perturbations (G14)

**Target:**
- the linear fluid equations (conformal Newtonian gauge) for a component with (w, c_s^2, linear coupling eps). At
  w = 0, c_s^2 = 0, eps = 0 they reduce exactly to CDM's;
- with the clock dust's c_s^2 <= 1e-9 (L297's cold face), the pressure term is bounded by c_s^2 k^2 |delta|;
- the linear coupling vanishes by Y-gating;
- the Poisson source is rho_b (delta_b + X delta_c);
- the Einstein-de Sitter growth modes t^(2/3) and t^(-1) solve the growth equation (real analysis);
- the cold reference is CDM with omega_c = X omega_b.

**Residual expected:** the photon / neutrino Boltzmann hierarchy, recombination and the line-of-sight projection.
Mathlib has no existence theory for the infinite ODE hierarchy and no spherical Bessel functions; CLASS / CAMB do
it numerically. Also the fit of X itself.

**Regression:** CO1's stored best fit omega_d / omega_b against X = 5.41. This is information, not 1e-12 (X is
fitted, and the ratio is a fit's output). The words state that no 1e-12 closed form exists for the Boltzmann
numerics.

**MUTATE:** c_s^2 = 0 replaced by c_s^2 = 1/3. Predicted to fail exactly the CDM-reduction theorem(s).

## 3. Spine word after A1

- **SPINE COMPLETE** only if every gap in `SPINE.md` closes.
- The gaps A1 does not address remain: the Euler-Lagrange variation, the Bianchi step, rule 6, and the screen's key.
  So the expected word stays **SPINE PARTIAL**.
- The counts (PROVED / PARTIAL / NOT FORMALIZED) are recomputed in `SPINE.md` and `RESULT.md`, verdict first.
