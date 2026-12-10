# DRV1 addendum A2 — drive the spine toward SPINE COMPLETE (frozen criteria, 2026-12-10)

Committed ALONE, before any A2 Lean module, script or number. Base: `FROZEN_CRITERIA.md` (ad4a23c102),
`FROZEN_CRITERIA_A1.md` (eb88293e48), the spine as of origin 91e07a370e (ELV1 patches 1 and 2 applied). A2's
departures go in `DEPARTURES.md` under the heading "A2".

Opened on Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2 and 5.41
FITTED. Footings never pooled. Cold dark energy is a gravitating field component. ELV1 works gap (i) (general domains,
field nulls) in its own modules; A2 edits no ELV1 file and may import the `ELV1` library.

## 1. Read before this file (not blind)

Read before freezing: KM3 (`KM3_chk_one_pn.py`: the reduced static Lagrangian
r^2 e^(n + zeta) [-(4 lap zeta + 2 zeta'^2) + alpha_c n'^2] and its sympy Euler-Lagrange series), KM1's linear system
(`KM_khronon_momentum.lean`), GTL3 / H2N4 / H2N5 (G8b chain), ELV1's `Variation.lean` statement list, Mathlib's
`InnerProductSpace/Laplacian.lean` and `Harmonic/Basic.lean` (definitions only; no mean-value property, Liouville
theorem or Newtonian potential on R^n), FORM6's rule 6 and the screen's statement. No A2 number exists.

## 2. Status words (A2 adds one)

- **PROVED**; **PROVED (PARTIAL: exact residual)**; **NOT FORMALIZED (precise Mathlib gap)** — as A1.
- **POSTULATE** / **POSTULATE-FITTED** — a named premise. A2 marks those the action does not derive as
  "physics not derived by the action".
- **COMPLETE-WITH-NUMERICS** (new, defined here before any grading): a step that is the numerical integration of
  equations PROVED in Lean, where a regression test shows that the code integrates exactly those proved equations
  (right-hand sides agree with the Lean closed forms at relative 1e-12 on a random grid, and the code's output is
  reproduced by an independent integration of the proved equations at the code's own stated tolerance). The proved
  equations must be cited. A code whose right-hand sides cannot be extracted and compared (e.g. compiled CLASS / CAMB
  internals) does NOT qualify.

**SPINE COMPLETE** iff every row of `SPINE.md` section 1 is PROVED, COMPLETE-WITH-NUMERICS, POSTULATE or
POSTULATE-FITTED, i.e. complete relative to the named postulate list. Otherwise **SPINE PARTIAL**, with the rows that
block it named.

## 3. Items, in order, with targets, expected residuals and MUTATE

### (iv) S12d — PN field equations from the action

Target:
- static slices: K_ij = 0, so the K_ij K^ij - (1 + c_2) K^2 terms and their first variation vanish;
- the conformally flat spatial curvature: for gamma_ij = e^(2 zeta) delta_ij, the Ricci scalar computed from the
  Christoffel symbols in coordinates (Fin 3 sums, pointwise jets) is R3 = -e^(-2 zeta) (4 lap zeta + 2 |grad zeta|^2);
  a_i a^i = e^(-2 zeta) |grad n|^2 for N = e^n;
- the radial reduction: for radial functions lap = f'' + 2 f'/r (pointwise jet algebra);
- integration by parts: KM3's Lagrangian equals r^2 e^(n+zeta) [4 n' zeta' + 2 zeta'^2 + alpha_c n'^2] plus a total
  derivative, so both have the same Euler-Lagrange equations;
- the Euler-Lagrange equations of the first-order Lagrangian, and their O(e), O(e^2) coefficients on the ansatz
  n = -e m/r + e^2 b m^2/r^2, zeta = e c1 m/r + e^2 d m^2/r^2: O(e) vanishes identically and O(e^2) is
  (m^2/r^2) * DRV1.eqN / eqZ (A1's KM3 forms), so `beta_one` now rests on derived equations;
- the static linear (KM1) equations as the O(e) part of the same Lagrangian with a point / smooth source, giving
  `static_linear`'s system.
Residual expected: the step from the covariant action to N sqrt(gamma)[R3 + alpha a^2] in the static, shift-free,
K = 0 sector (the ADM split itself), and the matter coupling term's form. Name them if they stay.
MUTATE: the R3 coefficient 2 |grad zeta|^2 -> 3 |grad zeta|^2. Predicted: the curvature theorem and every theorem
that uses it fail (listed in the script before the run).

### (vi) S14b — Minkowski scalar sector; G8b chain

Target:
- KM1's linear system as the Euler-Lagrange equations of a symmetric quadratic form in (phi, s, psi) (the symmetry is
  proved); eliminating the two constraints (phi, s) gives the reduced scalar Lagrangian
  A omega^2 - B k^2 with A = (8 + 12 eps)/eps, B = 4 (2 - alpha)/alpha (alpha = r eps); no ghost (A > 0) and no gradient
  instability (B > 0) for eps > 0, 0 < alpha < 2; mode speed c_s^2 = eps (2 - alpha) / (alpha (2 + 3 eps)), which is
  the vanishing of KM1's determinant Delta; the tensor speed from A1 (omega^2 = k^2).
- G8b: restate H2N5's multi-cell discretised chain in Lean on this spine (matrices; inverse antitonicity), if it
  compiles with targeted imports under the memory cap; else keep it cited.
Residual expected: the quadratic action's derivation from the covariant action (KM1's sympy), the sign convention of
the quadratic form (fixed by the matter coupling -rho Phi), G8b's continuum hypotheses H-W, H-R, H-T (Sobolev spaces,
closed forms, Friedrichs extension: not in Mathlib).
MUTATE: flip the sign of eps (eps -> -eps in the health hypothesis). Predicted: the no-ghost theorem fails.

### (ii) S10c-disc — 3-D existence and uniqueness

Target: the Newtonian potential of a compactly supported C^2 density solves Poisson's equation (convolution with
1/|x|, differentiation under the integral), then QUMOND existence as two Poisson solves; uniqueness on R^3 with decay
(Liouville or an energy argument).
Residual expected: Mathlib has the Laplacian and the definition of harmonic functions on inner-product spaces, but no
Newtonian potential, no mean-value property or Liouville theorem on R^n, and no Green's identities on R^3; the item
is expected to stay PROVED (PARTIAL) unless a self-contained proof fits in the lane. Whatever is proved is stated
exactly (e.g. the algebraic reduction of QUMOND to two Poisson problems; uniqueness of decaying harmonic functions if
reached).
MUTATE: as fits the proved statement, predicted in the script before the run.

### (vii) S16 rule 6 and (viii) S12b the screen — postulates with exact statements

Target: state P16 and P14 as exact Lean structures that the action does not derive, labelled "physics not derived by
the action":
- P14: a screen length L* > 0 and the key r < L* (radius form); the field is g_N inside and the law outside.
- P16: v*(z) = v*(0) H0 / H(z); a radius R_3 > 0 (a fitted fraction of R_fold); for v < v*(z) the cold mass profile is
  the law's phantom mass inside R_3 and the reference layout's shape outside, joined at R_3; for v >= v*(z) the
  reference layout everywhere; the total cold mass is X M_b (counted once).
Then prove from them every formula-level scorecard consequence: Newton inside L* (G1, G2, G6, G15), the law outside;
the joined profile's continuity and monotonicity at R_3, the lensing mass inside R_3 = M + M_ph (G11, G13), the fast
branch's reference layout, the total X M_b, v*(z) falling with H.
Word for S12b and S16: POSTULATE (physics not derived by the action), consequences PROVED. Their numerical values
(L*, R_3 fraction, v*(0)) are POSTULATE-FITTED.
MUTATE: drop the join condition at R_3. Predicted: the continuity theorem fails.

### (v) S13d — truncated hierarchy

Target: the cold species' moment hierarchy truncated at l_max (Ma-Bertschinger form with velocity parameter
v = q k / eps): at v = 0 every l >= 2 moment has zero derivative (stays zero from zero initial data) and l = 0, 1
reduce exactly to CDM's delta, theta equations, for every l_max >= 2. The photon / neutrino hierarchy and
recombination are NOT claimed. COMPLETE-WITH-NUMERICS is awarded only if section 2's test can be run against the
code that produced G14's numbers; otherwise S13d stays PROVED (PARTIAL) with the Boltzmann step named.
MUTATE: v = 0 replaced by v = 1/10. Predicted: the reduction theorem fails.

### (iii) S9 — general-spacetime Bianchi

Target: via Mathlib differential geometry if feasible; otherwise the record states that a0 enters only on FRW
(S8, S9, S13), so the FRW scope (ELV1) suffices for the spine, and the row's word reflects that scope.

## 4. Hygiene and outputs

As A1: `lake build DRV1` with LEAN_NUM_THREADS=2, peak RSS under 6 GB; `#print axioms` only Lean's three; no `sorry`,
`native_decide`, physics `axiom`; MUTATE twins (error or sorryAx dependence counts as fail; predicted sets in the
script before the first run); Python regressions at 1e-12 where a closed form exists. Update `SPINE.md`, `RESULT.md`
(verdict first, recounted), `POSTULATES.md`, `DEPARTURES.md`.
