# ELV2 — RESULT: uniqueness of the 3-D field equation

Lane ELV2, 2026-12-10. Carl's decision (2026-12-10): keep working on the mathematical spine. Criteria frozen first
(`FROZEN_CRITERIA.md`, origin 10a6ab2e8a, committed alone). Information only; adopts nothing; changes no gate word.
kappa = 1/2, X = 5.41 and L* stay POSTULATE-FITTED. Footings are never pooled. Cold dark energy is a gravitating
field component.

## Verdict, in plain words

- **(A) The 3-D variation: NOT CLAIMED BY ELV2.** ELV1 addendum A1 owns it. A1 proves that on a box form B's action
  is stationary iff div(mu(|grad phi|/a0) grad phi) = 4 pi G rho, wherever grad phi != 0 (PROVED (PARTIAL), DRV1
  patch 2). ELV2 did not duplicate it. ELV2 adds one wiring theorem on top: the action's stationary points are
  unique (`ELV2.stationary_unique`, D1).
- **(B) Uniqueness: PROVED (boxes, Dirichlet data).** Form B's flux v -> mu(|v|/a0) v is strictly monotone. It
  satisfies (J(u) - J(v)) . (u - v) > 0 for u != v, proved algebraically from Cauchy-Schwarz and the strict increase
  of t^2/(a0 + t). From that, the monotone-operator argument shows two C^1 weak solutions of the AQUAL / form B
  equation on a box agree on the whole box when they have the same rho and the same boundary values. Strong (C^1
  flux) solutions are weak solutions, by Mathlib's divergence theorem. Two stationary points of the action with
  equal boundary values therefore coincide. The same argument with the identity flux gives uniqueness for the linear
  Poisson problem, which covers the Newtonian potential and QUMOND's second step.
  **Residuals:** whole-space uniqueness with a condition at infinity, regions other than boxes, and solutions below
  C^1.
- **(C) Existence and the Helmholtz identification: NOT FORMALIZED (residuals named).** Existence needs the direct
  method on a Sobolev space. Mathlib has no Sobolev spaces. The AQUAL vs QUMOND curl term needs a Helmholtz-Hodge
  decomposition of L^2(R^3) and a Newtonian potential on R^3. Neither is in Mathlib.
- **Spine counts unchanged:** 34 rows; 28 PROVED, 5 PROVED (PARTIAL), 0 POSTULATE, 1 POSTULATE-FITTED (L*),
  0 NOT FORMALIZED. Row S10c-disc stays PROVED (PARTIAL), but its residual narrows: uniqueness on boxes is now
  proved; existence, the whole-space problem and the Helmholtz identification remain.

## Per target

| target | statement | word | Lean (`ELV2.x`) |
|---|---|---|---|
| B1a | (J_B(u) - J_B(v)) . (u - v) > 0 for u != v, J_B(v) = mu(abs(v)/a0) v, mu = DRV1's `muB`, a0 > 0 | PROVED | `JB_strictMono` (with `dot_le` Cauchy-Schwarz, `dot_smul_sub`, `muB_div`) |
| B1b | J_B continuous | PROVED | `JB_continuous` |
| B2 | J continuous, strictly monotone; two C^1 weak solutions (Dirichlet test class) with the same source and equal values on the boundary agree on the closed box | PROVED | `weak_unique` |
| B3 | flux C^1 on an open set containing the box, div J(grad phi) = sigma on the open box: phi is a weak solution | PROVED | `strong_is_weak_on`, `strong_is_weak` |
| B3' | strong uniqueness | PROVED | `strong_unique` |
| B4 | form B: div(mu(abs(grad phi)/a0) grad phi) = 4 pi G rho with Dirichlet data has at most one C^1 solution on the box (weak and strong) | PROVED | `formB_weak_unique`, `formB_strong_unique` |
| extra (D2) | linear Poisson with Dirichlet data (Newtonian; QUMOND's second step): unique | PROVED | `id_strictMono`, `poisson_unique` |
| wiring (D1) | two stationary points of form B's 3-D action (ELV1 A1: C^2, grad phi != 0 on the box, rho continuous) with equal boundary values agree on the box | PROVED | `stationary_is_weak`, `stationary_unique`, `flux_agree` |
| B overall | | **PROVED (boxes, Dirichlet)**; R-B1 whole space / condition at infinity, R-B2 non-box regions, R-B3 sub-C^1 solutions NOT CLAIMED | |
| (A) | 3-D Euler-Lagrange variation | NOT CLAIMED BY ELV2 (ELV1 A1: PROVED (PARTIAL: boxes, grad phi != 0)) | ELV1 `D3.formB_stationary3_iff` |
| (C) | R-C1 existence (direct method); R-C2 Helmholtz identification AQUAL vs QUMOND | NOT FORMALIZED (Mathlib gaps: Sobolev spaces and weak compactness on them; Helmholtz-Hodge on L^2(R^3); Newtonian potential on R^3) | - |

How the proof goes (B2): put psi = phi1 - phi2. It is C^1 and zero on the boundary, so it is a Dirichlet test
function. Subtracting the two weak equations tested with psi gives a zero integral of
w = (J(grad phi1) - J(grad phi2)) . grad psi. The integrand w is continuous and, by monotonicity, >= 0. So w = 0
almost everywhere, and by continuity everywhere on the open box (`Measure.eqOn_open_of_ae_eq`). Strict
monotonicity then gives grad phi1 = grad phi2 there. The mean value theorem along the segment from the corner a, a
boundary point where psi = 0, to any interior point x gives psi(x) = psi(a) = 0.

Note for the strong statements: the flux is required to be C^1 on an open set around the box. For form B, A1 proves
this where grad phi != 0. ELV1 addendum A2 (frozen 7c2fa2ae2e, N2) targets C^1 of v -> mu(|v|/a0) v everywhere,
which would remove that condition from `stationary_unique`. The weak statements `weak_unique` and
`formB_weak_unique` need no flux regularity and hold across field nulls already.

## Hygiene

| line | result |
|---|---|
| H1 build | `lake build ELV2` exit 0 (`elv2_build.out`): 18.5 s wall, peak RSS 2.83 GB, LEAN_NUM_THREADS=2. No other Lean build was running at the start; the warnings are style linters in DRV1/ELV1 files and one docstring linter. |
| H2 axioms | `elv2_axioms.lean` -> `elv2_axioms.out`: 38 / 38 `#print axioms` lines (every ELV2 theorem) are exactly [propext, Classical.choice, Quot.sound]. |
| H3 | 0 sorry, 0 admit, 0 native_decide, 0 #eval, 0 axiom in `ELV2.lean`, `ELV2/*.lean`. |
| H4 MUTATE | `elv2_mutate.py` -> `elv2_mutate.out`: ALL AS PREDICTED (after the D3 harness fix). M1 (non-monotone flux v/(1 + abs(v)^2)): control exit 0, mutant exit 1; the library proves the mutant claim false (`bad_not_strictMono`: e_0/2 and 2 e_0 have the same flux). M2 (boundary condition dropped from `formB_strong_unique`): control exit 0, mutant exit 1; the library proves the mutant claim false (`no_bc_not_unique`: rho = 0, phi1 = 0 and phi2 = x_0 both solve form B's equation on the unit box and differ at its centre). M3 (monotonicity dropped from `weak_unique`): control exit 0, mutant exit 1. |
| H5 | No DRV1 or ELV1 source edited. The lakefile change is one appended `ELV2` block, committed alone. |

## What changes in DRV1's spine

See `ELV2_SPINE_PATCH.md`. Row S10c-disc keeps PROVED (PARTIAL); its residual loses "uniqueness" (now proved on
boxes with Dirichlet data, for AQUAL / form B and for both linear Poisson steps of QUMOND) and keeps existence, the
whole-space problem (condition at infinity), non-box regions and the Helmholtz identification. Gap (ii)'s text
changes the same way. The counts do not change.

## Files

`FROZEN_CRITERIA.md`, `RESULT.md`, `DEPARTURES.md`, `ELV2_SPINE_PATCH.md`, `elv2_build.out`, `elv2_axioms.lean`,
`elv2_axioms.out`, `elv2_mutate.py`, `elv2_mutate.out`, `elv2_m{1,2,3}_{control,mutant}.lean`. Lean:
`fable_independent_2026/lean_2026/ELV2.lean`, `ELV2/Monotone.lean`, `ELV2/Unique.lean`, `ELV2/Wire.lean`.

## Addendum (post hoc, after the words): the parent session's statement-design check

The parent session sent a hand derivation after the words were set. It was checked here with sympy, not taken on
trust. Writing F(s) = s^2 - 2s + 2 ln(1 + s) with s = |grad phi|/a0 gives the same function as DRV1's
F(|grad phi|^2/a0^2). Its derivative is dF/ds = 2 s mu(s), and the flux magnitude h(s) = s^2/(1 + s) has
h'(s) = s(s + 2)/(1 + s)^2 > 0. This is the monotonicity that `JB_strictMono` proves.

Near zero F(s) = (2/3) s^3 + O(s^4). Around an isolated mass in the deep regime (g = K/r), the radial action density
r^2 F(K/r) therefore falls as (2/3) K^3 / r. Its integral diverges logarithmically, so on all of R^3 the physical
solution is not a minimiser of a finite functional. This agrees with the lane's design. ELV1 A1's variation uses
compactly supported variations on a bounded box, and ELV2's uniqueness is stated on a bounded box with Dirichlet
data. The exterior / whole-space case stays residual R-B1. When it is attempted, it should be stated for
differences of solutions, with an explicit decay or integrability hypothesis on grad(phi1 - phi2), and not as
minimisation. Nothing graded changes.
