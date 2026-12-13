# QW5_SHORTTIME · DEPARTURES

Lane QW5_SHORTTIME, qwen_4_push wave 2026-12-12. Information only; adopts nothing; changes no gate
word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled.

Departures from the frozen text (`FROZEN_CRITERIA.md`, commit `ae8b2f94ef`), each with what moved and
why. No measured number is withdrawn; two FROZEN CLauses FAIL as written and are marked so.

## D1 · The type is a singular pencil, not a Cauchy problem

`FROZEN_CRITERIA.md` section 0 quotes the frozen system as a set of equations in `(Q,V,C)`; it does
not say what type the system has. The frozen assumption worth naming: the carrier equation E4 has no
τ-derivative, so the four-unknown first-order form `(Q,V,C,W=C_u)` has τ-principal matrix
`diag(1,1,0,0)`, whose determinant is identically zero and whose kernel contains the two carrier slots
(Lean `tau_principal_singular`; sympy S1). Consequences carried in REPORT §1: the system is an
index-one differential-algebraic system; **no Cauchy–Kowalevski theorem applies to it as stated**, and
no symmetrizer of the full system exists (the carrier slot has no τ symbol at all). The work reported
is therefore a method-of-lines reduction, not a PDE Cauchy–Kowalevski argument. This is a departure
from the task's suggested menu (which listed symmetric hyperbolic / parabolic / ODE-in-u coupled by
transport) only in that it REFINES the third entry: the coupling is a constraint (index-one DAE), and
the (Q,V) block is symmetric hyperbolic with a single, double characteristic speed.

## D2 · The minimal (Cauchy) closure is ill conditioned and loses the cap — FINDING

The frozen step's text pins `C(0) = Cm` and nothing else about the carrier's u-data. The minimal
reading is Cauchy data at the inner edge: `(C(u1), C_u(u1))` frozen in τ (the member's values are
`(0, 27.520213)` canonical, `(0, 26.106387)` alt). Measured: the τ-frozen Cauchy march over
`[0.12, 3.5] x_ta` **loses the `|p| < 1` cap** for the base data and for every perturbed slice, on
both footings (`QW5ST_MEMBER.out` R2b). The cause is exact: the homogeneous mode `u^3` of
`C_uu - 2C_u/u = f` amplifies a unit datum by `1.11e5` (canonical) / `1.22e5` (alt) across the
annulus. No finite `Ls_Cauchy` is therefore reportable — the measured status is "march fails", not a
number, and it is reported that way.

What the lane does instead: the bundle's constants are measured with the **record's own Dirichlet
closure** `C(u1) = C(u2) = 0` (the two-point data the member was constructed with; QW5_CARRIER_NONHELD
/ QW5_CERT_MOTION), which is well conditioned (`Ls = 1.728138` canonical / `1.562406` alt). Both
closures satisfy the frozen def (`C(0) = Cm`); the frozen text does not choose between them. **The
record must name its closure** before the bundle can be closed without this departure. This is a
finding about the frozen step's text, not an error in any number.

## D3 · FROZEN R2's clause count is exceeded — FAIL AS FROZEN

`FROZEN_CRITERIA.md` R2 allowed **at most four** clauses in the hypothesis bundle, each of the three
kinds (i) Lipschitz/bound, (ii) existence+regularity of a named u-ODE/τ-ODE, (iii) positivity/cap.
The bundle as proved (`MethodOfLines`) has **six** clauses: (H1) the slice Banach space + `F` +
decode; (H2) bound `M`; (H3) Lipschitz `L`; (H4) `eps > 0`, `2 eps M <= 1`, `2 eps L <= 1`;
(H5) τ-continuity of `F`; (H6) the decode compatibility (initial data, `MovingFields`, joint C¹).
(H5) and (H1) are outside the three frozen kinds (continuity and a space construction), and the count
is six. **R2 is FAIL as frozen.**

Word discipline: the lane word is issued as `REDUCED TO A STANDARD PDE THEOREM (exact hypotheses
printed)` on R1, R3, R4 and the printed six-clause bundle. A parent who holds the four-clause
threshold binding must downgrade it to `OPEN (constructing the C¹ slice Banach space and the
method-of-lines identification)`; the mathematics is identical under both readings, and the bundle is
printed in full so the judgement is checkable. Nothing in this lane adopts the bundle or asserts the
member's continuation outright.

## D4 · FROZEN N5's E4 sub-item FAILS as frozen — with the diagnosis and the refinement

`FROZEN_CRITERIA.md` N5 set `1e-6` on the scaled residuals of E1, E2, E4 and the cap along the
continuation. Measured: E1 `6.2e-11`, E2 `1.1e-7` (worst; `8.5e-12` at the interior 5-point sample),
cap `0.079432` — all inside the frozen thresholds. **E4 does not: `3.51e-5` at tau = 0 measured with
the record's own two-point carrier, and `44.8` along the continuation measured with the
finite-difference carrier.** Diagnosis: the carrier operator `d² - (2/u)d - k`, `k = eta^2/(1-|p|)`,
is exponentially stiff (`exp(sqrt(k)(u2-u1)) ~ 1e5` over this annulus). A global Chebyshev solve
diverges (measured: `C(x)` = -322.6 / -144.0 / 75.9 / -288.0 at n = 128 / 256 / 512 / 768 — no
convergence), the Cauchy march loses the cap (D2), and the two-point finite-difference solve carries
an `O(h)`-to-`O(h^2)` truncation residual concentrated in the boundary layer. Refinement study of
that residual (n, h, scaled E4): (1000, 0.379, 44.8), (2000, 0.189, 29.9), (4000, 0.095, 17.4),
(8000, 0.047, 9.45), (16000, 0.024, 4.92). The record's own `solve_bvp` carrier needs ~1e3-1e5 nodes
for the same reason (its own QW5_CERT_MOTION capture uses 1500-85358 columns). Reported as a
numerical-hardware fact about the record's stiff carrier equation; it is NOT a defect of the
τ-evolution (E1/E2 are at `1e-11`) and NOT part of the theorem.

## D5 · The decode clause is what `green_representation` + `greenField_ode` supply

`FROZEN_CRITERIA.md` R4 forbade a bundle clause quantifying over the conclusion's fields. (H6) does
not quantify over `Q,V,C`; it quantifies over the ODE curve `y` and produces the fields by `decode`.
Its two substantive halves are proved unconditionally in this lane: `green_representation` (the decoded
carrier IS the Green field of `Q`) and `greenField_ode` (the Green field solves E4). Recorded because
(H6) is the clause a reader will suspect, and its content is in the lane, not assumed.

## D6 · A statement about `FROZEN_CRITERIA.md` N7's reference values

N7 listed the canonical references (`C(x) = 118.899446`, ratio 0.950967, `|p| <= 0.079432`). Two
details: (a) `|p|max` is compared against the record's full-precision `0.0794324043`, not the printed
3-decimal `0.079432` — against the printed value the deviation is 5.1e-6, above the frozen `1e-6`;
against the full-precision value it is 3.7e-10. The record's own capture prints `0.079432` as a
3-decimal rounding of that number; the full-precision reading is used. (b) The alt footing has no
published `C(x)` or `|p|max` in the record, so only its ratio (0.951702, published) is compared;
its `C(x)` and `|p|max` are REPORTED, not asserted. No number is withdrawn.

## D7 · Twin T4 is arithmetic, not a Lean re-derivation of CHAIN5's surface law

Twin T4 encodes the mutation "drop the relative-motion term `-V` from
`Q_tau + Q_u Udot = 4 pi U^2 N (Udot - V)`" at the concrete data where it fails (`1 = 2`), rather
than re-proving the surface law inside the twin. Consequence: T4 fails on content (an arithmetic
contradiction) but does not exercise the `characteristic_*` proofs themselves. T1 and T2 do reference
this lane's definitions (`greenKernel`, `HasDerivAt`); T3 references the bundle's Lipschitz clause.
All four fail on content and all four controls compile, as frozen.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
