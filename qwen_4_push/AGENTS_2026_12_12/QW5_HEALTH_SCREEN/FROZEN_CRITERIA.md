# QW5_HEALTH_SCREEN — FROZEN CRITERIA (committed alone, before any script, number, Lean file or build output exists in this folder)

Lane folder: `qwen_4_push/AGENTS_2026_12_12/QW5_HEALTH_SCREEN/` — the only place this lane writes.
Read first: `qwen_4_push/AGENTS_2026_12_11/BRIEF.md`, `qwen_4_push/AGENTS_2026_12_12/WAVE5_STATUS.md`.

Information only. This lane adopts nothing, changes no gate word, edits no record file. kappa = 1/2; the share
5.41 and L* stay FITTED. Footings never pooled: canonical a0 = 9.3603e-11 m/s^2, alt a0 = 1.1312e-10 m/s^2.
**This lane prints no footing-dependent number** — every number it prints is an exact rational, an integer
count, or a symbolic identity, each with its source file named. P14 (the screen) and P16 (the joint) are
postulates pending screen selection and are treated as postulates here; nothing is promoted.

## 1. The frozen question

QW4_HEALTH_CONST (`f584195264`/its own result commit; REPORT and `QW4HC_HealthConst.lean`) established, at the
record's placed point (eps, alpha) = (0, 0):

- `det km1M = -16 eps k^4 Delta` with `Delta = eps k^2 r + 3 eps omega^2 r - 2 k^2 + 2 omega^2 r`, so the
  determinant vanishes identically and the explicit vector `(-omega, k, 0)` is a zero mode for every (k, omega, r);
- the constraint elimination that produces the health coefficients divides by `M00 = 2 r eps k^2` and
  `M11 = -2 eps k^2`, both zero at eps = 0 (`reduced_scalar` assumes k != 0, eps != 0, r != 0);
- `c_s^2` has no continuous extension to that point (19/23 vs 1/23 at eps = 1/10 along alpha = eps and alpha = 1);
- the predicate is non-vacuous at (1, 1), giving A = 20, B = 4, c_s^2 = 1/5;
- form B's OWN scalar sector (the `(Q-1)^2`, `P.A`, `W`, `gamma_L F(Pi)` sector) remains OPEN there.

That lane decided ONE point. It left the plane unmapped. **The frozen question: derive the exact degeneracy
locus in the (eps, alpha) plane (where the kinetic matrix `det km1M` vanishes identically in the mode, where a
zero mode appears, where `c_s^2` is defined and where it is extendable), and map the complement — the exact set
of (eps, alpha) on which the record's health test is defined, non-degenerate, and carries a physical branch
(positive kinetic coefficient, B > 0, c_s^2 > 0, and c_s^2 <= 1); or prove a scoped no-go for the frozen class.
Then state what P14 and P16 require of that domain.**

## 2. The frozen class (definitions, all from the record, none invented)

- Variables `(eps, alpha) ∈ R^2`; the record's own map `alpha = r * eps` (DRV1/Scalar.lean line 7:
  "lambda = 1 + eps, alpha = r eps"). `k != 0` is the dispersion setting (`reduced_scalar` and
  `dispersion_is_det` both assume it); `omega` is free.
- The kinetic matrix is `DRV1.km1M eps k omega r` (fable_independent_2026/lean_2026/DRV1/Scalar.lean:24-33).
  In the (eps, alpha) plane, for eps != 0, it is `M2(eps, alpha, k, omega) := km1M eps k omega (alpha/eps)`.
  The line eps = 0 is the blow-up of that map: `alpha = r * 0 = 0` for every r, so the whole r-axis collapses
  to the origin, and the points (0, alpha != 0) are attained only as the limit r -> infinity. Reported as a
  parametrisation fact, not hidden.
- The record's health coefficients (DRV1/Scalar.lean:90-97, `scalar_healthy` and `reduced_scalar`):
  `A(eps) = (8 + 12*eps)/eps`, `B(alpha) = 4*(2 - alpha)/alpha`,
  `cs2(eps, alpha) = eps*(2 - alpha)/(alpha*(2 + 3*eps))`.
- The health predicate, the record's three positivity conjuncts and nothing else:
  `H(eps, alpha) := 0 < A(eps) ∧ 0 < B(alpha) ∧ 0 < cs2(eps, alpha)`.
- Non-degeneracy of the health test = the constraint elimination is available: `M00 != 0 ∧ M11 != 0`.
- The **physical branch** (frozen EXTRA label, not the record's words): `PHYS := H ∧ cs2 <= 1`. The record's
  predicate asks only `cs2 > 0`; the subluminal clause is frozen here as the causal reading (`c_s <= c`), it is
  reported as a separate label, and no gate word depends on it.
- Sampling: `eps = 0` and `alpha = 0` are not "health failures" but undefined points (division by zero in the
  record's own coefficients); they are reported as the degeneracy locus, never as negative values.

## 3. Frozen verdict space (exactly one compound will be earned)

- **V1 SCREEN DOMAIN MAPPED** — the degeneracy locus is exactly characterized, the healthy domain is exactly
  characterized (as a set, with its component count), at least one explicit exact witness sits in each component
  and in the physical sub-branch, and the map is Lean-certified where algebraic.
- **V2 NO-GO (scoped)** — no (eps, alpha) in the frozen class yields a healthy non-degenerate sector, with the
  scope named.
- **V3 OPEN** — the map is not closed; the missing steps are named.

V1 and a SCOPED V2 are not exclusive: a map can carry a no-go on a named sub-locus. This lane expects
V1 for the plane plus a scoped V2 for the line `eps = 0` (the line that contains the record's placed point).
Any other earned combination is reported as earned.

## 4. Frozen checks (exact; sympy 1.13.x and `fractions.Fraction`; no floats anywhere)

K1. **(eps, r) determinant.** `det km1M = -16*eps*k^4*Delta` with `Delta = eps*k^2*r + 3*eps*omega^2*r -
    2*k^2 + 2*omega^2*r`, and that second factor is exactly `dispersion_is_det`'s Delta. Reproduces QW4 C-D.
    Threshold: symbolic difference exactly 0.
K2. **(eps, alpha) determinant.** For eps != 0:
    `det km1M = -16*k^4*(alpha*(2 + 3*eps)*omega^2 - eps*(2 - alpha)*k^2)`.
    Threshold: symbolic difference exactly 0, and 8 exact rational spot checks.
K3. **Single-mode locus.** For eps != 0, alpha != 0, 2 + 3*eps != 0:
    `det km1M = 0  <=>  omega^2 = cs2(eps,alpha)*k^2`. Threshold: the exact cancellation, symbolic.
K4. **Structural degeneracy.** With k != 0, `det` vanishes identically in (k, omega)
    `<=>  eps = 0` (DRV1's reading: every r) `or  (eps, alpha) = (-2/3, 2)`.
    Threshold: coefficient analysis in omega, both coefficients zero, both directions.
K5. **Zero modes.** `(-omega, k, 0)` annihilates every row of `km1M 0 k omega r` for all (r, k, omega);
    `(1, 0, 1)` annihilates every row of `km1M (-2/3) k omega (-3)` for all (k, omega);
    at alpha = 0 with eps != 0 the kernel of `M2` is trivial. Threshold: all row products identically 0, and
    the rank-2 statement at alpha = 0.
K6. **A's sign law.** `0 < A(eps) <=> (0 < eps  or  eps < -2/3)`; `A(eps) = 0 <=> eps = -2/3`;
    `A(eps) < 0 <=> (-2/3 < eps and eps < 0)`. Threshold: exact rational grid over
    eps in {-3, -1, -2/3, -1/2, -1/3, -1/10, -1/1000, 1/1000, 1/10, 1/2, 1, 3}, 0 mismatches, plus the exact
    symbolic sign analysis.
K7. **B's sign law.** `0 < B(alpha) <=> (0 < alpha and alpha < 2)`; `B(alpha) = 0 <=> alpha = 2`;
    `B(alpha) < 0 <=> (alpha < 0 or 2 < alpha)`. Same threshold, alpha grid
    {-3, -1, -1/10, 0, 1/1000, 1/10, 1/2, 1, 2, 3, 10}.
K8. **The health domain.** `H(eps, alpha) <=> (0 < alpha and alpha < 2 and (0 < eps or eps < -2/3))`.
    Threshold: a 2-D exact rational grid of at least 120 points (eps x alpha), direct sign evaluation of
    A, B, cs2 against the predicted predicate, 0 mismatches, plus the Lean equivalence L15.
K9. **Ratio identity.** `B(alpha)/A(eps) = cs2(eps, alpha)` for eps, alpha != 0, 2 + 3*eps != 0.
    Threshold: symbolic difference exactly 0.
K10. **Subluminal identity.** `cs2 - 1 = 2*(eps - alpha*(1 + 2*eps))/(alpha*(2 + 3*eps))`; hence on H,
    `cs2 <= 1 <=> alpha >= eps/(1 + 2*eps)`, and `cs2 = 1` exactly on that curve.
    Threshold: symbolic difference exactly 0 and a 2-D grid check, 0 mismatches.
K11. **Extendability of c_s^2.** (a) eps = 1/10, three values of alpha: `cs2 = 19/23` (alpha = eps),
    `199/23` (alpha = eps^2), `1/23` (alpha = 1) — three distinct limits, no extension at the origin;
    (b) fixed alpha = 1, eps = 10^-1..10^-6: `1/23, 1/203, 1/2003, 1/20003, 1/200003, 1/2000003` (-> 0);
    (c) fixed eps = 1, alpha = 10^-1..10^-6: `19, 199/5, 1999/5, 19999/5, 199999/5, 1999999/5` (no finite
    limit at alpha = 0: a pole); (d) eps = -2/3, alpha != 2: a pole. Threshold: exact rationals, all four.
K12. **Sample table.** Exact A, B, cs2, det at 12 named points, plus the exact characteristic polynomial and
    eigenvalue count of `M2` at (1,1,k=1,omega=0) and (1,1,k=1,omega=1). Threshold: exact rational/symbolic.
K13. **P14 / P16 structure.** The field lists of `DRV1.P14Screen` (Lstar, Lstar_pos) and `DRV1.P16Joint`
    (vstar0, H0, Hz, R3, R3_pos, S, S_mono, S_cont, S_zero, S_lt, S_lim) contain no eps and no alpha, read
    from `fable_independent_2026/lean_2026/DRV1/Rules.lean:23-69`. Threshold: quoted field lists match.
K14. **Witnesses.** (1,1) -> A=20, B=4, cs2=1/5 (record branch, subluminal); (1,1/3) -> cs2=1 exactly
    (luminal); (1,1/10) -> cs2=19/5 (superluminal); (-1,1) -> A=4, B=4, cs2=1 exactly (second component,
    luminal); (-3,1/2) -> cs2=9/7 (second component, superluminal); (-1/3,1) -> A=-12 (ghost band);
    (1,3) -> B=-4/3. Threshold: exact rationals.

## 5. Frozen Lean certificates (namespace QW5HS, file QW5HS_HealthScreen.lean, `import DRV1.Scalar`;
## standard axioms only [propext, Classical.choice, Quot.sound]; zero sorry/admit)

L1. `det_alpha_form (eps alpha k omega) (he : eps != 0)`:
    `Matrix.det (Matrix.of (M2 eps alpha k omega)) = -16*k^4*(alpha*(2 + 3*eps)*omega^2 -
    eps*(2 - alpha)*k^2)`.
L2. `det_dispersion_iff (eps alpha k omega) (he) (ha : alpha != 0) (h23 : 2 + 3*eps != 0)`:
    `det = 0 <=> omega^2 = cs2 eps alpha * k^2`.
L3. `det_zero_at_eps_zero (r k omega)`: `det (km1M 0 k omega r) = 0`.
L4. `zero_mode_eps_zero (r k omega)`: every row of `km1M 0 k omega r` annihilates `kerVec omega k`.
L5. `zero_mode_double (k omega)`: every row of `km1M (-2/3) k omega (-3)` annihilates `(1, 0, 1)`.
L6. `elim_coeffs (eps alpha k omega) (he : eps != 0)`: `M2 .. 0 0 = 2*alpha*k^2` and
    `M2 .. 1 1 = -2*eps*k^2`.
L7. `elim_degenerate_iff (eps alpha k omega) (he) (hk : k != 0)`:
    `(M2 .. 0 0 = 0 or M2 .. 1 1 = 0) <=> alpha = 0`.
L8. `A_pos_iff (eps) (he : eps != 0)`, L9. `A_neg_iff`, L10. `A_eq_zero_iff`,
    L11. `B_pos_iff (alpha) (ha : alpha != 0)`, L12. `B_neg_iff`, L13. `B_eq_zero_iff`.
L14. `cs2_ratio (eps alpha) (he) (ha) (h23)`: `B alpha / A eps = cs2 eps alpha`.
L15. `health_iff (eps alpha) (he) (ha)`:
    `(0 < A eps and 0 < B alpha and 0 < cs2 eps alpha) <=> (0 < alpha and alpha < 2 and
    (0 < eps or eps < -2/3))`.
L16. `cs2_sub_one_identity (eps alpha) (ha) (h23)`:
    `cs2 eps alpha - 1 = 2*(eps - alpha*(1 + 2*eps))/(alpha*(2 + 3*eps))`.
L17. `subluminal_iff (eps alpha) (h : 0 < alpha and alpha < 2 and (0 < eps or eps < -2/3))`:
    `cs2 eps alpha <= 1 <=> eps/(1 + 2*eps) <= alpha`.
L18. `exists_A_zero`: `exists eps in (-1, -1/2), A eps = 0` (IVT), and `A_zero_exact`: `A (-2/3) = 0`.
L19. `exists_cs2_luminal`: `exists alpha in (1/10, 1), cs2 1 alpha = 1` (IVT), and `cs2_luminal_exact`:
    `cs2 1 (1/3) = 1`.
L20. `form_witness_pos`: `Q(e1) = M00 = 2*alpha*k^2 > 0` on H; `form_witness_neg`: `Q(0,1,0) = M11 < 0` for
    eps > 0 and `Q(0,0,1) = M22 < 0` at (1,1,k=1,omega=1); `det_sample` exact values.
    (This proves the full 3x3 form is indefinite at healthy points: "positive kinetic eigenvalues of km1M" is
    not a well-posed demand, and the health content is the reduced coefficient A.)
L21. `cs2_three_way_at_tenth`: the three exact values 19/23, 199/23, 1/23.
L22. `not_pos_def_on_branch1`, `not_pos_def_on_branch2`: the 2x2 principal minors that rule out positive
    definiteness on both healthy components.
L23. Sample-value identities: `A 1 = 20`, `A (1/10) = 92`, `A (-1) = 4`, `A (-1/3) = -12`, `B 1 = 4`,
    `B (1/10) = 76`, `det` at (1,1,1,1) and (1/10,1,1,1).

Every hypothesis set carries a witness: L8-L13 are instantiated at the K14 values; L15 at (1,1), (1/10,1),
(-1,1), (-1/3,1), (1,3); L17 at (1,1), (1,1/10), (-1,1), (-3,1/2); L18-L19 are the IVT statements themselves
with the rational endpoints supplied; L20's witnesses are printed vectors.

## 6. Frozen twins (each MUST fail on content) and controls (each MUST compile)

T1 `T1_det_no_delta`: the determinant asserted without the dispersion factor, `det (km1M 1 1 1 1) = -16`
    (the true value is -64) — proof attempt must error inside the twin file.
    Control C1: the true value, `det (km1M 1 1 1 1) = -64`.
T2 `T2_health_needs_pos_eps`: the claim that health implies `0 < eps` (i.e. the record's region is the WHOLE
    healthy domain) — false at (eps, alpha) = (-1, 1), where A = 4, B = 4, cs2 = 1; proof attempt must error
    inside the twin file. Control C2: the correct disjunction `0 < eps or eps < -2/3`.
T3 `T3_kernel_all_eps`: the claim that `kerVec omega k` annihilates every row of `km1M 1 k omega r` (the zero
    mode at eps = 1) — false; proof attempt must error inside the twin file.
    Control C3: the eps = 0 statement.
T4 `T4_cs2_always_subluminal`: the claim `cs2 eps alpha <= 1` under the record's hypotheses `0 < eps`,
    `0 < alpha < 2` — false at (1, 1/10), cs2 = 19/5; proof attempt must error inside the twin file.
    Control C4: the correct criterion `alpha >= eps/(1 + 2*eps)`.

A twin that passes means the criteria were wrong: say so in DEPARTURES.md.

## 7. Frozen build discipline and thresholds

- Build script `build_qw5hs.py` copies the pattern of `closure_2026_12_11/SLP1_radial_slip/build_slp1.py`:
  compile every module of the import closure FROM SOURCE, one Lean process at a time, `nice -n 10`,
  `LEAN_NUM_THREADS=2`, output folder empty and OUTSIDE the repository, the record's own lake build folder
  stripped from `LEAN_PATH`. `REPO = LANE/../../..` (this folder is three levels below the repo root).
- Thresholds for the line `QW5_HEALTH_SCREEN BUILD OK`:
  T1 every record module in the import closure compiles exit 0;
  T2 every lane module compiles exit 0 with zero sorry-warnings;
  T3 `#audit_axioms QW5HS` reports non-standard 0 over every theorem under the namespace;
  T4 source scan: no sorry/admit/axiom/native_decide/unsafe/implemented_by in code lines;
  T5 twins 4/4 FAIL on content (non-zero exit, error inside the twin file, not an import error);
     controls 4/4 COMPILE (exit 0, no errors); counts equal;
  T6 anchors: SHA-256 of every record source in the import closure identical before/after;
  T7 peak child resident memory (getrusage RUSAGE_CHILDREN) printed in the report;
  T8 `qw5hs_paths.py` ends `QW5HS COMPLETE: N/N checks PASS.` and `QW5_HEALTH_SCREEN_results.json` records
     every check with its measured value, threshold and source;
  T9 no absolute repo path inside any committed output (rewritten to repo-relative);
  T10 the run ends with `QW5_HEALTH_SCREEN BUILD OK` only if T1-T9 hold.
- Numbers: every number printed anywhere comes from `qw5hs_paths.py` (exact Fractions/sympy) or from a Lean
  `norm_num`/`ring` instance, with its source file and hypothesis set named. No fabricated number. An honest
  FAIL is a deliverable.

## 8. Words this lane will use (exact)

- **SCREEN DOMAIN MAPPED** (with the exact set, the component count and the numbers), if V1 is earned.
- **NO-GO (scoped)** with the scope named (expected: the line eps = 0, which contains the record's placed
  point, and the isolated point (eps, alpha) = (-2/3, 2)).
- **PROVED (scope)** for each Lean certificate as earned.
- **STATEMENT FALSE** ONLY if a record claim is earned false by a certificate; this lane edits no record file
  and changes no gate word.
- **NOT EVALUATED**: form B's own scalar sector (the `(Q-1)^2`, `P.A`, `W`, `gamma_L F(Pi)` sector) and the
  physical admissibility of eps < -2/3 (lambda < 1/3) inside the record's parameter constraints.
- **OPEN (named)**: (i) the placement (eps, alpha) = (0,0) as Lean; (ii) form B's own clock-perturbation health;
  (iii) whether eps < -2/3 is admissible for the record's lambda; (iv) any repair of the KM1 reduction on the
  degenerate lines.

## 9. Deliverables (this folder only)

FROZEN_CRITERIA.md (this file, committed alone first), REPORT.md, QW5HS_HealthScreen.lean, qw5hs_paths.py,
build_qw5hs.py, captured outputs (qw5hs_build.out, qw5hs_axioms.out, qw5hs_twins.out, qw5hs_anchors.out,
qw5hs_paths.out), QW5_HEALTH_SCREEN_results.json, twins/ (4 twins + 4 controls), DEPARTURES.md, SOURCES.md.
Scratch stays in `_scratch/` inside this folder and is NOT committed. Read-only everywhere else.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
