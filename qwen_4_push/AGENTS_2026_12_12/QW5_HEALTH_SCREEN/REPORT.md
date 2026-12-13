# QW5_HEALTH_SCREEN — REPORT (the healthy (epsilon, alpha) domain of the record's own reduced scalar)

Lane QW5_HEALTH_SCREEN, qwen_4_push wave 2026-12-12. Information only: this lane adopts nothing,
writes no gate word, and edits no record file. kappa = 1/2; the share 5.41 and L* stay FITTED.
Footings (canonical a0 = 9.3603e-11 m/s^2, alt a0 = 1.1312e-10 m/s^2) are never pooled; this lane
prints no footing-dependent number — every number below is an exact rational, an integer count, or
a symbolic identity, each with its source file named.

Criteria: `FROZEN_CRITERIA.md`, committed alone first as `9dc3102b37`, not edited.
Rescued as found at `1c9fe3ac10` (Lean module, exact-arithmetic script, results JSON, build / axiom /
anchor / path / twin captures, twins on disk; no word claimed there). This pass is the
continue-from-disk verification: rebuild from source, rerun the exact script, confirm the twins and
controls, write this report, land the result commit. No Lean statement changed; no measured value
changed; two descriptive-count strings in the exact script were corrected and the script rerun
(D4).

## 1. Verdict — lane word

**SCREEN DOMAIN MAPPED (numbers: the exact set, TWO open components, exact witnesses in each and in
the physical sub-branch)** — plus **NO-GO (scoped: the line eps = 0, which contains the record's
placed point, and the isolated point (eps, alpha) = (-2/3, 2))**.

The record's health predicate `0 < A ∧ 0 < B ∧ 0 < c_s^2` holds on exactly

    H = {(eps, alpha) : 0 < alpha < 2  and  (eps > 0  or  eps < -2/3)},

two open components — P1 = `{eps > 0, 0 < alpha < 2}` (the record's own stated region) and
P2 = `{eps < -2/3, 0 < alpha < 2}` (which the record never states). The frozen physical label
`PHYS := H ∧ c_s^2 <= 1` is exactly `H ∧ alpha >= eps/(1 + 2 eps)` and is nonempty in BOTH
components: (1,1) gives A = 20, B = 4, c_s^2 = 1/5; (-1,1) gives A = 4, B = 4, c_s^2 = 1 exactly.
The superluminal part of H is nonempty too: (1, 1/10) gives c_s^2 = 19/5; (-3, 1/2) gives 9/7.

The degeneracy locus is exact: the health coefficients are undefined on eps = 0 (A and c_s^2
undefined; M00 = M11 = 0; alpha = r eps = 0 for every r), on alpha = 0 (M00 = 0; B and c_s^2
undefined) and on eps = -2/3 (A = 0; c_s^2 has a pole). The determinant of KM1's matrix vanishes
identically in the mode at eps = 0 for every (r, k, omega), with the explicit zero mode
(-omega, k, 0), and at the isolated point (-2/3, 2), with the second explicit zero mode (1, 0, 1).
Everywhere else the single-mode zero locus is exactly the physical dispersion relation
`omega^2 = c_s^2 k^2` — a dispersion surface, not a pathology. `c_s^2` has no extension to the
origin: at eps = 1/10 the three directions alpha = eps, alpha = eps^2 and alpha = 1 give 19/23,
199/23 and 1/23.

The record's placed point (eps, alpha) = (0, 0) lies on the degenerate line eps = 0: no point of
that line is healthy or non-degenerate. That is the scoped NO-GO. The second degenerate point
(-2/3, 2) is doubly degenerate (A = B = 0 and a zero mode); it is isolated and is reported with the
same word.

The record's own theorem `scalar_healthy` is not refuted: it is a sufficiency statement on P1 and
remains true there (instantiated at (1,1) as `record_instance_at_one`). What the record does not
state is the second component P2.

**Words, exactly.** SCREEN DOMAIN MAPPED (numbers) for V1; NO-GO (scoped) for the line eps = 0 and
the isolated point; PROVED (scope) for every Lean certificate below; NOT EVALUATED for form B's own
scalar sector and for the physical admissibility of eps < -2/3; OPEN (named) for the four items of
§9. No STATEMENT FALSE is earned: no record claim is contradicted by a certificate — the record's
claim is narrower than the domain, not wrong.

## 2. The frozen class (all from the record, nothing invented)

- Variables (eps, alpha) in R^2, with the record's own map `alpha = r * eps`
  (`DRV1/Scalar.lean:7`). `k != 0` is the dispersion setting of `reduced_scalar` and
  `dispersion_is_det`; omega is free.
- Kinetic matrix `DRV1.km1M eps k omega r` (`DRV1/Scalar.lean:24-33`). In the plane, for eps != 0,
  `M2 eps alpha k omega := km1M eps k omega (alpha/eps)`. The line eps = 0 is the blow-up of the
  map: alpha = r * 0 = 0 for every r, so the whole r-axis collapses to the origin and the points
  (0, alpha != 0) are attained only as r -> infinity. Reported as a parametrisation fact.
- Health coefficients (`DRV1/Scalar.lean:80-97`): `A(eps) = (8 + 12 eps)/eps`,
  `B(alpha) = 4 (2 - alpha)/alpha`, `c_s^2(eps, alpha) = eps (2 - alpha)/(alpha (2 + 3 eps))`.
- Health predicate: `H(eps, alpha) := 0 < A(eps) ∧ 0 < B(alpha) ∧ 0 < c_s^2(eps, alpha)`.
- Non-degeneracy: the constraint elimination is available iff `M00 != 0 ∧ M11 != 0`.
- Physical branch (frozen EXTRA label, not the record's words): `PHYS := H ∧ c_s^2 <= 1`; the
  record's predicate asks only `c_s^2 > 0`. No gate word depends on this label.
- Sampling: eps = 0 and alpha = 0 are undefined points, not health failures; they are reported as
  the degeneracy locus.

## 3. The map

### 3.1 Degeneracy locus (exact)

| locus | what happens | source |
|---|---|---|
| eps = 0 | A and c_s^2 undefined; `M00 = 2 r eps k^2` and `M11 = -2 eps k^2` both 0; `alpha = r eps = 0` for every r; `det km1M = 0` for every (r, k, omega); zero mode (-omega, k, 0) | K4, K5; L3, L4, L4', L6, L7 |
| alpha = 0 (eps != 0) | `M00 = 2 alpha k^2 = 0`; B and c_s^2 undefined; kernel of M2 trivial (rank 3), det = 32 at (1, 0, k=1, omega=1) | K5; L6, L7 |
| eps = -2/3 (alpha != 2) | A = 0; c_s^2 has a pole (`2 + 3 eps = 0`); det is `-32/3` at (eps, alpha, k, omega) = (-2/3, 1, 1, 1), nonzero | K11, K12; L10 |
| (eps, alpha) = (-2/3, 2) | A = B = 0; `det km1M = 0` for every (k, omega); second zero mode (1, 0, 1); rank 2; the record's total division gives all three coefficients 0 | K4, K5, K11, K12; L5, L5' |

The determinant in the plane is a polynomial, with no residual division (K1, K2, L1):

    det (M2 eps alpha k omega) = -16 k^4 ( alpha (2 + 3 eps) omega^2 - eps (2 - alpha) k^2 ).

The structural statement is exact in both directions (K4, omega-coefficient analysis): with k != 0,
`det` vanishes identically in (k, omega) iff eps = 0 or (eps, alpha) = (-2/3, 2). At eps = 0 the
vanish is DRV1's reading (every r); at (-2/3, 2) it is the isolated double-zero point. Elsewhere
the zero locus is one equation in omega^2, i.e. the physical dispersion surface `omega^2 = c_s^2 k^2`
(K3; L2, which carries the frozen hypotheses eps != 0, alpha != 0, 2 + 3 eps != 0 and the dispersion
setting k != 0).

### 3.2 The healthy domain

`A > 0` exactly on `eps > 0 or eps < -2/3` (K6, 12/12 exact grid; L8); `A = 0` exactly at eps = -2/3
(L10); `A < 0` exactly on the ghost band `-2/3 < eps < 0` (L9, closing `DRV1.ghost_if_eps_neg` to an
iff). `B > 0` exactly on `0 < alpha < 2` (K7, 10/10 exact grid; L11); `B = 0` exactly at alpha = 2
(L13); `B < 0` exactly on `alpha < 0 or 2 < alpha` (L12). The third conjunct is implied by the first
two through the ratio identity `B/A = c_s^2` (K9, difference 0; L14). Hence (K8, 169-point exact
grid, 0 mismatches; L15):

    H = {0 < alpha < 2} ∩ ({eps > 0} ∪ {eps < -2/3}).

The two components are open rectangles `(0, 2) x (0, +inf)` and `(0, 2) x (-inf, -2/3)`: exactly
two, both nonempty. Exact witnesses: P1 at (1, 1) with (A, B, c_s^2) = (20, 4, 1/5); P2 at (-1, 1)
with (4, 4, 1). The ghost band and the B-negative region are witnesses that the sign tests are real:
(-1/3, 1) gives A = -12 and c_s^2 = -1/3; (1, 3) gives B = -4/3 and c_s^2 = -1/15.

### 3.3 The physical (sub-luminal) branch

The exact identity (K10, difference 0; L16)

    c_s^2 - 1 = 2 (eps - alpha (1 + 2 eps)) / (alpha (2 + 3 eps))

gives, on H (L17; K10 grid 8/8 in H, 0 mismatches):

    PHYS = H ∧ alpha >= eps/(1 + 2 eps), with c_s^2 = 1 exactly on the curve alpha = eps/(1 + 2 eps).

PHYS is nonempty in both components — (1, 1) c_s^2 = 1/5 and (-1, 1) c_s^2 = 1 (luminal boundary,
included by `<=`) — and the superluminal part of H is nonempty: (1, 1/10) c_s^2 = 19/5 and
(-3, 1/2) c_s^2 = 9/7. On P1 the curve `alpha = eps/(1 + 2 eps)` is the luminal boundary; at eps = 1
it is alpha = 1/3, certified exactly (`cs2_luminal_exact`) and crossed by IVT between alpha = 1/10
and alpha = 1 (`exists_cs2_luminal`).

### 3.4 What P14 and P16 require of that domain

K13 reads the field lists verbatim from `DRV1/Rules.lean:23-69`:

- `P14Screen`: `Lstar : ℝ`, `Lstar_pos : 0 < Lstar` — two fields.
- `P16Joint`: `vstar0`, `H0`, `Hz`, `R3`, `R3_pos`, `S`, `S_mono`, `S_cont`, `S_zero`, `S_lt`,
  `S_lim` — eleven fields.

Neither structure carries eps or alpha, and no field is a function of them. So neither postulate
selects a component of H or a point in it: the screen fixes a length L*, the joint fixes the
velocity profile v*(z) = v*(0) H0/H(z), R_3 and the layout shape S. What both require of the scalar
plane is only that a scalar sector exist non-degenerately — eps != 0, alpha != 0, A > 0, so that a
propagating mode and a definite-sign reduced stress-energy exist. Which of the two components that
sector occupies is not fixed by either postulate; a selection, if wanted, must come from outside
this class (OPEN).

## 4. The Lean certificates — every hypothesis printed

Namespace QW5HS, file `QW5HS_HealthScreen.lean`, `import DRV1.Scalar` + `Mathlib.Tactic`.
41 theorem declarations; with the 12 generated structure equation lemmas (`M2.eq_1`, `dvec.eq_1-3`,
`e0/e1/e2.eq_1`, `kerVec.eq_1-3`, `qform.eq_1`, `v201.eq_1`) the audit walks 53 theorem constants,
all with axioms exactly `[propext, Classical.choice, Quot.sound]`, non-standard 0.

| # | declaration | hypotheses | content | word |
|---|---|---|---|---|
| L1 | `det_alpha_form` | eps alpha k om : ℝ; `he : eps ≠ 0` | the plane determinant polynomial above | PROVED |
| L2 | `det_dispersion_iff` | eps alpha k om; `he`; `ha : alpha ≠ 0`; `h23 : 2 + 3*eps ≠ 0`; `hk : k ≠ 0` | `det = 0 ↔ omega^2 = c_s^2 k^2` | PROVED (scope: the dispersion setting; see D2) |
| L3 | `det_zero_at_eps_zero` | r k om : ℝ | `det (km1M 0 k om r) = 0` for all r, k, omega | PROVED |
| L4 | `zero_mode_eps_zero` | r k om : ℝ | every row of `km1M 0 k om r` kills `kerVec om k = (-omega, k, 0)` | PROVED |
| L4' | `zero_mode_alpha_line` | alpha k om : ℝ | the same at eps = 0 in the (eps, alpha) reading | PROVED |
| L5 | `zero_mode_double` | k om : ℝ | every row of `km1M (-2/3) k om (-3)` kills `(1, 0, 1)` | PROVED |
| L5' | `zero_mode_double_M2` | k om : ℝ | the same at (eps, alpha) = (-2/3, 2) in the M2 reading | PROVED |
| L6 | `elim_coeffs` | eps alpha k om; `he` | `M00 = 2 alpha k^2`, `M11 = -2 eps k^2` | PROVED |
| L7 | `elim_degenerate_iff` | eps alpha k om; `he`; `hk : k ≠ 0` | `(M00 = 0 ∨ M11 = 0) ↔ alpha = 0` | PROVED |
| L8 | `A_pos_iff` | eps; `he` | `0 < A ↔ (0 < eps ∨ eps < -2/3)` | PROVED |
| L9 | `A_neg_iff` | eps; `he` | `A < 0 ↔ (-2/3 < eps ∧ eps < 0)` | PROVED |
| L10 | `A_eq_zero_iff` | eps; `he` | `A = 0 ↔ eps = -2/3` | PROVED |
| L11 | `B_pos_iff` | alpha; `ha` | `0 < B ↔ (0 < alpha ∧ alpha < 2)` | PROVED |
| L12 | `B_neg_iff` | alpha; `ha` | `B < 0 ↔ (alpha < 0 ∨ 2 < alpha)` | PROVED |
| L13 | `B_eq_zero_iff` | alpha; `ha` | `B = 0 ↔ alpha = 2` | PROVED |
| L14 | `cs2_ratio` | eps alpha; `he`; `ha`; `h23` | `B/A = c_s^2` | PROVED |
| L15 | `health_iff` | eps alpha; `he`; `ha` | `(0 < A ∧ 0 < B ∧ 0 < c_s^2) ↔ (0 < alpha ∧ alpha < 2 ∧ (0 < eps ∨ eps < -2/3))` | PROVED — THE MAP |
| L16 | `cs2_sub_one_identity` | eps alpha; `ha`; `h23` | `c_s^2 - 1 = 2 (eps - alpha (1 + 2 eps))/(alpha (2 + 3 eps))` | PROVED |
| L17 | `subluminal_iff` | eps alpha; `h : 0 < alpha ∧ alpha < 2 ∧ (0 < eps ∨ eps < -2/3)` | `c_s^2 <= 1 ↔ eps/(1 + 2 eps) <= alpha` | PROVED |
| L18a | `exists_A_zero` | none (statement fixes the interval `(-1, -1/2)`) | `∃ eps ∈ (-1, -1/2), A eps = 0` (IVT) | PROVED |
| L18b | `A_zero_exact` | none | `A (-2/3) = 0` | PROVED |
| L19a | `exists_cs2_luminal` | none (statement fixes `alpha ∈ (1/10, 1)`) | `∃ alpha ∈ (1/10, 1), c_s^2 1 alpha = 1` (IVT) | PROVED |
| L19b | `cs2_luminal_exact` | none | `c_s^2 1 (1/3) = 1` | PROVED |
| L20a | `qform_e0` | M : Fin 3 -> Fin 3 -> ℝ | `Q(e0) = M00` | PROVED |
| L20b | `qform_e1` | M | `Q(e1) = M11` | PROVED |
| L20c | `form_indefinite_branch1` | eps alpha k om; `he : 0 < eps`; `ha : 0 < alpha`; `hk : k ≠ 0` | `0 < Q(e0)` and `Q(e1) < 0`: the 3x3 form is indefinite at every healthy point of P1 | PROVED |
| L20d | `form_indefinite_branch2_sample` | none (sample (-1, 1/2, k=1, omega=1)) | `Q(2,0,1) = -2` and `Q(e1) = 2`: indefinite on P2 | PROVED |
| L20e | `qform_e2` | M | `Q(e2) = M22` | PROVED |
| L20f | `qform_e2_sample` | none (sample (1,1,k=1,omega=1)) | `Q(e2) = M22 = -26` | PROVED |
| L21a | `det_sample_11` | none | `det (km1M 1 1 1 1) = -64` | PROVED |
| L21b | `det_sample_tenth` | none (sample km1M (1/10) 1 1 10, i.e. r = alpha/eps = 10) | `det = -176/5` | PROVED |
| L21c | `det_sample_11_ne_zero` | none | `det ≠ 0` at (1,1,1,1) | PROVED |
| L22 | `not_pos_def_on_branch1/2` (frozen names; a mapping row, no separate declaration) | — | delivered as the indefiniteness theorems L20c/L20d; see D1 | PROVED (renamed) |
| L23a | `A_one` | none | `A 1 = 20` | PROVED |
| L23b | `A_tenth` | none | `A (1/10) = 92` | PROVED |
| L23c | `A_neg_one` | none | `A (-1) = 4` | PROVED |
| L23d | `A_neg_third` | none | `A (-1/3) = -12` | PROVED |
| L23e | `B_one` | none | `B 1 = 4` | PROVED |
| L23f | `B_tenth` | none | `B (1/10) = 76` | PROVED |
| L23g | `B_neg_one` | none | `B (-1) = -12` | PROVED |
| L21 (file: L24) | `cs2_three_way_at_tenth` | none | `c_s^2 (1/10) (1/10) = 19/23`, `c_s^2 (1/10) (1/100) = 199/23`, `c_s^2 (1/10) 1 = 1/23` | PROVED |
| L25 | `record_instance_at_one` | none | `0 < A 1 ∧ 0 < B 1 ∧ 0 < c_s^2 1 1` (non-vacuity of the record predicate) | PROVED |

Hypothesis sets that are empty are closed statements, not vacuous ones: every one is instantiated
by an exact value or an exact sample point above (K14, K12; see D3 for the four L15 witness points
certified only in exact arithmetic).

## 5. Numbers (exact; every one from `qw5hs_paths.py` or a Lean `norm_num` instance)

Check table (results JSON `checks`; sources named per check):

| id | fact | measured (exact) |
|---|---|---|
| K1 | `det km1M = -16 eps k^4 Delta`, Delta the record's | difference `0`; Delta difference `0` |
| K2 | plane determinant polynomial | difference `0`; 8/8 rational spot checks (e.g. (1,1,1,1): -64; (1/10,1,2,3): -25984/5; (-1,1,1,1): 0; (-3,1/2,5,7/3): -8410000/9) |
| K3 | single-mode locus is the dispersion | cancellation `0`; det = 0 at omega = c_s k in 4 exact points; det = -48, -1536/5, 34992, 216 at omega = 2 c_s k |
| K4 | structural degeneracy | omega^2 coefficient `-16 alpha k^4 (3 eps + 2)`; constant `-16 eps k^6 (alpha - 2)`; solutions (-2/3, 2), (0, 0); det at eps = 0 is `0` |
| K5 | zero modes | rows (0,0,0) both cases; rank 2 and det 0 at (-2/3,2); at (eps=1, alpha=0, k=1, omega=1) matrix `[[0,0,-4],[0,-2,-10],[-4,-10,-26]]`, det `32`, nullspace dim `0` |
| K6 | A sign law | 12/12 grid MATCH, 0 mismatches; `A = 4 (3 eps + 2)/eps` |
| K7 | B sign law | 10/10 grid MATCH, 0 mismatches (alpha = 0 is undefined and not sampled); `B = -4 (alpha - 2)/alpha` |
| K8 | health domain | 169 grid points, 133 defined, 36 flagged undefined, **0 mismatches**; every flagged point lies on eps = 0, alpha = 0 or eps = -2/3 |
| K9 | ratio identity | difference `0` |
| K10 | sub-luminal identity | difference `0`; 8/8 points that lie in H MATCH (the 9th candidate, (-1/2,1), is off H); `c_s^2 1 (1/3) = 1` |
| K11 | extendability | see table below |
| K12 | sample table | 14 exact points; e.g. det(1,1,1,1) = -64, det(1,1,1,0) = 16, det(1/10,1,1,1) = -176/5, det(-1,1,1,1) = 0, det(1,1/3,1,1) = 0, det(-2/3,2,1,1) = 0; charpoly at (1,1,k=1,omega=0) = `-(lam+2)(lam^2-6 lam-8)`; at (1,1,1,1) = `-lam^3-26 lam^2+120 lam-64`; at (-1,1,1,1) = `-lam (lam-12)(lam-2)`; inertia by exact Sturm sequences |
| K13 | P14/P16 structure | 2 fields / 11 fields; `eps_or_alpha_field: false` |
| K14 | witnesses | A = [20, 20, 20, 4, 28/3, -12, 20]; B = [4, 20, 76, 4, 12, 4, -4/3]; c_s^2 = [1/5, 1, 19/5, 1, 9/7, -1/3, -1/15] at the seven frozen points |

`qw5hs_paths.out` records `QW5HS COMPLETE: 14/14 checks PASS.` (the capture then prints the VERDICT
and BUILD blocks and the termination line).

Witness table (K14; A, B, c_s^2 exact):

| (eps, alpha) | A | B | c_s^2 | reading |
|---|---|---|---|---|
| (1, 1) | 20 | 4 | 1/5 | P1, PHYS (sub-luminal) |
| (1, 1/3) | 20 | 20 | 1 | P1, luminal boundary |
| (1, 1/10) | 20 | 76 | 19/5 | P1, superluminal |
| (-1, 1) | 4 | 4 | 1 | P2, luminal boundary (PHYS) |
| (-3, 1/2) | 28/3 | 12 | 9/7 | P2, superluminal |
| (-1/3, 1) | -12 | 4 | -1/3 | ghost band (not H) |
| (1, 3) | 20 | -4/3 | -1/15 | B < 0 (not H) |

K11, extendability of c_s^2 (exact rationals):

| path | values |
|---|---|
| eps = 1/10, alpha = eps | 19/23 |
| eps = 1/10, alpha = eps^2 = 1/100 | 199/23 |
| eps = 1/10, alpha = 1 | 1/23 |
| eps -> 0 at alpha = 1, eps = 10^-1..10^-6 | 1/23, 1/203, 1/2003, 1/20003, 1/200003, 1/2000003 |
| alpha -> 0 at eps = 1, alpha = 10^-1..10^-6 | 19/5, 199/5, 1999/5, 19999/5, 199999/5, 1999999/5 |
| eps = -2/3, alpha = 1 or 19/10 | UNDEFINED (pole) |
| eps = -2/3, alpha = 2 | 0 under the record's total division (A = B = 0 too; ordinary arithmetic: 0/0 undefined) |

Three distinct limits at the origin (1, +infinity, 0) — no continuous extension. The eps -> 0 ray at
fixed alpha converges to 0; the alpha -> 0 ray diverges as 1/alpha.

K12 sample rows used above are printed in full in the results JSON; the inertia counts are exact
Sturm root counts, never numerical.

## 6. Build facts (frozen T1-T10)

Recipe: `build_qw5hs.py`, one Lean process at a time, `nice -n 10`, `LEAN_NUM_THREADS=2`, output
folder empty and outside the repository, the record's own lake build folder stripped from
`LEAN_PATH`; every module compiled from source.

- toolchain Lean 4.34.0-rc2 (commit `6a10ac8c22beadecabdbb0919c2b50214762f91d`); Mathlib revision
  `85e3a25e006c35636f0e53b0e9296caca2685bc0` (`lake-manifest.json`).
- record modules in the import closure: **14** — `DRV1.Law`, `DRV1.Field`, `DRV1.Scale`,
  `DRV1.Phantom`, `DRV1.Lensing`, `DRV1.Solar`, `DRV1.Cosmo`, `DRV1.Spine`, `DRV1.Health`,
  `DRV1.PPN`, `DRV1.Disc`, `DRV1.Perturb`, `DRV1.PNDerive`, `DRV1.Scalar` — all exit 0,
  0 errors, 0 sorry-warnings.
- lane modules: **1** — `QW5HS_HealthScreen` exit 0, 0 errors, 0 sorry-warnings.
- axiom walk: 53 theorem constants under QW5HS, **non-standard 0**; every line exactly
  `[propext, Classical.choice, Quot.sound]` (`qw5hs_axioms.out`).
- source scan (comment-stripped code lines): **0** lines with sorry / admit / axiom / native_decide /
  unsafe / implemented_by.
- twins: **4/4 fail as required**; controls: **4/4 compile as required** (`qw5hs_twins.out`).
- anchors: **14 record sources, SHA-256 identical before and after** (`qw5hs_anchors.out`); the 14
  hashes were also re-checked against the current files at this pass and match exactly.
- peak child resident set size (getrusage RUSAGE_CHILDREN): **3243.7 MiB**; total wall **58.3 s**
  (`qw5hs_build.out`). The rescue capture read 3241.8 MiB and had no `# total wall` line (D5); the
  spread is run-to-run load, the same order as QW4's 3240.8-3242.7 MiB.
- the run ends `QW5_HEALTH_SCREEN BUILD OK`.

Verification of the captures at this pass: the rebuilt `qw5hs_build.out`, `qw5hs_axioms.out`,
`qw5hs_twins.out` and `qw5hs_anchors.out` are identical to the rescue captures outside per-module
timings, peak RSS and the added total-wall line; the rerun of `qw5hs_paths.py` reproduces
`QW5_HEALTH_SCREEN_results.json` with only the peak-RSS entry and the two corrected descriptive
counts (D4) changed. No measured value moved.

## 7. Twins and controls (frozen T1-T4, C1-C4)

Re-run independently at this pass with the build's `LEAN_PATH`; each error is inside the twin file,
with no import or object-file error, and the goal printed is the mutated statement:

| twin | mutation | exit | error and goal |
|---|---|---|---|
| T1 `T1_det_no_delta` | `det (km1M 1 1 1 1) = -16` (Delta dropped; true value -64) | 1 | `T1_det_no_delta.lean:15:66: error: unsolved goals`, `⊢ False` |
| T2 `T2_health_needs_pos_eps` | health implies `0 < eps` (false at (-1,1): A = 4, B = 4) | 1 | `:24:2: error: linarith failed to find a contradiction`, `⊢ False` |
| T3 `T3_kernel_all_eps` | `kerVec` annihilates every row at eps = 1 (false) | 1 | `:17:60: error: unsolved goals`, rows reduce to `⊢ k = 0` and `⊢ -(k^2 * om * 6) = 0` |
| T4 `T4_cs2_always_subluminal` | `c_s^2 <= 1` from `0 < eps, 0 < alpha < 2` alone (false at (1,1/10): 19/5) | 1 | `:18:59: error: linarith failed to find a contradiction`, `⊢ False` |

Controls C1 (`det = -64`), C2 (`0 < eps ∨ eps < -2/3`), C3 (the eps = 0 kernel statement), C4 (the
criterion `alpha >= eps/(1 + 2 eps)`) all exit 0 with 0 errors. Counts equal, 4/4 and 4/4. A twin
that compiled would have meant the criteria were wrong; none did.

## 8. Provenance and commit topology

- `9dc3102b37` — FROZEN_CRITERIA.md, alone, before any script, number, Lean file or capture.
- `1c9fe3ac10` — rescue: the lane's Lean module, script, results JSON, captures and twins committed
  AS FOUND after the lane died on HTTP 402; no word claimed, no number asserted.
- this result commit — REPORT.md, DEPARTURES.md, SOURCES.md, the refreshed captures, the
  regenerated results JSON, and the two descriptive-count corrections in `qw5hs_paths.py` (D4).
  No statement, threshold or measured value changed; FROZEN_CRITERIA.md untouched.

## 9. What this is not, and the open steps

**NOT EVALUATED.** Form B's own scalar sector (the `(Q-1)^2`, `P.A`, `W`, `gamma_L F(Pi)` sector):
this lane maps the record's reduced khronometric scalar `km1M`, not form (A)'s own sector. The
physical admissibility of eps < -2/3 (`lambda = 1 + eps < 1/3`) inside the record's parameter
constraints is NOT EVALUATED; P2 is an algebraic component of the record's own formulas, not a
claim that the record admits it.

**OPEN (named).**

- (i) The placement (eps, alpha) = (0, 0) as Lean: it is the record's computer algebra (KM1 header,
  PNX1's reading), cited here, never a Lean hypothesis.
- (ii) Form B's own clock-perturbation health: the `(Q-1)^2`, `P.A`, `W`, `gamma_L F(Pi)` sector,
  open as QW4_HEALTH_CONST left it.
- (iii) Whether eps < -2/3 (lambda < 1/3) is admissible for the record's lambda: if not, P2 is
  algebraically healthy but physically excluded, and the honest domain is P1 alone. This lane does
  not decide it.
- (iv) Any repair of the KM1 reduction on the degenerate lines (eps = 0, alpha = 0, eps = -2/3):
  none is proposed by this lane and none is on the record.

No record file was written; no gate word changed; nothing adopted. `scalar_healthy`'s word stands as
the record has it, now with the scope of its domain printed.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
