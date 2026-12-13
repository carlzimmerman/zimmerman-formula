# QW5 J DERIVE — can class J be derived from (A)'s own matching conditions? (frozen criteria, 2026-12-12)

Committed ALONE, before any script, Lean file, number or build output exists in this folder. Information only:
adopts nothing, changes no gate word, applies no spine patch. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
The numbers this lane produces are dimensionless linear-analysis numbers of the record's frozen-coefficient model;
no footing enters any of them, so neither footing is used or pooled.

## 0. The named gap this lane answers

HCK1 A5 (`closure_2026_12_10/HCK1_held_clock_p18/RESULT_A5.md`, result `3c9a137423`) issued **REPAIR TERM FOUND
(new assumption; rows graded)** for class J — the direct uncapped `(1 - s)(eps/2) A.A` term with `W` compensated —
and graded its junction with A4's S3 Lopatinskii rule (`FROZEN_CRITERIA_A5.md` §2 R, Row R-S3). QW4 HCK1 JUNCTION
(`qwen_4_push/AGENTS_2026_12_11/QW4_HCK1_JUNCTION/REPORT.md`, result commit `0f7f3dcb81`) regraded the junction with
exact enclosures and found **J SURVIVES (graded rows)** on the frozen ladder. Neither lane derived class J from (A):
A5 labels it a NEW ASSUMPTION, QW4 graded it. This lane asks the derivation question and nothing else.

- **Q0 (definition and exact reduction).** State class J exactly as the record defines it — the repair term, its
  grading rows, and the junction/interface condition it assumes at the healthy-sector boundary — with the Lean and
  Python definitions quoted; then reduce the junction content to an exact statement about (A)'s variational matching
  rows.
- **Q1 (the derivation question).** Attempt a derivation of that junction content from (A)'s own matching conditions:
  (R1) the variational matching conditions at the interface (continuity of the canonical momenta / the DtN map,
  first-order junction conditions); (R2) the count/index of the interface problem; (R3) the multiplier/clock slots;
  (R4) the frozen healthy-sector requirement. Decide: J follows, is equivalent to a weaker stated condition, or cannot
  follow (a scoped no-go naming the missing ingredient), with a named family of matching conditions under which J
  fails, each member excluded by an explicit inequality.
- **Q2 (the admissible-strength check; beside the derivation but graded).** A5's own limits say the junction was
  checked at `e in {0.05, 0.2}` and **not** at the Row-S admissible `e = 1.96e-8` (`RESULT_A5.md` §2, junction caveat;
  `FROZEN_CRITERIA_A5.md` §2 R Row S). Measure the junction at the admissible strength and report whether the grade
  transfers.

## 1. Read before this file (the record; not blind)

- `closure_2026_12_10/HCK1_held_clock_p18/FROZEN_CRITERIA_A5.md` (origin `77235b51da`) §2 R, class J: the repair
  term, the convexity bound, the grid parameter `e = eps H_l in {0.05, 0.2}`, Rows R-S1, R-S3, R-ghost, F, L, S, G,
  and the word rules.
- `closure_2026_12_10/HCK1_held_clock_p18/RESULT_A5.md` (result `3c9a137423`) — the class-J words, the junction
  caveat, the Row-S `e = 1.96e-8`, and the sentence that the KL check was not run at that `e`.
- `closure_2026_12_10/HCK1_held_clock_p18/hck1_a5.py` (result `3c9a137423`) — the L2, the pencil
  `M = M0 + lam M1 + lam^2 M2`, the boundary rows `Rext` / `rows_int`, `lop`, the frozen grid.
- `closure_2026_12_10/HCK1_held_clock_p18/HCK1_A5.lean` (result `3c9a137423`) — `RJ_static`, `RJ_uncapped`,
  `RJ_bounded`, `RJ_convex`, `RJ_witness` (the whole Lean content of class J).
- `closure_2026_12_10/HCK1_held_clock_p18/FROZEN_CRITERIA_A4.md` (file `a3a6afba96`; criteria origin `e9500a26b7`
  per `RESULT_A4`) and `RESULT_A4.md`
  (result `d3ec8477c9`) — the S3 Lopatinskii definition, the junction data "all variational, from the switch" (B1-B4),
  the count statement "2 decaying modes + 1 interior for 3 conditions; 3 + 1 for 4", the eta = 10 zeros (48 of 192
  states, smallest `min abs(Delta)/median = 2.6e-14`), and "KL HOLDS with a shift s0 of about 0.7".
- `qwen_4_push/AGENTS_2026_12_11/QW4_HCK1_JUNCTION/{REPORT.md,DEPARTURES.md,MUTATE.md,FROZEN_CRITERIA.md}` (result
  commit `19fd6ec222`, criteria origin `5bb5e36a80`) — J SURVIVES on the graded rows; the ladder ratios; the exact
  certification method; the above-1000 probe was a float artefact; the named OPEN step "certified determinant
  continuation in s"; the MUTATE finding that `u_x`, `u_y` carry no time kinetic term (diagonal `s^2` coefficients
  `[-1, 0, 0, -0.125]`).
- `closure_2026_12_10/DRV1_derivation_spine/SPINE.md` (`d1ed594f3e`) — S12d OPEN; the P18M health list; "H3: NOT
  DECIDED ... Not done: the junction Kreiss-Lopatinskii condition".
- `astra_63_push/CLOSURE.md` (`6d19b7f2a9`) §3 S12d: "Require a preserved healthy sector or regrade the
  proposed new repair including its junction."

## 2. Class J exactly as the record defines it (quoted, not paraphrased)

**Definition (FROZEN_CRITERIA_A5.md §2 R, "Class J (direct uncapped term)"), verbatim:**

> Add (1 - s)(eps/2) A.A to (A), and replace W by W_eps with Legendre transform K0_eps = K0 - eps A.A/2 (K0 the
> law's P-eliminated function, K0'' = 1/(K(1 + u)^2) along A, K0'/|A| = 1/(K(1 + u)) across). Convex (so W_eps
> exists) iff eps <= 1/(K(1 + u_max)^2) on |A| <= a0 u_max; frozen u_max = 100. Linear: H_eps^-1 = H^-1 - eps. Grid
> parameter e = eps H_l in {0.05, 0.2} (eps H_t <= 0.4 < 1).

**Its junction row (FROZEN_CRITERIA_A5.md §2 R, Row R-S3), verbatim:** "R-S3: A4's S3 Lopatinskii with the repair, eta
in {100, 1000}, same scan and confined minimiser; KL HOLDS rule as A4."

**Its Lean content (HCK1_A5.lean, namespace `HCK1A5`), verbatim signatures:**

```
theorem RJ_static (H ε : ℝ) (hH : 0 < H) (hε : 0 ≤ ε) (h1 : ε * H < 1) :
    ε + 1 / (H / (1 - ε * H)) = 1 / H
theorem RJ_uncapped (Hε γ k ε : ℝ) (hH : 0 < Hε) (hγ : 0 ≤ γ) (hε : 0 < ε) :
    ε ≤ ε + 1 / (Hε + γ * k ^ 2)
theorem RJ_bounded (a c ε k2 kin : ℝ) (ha : 0 < a) (hc : 0 ≤ c) (hε : 0 < ε) (hk : 0 ≤ k2)
    (hkin : a + ε * k2 ≤ kin) : c * k2 / kin ≤ c / ε
theorem RJ_convex (K u U ε : ℝ) (hK : 0 < K) (hu : 0 ≤ u) (huU : u ≤ U)
    (hε : ε ≤ 1 / (K * (1 + U) ^ 2)) : 0 ≤ 1 / (K * (1 + u) ^ 2) - ε
```

**Its Python content (hck1_a5.py), verbatim lines:**

```
epsJ = er/Hl                         # eps = e/H_l
Hle = Hl/(1 - epsJ*Hl) if COMP else Hl
Hte = Ht/(1 - epsJ*Ht) if COMP else Ht
L2 = (LK2 + ux*dAx + uy*dAy - (Hle*ux**2 + Hte*uy**2)/2 + epsJ*(dAx**2 + dAy**2)/2 - gam*th*dPi**2/2
      + sE/(16*K)*(h.diff(t)**2 - h.diff(x)**2 - h.diff(y)**2))
```

and the junction object (`lop`): the `nb x (sdim + 1)` matrix whose first `sdim` columns are `(b0 + b1 lam)` applied to
an orthonormal basis of the stable invariant subspace of the pencil in the 8-dim state `(v; lam v)`, whose last column
is the interior row at `lam_i = -sqrt(s^2 + eta^2)`, every row divided by its 2-norm, and `Delta = abs(det)`.

**What class J assumes at the healthy-sector boundary (J_junc, frozen here):** that the composite interface problem
defined by (A)'s variational junction rows — the exterior L2 on one side, the interior Einstein-proxy h-sector on the
other, the layer term `ell = -m_L psi^2/2` — has **no non-trivial decaying solution**, i.e. `Delta != 0`, on the frozen
scan, at the ladder etas. Equivalently (Q0 below): the interface matching operator is injective on the decaying
subspace. A5 grades it by the ratio rule `min abs(Delta) < 1e-6 x median` = "zero" (A4 verbatim).

## 3. Q0 — the exact reduction (graded)

**Frozen object.** The interface problem of §2 in the record's frozen model at one state and one `(s, eta)`: exterior
decaying subspace `E^s` of dimension `nd` (`nd = 3` at theta = 1, `nd = 2` at theta = 0), interior decaying mode
`lam_i = -sqrt(s^2 + eta^2)` (`ni = 1`), `nb` variational rows (`nb = 4` at theta = 1, `nb = 3` at theta = 0). The
interface matrix is `B = [R_ext Z_s | c_int]`, `nb x (nd + ni)`.

**Q0 statements to be certified (Lean where algebraic, Python where not).**
- **S1 (counts).** `nb = nd + ni` at both theta classes: `4 = 3 + 1`, `3 = 2 + 1`, and `ni = 1` exactly.
- **S2 (equivalence).** J holds at `(s, eta)` iff `det B != 0` iff `B` is injective iff the homogeneous matching
  conditions have only the zero decaying solution.
- **S3 (span invariance).** `det (G B) = det G * det B`, so non-vanishing is invariant under every invertible
  recombination of the matching rows: J depends only on the row *span* and the symbol, never on how the rows are
  written.
- **S4 (degeneracy).** The record's kinetic matrix at the frozen state has diagonal `s^2` coefficients
  `(-1, 0, 0, -1/8)`; its kernel contains two independent vectors (`u_x`, `u_y` slots), so the symbol is degenerate
  in the kinetic slot for every state and every `e`.

**Word rules (Q0).**
- **J EQUIVALENT TO A NAMED CONDITION (exact)** iff S1-S4 are certified and S2 exhibits the junction content as an
  injectivity/rank property of the variational matching operator (a named condition stated without reference to the
  frozen scan or the 1e-6 rule).
- **NOT EVALUATED** if any of S1-S4 fails to certify.

## 4. Q1 — the derivation question (graded; the lane's primary word)

**Routes attempted, each to a decision, not to a gesture.**
- **R1 the matching conditions as a condition.** Are the record's rows exactly the variational matching conditions
  (canonical momenta / DtN continuity, first-order junction data)? If so, does their *form* force J?
- **R2 the count/index.** Does `nb = nd + ni` (or any count inequality) force J?
- **R3 the multiplier/clock slots.** Does the khronon multiplier slot, or the clock's natural condition, supply the
  missing datum? (A5's B0: on the aligned static branch the multiplier is empty — `lambda = 0`, radial current `0`,
  divergence `0` identically.)
- **R4 the frozen healthy-sector requirement.** Does the frozen requirement (Q >= 1 outside the screen; the A5 B2
  scope) force J?

**Named families of matching conditions (each must be excluded by an explicit inequality).** A member of a family is a
row set built from (A)'s own variational junction data (h continuity + the canonical momentum/flux rows of the
record's L2 with the layer term `ell`), with the stated count.
- **F1 short (weaker matching).** `nr < nd + ni`, e.g. `{h continuity, h momentum}` (`nr = 2 < 4`). J fails at every
  state: an under-determined homogeneous system has a non-trivial kernel. Inequality: `rank B <= nr < nd + ni`.
- **F2 long (stronger matching).** `nr > nd + ni`, e.g. the record's four rows plus a clock-holding Dirichlet row
  `[phi] = 0` (`nr = 5 > 4`). The interface problem is not solvable for generic data. Inequality: `rank B <= nd + ni <
  nr`, so some datum has no solution.
- **F3 duplicated / dependent rows (maximal count, degenerate span).** Two identical rows (`det B = 0` identically,
  every state, every `(s, eta)`). Inequality: `det B = 0`.
- **F4 maximal, variational, un-repaired (the record's own span at `e = 0`).** The record's own A4 S3 evaluation
  reports zeros at eta = 10 (48 of 192 states; smallest `min abs(Delta)/median = 2.6e-14`); this lane re-measures the
  point. Inequality: `min abs(Delta) < 1e-6 x median` (the record's own zero rule).

**Word rules (Q1).**
- **J DERIVED (scope)** iff a Lean-checked implication, whose only hypotheses are named matching-condition statements
  of (A) (R1-R4), concludes J_junc on the frozen window; the scope is stated and contains the frozen window. The
  implication must hold for every state of the frozen grid, not one.
- **J EQUIVALENT TO A NAMED CONDITION (exact)** iff J_junc is Lean-checked equivalent to a condition stated
  independently of J_junc, and that equivalence is what closes the derivation.
- **NO-GO (scoped)** iff (i) Q0's exact reduction is certified, (ii) every route R1-R4 is decided with a stated
  reason, (iii) at least three of F1-F4 are excluded by the stated explicit inequality, and (iv) F4 fires with the
  record's own zero rule at a named `(state, e, eta)` on the frozen scan. The scope is the frozen linear model, the
  record's variational rows, the frozen grid and the frozen scan; the missing ingredient is named.
- **OPEN (exact step)** iff the decision turns on an unproved step; the step is named and nothing else is claimed.

Only one of these four is issued as the primary Q1 word. A NO-GO does not say "J is false" (it is not: QW4's ladder
shows it holds there); it says "J is not a consequence of the named hypotheses".

## 5. Q2 — the admissible-strength junction (graded, beside the derivation)

**Check.** At the A5 thinnest state S* = `(a = 0.5, H_l = 2, H_t = 1, gamma = 2, P0 = 0.7, A0 = 0, Q0 = 0.8, m_L = 0,
theta = 1)`, run the frozen 8 x 13 scan + confined minimiser at `e in {0, 1.96e-8, 0.05, 0.2}` and
`eta in {10, 100, 1000, 10000}`, and report `min abs(Delta)/median` against the 1e-6 line. `e = 1.96e-8` is the
largest `e` at which A5's Row S still passes; `e in {0.05, 0.2}` are the graded values; `e = 0` is the un-repaired
action. Also report the exact dimensionless repair size `eps eta^2` at each cell.

**Words (Q2).** **J HOLDS AT ROW-S e** iff at `e = 1.96e-8` every ladder eta has `min abs(Delta)/median >= 1e-6`;
**J FAILS AT ROW-S e** iff some eta has `< 1e-6`; **NOT CERTIFIED (point)** if the count or the precision check fails
at the deciding point (the point is then named and excluded from the word).

## 6. Precision, controls, mutation, thresholds (all frozen now)

**Precision rules (every graded determinant).**
- Determinants and roots are computed at 60 and at 100 decimal digits; `abs(Delta_60/Delta_100 - 1) <= 1e-20`
  required at every graded point, else the point is NOT CERTIFIED and reported.
- Root residual `abs(M(lam_i) v_i)/(abs(M) abs(v_i)) <= 1e-40` at every stable root, else NOT CERTIFIED.
- Root count: `nstable = nd` required; a root with `abs(Re lam)/abs(lam) < 1e-6` is ambiguous, the point is NOT
  CERTIFIED and reported.
- These are high-precision, not exact-arithmetic, certificates; every number is reported as "high-precision
  (60/100 digits) with the above checks", never as exact.

**Control M6 (must pass).** The re-instantiated model must reproduce the record before it is used: at S*, `e = 0.2`,
`eta = 100`, the frozen scan must give `min abs(Delta)/median` agreeing with QW4's certified `0.9982` (A5's float
`lop` gives the same to its precision) to `1e-3` relative, and at `eta = 1000` with `0.999982` to `1e-6` relative.
Reproducing the record is a precondition for every word above.

**Control M7 (structural).** `det B` for the identity row set must equal `det` times `det` of the recombined row set
up to `abs(det G)`: `abs(det(G B)/det B - det G) <= 1e-12 abs(det G)` at one graded point (span invariance S3).

**Twins (each must FAIL on content).**
- **T1 Lean.** Claim "a linear map `(Fin 5 -> K) -> (Fin 3 -> K)` is injective". Must not compile.
- **T2 Lean.** Claim "a 2 x 2 matrix with two equal rows has `det != 0`". Must not compile.
- **T3 Lean.** Claim "the kinetic diagonal matrix `diag(-1, 0, 0, -1/8)` has `det != 0`". Must not compile.
- **T4 Python.** Duplicate one boundary row at S*, `e = 0.2`, `eta = 1000`; the frozen zero rule must fire
  (`min abs(Delta)/median < 1e-6`). If it does not, the criteria are wrong and DEPARTURES says so.
- **T5 Python.** Run the F2 long family (`nr = 5 > 4`); the rank test must report `rank <= 4 < 5` and exhibit a
  datum with no solution.
**Controls (must pass).**
- **C1-C3 Lean.** The same three statements with the mutation undone must compile (short map not injective; equal rows
  give `det = 0`; the degenerate matrix has `det = 0` and a kernel vector).
- **C4 Python.** The healthy run of M6 must reproduce the record (it is the control for T4/T5).

## 7. Words, files, style

- Words, exactly: **J EQUIVALENT TO A NAMED CONDITION (exact)**, **J DERIVED (scope)**, **NO-GO (scoped)**,
  **OPEN (exact step)**, and for Q2 **J HOLDS AT ROW-S e** / **J FAILS AT ROW-S e** / **NOT CERTIFIED (point)**;
  MUTATE **BITES** / **NO BITE**; controls **PASS** / **FAIL**. No gate word is written, adopted or changed. A
  negative result is a deliverable.
- Every number printed with its script, the exact hypothesis set, and the measured value and threshold stated
  separately. No absolute repository paths in committed outputs. Scratch stays in `_scratch/`, not committed.
- Files: FROZEN_CRITERIA.md (this file, alone), REPORT.md, `qw5j_pencil.py`, `qw5j_derive.py` (+ `.out`), 
  `QW5_J_DERIVE_results.json`, `scripts/QW5_J_Derive.lean` (+ build script, axiom/twin/build `.out`), `twins/` and
  `twins/controls/`, `MUTATE` records in REPORT.md, DEPARTURES.md (D1..Dn), SOURCES.md (with commit pins), and the
  peak resident memory of every long run.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
