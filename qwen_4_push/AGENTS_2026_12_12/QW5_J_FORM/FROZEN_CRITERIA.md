# QW5 J FORM — the definite boundary form (Kreiss symmetrizer) and the uniform bound on |Delta| (frozen criteria, 2026-12-12)

Committed ALONE, before any script, Lean file, number or build output exists in this folder. Information only:
adopts nothing, changes no gate word, applies no spine patch. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
The numbers this lane produces are dimensionless linear-analysis numbers of the record's frozen-coefficient model
(`closure_2026_12_10/HCK1_held_clock_p18/hck1_a5.py`, result `3c9a137423`); no footing enters any of them, so neither
footing is used or pooled.

## 0. The named gap this lane answers, and the prior information it starts from

`qwen_4_push/AGENTS_2026_12_12/QW5_J_DERIVE/REPORT.md` (result `47ce91afc4`, criteria `063b555db8`) issued
**NO-GO (scoped)** for the derivation question and named exactly one missing ingredient (§3, §8 item 1, verbatim):

> "A definite boundary form for (A)'s degenerate symbol at the healthy-sector boundary — equivalently a **uniform
> positive lower bound on `abs(Delta)` over the frozen window** (which is QW4's named OPEN step "certified determinant
> continuation in `s`", extended to `eta`), or a constraint-preservation theorem for the two constraint slots."

Its Q0 established (exact) that `J` at `(s, eta)` ⟺ `det B != 0` ⟺ the variational matching operator is injective on
the decaying subspace; that `nb = nd + ni`; that `det (G B) = det G det B`; and that the kinetic matrix has diagonal
`s^2` coefficients `(-2a, 0, 0, -sigma_E/(8K))`, a two-dimensional kernel, "for every state and every `e`".

This lane takes that named gap as its whole task: **construct the symmetrizer; prove the uniform lower bound on
`|Delta|` for the record's four-row class; or prove that the margin collapses on a named subfamily.**

**Prior information, declared.** Before this file was written, exploratory computation was run OUTSIDE the repository
(in the agent scratch directory, nothing committed) on a copy of `qw5j_pencil.py`, to choose a finite, checkable
question. It found (i) that the kinetic matrix is exactly diagonal at general parameters with a two-dimensional kernel,
(ii) that the classical "definite `H G` on the decaying subspace" statement is impossible for a dimension reason, and
(iii) a candidate exact zero of the interface determinant at one point of the record's own grid (state
`(a, H_l, H_t, gamma, P0, A0, Q0, m_L, theta) = (2, 1/2, 1, 1/2, 7/10, 3/10, 5/4, 0, 1)`, `eta = 10`, real
`s_hat = 0.0599932...`). The criteria below are written to **test** those three findings under frozen thresholds, not
to assume them: every number reported by the lane is produced by the committed scripts, and the graded statements
below are the ones the scripts decide. The exploratory numbers are not carried into the record.

## 1. Frozen objects (the record's model, quoted, not paraphrased)

- **The pencil.** `M(s, lam, eta) = M0 + lam M1 + lam^2 M2`, the 4 x 4 Euler-Lagrange symbol of A5's exterior `L2` in
  the field order `(phi, u_x, u_y, h)`, exactly as `hck1_a5.py` builds it (the repair `epsJ = e/H_l`, `H -> H/(1-eps H)`,
  `+(eps/2)|dA|^2`); the interior `L_int = sigma_E/(16K)(h_t^2 - h_x^2 - h_y^2)`.
- **The interface matrix.** `B = [R_ext Z_s | c_int]`, `nb x (nd + ni)`; `Z_s` an orthonormal basis of the stable
  invariant subspace of the companion pencil in the 8-dim state `(v; lam v)`; `c_int` the interior row at
  `lam_i = -sqrt(s^2 + eta^2)`; every row divided by its 2-norm; `Delta = abs(det B)` (A4/A5's `lop`, verbatim).
- **Kinetic symbol.** `G :=` the coefficient of `s^2` in `M` (the time-kinetic matrix of the symbol).
- **The frozen window and ladder** (A4/A5 verbatim): `Re s-hat in [0.05, 1.0]` (8 points), `Im s-hat in [-1.5, 1.5]`
  (13 points), `s = s-hat * eta`, `eta in {10, 100, 1000, 10000}`; plus the confined local minimiser of `abs(Delta)`.
- **The frozen state grid** (A4/A5 verbatim, `H_t = 1`, `sigma_E = K = 1`): `a in {1/2, 2}`, `H_l in {1/2, 2}`,
  `gamma in {1/2, 2}`, `P0 in {0, 7/10}`, `A0 in {0, 3/10}`, `Q0 in {4/5, 5/4}`, `m_L in {0, 1}`, `theta in {0, 1}`.
- **The record's four-row class `C4`** (this lane's named class): the record's own four variational rows `R_ext`
  (h continuity; h momentum `B2 = -F_h + d(ell)/dh`; the clock's natural condition `B3 = -F_phi - d_t(d(ell)/d phi_t)`;
  the `gamma dPi = 0` row `B4 = -F_ux`), the state grid of §1, the frozen window and ladder, at `e = 0` (the
  un-repaired action, i.e. the four-row span as the record writes it), with `e = 1.962e-8` (A5's Row S) as a
  secondary member of the class.
- **The record's own zero rule** (A4 verbatim, used by A5's Row R-S3 and by QW5_J_DERIVE): `min abs(Delta) <
  1e-6 x median` = "zero".

## 2. Q1 — the symmetrizer (graded)

**S1 (exact structure of `G`).** Certify symbolically at GENERAL parameters and every `e`:
`G = diag(-(2a + e eta^2/(H_l Q0^2)), 0, 0, -sigma_E/(8K))`; the two zero slots are exactly `u_x, u_y`; every nonzero
entry is strictly negative for `a, H_l, Q0, K, sigma_E > 0`, `e >= 0`. Hence `rank G = 2`, `ker G = span(e_ux, e_uy)`,
signature `(2 negative, 2 zero)`, for every state and every repair strength.

**S2 (the impossibility, graded as a theorem).** For every symmetric `H` (4 x 4, over the reals, positive definite
or not) and every subspace `E` of dimension `nd = 3`: `dim (E ∩ ker G) >= 3 + 2 - 4 = 1`, so there is `0 != v in E`
with `G v = 0`, so `v^T H G v = 0`. Word if certified: **SYMMETRIZER IMPOSSIBLE (exact)** — no symmetric `H` makes
`H G` definite (or even non-zero) on the decaying subspace, for any state and any `e`. This is the sharp form of
"S4" in QW5_J_DERIVE and it is what makes the classical Kreiss route unavailable on the kinetic slot.

**S3 (the construction on the quotiented symbol, graded).** On `C^4 / ker G ≅ C^2` the kinetic form is
`G_red = diag(-(2a + e eta^2/(H_l Q0^2)), -sigma_E/(8K))`. The explicit symmetrizer
`H_red = diag(1/(2a + e eta^2/(H_l Q0^2)), 8K/sigma_E)` is symmetric positive definite and `H_red G_red = -I_2`
exactly, so the definite boundary form is `b(v) = v^T H_red G_red v = -|v|^2`: **definiteness with the exact
constant 1**, on the propagating slots, for every state with `a, K, sigma_E > 0`, `e >= 0`. Word if certified:
**SYMMETRIZER CONSTRUCTED (scope: constraint-reduced symbol; constant 1)**. The claim is deliberately *scoped*: it is
NOT a claim that `H G` is definite on `E^s` (S2 forbids that).

**Word rules (Q1).** S2 must be Lean-checked (dimension formula over a finite-dimensional rational vector space).
S1 and S3 must be certified symbolically (exact, sympy) *and* in Lean at the frozen numbers. If S2 fails to certify:
**NOT EVALUATED (Q1)**. If S3 fails: **SYMMETRIZER IMPOSSIBLE (exact)** only.

## 3. Q2 — the uniform lower bound on |Delta| (graded; the lane's primary word)

**The question, stated exactly.** Does there exist `delta > 0` with `abs(Delta) >= delta` for every member of `C4`
(the state grid x the frozen window x the ladder)? Note `C4` is a finite union of compact windows (one per state and
ladder rung), so the question is whether the infimum over `C4` is positive.

**The reduction (graded, exact).** Certify symbolically that the interior column is exactly
`c_int ∝ (-1, -sigma_E lam_i/(8K), 0, 0)` at general parameters, so by Laplace expansion along it
`det B = d0 - (sigma_E/(8K)) lam_i d1`, where `d0 = det` of the three exterior columns in rows `(1,2,3)` and `d1` the
same in rows `(0,2,3)`. `abs(Delta)` is therefore `abs(d0 - kappa lam_i d1)` divided by the row-norm product.

**A certified zero is decisive (frozen definition).** A point of `C4` is a **certified zero** iff all of:
- (z1) `nstable = nd = 3` and no root has `abs(Re lam)/abs(lam) < 1e-3` (no axis root, no ambiguity);
- (z2) every stable root is separated: `min_{i<j} abs(lam_i - lam_j) / abs(lam_i) >= 1e-2` (no coalescence, so the
  null vectors are simple and the adjugate construction is valid);
- (z3) the root residual `abs(M(lam_i) v_i)/(abs(M) abs(v_i)) <= 1e-40`;
- (z4) `abs(Delta) <= 1e-12` at a rational `s-hat` approximation of the point, with `abs(Delta)` at 60 and at 100
  decimal digits agreeing to `<= 1e-20` relative;
- (z5) `abs(Delta)` recomputed by a SECOND, independent algorithm (LAPACK `svd` null vectors in float and the
  adjugate column in 60-100 digits) agrees to `<= 1e-10` relative;
- (z6) the collapse is linear, not a narrow accidental dip: over at least four decades of `|s-hat - s-hat*|`,
  `abs(Delta)/(abs(s-hat - s-hat*))` stays inside `[0.2, 2.0]` (the linear-scaling check);
- (z7) `abs(Delta) < 1e-6 x median` of the frozen window at that state and `eta` (the record's own zero rule fires).

A certified zero proves that no `delta > 0` exists on `C4` and therefore that J is not a theorem for `C4`.

**Word rules (Q2).**
- **NO-GO (collapse on a named family)** iff (z1)-(z7) hold at a named point of `C4`, and the named family is the
  explicit sequence `s-hat -> s-hat*` at that state and `eta` (with `abs(Delta) -> 0` linear, the rate printed), plus
  at least one further 1-parameter sequence in a state parameter that also drives `abs(Delta) -> 0`.
- **SYMMETRIZER PROVED (scope: named class; uniform bound with constants)** iff no certified zero exists AND a
  uniform lower bound is established with explicit constants on the whole of `C4` (a proof, not a scan).
- **MODULO ONE ESTIMATE (exact)** iff no certified zero exists, the reduction and the symmetrizer are exact, and the
  uniform bound reduces to exactly one named scalar estimate which is measured but not proved.
- **NOT EVALUATED (Q2)** if the model fails to reproduce the record (control M6) or a precision rule fails.

**Scope statement (frozen).** The collapse question is decided on `C4` as defined in §1: the record's state grid, its
window, its ladder. A zero at one ladder rung and one grid corner is enough for the NO-GO; the word is then scoped to
`C4` and the rungs where no zero is found are reported separately, with their measured margins.

## 4. Q3 — controls, precision, and the record anchors (all graded)

- **M6 (control, must pass).** The re-instantiated model reproduces the record before it is used: at
  `S* = (a, H_l, H_t, gamma, P0, A0, Q0, m_L, theta) = (1/2, 2, 1, 2, 7/10, 0, 4/5, 0, 1)`, `e = 0.2`, the frozen scan
  must give the certified ratio `0.998184533854762` at `eta = 100` (QW4's `0.9982`, relative `<= 1e-3`) and
  `0.9999816395650564` at `eta = 1000` (`0.999982`, relative `<= 1e-6`).
- **M7 (control, must pass).** The lane reproduces QW5_J_DERIVE's thinnest certified A4-class margin as its own
  control: at the A4 corner `(2, 1/2, 1, 1/2, 7/10, 3/10, 5/4, 0, 1)`, `e = 0`, `eta = 10`, the frozen scan plus the
  confined minimiser must give `min abs(Delta)/median = 2.189e-05` to a relative `1e-2`, and `abs(Delta)` there must
  be `3.59e-06` to a relative `1e-2`.
- **M8 (new, must pass; the resolution control).** The lane's minimiser must resolve what the record's minimiser did
  not: starting from the M7 minimum, a bisection on the smallest singular value of `B` must reach
  `sigma_min <= 1e-12` at a rational `s-hat`, with `sigma_min` decreasing monotonically over the last four
  bisection decades. If M8 fails, the M7 agreement is the final word and Q2's NO-GO cannot be issued (the report
  says so).
- **Precision rules** (as A4/A5/QW5_J_DERIVE): determinants at 60 and 100 digits with `abs(D60/D100 - 1) <= 1e-20`;
  root residual `<= 1e-40`; no ambiguous root. Every number is "high-precision (60/100 digits) with the stated
  checks", never "exact", except the symbolic statements and the Lean ones.
- **The eta tail (reported, not graded).** At three fixed `s-hat`, `abs(Delta)` is measured at
  `eta = 10^1 .. 10^5` to show the ladder's behaviour (convergence like `1/eta` was seen in exploration; the graded
  statement is only that the tail is measured and reported, with the ratio table).

## 5. Lean core (graded; every item compiled from source)

The Lean module certifies the algebraic core, under namespace `QW5JF`, standard axioms only
`[propext, Classical.choice, Quot.sound]`, zero `sorry`/`admit`/`axiom`/`native_decide`:

- **L1** `kinG` is diagonal with the record's entries `(-(2a + e eta^2/(H_l Q0^2)), 0, 0, -sigma_E/(8K))` at the frozen
  numbers; `det kinG = 0`; `e_ux` and `e_uy` are in the kernel; they are independent (rank 2 by the nonzero 2x2 minor).
- **L2** the impossibility: for every `H : Matrix (Fin 4) (Fin 4) Q` and every `E : Submodule Q (Fin 4 -> Q)` with
  `finrank E = 3`, there is `v in E`, `v != 0`, with `kinG.mulVec v = 0` and hence `v^T (H * kinG) v = 0` (so no `H`
  makes the form definite on `E`). Proof by `finrank (E ⊓ ker kinG) >= 1`.
- **L3** the reduced symmetrizer: `Hred * Gred = -1` (2x2, frozen numbers) and `Hred` is positive definite
  (`0 < x^T Hred x` for `x != 0`).
- **L4** the Laplace structure: a 4 x 4 matrix whose last column has zeros in rows 2 and 3 has determinant equal to
  the two-term expression `b03 * m0 + b13 * m1` with the two 3x3 minors; at the frozen numbers, the exact identity.
- **L5** the determinant bound at sample parameters: at a rational sample of the class (all entries rational), the
  exact value `abs(det B) = p/q > 0` and `abs(det B) >= c` with `c` printed. If a rational sample with an EXACT zero
  is found, L5 is replaced by L5' (the collapse witness): `det B = 0` exactly at that rational point, and the kernel
  vector is exhibited with `B c = 0`, `c != 0`.
- **L6** the collapse witness if any (L5'), plus the structural lemma behind it.

**Twins (each must FAIL on content).** T1: claim that the kinetic matrix is invertible (`det != 0`). T2: claim that
some symmetric `H` makes `H G` positive definite on a 3-dim subspace (the negation of L2). T3: claim that the
reduced `Hred` is not positive definite / that `Hred Gred = +1`. T4: claim that the two-term Laplace expression equals
a one-term expression (dropping the second minor).

**Controls (must compile).** C1-C4: the same statements with the mutation undone.

**Build**: from source into an empty folder OUTSIDE the repository, the record's own lake build folder OFF
`LEAN_PATH` (the pattern of `closure_2026_12_11/SLP1_radial_slip/build_slp1.py`, adjusted for this lane's depth
`LANE/../../..`), one Lean process at a time, `#print axioms` over every theorem under the namespace, peak resident
memory reported, and the run ends with `QW5JF BUILD OK` only if everything holds.

## 6. Words, files, style

- Lane outcome, one of: **SYMMETRIZER PROVED (scope: named class; uniform bound with constants)** /
  **MODULO ONE ESTIMATE (exact)** / **NO-GO (collapse on a named family)**. Sub-words, exactly:
  **SYMMETRIZER IMPOSSIBLE (exact)**, **SYMMETRIZER CONSTRUCTED (scope: constraint-reduced symbol; constant 1)**,
  **CERTIFIED ZERO (point)**, **NO CERTIFIED ZERO (class)**, MUTATE **BITES** / **NO BITE**, controls
  **PASS** / **FAIL**. No gate word is written, adopted or changed. **A5's word stays unchanged either way — this lane
  produces the ingredient; the owner decides whether the word changes.** A negative result is a deliverable.
- Every number printed with its script, the exact hypothesis set, and the measured value and threshold stated
  separately. No absolute repository paths in committed outputs. Scratch stays in `_scratch/`, not committed.
- Files: FROZEN_CRITERIA.md (this file, alone), REPORT.md, `qw5jf_pencil.py` (the model, copied from the read-only
  reference and extended), `qw5jf_form.py` (+ `.out`), `QW5_J_FORM_results.json`, `scripts/QW5_J_Form.lean`
  (+ build script, axiom/twin/build `.out`), `twins/` and `twins/controls/`, DEPARTURES.md (D1..Dn), SOURCES.md
  (with commit pins), and the peak resident memory of every long run.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
