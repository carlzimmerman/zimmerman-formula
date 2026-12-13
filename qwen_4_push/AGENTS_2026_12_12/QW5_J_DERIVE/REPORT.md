# QW5 J DERIVE — can class J be derived from (A)'s own matching conditions?

Criteria `FROZEN_CRITERIA.md` in this folder, committed ALONE first (origin `063b555db8`), before any script, Lean
file or number. Information only: adopts nothing, changes no gate word, applies no spine patch. kappa = 1/2, 5.41 and
L* FITTED; footings never pooled. No footing enters any number below: everything here is dimensionless
linear-analysis output of the record's frozen-coefficient interface model (`closure_2026_12_10/HCK1_held_clock_p18/
hck1_a5.py`, result `3c9a137423`), re-instantiated in `qw5j_pencil.py` and checked against the record before use
(control M6).

## Verdict

| Item | Word | Where |
|---|---|---|
| Q0 class J's junction content, stated and reduced exactly | **J EQUIVALENT TO A NAMED CONDITION (exact)** — J at `(s, eta)` ⟺ `det B != 0` ⟺ the variational matching operator is injective on the decaying subspace; `nb = nd + ni` at both theta classes; non-singularity is span-invariant; the kinetic matrix has a two-dimensional kernel | §1, §2 |
| Q1 the derivation question | **NO-GO (scoped)** — J does not follow from (A)'s matching conditions. Scope: the class of admissible matching-condition sets built from (A)'s variational junction data (families F1-F3, each excluded by an explicit inequality) and the exact reduction of Q0. **Not** a claim that (A)'s own four rows fail — they pass on the frozen scan (measured, thinnest certified margin `2.189e-05`, §4). The missing ingredient is named: a definite boundary form (Kreiss symmetrizer) for (A)'s degenerate symbol, equivalently a uniform positive lower bound on `abs(Delta)` — which (A) does not supply | §3, §4 |
| Q2 the junction at the Row-S admissible repair strength `e = 1.96e-8` (A5 never ran it) | **J HOLDS AT ROW-S e** — ratios `0.1135 / 4.542e-3 / 2.331e-3 / 1.286e-2` at `eta = 10/100/1000/10000`, all above the 1e-6 line, but the margin is that of the un-repaired action (`4.566e-3 / 4.630e-3 / 4.606e-3`), not the margin the graded `e = 0.05/0.2` cells show (`0.998 - 0.9999998`) | §5 |
| Beside (not graded, §4.3) | A4's `eta = 10` interface-mode zeros (**48 of 192 states, min ratio 2.6e-14**) are **not reproduced** by the certified determinant: over the A4 class the smallest certified ratio is `2.189e-05`, 0 of 128 states with a zero | §4.3 |
| A5's word | **unchanged**: `REPAIR TERM FOUND (new assumption; rows graded)`. Class J remains a NEW ASSUMPTION. Nothing here adopts it or changes a gate word | §7 |

## 1. What class J is, exactly as the record defines it

**The repair (FROZEN_CRITERIA_A5.md §2 R, "Class J (direct uncapped term)", verbatim):** "Add (1 - s)(eps/2) A.A to
(A), and replace W by W_eps with Legendre transform K0_eps = K0 - eps A.A/2 ... Convex (so W_eps exists) iff
eps <= 1/(K(1 + u_max)^2) on |A| <= a0 u_max; frozen u_max = 100. Linear: H_eps^-1 = H^-1 - eps. Grid parameter
e = eps H_l in {0.05, 0.2} (eps H_t <= 0.4 < 1)."

**Its junction row (same file, Row R-S3, verbatim):** "R-S3: A4's S3 Lopatinskii with the repair, eta in {100, 1000},
same scan and confined minimiser; KL HOLDS rule as A4."

**The Lean content of class J is exactly four algebraic facts** (`HCK1_A5.lean`, namespace `HCK1A5`):

```
RJ_static   : 0 < H → 0 ≤ ε → ε * H < 1 → ε + 1 / (H / (1 - ε * H)) = 1 / H
RJ_uncapped : 0 < Hε → 0 ≤ γ → 0 < ε → ε ≤ ε + 1 / (Hε + γ * k ^ 2)
RJ_bounded  : 0 < a → 0 ≤ c → 0 < ε → 0 ≤ k2 → a + ε * k2 ≤ kin → c * k2 / kin ≤ c / ε
RJ_convex   : 0 < K → 0 ≤ u → u ≤ U → ε ≤ 1 / (K * (1 + U) ^ 2) → 0 ≤ 1 / (K * (1 + u) ^ 2) - ε
```

No Lean theorem in the record states the junction. The junction is the Python object `lop` in `hck1_a5.py`
(verbatim): the `nb x (sdim + 1)` matrix whose first `sdim` columns are `(b0 + b1 lam)` applied to an orthonormal
basis of the stable invariant subspace of the pencil `M = M0 + lam M1 + lam^2 M2` in the 8-dim state `(v; lam v)`,
whose last column is the interior row at `lam_i = -sqrt(s^2 + eta^2)`, every row divided by its 2-norm, and
`Delta = abs(det)`.

**So class J's junction assumption — J_junc, frozen here — is:** the composite interface problem defined by (A)'s
variational junction rows (h continuity; the h-flux row with the layer term `ell = -m_L psi^2/2`; the clock's natural
condition; the `gamma dPi = 0` row where theta = 1) against the interior Einstein-proxy h-sector has **no non-trivial
decaying solution**, i.e. `det B != 0` on the frozen scan. A5 grades it by the ratio rule `min abs(Delta) <
1e-6 x median` = "zero" (A4's rule, verbatim).

**Where the assumption sits in the record's own words.** A4's junction data are "all variational, from the switch";
A4's counts are "2 decaying modes + 1 interior for 3 conditions (theta = 0); 3 + 1 for 4 (theta = 1)"; `SPINE.md`
(S12d) records "Not done: the junction Kreiss-Lopatinskii condition"; `astra_63_push/CLOSURE.md` §3 asks to "Require
a preserved healthy sector or regrade the proposed new repair including its junction". J_junc is that preserved
healthy sector, stated as a non-vanishing determinant.

## 2. Q0 — the exact reduction (word: J EQUIVALENT TO A NAMED CONDITION (exact))

| Statement | Evidence | Number |
|---|---|---|
| **S1 counts** `nb = nd + ni` | Lean `index_theta1`, `index_theta0`; Python count of decaying roots | `4 = 3 + 1` (theta = 1), `3 = 2 + 1` (theta = 0); measured `nstable = 3` at all 12 graded theta = 1 points (`qw5j_derive.out`) |
| **S2 equivalence** J ⟺ `det B != 0` ⟺ injective | Lean `det_ne_zero_iff_kernel` (from `Matrix.exists_mulVec_eq_zero_iff`), `det_ne_zero_iff_injective` | the junction content is a rank property: a non-zero kernel vector *is* an interface mode |
| **S3 span invariance** | Lean `row_recombine` (`det (G * B) = det G * det B`), `row_recombine_iff` | measured `abs(det(GB)/(det G det B) - 1) = 4.923e-80` at S*, e = 0.2, eta = 100 |
| **S4 kinetic degeneracy** | symbolic exact: the diagonal `s^2` coefficients are `(-2a, 0, 0, -sigma_E/(8K))`; at S*, e = 0.2 they are `(-1, 0, 0, -1/8)` | Lean `kinDiag_det`, `kinDiag_ker_ux`, `kinDiag_ker_uy`, `kinDiag_two_independent`: two independent kernel vectors, for every state and every e |
| **S5 homogeneity** | Lean `kernel_smul`, `kernel_add` | the decaying solutions satisfying the rows form a submodule: no amplitude argument can exclude an interface mode |

**The named condition.** J_junc ⟺ *the interface matching operator `B` is injective on
`E^s ⊕ span(c_int)`*; equivalently, the Dirichlet-to-Neumann map of the interface is well defined. This is exact and
it is the whole of class J's junction content — nothing about the repair's size, sign or Legendre compensation enters
the junction except through the symbol.

## 3. Q1 — the derivation attempt, route by route

**R1 the variational matching conditions.** The record's four rows *are* the variational (Israel-type) junction
conditions: `[h] = 0`, `B2 = -F_h + d(ell)/dh`, `B3 = -F_phi - d_t(d(ell)/d phi_t)`, `B4 = -F_ux`. They are linear
and homogeneous in the field coefficients and are fixed by the action and the switch, not by the solution (S5). By
S2-S3 the junction content is a property of their **span** and the **symbol**: the rows fix which functionals vanish,
they do not fix the rank of the resulting square matrix. So R1 gives no derivation: it gives the object whose rank J
is.

**R2 the count/index.** The record's count is exactly maximal (`nb = nd + ni`). A weaker count always has a kernel
(Lean `kernel_of_short`: `nr < nc ⟹ ∃ v ≠ 0, f v = 0`); a stronger count is never onto (Lean
`not_surjective_of_long`: `nc < nr ⟹ ∃ b, ∀ v, f v ≠ b`). At the exact count both outcomes are realised among square
matrices (Lean `count_alone_decides_nothing`: `1` and `0` of size 4). So the count is necessary and not sufficient;
the whole content left to J is one determinant, a free scalar.

**R3 the multiplier / clock slots.** On the aligned static branch the multiplier is empty — A5's B0 gives
`lambda = 0`, radial current `0`, divergence `0` identically — and the multiplier is not a slot of the frozen L2
(four slots: `phi, u_x, u_y, h`), so it contributes **zero rows**. The clock's natural condition is already row `B3`
of the `nb`; it supplies no extra datum and carries no sign. R3 gives no derivation.

**R4 the frozen healthy-sector requirement.** `Q >= 1` outside the screen (A5's B2 scope: aligned, weak field,
spherical, total source `>= 0`, `Q >= 1` on the boundary) is a **bulk inequality on the state**, not a condition on
the interface rows, and A5's own Q < 1 stationary examples (E1, E1g on CTS1; the self-sourced void E2) show it does
not hold globally. It selects which states are graded; it forces nothing about `det B`. R4 gives no derivation.

**The named families of matching conditions, each excluded by an explicit inequality.**

| Family | Count | Explicit inequality | Measured |
|---|---|---|---|
| **F1 short** `{[h] = 0, h momentum}`, S*, e = 0.2, eta = 100 | `nr = 2 < nd + ni = 4` | `rank B <= nr = 2 < 4` ⟹ a non-trivial kernel at every state | rank = 2 |
| **F2 long** the record's 4 rows `+ [phi] = 0` | `nr = 5 > nd + ni = 4` | `rank B <= nd + ni = 4 < 5` ⟹ some datum has no solution | `rank B = 4`, `rank [B | e5] = 5`: the datum `e5` has none |
| **F3 dependent** two identical rows, S*, e = 0.2, eta = 1000 | `nr = 4` | `det B = 0` identically (Lean `dup_rows_singular`) | `abs(Delta) = 0.000e+00`, ratio to the healthy median `0.000e+00`: the frozen zero rule fires |
| **F4 the record's own maximal span**, e = 0, eta = 10 | `nr = 4 = nd + ni` | the record's own zero rule `min abs(Delta) < 1e-6 x median` | **does NOT fire** — see §4.3 |

**The derivation decision.** J is not a consequence of (A)'s matching conditions:
- the matching conditions are homogeneous and span-invariant, and their count is exactly maximal, so no property of
  them (form, count, sign, normalisation) can force `det B != 0`;
- the three named admissible families F1-F3 each fail J by an explicit inequality, so the class of matching-condition
  sets does not imply J;
- the one classical route that could force it — a definite boundary form (Kreiss symmetrizer) with a monotone
  Dirichlet-to-Neumann map — is **unavailable in (A)** for a reason that is exact: the symbol's kinetic matrix is
  singular (S4), with a two-dimensional kernel in the `u_x, u_y` constraint slots, for every state and every value of
  the repair parameter. A symmetric-hyperbolic energy argument has no positive-definite kinetic form to start from,
  and the multiplier slot that might have supplied a constraint-preservation boundary datum is empty (R3).

**The missing ingredient, named.** A definite boundary form for (A)'s degenerate symbol at the healthy-sector
boundary — equivalently a **uniform positive lower bound on `abs(Delta)` over the frozen window** (which is QW4's
named OPEN step "certified determinant continuation in `s`", extended to `eta`), or a constraint-preservation theorem
for the two constraint slots. Neither exists in the record, and neither follows from the matching conditions.

## 4. Q1 — what the record's own span does (F4, and the A4 zeros)

### 4.1 The record's own four rows at S*

`e = 0` (the un-repaired action), S*, the frozen 8 x 13 scan, 99 certified points of 104 (5 excluded by the count
rule, D3):

| eta | min abs(Delta) | median | ratio | argmin |
|---|---|---|---|---|
| 10 | 2.277e-02 | 2.005e-01 | 1.135e-01 | s-hat = (1/20, 0) |
| 100 | 6.933e-04 | 1.518e-01 | 4.566e-03 | s-hat = (13/35, 0) |
| 1000 | 6.845e-04 | 1.478e-01 | 4.630e-03 | s-hat = (13/35, 0) |
| 10000 | 6.807e-04 | 1.478e-01 | 4.606e-03 | s-hat = (13/35, 0) |

No zero at any ladder eta for the un-repaired action at S*: the frozen rule's line is 1e-6 and the thinnest margin is
`4.566e-03`, 4,566x the line. So **F4 does not fire at S***.

### 4.2 The interface mode is a kernel vector, not a puzzle

At the un-repaired `(e = 0, eta = 10, s-hat = 1/20)` minimum the interface matrix is not singular (`abs(Delta) =
2.277e-02`), but the machinery's kernel vector is the mode that would become an interface mode as the determinant
crosses zero: `(c_ext1, c_ext2, c_ext3, c_int) = (1.000i, 0.0752549, 0.0964527i, 0.0305081)`. This is S2 in
practice: the junction content is exactly whether this vector is annihilated.

### 4.3 A4's eta = 10 zeros are not certified interface modes

A4 reported (RESULT_A4.md §1) zeros at eta = 10 on **48 of 192 states**, at real `s = 0.53-0.70` absolute, with the
smallest `min abs(Delta)/median = 2.6e-14`, and read them as bounded interface modes ("KL HOLDS with a shift s0 of
about 0.7").

`qw5j_f4class.py` re-measures **128 states** (the 64 parameter corners of A4's grid `x` theta, `m_L = 0`) at
`eta = 10`, `e = 0`, over a coarse window covering A4's reported locations (`Re s-hat in [0.045, 0.4]`,
`Im in [-0.5, 0.5]`) plus the frozen 8 x 13 scan and a local refinement for every state whose coarse minimum is
below 1e-2:

- **states with a refined zero: 0 of 128**;
- smallest certified ratio over the class: **`2.189e-05`**, at `(a, H_l, gamma, P0, A0, Q0) = (2, 1/2, 1/2, 7/10,
  3/10, 5/4)`, theta = 1, `s-hat = (3/50, 0)` — which is A4's own reported location (`s = 0.6` absolute at
  `eta = 10`), 9 orders of magnitude above A4's `2.6e-14`.

The location matches A4; the value does not. The record's `lop` is a float ordered-QZ construction, and QW4 already
certified that this construction is quantitatively wrong wherever it is well-conditioned above eta = 1000 (all 82
QZ-valid points at eta = 1000 differ from the certified determinant by more than 1e-2, worst 437x). The consistent
reading — stated here as the explanation, with the certified number as the evidence — is that A4's eta = 10 zeros are
the same float artifact, not interface modes. Consequence: the frozen rule's verdict at eta = 10 is **KL HOLDS**
(thinnest certified margin `2.189e-05`), so A4's "shift s0 about 0.7" is not needed on this evidence. **This is a
statement about the model's linear determinant, not about A4's physics word**, and it is beside Q1 (it is what makes
F4 not fire).

## 5. Q2 — the junction at the Row-S admissible repair strength

A5's Row S allows `e <= 1.96e-8`; the junction row R-S3 was graded at `e in {0.05, 0.2}` and A5's own limits say the
KL check "was also run at e = 0.05 and 0.2, not at the Row-S e = 2e-8". The repair enters the symbol through
`eps eta^2` (`eps = e/H_l`), so `e` and the ladder's `eta` are **not independent**:

| e | eps eta^2 at eta = 10 / 100 / 1000 / 10000 | ratios (frozen scan + confined minimiser, 60 digits) |
|---|---|---|
| 0 (un-repaired) | 0 / 0 / 0 / 0 | 1.135e-01 / 4.566e-03 / 4.630e-03 / 4.606e-03 |
| **1.962e-08 (Row S)** | 9.81e-07 / 9.81e-05 / 9.81e-03 / 9.81e-01 | **1.135e-01 / 4.542e-03 / 2.331e-03 / 1.286e-02** |
| 0.05 | 2.5 / 2.5e+02 / 2.5e+04 / 2.5e+06 | 5.124e-01 / 9.981e-01 / 9.99980e-01 / 9.999998e-01 |
| 0.2 (the graded value) | 10 / 1.0e+03 / 1.0e+05 / 1.0e+07 | 8.776e-01 / 9.98185e-01 / 9.99982e-01 / 9.999998e-01 |

**Word: J HOLDS AT ROW-S e** — no cell at `e = 1.962e-8` is below the 1e-6 line. But the margin there is the
un-repaired margin (`2.331e-03` at eta = 1000, 2,331x the line; `4.542e-03` at eta = 100), not the near-unit margin
of the graded cells (`0.998 - 0.9999998`). The graded junction evidence lives at `eps eta^2` between 2.5 and 1e7; the
admissible strength lives at `9.8e-07 .. 9.8e-01`. **The record's junction grade therefore transfers to the
admissible strength as a pass above the line, not as a margin.** The repair at the admissible strength even lowers the
eta = 1000 margin (4.630e-03 -> 2.331e-03).

## 6. Controls, twins, build

- **M6 (control, must pass): PASS.** The re-instantiated model reproduces the record before it is used: at S*,
  `e = 0.2`, the certified ratio is `0.998184533854762` at eta = 100 (QW4's certified `0.9982`, relative
  `1.549e-05`) and `0.9999816395650564` at eta = 1000 (QW4's `0.999982`, relative `3.604e-07`).
- **Precision (every graded determinant):** 60 and 100 decimal digits, required `abs(Delta_60/Delta_100 - 1) <=
  1e-20`; measured over the 18 graded cells (16 Q2 cells, F3 and F4) the worst 60/100 disagreement is `2e-64` (every cell between `1e-77` and `1e-64`). Root
  residual `abs(M lam v)/(abs(M) abs(v))`: worst `2e-68`. No ambiguous root (`abs(Re lam)/abs(lam) >= 6e-02` at every
  graded point).
- **T4 (Python twin, must bite): BITES.** One duplicated boundary row at S*, e = 0.2, eta = 1000 gives `abs(Delta) =
  3.142e-89 / 0.000e+00 / 6.284e-89` at `s-hat = (1/2, 0) / (1/2, 1/4) / (1/20, 0)`, ratios `1.307e-85 / 0 / 2.613e-85`
  — the frozen zero rule fires at all three probed points (3/3).
- **T5 (Python twin, must bite): BITES.** The F2 long family reports `rank = 4 < 5` and `rank [B | e5] = 5`, so the
  over-determined matching is unsatisfiable.
- **Lean:** `scripts/QW5_J_Derive.lean`, namespace `QW5J`, **23 declarations** (22 theorems plus the equation lemma
  `kinDiag.eq_1`), every axiom set a subset of `[propext, Classical.choice, Quot.sound]` (19 on the full three, 2 on
  `[propext]`, 2 on `[propext, Quot.sound]`; `QW5J_AxAll` audit: `AUDIT QW5J: theorems 23, non-standard 0`); 0
  `sorry`/`admit`/`axiom`/`native_decide` code lines; every hypothesis set has a witness (`witness_short`,
  `witness_long`, `witness_dup`, `witness_compensation`, `witness_kin`).
- **Build:** from source into an empty folder outside the repository, the record's own lake build folder OFF
  `LEAN_PATH` (0 record build entries on the path), one Lean process at a time: `QW5J BUILD OK`. Twins 3/3 fail on
  content (`T1_short_injective`, `T2_dup_det`, `T3_kinetic_invertible`), controls 3/3 compile
  (`C1_short_not_injective`, `C2_dup_det_zero`, `C3_kinetic_singular`).
- **Peak resident memory:** Lean 3.07 GiB (largest process, `QW5J_AxAll`; lane module 2.81 GiB); Python main run
  97.8 MB (119.8 s), class run 70.0 MB (219.2 s), MUTATE run 97.8 MB (see `qw5j_derive_MUTATE.out`).

## 7. What is NOT claimed

- **A5's word is unchanged.** `REPAIR TERM FOUND (new assumption; rows graded)` stands, class J remains a NEW
  ASSUMPTION, and nothing here adopts it, adopts anything else, or changes a gate word.
- **No claim that (A)'s own rows fail.** They pass on the frozen scan (thinnest certified margin `2.189e-05` over the
  A4 class at eta = 10; `4.566e-03` at S*, eta = 100, un-repaired). The no-go is about *derivability*, not about the
  record's row set.
- **No claim about nature, and no footing.** Linear, frozen coefficients, dimensionless; no data; no footing is used
  or pooled.
- **The F4 leg of the frozen NO-GO rule did not fire** — the criteria's clause (iv) presumed A4's eta = 10 zeros were
  genuine interface modes; the certified determinant does not reproduce them (§4.3). The word is issued on clauses
  (i)-(iii); DEPARTURES D2 records the criteria error.

## 8. Remaining open steps (named, for the next wave)

1. **A definite boundary form for the degenerate symbol** (equivalently a uniform lower bound on `abs(Delta)`, i.e.
   QW4's certified continuation in `s` extended to `eta`, or a constraint-preservation theorem for the `u_x, u_y`
   slots): the one missing ingredient of the derivation. Without it, class J stays a new assumption.
2. **A4's eta = 10 zeros re-examined**: 192-state certified rerun *beside* the float QZ path, to settle whether A4's
   48 zeros and its "shift s0 about 0.7" survive at all (this lane's 128-state certified run says no; the
   192-state coverage and the float path beside are not done here).
3. **The excluded scan points**: 5 of 104 points at eta in {10, 100, 1000} have a decaying-root count different from
   `nd = 3` and are excluded by the frozen rule; itemising them and the reason (axis root or coalescence) is not done
   here.
4. **theta = 0 KL ladder**: the theta = 0 class is scanned only at eta = 10 in the F4 class run; its ladder is OPEN
   (QW4's named step, unchanged).
5. **The e-ladder between 1.962e-8 and 0.05**: the margin's dependence on `eps eta^2` is measured at four points
   only; where the margin crosses from the un-repaired value to unit is not located.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
