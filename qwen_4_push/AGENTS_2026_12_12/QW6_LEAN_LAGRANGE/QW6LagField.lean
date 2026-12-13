import QW6LagOps

/-!
# QW6LagField — the Lagrangian field in `C(Icc u1 u2, R)^2`, its bound, its Lipschitz constant, and
Picard–Lindeloef

Lane QW6_LEAN_LAGRANGE, qwen_4_push wave 2026-12-12 (neon blueprint L1). Information only; adopts
nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled.

The frozen M1–M4 system in the u-form, along the label characteristics `lambda |-> X(tau,lambda)`,
is the ODE in `tau`

    X' = V,        V' = -(1 + q lambda)/X^2 + W'(p),      p = (q lambda - C)/X^2

(THEORY.md M1–M4 in the Lagrangian frame; `QW5Chain5.MovingFields` E1/E2 along `X' = V`,
`QW5ShortTimeType.characteristic_charge`, `characteristic_velocity`). **The right side contains no
`lambda`-derivative of the state**: it is algebraic in `(X,V)` at the label, composed with the
carrier value `c lambda X` and `W'`. That is the whole point of the Lagrangian formulation — the
Eulerian field `(Q,V) |-> (-V Q_u, -V V_u + ...)` loses one derivative; this one loses none.

Proved here, with no `sorry`:

* `LagData` — the record's bounded-data hypotheses, printed as one structure.
* `LagData.rhsV` — the field on the slice, through the clamped surrogates of `QW6LagOps`, so it is
  defined and Lipschitz everywhere; `rhsV_eq_true` proves it is the record's own expression on the
  admissible region.
* `LagData.continuous_rhsV` — the field, read as a slice, is continuous in `lambda`.
* `LagData.lagField` — the field as a map `Lag2 -> Lag2`; `lagField_pointwise` is **the
  derivative-loss theorem**.
* `LagData.lagField_norm_le_max`, `lagField_lipschitz` — the explicit `M` and `Λ`.
* `lag_picard_exists` — Picard–Lindeloef in `C(Icc u1 u2, R)^2` on `[0, T*]`, `T* > 0`.
* `lag_solution_mem_ball` — the Grönwall estimate: the solution stays in the unit ball.
-/

noncomputable section

namespace QW6Lag

open Set Filter Metric
open scoped Topology

/-! ## 1 · the slice space and the Lagrangian state -/

/-- The slice space over the label/radius annulus: continuous functions with the sup norm. This is
a Banach space in pinned Mathlib (`ContinuousMap` over a compact domain with complete codomain) — no
construction is needed, which is the first half of the blueprint's L1 step. -/
abbrev Slice (u1 u2 : ℝ) : Type := C(Icc u1 u2, ℝ)

/-- The Lagrangian state `(X, V)` of the transport block: position and velocity as slices. -/
abbrev Lag2 (u1 u2 : ℝ) : Type := Slice u1 u2 × Slice u1 u2

/-- **T1: the slice product is a complete normed space, by `inferInstance` from pinned Mathlib.** -/
theorem lag2_complete (u1 u2 : ℝ) : CompleteSpace (Lag2 u1 u2) := inferInstance

/-! ## 2 · the record's bounded data, printed -/

/-- **The bounded-data hypotheses of the short-time Lagrangian argument.** Every field is a datum
the record's own slice supplies (the charge profile on labels, the carrier field on the annulus, the
potential's derivative on the cap); every inequality is a bound the record's certificate already
carries. Nothing is measured or fitted: `M` and `Λ` are *computed* from these fields in `MV` and
`KV` below. -/
structure LagData (u1 u2 : ℝ) where
  /-- the annulus is non-degenerate and inside the positive half-line -/
  hu1 : 0 < u1
  hu : u1 ≤ u2
  /-- the charge profile on labels -/
  q : Icc u1 u2 → ℝ
  /-- its sup bound -/
  Qmax : ℝ
  hQmax : 0 ≤ Qmax
  hq : Continuous q
  hqbound : ∀ lam, |q lam| ≤ Qmax
  /-- the position floor -/
  xm : ℝ
  hxm : 0 < xm
  /-- the polarization cap -/
  p0 : ℝ
  hp0 : 0 ≤ p0
  /-- the carrier field `c(lam, u)` on the annulus, as a continuous function on the compact square -/
  c : Icc u1 u2 × Icc u1 u2 → ℝ
  Cmax : ℝ
  hCmax : 0 ≤ Cmax
  Lc : ℝ
  hLc : 0 ≤ Lc
  hccont : Continuous c
  hcbound : ∀ lam u, |c (lam, u)| ≤ Cmax
  hclip : ∀ (lam : Icc u1 u2) (u u' : Icc u1 u2),
    |c (lam, u) - c (lam, u')| ≤ Lc * |(u : ℝ) - (u' : ℝ)|
  /-- the potential's first derivative on the cap -/
  W' : ℝ → ℝ
  LipW : ℝ
  hLipW : 0 ≤ LipW
  MW : ℝ
  hMW : 0 ≤ MW
  hWcont : ContinuousOn W' (Icc (-p0) p0)
  hWlip : ∀ p ∈ Icc (-p0) p0, ∀ p' ∈ Icc (-p0) p0, |W' p - W' p'| ≤ LipW * |p - p'|
  hWbound : ∀ p ∈ Icc (-p0) p0, |W' p| ≤ MW

namespace LagData

variable {u1 u2 : ℝ} (D : LagData u1 u2)

/-! ## 3 · the field: clamped everywhere, the record's own on the admissible region -/

/-- The carrier at label `lam` and position `X`, clamped into the annulus (the identity there). -/
def cPt (lam : Icc u1 u2) (X : ℝ) : ℝ :=
  D.c (lam, ⟨safePos u1 u2 X, safePos_mem D.hu X⟩)

/-- The record's own polarization at a label and an annulus position. -/
def polTrue (lam : Icc u1 u2) (X : Icc u1 u2) : ℝ :=
  (D.q lam - D.c (lam, X)) * (1 / (X : ℝ) ^ 2)

/-- The clamped polarization the field is built from. -/
def polClamped (lam : Icc u1 u2) (X : ℝ) : ℝ :=
  (D.q lam - D.cPt lam X) * safeInvSq D.xm X

/-- The clamped polarization, clamped into the cap. -/
def polHat (lam : Icc u1 u2) (X : ℝ) : ℝ := safeClamp D.p0 (D.polClamped lam X)

/-- **The Lagrangian velocity field**, clamped: `-(1 + q lambda)/X^2 + W'(p)`. -/
def rhsV (lam : Icc u1 u2) (X : ℝ) : ℝ :=
  -((1 + D.q lam) * safeInvSq D.xm X) + D.W' (D.polHat lam X)

/-- The record's own velocity field, verbatim: no clamp anywhere. -/
def rhsV_true (lam : Icc u1 u2) (X : Icc u1 u2) : ℝ :=
  -((1 + D.q lam) * (1 / (X : ℝ) ^ 2)) + D.W' (D.polTrue lam X)

theorem polHat_mem (lam : Icc u1 u2) (X : ℝ) : D.polHat lam X ∈ Icc (-D.p0) D.p0 :=
  safeClamp_mem D.hp0 _

/-- The clamped position at an annulus point is the point itself (as a subtype). -/
theorem cPt_eq {lam : Icc u1 u2} (X : Icc u1 u2) : D.cPt lam (X : ℝ) = D.c (lam, X) := by
  unfold cPt
  simp only [safePos_eq X.2]

theorem polClamped_eq_true {lam : Icc u1 u2} {X : Icc u1 u2} (hx : D.xm ≤ (X : ℝ)) :
    D.polClamped lam (X : ℝ) = D.polTrue lam X := by
  unfold polClamped polTrue
  rw [D.cPt_eq X, safeInvSq_eq hx]

/-- Clamping is the identity on the admissible cap. -/
theorem polHat_eq {lam : Icc u1 u2} {X : ℝ} (hp : |D.polClamped lam X| ≤ D.p0) :
    D.polHat lam X = D.polClamped lam X := safeClamp_eq hp

/-- **Agreement with the record's field** on the admissible region: `X >= xm` and `|p| <= p0`. -/
theorem rhsV_eq_true {lam : Icc u1 u2} {X : Icc u1 u2} (hx : D.xm ≤ (X : ℝ))
    (hp : |D.polTrue lam X| ≤ D.p0) :
    D.rhsV lam (X : ℝ) = D.rhsV_true lam X := by
  unfold rhsV rhsV_true polHat
  rw [D.polClamped_eq_true hx, safeClamp_eq hp, safeInvSq_eq hx]

/-! ## 4 · continuity in the label: the field is a slice -/

/-- **The field is continuous in `lambda`**: every ingredient is a composition of the data
continuity with the clamps of `QW6LagOps`. This is what makes `lagField` an element of the Banach
space, and it is the step the Eulerian formulation cannot take. -/
theorem continuous_rhsV (y : Lag2 u1 u2) :
    Continuous fun lam : Icc u1 u2 => D.rhsV lam (y.1 lam) := by
  have hq1 : Continuous fun lam : Icc u1 u2 => 1 + D.q lam :=
    continuous_const.add D.hq
  have hsis : Continuous fun lam : Icc u1 u2 => safeInvSq D.xm (y.1 lam) :=
    (continuous_safeInvSq D.hxm).comp y.1.continuous
  have hsub : Continuous fun lam : Icc u1 u2 =>
      (⟨safePos u1 u2 (y.1 lam), safePos_mem D.hu (y.1 lam)⟩ : Icc u1 u2) :=
    Continuous.subtype_mk ((continuous_safePos u1 u2).comp y.1.continuous) _
  have hcpt : Continuous fun lam : Icc u1 u2 => D.cPt lam (y.1 lam) := by
    unfold cPt
    exact D.hccont.comp (continuous_id.prodMk hsub)
  have harg : Continuous fun lam : Icc u1 u2 =>
      (D.q lam - D.cPt lam (y.1 lam)) * safeInvSq D.xm (y.1 lam) :=
    (D.hq.sub hcpt).mul hsis
  have hcl : Continuous fun lam : Icc u1 u2 =>
      safeClamp D.p0 ((D.q lam - D.cPt lam (y.1 lam)) * safeInvSq D.xm (y.1 lam)) :=
    (continuous_safeClamp D.p0).comp harg
  have hW : ContinuousOn D.W' (Icc (-D.p0) D.p0) := D.hWcont
  have hWc : Continuous fun lam : Icc u1 u2 => D.W' (safeClamp D.p0
      ((D.q lam - D.cPt lam (y.1 lam)) * safeInvSq D.xm (y.1 lam))) :=
    hW.comp_continuous hcl (fun lam => safeClamp_mem D.hp0 _)
  exact (hq1.mul hsis).neg.add hWc

/-- **The Lagrangian field as a map on the slice product.** -/
def lagField (y : Lag2 u1 u2) : Lag2 u1 u2 :=
  (y.2, ⟨fun lam => D.rhsV lam (y.1 lam), D.continuous_rhsV y⟩)

@[simp] theorem lagField_fst (y : Lag2 u1 u2) : (D.lagField y).1 = y.2 := rfl

@[simp] theorem lagField_snd_apply (y : Lag2 u1 u2) (lam : Icc u1 u2) :
    (D.lagField y).2 lam = D.rhsV lam (y.1 lam) := rfl

/-! ## 5 · the derivative-loss theorem -/

/-- **T2: the field at a label reads only the state at that label.** Two states that agree at
`lambda` have the same field value at `lambda`. No `lambda`-derivative of the state is consumed, so
the map is `C^0 -> C^0` and Picard–Lindeloef applies in `C(Icc u1 u2, R)^2`. A formula containing
`deriv` cannot satisfy this congruence. -/
theorem lagField_pointwise (y z : Lag2 u1 u2) (lam : Icc u1 u2)
    (hX : y.1 lam = z.1 lam) (hV : y.2 lam = z.2 lam) :
    (D.lagField y).1 lam = (D.lagField z).1 lam ∧
      (D.lagField y).2 lam = (D.lagField z).2 lam := by
  refine ⟨?_, ?_⟩
  · rw [lagField_fst, lagField_fst, hV]
  · rw [lagField_snd_apply, lagField_snd_apply, hX]

/-! ## 6 · the explicit constants `M` and `Λ` -/

/-- **The bound `M`** of the field: `(1 + Qmax)/xm^2 + MW`. -/
def MV : ℝ := (1 + D.Qmax) * (1 / D.xm ^ 2) + D.MW

/-- **The Lipschitz constant `Λ`**: the inverse-square contribution `2/xm^3` and the potential's
slope times the polarization's X-Lipschitz constant. -/
def KV : ℝ := (1 + D.Qmax) * (2 / D.xm ^ 3)
  + D.LipW * (D.Lc * (1 / D.xm ^ 2) + (D.Qmax + D.Cmax) * (2 / D.xm ^ 3))

/-- **The pair Lipschitz constant**: the identity on the transported slot, `KV` on the force. -/
def KB : ℝ := max 1 D.KV

theorem inv_sq_nonneg : (0 : ℝ) ≤ 1 / D.xm ^ 2 := by
  have := D.hxm
  positivity

theorem two_inv_cube_nonneg : (0 : ℝ) ≤ 2 / D.xm ^ 3 := by
  have := D.hxm
  positivity

theorem MV_nonneg : 0 ≤ D.MV := by
  unfold MV
  nlinarith [D.hQmax, D.hMW, D.inv_sq_nonneg]

theorem KV_nonneg : 0 ≤ D.KV := by
  unfold KV
  have h3 : (0 : ℝ) ≤ D.Lc * (1 / D.xm ^ 2) + (D.Qmax + D.Cmax) * (2 / D.xm ^ 3) := by
    nlinarith [D.inv_sq_nonneg, D.two_inv_cube_nonneg, D.hQmax, D.hCmax, D.hLc]
  nlinarith [D.hLipW, D.hQmax, D.inv_sq_nonneg, D.two_inv_cube_nonneg]

theorem KB_nonneg : 0 ≤ D.KB := le_trans zero_le_one (le_max_left _ _)

theorem one_le_KB : 1 ≤ D.KB := le_max_left _ _

theorem KV_le_KB : D.KV ≤ D.KB := le_max_right _ _

theorem KB_pos : 0 < D.KB := lt_of_lt_of_le one_pos D.one_le_KB

/-! ## 7 · the bound and the Lipschitz estimate -/

theorem abs_polHat_le (lam : Icc u1 u2) (X : ℝ) : |D.polHat lam X| ≤ D.p0 := by
  have := D.polHat_mem lam X
  rw [abs_le]
  exact this

theorem abs_one_add_q (lam : Icc u1 u2) : |1 + D.q lam| ≤ 1 + D.Qmax := by
  have h := D.hqbound lam
  rw [abs_le] at h ⊢
  constructor <;> linarith [h.1, h.2]

/-- **T3, the bound.** `|V'| <= M` for every state. -/
theorem abs_rhsV_le (lam : Icc u1 u2) (X : ℝ) : |D.rhsV lam X| ≤ D.MV := by
  have hsis : |safeInvSq D.xm X| ≤ 1 / D.xm ^ 2 := by
    rw [abs_of_pos (safeInvSq_pos D.hxm X)]
    exact safeInvSq_le D.hxm X
  have h1 : |(1 + D.q lam) * safeInvSq D.xm X| ≤ (1 + D.Qmax) * (1 / D.xm ^ 2) := by
    rw [abs_mul]
    refine mul_le_mul (D.abs_one_add_q lam) hsis (abs_nonneg _) ?_
    nlinarith [D.hQmax]
  have h2 : |D.W' (D.polHat lam X)| ≤ D.MW := D.hWbound _ (D.polHat_mem lam X)
  calc |D.rhsV lam X| = |-((1 + D.q lam) * safeInvSq D.xm X) + D.W' (D.polHat lam X)| := rfl
    _ ≤ |(1 + D.q lam) * safeInvSq D.xm X| + |D.W' (D.polHat lam X)| := by
        have h := abs_add_le (-((1 + D.q lam) * safeInvSq D.xm X)) (D.W' (D.polHat lam X))
        rwa [abs_neg] at h
    _ ≤ D.MV := by unfold MV; linarith

/-- The polarization's X-Lipschitz constant, as a formula in the data. -/
theorem abs_pol_sub_le (lam : Icc u1 u2) (X X' : ℝ) :
    |D.polClamped lam X - D.polClamped lam X'|
      ≤ (D.Lc * (1 / D.xm ^ 2) + (D.Qmax + D.Cmax) * (2 / D.xm ^ 3)) * |X - X'| := by
  have hsis : ∀ Z : ℝ, |safeInvSq D.xm Z| ≤ 1 / D.xm ^ 2 := fun Z => by
    rw [abs_of_pos (safeInvSq_pos D.hxm Z)]
    exact safeInvSq_le D.hxm Z
  have hsp : |safePos u1 u2 X - safePos u1 u2 X'| ≤ |X - X'| := safePos_lipschitz u1 u2 X X'
  have hcpt : |D.cPt lam X - D.cPt lam X'| ≤ D.Lc * |safePos u1 u2 X - safePos u1 u2 X'| := by
    simpa only [cPt] using
      (D.hclip lam ⟨safePos u1 u2 X, safePos_mem D.hu X⟩
        ⟨safePos u1 u2 X', safePos_mem D.hu X'⟩)
  have hc : |D.cPt lam X - D.cPt lam X'| ≤ D.Lc * |X - X'| := by
    calc |D.cPt lam X - D.cPt lam X'| ≤ D.Lc * |safePos u1 u2 X - safePos u1 u2 X'| := hcpt
      _ ≤ D.Lc * |X - X'| := mul_le_mul_of_nonneg_left hsp D.hLc
  have hbc : |D.q lam - D.cPt lam X'| ≤ D.Qmax + D.Cmax := by
    have h := D.hqbound lam
    have h2 : |D.cPt lam X'| ≤ D.Cmax := by
      simpa only [cPt] using D.hcbound lam ⟨safePos u1 u2 X', safePos_mem D.hu X'⟩
    rw [abs_le] at h h2 ⊢
    constructor <;> linarith [h.1, h.2, h2.1, h2.2]
  have e : D.polClamped lam X - D.polClamped lam X'
      = (D.cPt lam X' - D.cPt lam X) * safeInvSq D.xm X
        + (D.q lam - D.cPt lam X') * (safeInvSq D.xm X - safeInvSq D.xm X') := by
    unfold polClamped
    ring
  have hA : |(D.cPt lam X' - D.cPt lam X) * safeInvSq D.xm X|
      ≤ D.Lc * |X - X'| * (1 / D.xm ^ 2) := by
    rw [abs_mul, abs_sub_comm (D.cPt lam X') (D.cPt lam X)]
    exact mul_le_mul hc (hsis X) (abs_nonneg _) (by nlinarith [D.hLc, abs_nonneg (X - X')])
  have hB : |(D.q lam - D.cPt lam X') * (safeInvSq D.xm X - safeInvSq D.xm X')|
      ≤ (D.Qmax + D.Cmax) * (2 / D.xm ^ 3 * |X - X'|) := by
    rw [abs_mul]
    exact mul_le_mul hbc (safeInvSq_lipschitz D.hxm X X') (abs_nonneg _)
      (by nlinarith [D.hQmax, D.hCmax])
  calc |D.polClamped lam X - D.polClamped lam X'|
      = |(D.cPt lam X' - D.cPt lam X) * safeInvSq D.xm X
        + (D.q lam - D.cPt lam X') * (safeInvSq D.xm X - safeInvSq D.xm X')| := by rw [e]
    _ ≤ |(D.cPt lam X' - D.cPt lam X) * safeInvSq D.xm X|
          + |(D.q lam - D.cPt lam X') * (safeInvSq D.xm X - safeInvSq D.xm X')| := abs_add_le _ _
    _ ≤ D.Lc * |X - X'| * (1 / D.xm ^ 2) + (D.Qmax + D.Cmax) * (2 / D.xm ^ 3 * |X - X'|) := by
        linarith
    _ = (D.Lc * (1 / D.xm ^ 2) + (D.Qmax + D.Cmax) * (2 / D.xm ^ 3)) * |X - X'| := by ring

/-- **T3, the Lipschitz estimate.** `|V'(X) - V'(X')| <= Λ |X - X'|` with the explicit `Λ`. -/
theorem abs_rhsV_sub_le (lam : Icc u1 u2) (X X' : ℝ) :
    |D.rhsV lam X - D.rhsV lam X'| ≤ D.KV * |X - X'| := by
  have hsis : |safeInvSq D.xm X - safeInvSq D.xm X'| ≤ 2 / D.xm ^ 3 * |X - X'| :=
    safeInvSq_lipschitz D.hxm X X'
  have h1 : |(1 + D.q lam) * (safeInvSq D.xm X - safeInvSq D.xm X')|
      ≤ (1 + D.Qmax) * (2 / D.xm ^ 3) * |X - X'| := by
    rw [abs_mul]
    have hq := D.abs_one_add_q lam
    have h := mul_le_mul hq hsis (abs_nonneg _) (by nlinarith [D.hQmax])
    calc |1 + D.q lam| * |safeInvSq D.xm X - safeInvSq D.xm X'|
        ≤ (1 + D.Qmax) * (2 / D.xm ^ 3 * |X - X'|) := h
      _ = (1 + D.Qmax) * (2 / D.xm ^ 3) * |X - X'| := by ring
  have hcl : |D.polHat lam X - D.polHat lam X'| ≤ |D.polClamped lam X - D.polClamped lam X'| :=
    safeClamp_lipschitz D.p0 (D.polClamped lam X) (D.polClamped lam X')
  have h2 : |D.W' (D.polHat lam X) - D.W' (D.polHat lam X')|
      ≤ D.LipW * ((D.Lc * (1 / D.xm ^ 2) + (D.Qmax + D.Cmax) * (2 / D.xm ^ 3)) * |X - X'|) := by
    calc |D.W' (D.polHat lam X) - D.W' (D.polHat lam X')|
        ≤ D.LipW * |D.polHat lam X - D.polHat lam X'| :=
          D.hWlip _ (D.polHat_mem lam X) _ (D.polHat_mem lam X')
      _ ≤ D.LipW * |D.polClamped lam X - D.polClamped lam X'| :=
          mul_le_mul_of_nonneg_left hcl D.hLipW
      _ ≤ D.LipW * ((D.Lc * (1 / D.xm ^ 2) + (D.Qmax + D.Cmax) * (2 / D.xm ^ 3)) * |X - X'|) :=
          mul_le_mul_of_nonneg_left (D.abs_pol_sub_le lam X X') D.hLipW
  have e : D.rhsV lam X - D.rhsV lam X'
      = -((1 + D.q lam) * (safeInvSq D.xm X - safeInvSq D.xm X'))
        + (D.W' (D.polHat lam X) - D.W' (D.polHat lam X')) := by
    unfold rhsV
    ring
  calc |D.rhsV lam X - D.rhsV lam X'|
      = |-((1 + D.q lam) * (safeInvSq D.xm X - safeInvSq D.xm X'))
        + (D.W' (D.polHat lam X) - D.W' (D.polHat lam X'))| := by rw [e]
    _ ≤ |(1 + D.q lam) * (safeInvSq D.xm X - safeInvSq D.xm X')|
          + |D.W' (D.polHat lam X) - D.W' (D.polHat lam X')| := by
        have h := abs_add_le (-((1 + D.q lam) * (safeInvSq D.xm X - safeInvSq D.xm X')))
          (D.W' (D.polHat lam X) - D.W' (D.polHat lam X'))
        simpa only [abs_neg] using h
    _ ≤ (1 + D.Qmax) * (2 / D.xm ^ 3) * |X - X'|
          + D.LipW * ((D.Lc * (1 / D.xm ^ 2) + (D.Qmax + D.Cmax) * (2 / D.xm ^ 3)) * |X - X'|) := by
        linarith
    _ = D.KV * |X - X'| := by unfold KV; ring

/-! ## 8 · the pair bound and the pair Lipschitz estimate -/

/-- The field is bounded by `M` on the transported slot. -/
theorem norm_snd_lagField_le (y : Lag2 u1 u2) : ‖(D.lagField y).2‖ ≤ D.MV := by
  rw [ContinuousMap.norm_le _ D.MV_nonneg]
  intro lam
  rw [lagField_snd_apply]
  exact D.abs_rhsV_le lam _

/-- **T3, the pair Lipschitz constant `Λ_pair = max 1 Λ`.** -/
theorem lagField_lipschitz (y z : Lag2 u1 u2) :
    ‖D.lagField y - D.lagField z‖ ≤ D.KB * ‖y - z‖ := by
  have h1 : ‖(D.lagField y - D.lagField z).1‖ ≤ D.KB * ‖y - z‖ := by
    have e : (D.lagField y - D.lagField z).1 = y.2 - z.2 := by
      rw [Prod.fst_sub, lagField_fst, lagField_fst]
    rw [e]
    calc ‖y.2 - z.2‖ ≤ ‖y - z‖ := lag2_snd_sub_le y z
      _ ≤ D.KB * ‖y - z‖ := by
        have h : (1 : ℝ) ≤ D.KB := D.one_le_KB
        nlinarith [norm_nonneg (y - z)]
  have h2 : ‖(D.lagField y - D.lagField z).2‖ ≤ D.KB * ‖y - z‖ := by
    refine ContinuousMap.norm_le _ ?_ |>.mpr ?_
    · nlinarith [D.KB_nonneg, norm_nonneg (y - z)]
    · intro lam
      have e : (D.lagField y - D.lagField z).2 lam
          = D.rhsV lam (y.1 lam) - D.rhsV lam (z.1 lam) := by
        rw [Prod.snd_sub, ContinuousMap.sub_apply, lagField_snd_apply, lagField_snd_apply]
      rw [e]
      calc |D.rhsV lam (y.1 lam) - D.rhsV lam (z.1 lam)|
          ≤ D.KV * |y.1 lam - z.1 lam| := D.abs_rhsV_sub_le lam _ _
        _ ≤ D.KV * ‖y.1 - z.1‖ := by
          have h : |y.1 lam - z.1 lam| ≤ ‖y.1 - z.1‖ := by
            have h' := ContinuousMap.norm_coe_le_norm (y.1 - z.1) lam
            rwa [ContinuousMap.sub_apply] at h'
          exact mul_le_mul_of_nonneg_left h D.KV_nonneg
        _ ≤ D.KV * ‖y - z‖ := mul_le_mul_of_nonneg_left (lag2_fst_sub_le y z) D.KV_nonneg
        _ ≤ D.KB * ‖y - z‖ := by
          have h := D.KV_le_KB
          nlinarith [norm_nonneg (y - z)]
  rw [Prod.norm_def]
  exact max_le h1 h2

/-- The field's pair bound by `max ‖y‖ MV`. -/
theorem lagField_norm_le_max (y : Lag2 u1 u2) : ‖D.lagField y‖ ≤ max ‖y‖ D.MV := by
  rw [Prod.norm_def]
  refine max_le ?_ ?_
  · rw [lagField_fst]
    calc ‖y.2‖ ≤ ‖y‖ := by rw [Prod.norm_def]; exact le_max_right _ _
      _ ≤ max ‖y‖ D.MV := le_max_left _ _
  · exact le_trans (D.norm_snd_lagField_le y) (le_max_right _ _)

/-- The field's linear growth bound, from the global Lipschitz estimate. -/
theorem lagField_norm_le_linear (y0 z : Lag2 u1 u2) :
    ‖D.lagField z‖ ≤ ‖D.lagField y0‖ + D.KB * ‖z - y0‖ := by
  have h := D.lagField_lipschitz z y0
  calc ‖D.lagField z‖ = ‖D.lagField y0 + (D.lagField z - D.lagField y0)‖ := by abel_nf
    _ ≤ ‖D.lagField y0‖ + ‖D.lagField z - D.lagField y0‖ := norm_add_le _ _
    _ ≤ ‖D.lagField y0‖ + D.KB * ‖z - y0‖ := by linarith

/-! ## 9 · Picard–Lindeloef on the slice product, with the explicit interval -/

/-- The field bound on the unit ball around `y0`: `M = max (‖y0‖+1) MV`. -/
def MB (y0 : Lag2 u1 u2) : ℝ := max (‖y0‖ + 1) D.MV

/-- **The explicit time interval** `T* = min (1/(2M)) (1/(2Λ))` with `M = MB y0`. -/
def Tstar (y0 : Lag2 u1 u2) : ℝ := min (1 / (2 * D.MB y0)) (1 / (2 * D.KB))

theorem MB_pos (y0 : Lag2 u1 u2) : 0 < D.MB y0 := by
  unfold MB
  have h : (0 : ℝ) < ‖y0‖ + 1 := by have := norm_nonneg y0; linarith
  exact lt_of_lt_of_le h (le_max_left _ _)

theorem Tstar_pos (y0 : Lag2 u1 u2) : 0 < D.Tstar y0 := by
  unfold Tstar
  exact lt_min (by have := D.MB_pos y0; positivity) (by have := D.KB_pos; positivity)

theorem Tstar_bound_left (y0 : Lag2 u1 u2) : D.Tstar y0 * D.MB y0 ≤ 1 / 2 := by
  have h : D.Tstar y0 ≤ 1 / (2 * D.MB y0) := min_le_left _ _
  have h2 := mul_le_mul_of_nonneg_right h (le_of_lt (D.MB_pos y0))
  have e : (1 / (2 * D.MB y0)) * D.MB y0 = 1 / 2 := by
    field_simp [ne_of_gt (D.MB_pos y0)]
  linarith [h2, e.le, e.ge]

theorem Tstar_bound_right (y0 : Lag2 u1 u2) : D.Tstar y0 * D.KB ≤ 1 / 2 := by
  have h : D.Tstar y0 ≤ 1 / (2 * D.KB) := min_le_right _ _
  have h2 := mul_le_mul_of_nonneg_right h (le_of_lt D.KB_pos)
  have e : (1 / (2 * D.KB)) * D.KB = 1 / 2 := by
    field_simp [ne_of_gt D.KB_pos]
  linarith [h2, e.le, e.ge]

/-- **Picard–Lindeloef, keeping the within-interval derivative.** Same theorem as
`QW5ShortTime.picard_local` but the conclusion is `HasDerivWithinAt` on `Icc 0 eps`, which is what
the Grönwall estimate consumes (it gives continuity on the closed interval). -/
theorem picard_local' {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] [CompleteSpace E]
    {F : ℝ → E → E} {y0 : E} {M L eps : ℝ}
    (hM : 0 ≤ M) (hL : 0 ≤ L) (heps : 0 < eps)
    (hbound : ∀ t ∈ Icc 0 eps, ∀ y ∈ closedBall y0 1, ‖F t y‖ ≤ M)
    (hlip : ∀ t ∈ Icc 0 eps, ∀ y ∈ closedBall y0 1, ∀ z ∈ closedBall y0 1,
      ‖F t y - F t z‖ ≤ L * ‖y - z‖)
    (hcont : ∀ x ∈ closedBall y0 1, ContinuousOn (F · x) (Icc 0 eps))
    (hT1 : eps * M ≤ 1 / 2) (_hT2 : eps * L ≤ 1 / 2) :
    ∃ y : ℝ → E, y 0 = y0 ∧ ∀ t ∈ Icc 0 eps, HasDerivWithinAt y (F t (y t)) (Icc 0 eps) t := by
  have hmul : M * max (eps - 0) (0 - 0) ≤ 1 - 0 := by
    have hmax : max (eps - 0) (0 - 0) ≤ eps := by
      apply max_le <;> linarith
    have h1 : M * max (eps - 0) (0 - 0) ≤ M * eps := mul_le_mul_of_nonneg_left hmax hM
    linarith
  have hPL : IsPicardLindelof (f := F) (tmin := 0) (tmax := eps)
      (t₀ := ⟨0, le_rfl, le_of_lt heps⟩) (x₀ := y0) (a := 1) (r := 0)
      (L := ⟨M, hM⟩) (K := Real.toNNReal L) := by
    refine ⟨?_, ?_, ?_, ?_⟩
    · intro t ht
      refine LipschitzOnWith.of_dist_le_mul ?_
      intro x hx z hz
      rw [Real.coe_toNNReal L hL, dist_eq_norm, dist_eq_norm]
      exact hlip t ht x hx z hz
    · exact hcont
    · intro t ht x hx
      exact hbound t ht x hx
    · show M * max (eps - 0) (0 - 0) ≤ 1 - 0
      exact hmul
  exact IsPicardLindelof.exists_eq_forall_mem_Icc_hasDerivWithinAt₀ hPL

/-- **Existence in the slice space.** For every initial slice `y0` the Lagrangian field has a
solution on `[0, T*]`, `T* > 0`, in `C(Icc u1 u2, R)^2`. -/
theorem lag_picard_exists (y0 : Lag2 u1 u2) :
    ∃ y : ℝ → Lag2 u1 u2, y 0 = y0 ∧
      ∀ t ∈ Icc 0 (D.Tstar y0), HasDerivWithinAt y (D.lagField (y t)) (Icc 0 (D.Tstar y0)) t := by
  refine picard_local' (F := fun _ y => D.lagField y) (y0 := y0) (M := D.MB y0) (L := D.KB)
    (eps := D.Tstar y0) (le_of_lt (D.MB_pos y0)) D.KB_nonneg (D.Tstar_pos y0) ?_ ?_ ?_
    (D.Tstar_bound_left y0) (D.Tstar_bound_right y0)
  · intro t _ y hy
    refine (D.lagField_norm_le_max y).trans ?_
    have h1 : ‖y‖ ≤ ‖y0‖ + 1 := by
      have h2 : ‖y - y0‖ ≤ 1 := by
        rwa [mem_closedBall, dist_eq_norm] at hy
      calc ‖y‖ = ‖y0 + (y - y0)‖ := by abel_nf
        _ ≤ ‖y0‖ + ‖y - y0‖ := norm_add_le _ _
        _ ≤ ‖y0‖ + 1 := by linarith
    exact max_le_max h1 le_rfl
  · intro t _ y _ z _
    exact D.lagField_lipschitz y z
  · intro x _
    exact continuousOn_const

/-! ## 10 · the solution stays in the ball (Grönwall) -/

/-- The elementary bound `exp u - 1 <= u exp u` for `u >= 0`. -/
theorem exp_sub_one_le {u : ℝ} (_hu : 0 ≤ u) : Real.exp u - 1 ≤ u * Real.exp u := by
  have h1 := Real.add_one_le_exp (-u)
  rw [Real.exp_neg] at h1
  have h2 : Real.exp u * (-u + 1) ≤ 1 := by
    have h3 := mul_le_mul_of_nonneg_left h1 (le_of_lt (Real.exp_pos u))
    rwa [mul_inv_cancel₀ (ne_of_gt (Real.exp_pos u))] at h3
  nlinarith [Real.exp_pos u]

/-- The Grönwall bound in closed form, `δ = 0`. -/
theorem gronwallBound_zero_le {K M0 t : ℝ} (hK : 0 ≤ K) (hM0 : 0 ≤ M0) (ht : 0 ≤ t) :
    gronwallBound 0 K M0 t ≤ M0 * t * Real.exp (K * t) := by
  by_cases hzero : K = 0
  · subst hzero
    rw [gronwallBound_K0]
    simp
  · have hKt : 0 ≤ K * t := mul_nonneg hK ht
    have h1 : Real.exp (K * t) - 1 ≤ K * t * Real.exp (K * t) := exp_sub_one_le hKt
    have h2 : M0 / K * (Real.exp (K * t) - 1) ≤ M0 / K * (K * t * Real.exp (K * t)) :=
      mul_le_mul_of_nonneg_left h1 (by positivity)
    have e : M0 / K * (K * t * Real.exp (K * t)) = M0 * t * Real.exp (K * t) := by
      field_simp
    rw [gronwallBound_of_K_ne_0 hzero]
    simpa only [zero_mul, zero_add] using le_trans h2 e.le

/-- **The Grönwall estimate**: the solution of the Lagrangian field stays within `M t e^{Λ t}` of
its initial slice — in particular inside the unit ball on `[0, T*]`. -/
theorem lag_solution_mem_ball (y0 : Lag2 u1 u2)
    {y : ℝ → Lag2 u1 u2} (hy0 : y 0 = y0)
    (hy : ∀ t ∈ Icc 0 (D.Tstar y0), HasDerivWithinAt y (D.lagField (y t)) (Icc 0 (D.Tstar y0)) t) :
    ∀ t ∈ Icc 0 (D.Tstar y0), y t ∈ closedBall y0 1 := by
  set M0 : ℝ := ‖D.lagField y0‖ with hM0
  set M : ℝ := D.MB y0 with hM'
  set K : ℝ := D.KB with hK'
  have hK0 : 0 ≤ K := D.KB_nonneg
  have hM00 : 0 ≤ M0 := norm_nonneg _
  have hMpos : 0 < M := D.MB_pos y0
  have hM0M : M0 ≤ M := by
    have h1 := D.lagField_norm_le_max y0
    have h2 : ‖y0‖ ≤ ‖y0‖ + 1 := by linarith
    exact h1.trans (max_le_max h2 (le_refl D.MV))
  have hcont : ContinuousOn (y - fun _ => y0) (Icc 0 (D.Tstar y0)) := by
    refine ContinuousOn.sub ?_ continuousOn_const
    intro t ht
    exact (hy t ht).continuousWithinAt
  have hderiv : ∀ x ∈ Ico 0 (D.Tstar y0),
      HasDerivWithinAt (y - fun _ => y0) (D.lagField (y x)) (Ici x) x := by
    intro x hx
    have hxI : x ∈ Icc 0 (D.Tstar y0) := ⟨hx.1, le_of_lt hx.2⟩
    have h0 : HasDerivWithinAt (y - fun _ => y0) (D.lagField (y x))
        (Icc 0 (D.Tstar y0)) x := by
      have h := (hy x hxI).sub (hasDerivWithinAt_const (c := y0)
        (s := Icc 0 (D.Tstar y0)) (x := x))
      simpa only [sub_zero] using h
    refine h0.mono_of_mem_nhdsWithin ?_
    have hδ : 0 < D.Tstar y0 - x := by linarith [hx.2]
    have hmem : (Ioo (x - (D.Tstar y0 - x)) (x + (D.Tstar y0 - x)) ∩ Ici x) ∈ 𝓝[Ici x] x :=
      Filter.inter_mem (mem_nhdsWithin_of_mem_nhds
        (Ioo_mem_nhds (by linarith) (by linarith))) self_mem_nhdsWithin
    refine mem_of_superset hmem ?_
    intro z hz
    exact ⟨le_trans hx.1 hz.2, by linarith [hz.1.2]⟩
  have hstart : ‖(y - fun _ => y0 : ℝ → Lag2 u1 u2) 0‖ ≤ 0 := by
    simp [hy0]
  have hbound : ∀ x ∈ Ico 0 (D.Tstar y0),
      ‖D.lagField (y x)‖ ≤ K * ‖(y - fun _ => y0 : ℝ → Lag2 u1 u2) x‖ + M0 := by
    intro x _
    have := D.lagField_norm_le_linear y0 (y x)
    have e : ‖(y - fun _ => y0 : ℝ → Lag2 u1 u2) x‖ = ‖y x - y0‖ := rfl
    rw [e]
    linarith
  have hgron := norm_le_gronwallBound_of_norm_deriv_right_le (f := y - fun _ => y0)
    (f' := fun x => D.lagField (y x)) (δ := 0) (K := K) (ε := M0) (a := 0) (b := D.Tstar y0)
    hcont hderiv hstart hbound
  intro t ht
  rw [mem_closedBall, dist_eq_norm]
  have e : ‖y t - y0‖ = ‖(y - fun _ => y0 : ℝ → Lag2 u1 u2) t‖ := rfl
  rw [e]
  have h1 : ‖(y - fun _ => y0 : ℝ → Lag2 u1 u2) t‖ ≤ gronwallBound 0 K M0 (t - 0) := hgron t ht
  rw [sub_zero] at h1
  have hform : gronwallBound 0 K M0 t ≤ M0 * t * Real.exp (K * t) :=
    gronwallBound_zero_le hK0 hM00 ht.1
  have hMt : M0 * t ≤ 1 / 2 := by
    have h1 : t ≤ D.Tstar y0 := ht.2
    have h2 : D.Tstar y0 * M ≤ 1 / 2 := D.Tstar_bound_left y0
    nlinarith [ht.1, hM00, le_of_lt hMpos]
  have hKt : K * t ≤ 1 / 2 := by
    have h2 : D.Tstar y0 * K ≤ 1 / 2 := D.Tstar_bound_right y0
    nlinarith [ht.1, hK0, ht.2]
  have hexp2 : Real.exp (K * t) ≤ 2 := by
    have h1 : Real.exp (K * t) ≤ Real.exp (1 / 2) := Real.exp_le_exp.mpr hKt
    have h2 : Real.exp (1 / 2) < 2 := by
      have hs : Real.exp (1 / 2) ^ 2 = Real.exp 1 := by
        rw [pow_two, ← Real.exp_add]
        norm_num
      nlinarith [Real.exp_pos (1 / 2), Real.exp_one_lt_d9]
    linarith
  have hfinal : M0 * t * Real.exp (K * t) ≤ 1 := by
    have h3 : M0 * t * Real.exp (K * t) ≤ (1 / 2) * 2 := by
      exact mul_le_mul hMt hexp2 (Real.exp_pos _).le (by norm_num)
    linarith
  linarith [h1, hform, hfinal]

end LagData

end QW6Lag

/-!
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
-/
