import QW5ShortTimePicard

/-!
# QW6LagOps — the clamped operations that make the Lagrangian field globally Lipschitz

Lane QW6_LEAN_LAGRANGE, qwen_4_push wave 2026-12-12 (neon blueprint L1). Information only; adopts
nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled.

The Lagrangian field of the transport block at a label `lam` is

    X' = V,        V' = -(1 + q lam)/X^2 + W'((q lam - c(lam,X))/X^2)

(`QW6LagField.lagRHS`). The record's `X |-> 1/X^2` is not continuous at `X = 0`, and `W'` is only
defined on the cap `|p| <= p0 < 1`; the two *clamped* surrogates below agree with the record's
expressions on the admissible region (`safeInvSq_eq`, `safeClamp_eq`, `safePos_eq`) and are globally
continuous and Lipschitz with explicit constants. That is what makes Picard–Lindeloef applicable in
the Banach space `C(Icc u1 u2, R)^2` with a *global* constant — the derivative loss of the Eulerian
formulation is exactly what the Lagrangian form removes.
-/

noncomputable section

namespace QW6Lag

open Set Filter Metric
open scoped Topology

/-! ## 1 · `1/x^2` clamped at `xm > 0` -/

/-- `1 / (max x xm)^2`: equals `1/x^2` on `xm <= x`, continuous everywhere for `xm > 0`. -/
def safeInvSq (xm x : ℝ) : ℝ := 1 / max x xm ^ 2

theorem safeInvSq_eq {xm x : ℝ} (h : xm ≤ x) : safeInvSq xm x = 1 / x ^ 2 := by
  unfold safeInvSq
  rw [max_eq_left h]

theorem safeInvSq_pos {xm : ℝ} (hxm : 0 < xm) (x : ℝ) : 0 < safeInvSq xm x := by
  unfold safeInvSq
  have h : 0 < max x xm := lt_of_lt_of_le hxm (le_max_right x xm)
  positivity

theorem safeInvSq_le {xm : ℝ} (hxm : 0 < xm) (x : ℝ) : safeInvSq xm x ≤ 1 / xm ^ 2 := by
  unfold safeInvSq
  have h : xm ≤ max x xm := le_max_right x xm
  have h2 : xm ^ 2 ≤ max x xm ^ 2 := pow_le_pow_left₀ hxm.le h 2
  exact one_div_le_one_div_of_le (by positivity) h2

theorem continuous_safeInvSq {xm : ℝ} (hxm : 0 < xm) :
    Continuous fun x : ℝ => safeInvSq xm x := by
  unfold safeInvSq
  have hmax : Continuous fun x : ℝ => max x xm := continuous_id.max continuous_const
  exact Continuous.div continuous_const (hmax.pow 2) (fun x => by
    have h : 0 < max x xm := lt_of_lt_of_le hxm (le_max_right x xm)
    positivity)

/-- **The Lipschitz constant of the clamped inverse square**: `2/xm^3`. -/
theorem safeInvSq_lipschitz {xm : ℝ} (hxm : 0 < xm) (x y : ℝ) :
    |safeInvSq xm x - safeInvSq xm y| ≤ 2 / xm ^ 3 * |x - y| := by
  set a : ℝ := max x xm with ha
  set b : ℝ := max y xm with hb
  have ha0 : 0 < a := lt_of_lt_of_le hxm (le_max_right x xm)
  have hb0 : 0 < b := lt_of_lt_of_le hxm (le_max_right y xm)
  have haxm : xm ≤ a := le_max_right x xm
  have hbxm : xm ≤ b := le_max_right y xm
  have hd : |b - a| ≤ |x - y| := by
    rw [abs_sub_comm b a]
    exact abs_max_sub_max_le_abs x y xm
  have key : safeInvSq xm x - safeInvSq xm y
      = (b - a) * (1 / (a ^ 2 * b) + 1 / (a * b ^ 2)) := by
    unfold safeInvSq
    rw [← ha, ← hb]
    field_simp
    ring
  have hpos : (0 : ℝ) < 1 / (a ^ 2 * b) + 1 / (a * b ^ 2) := by positivity
  have hb1 : 1 / (a ^ 2 * b) ≤ 1 / xm ^ 3 := by
    have h1 : xm ^ 2 ≤ a ^ 2 := pow_le_pow_left₀ hxm.le haxm 2
    have h : xm ^ 2 * xm ≤ a ^ 2 * b :=
      mul_le_mul h1 hbxm hxm.le (by positivity)
    have e : xm ^ 2 * xm = xm ^ 3 := by ring
    rw [← e]
    exact one_div_le_one_div_of_le (by positivity) h
  have hb2 : 1 / (a * b ^ 2) ≤ 1 / xm ^ 3 := by
    have h1 : xm ^ 2 ≤ b ^ 2 := pow_le_pow_left₀ hxm.le hbxm 2
    have h : xm * xm ^ 2 ≤ a * b ^ 2 :=
      mul_le_mul haxm h1 (by positivity) (by positivity)
    have e : xm * xm ^ 2 = xm ^ 3 := by ring
    rw [← e]
    exact one_div_le_one_div_of_le (by positivity) h
  calc |safeInvSq xm x - safeInvSq xm y|
      = |(b - a) * (1 / (a ^ 2 * b) + 1 / (a * b ^ 2))| := by rw [key]
    _ = |b - a| * (1 / (a ^ 2 * b) + 1 / (a * b ^ 2)) := by
        rw [abs_mul, abs_of_pos hpos]
    _ ≤ |b - a| * (2 / xm ^ 3) := by
        apply mul_le_mul_of_nonneg_left _ (abs_nonneg _)
        have hsum : 1 / (a ^ 2 * b) + 1 / (a * b ^ 2) ≤ 1 / xm ^ 3 + 1 / xm ^ 3 :=
          add_le_add hb1 hb2
        have h2 : (1 : ℝ) / xm ^ 3 + 1 / xm ^ 3 = 2 / xm ^ 3 := by ring
        linarith
    _ ≤ 2 / xm ^ 3 * |x - y| := by
        rw [mul_comm]
        exact mul_le_mul_of_nonneg_left hd (by positivity)

/-! ## 2 · the cap clamp on `p` -/

/-- The clamp to `[-r, r]`: `max (-r) (min s r)`. -/
def safeClamp (r s : ℝ) : ℝ := max (-r) (min s r)

theorem safeClamp_eq {r s : ℝ} (h : |s| ≤ r) : safeClamp r s = s := by
  rw [abs_le] at h
  unfold safeClamp
  rw [min_eq_left h.2, max_eq_right h.1]

theorem safeClamp_mem {r : ℝ} (hr : 0 ≤ r) (s : ℝ) : safeClamp r s ∈ Icc (-r) r := by
  unfold safeClamp
  exact ⟨le_max_left _ _, max_le (by linarith) (min_le_right _ _)⟩

theorem safeClamp_lipschitz (r s t : ℝ) : |safeClamp r s - safeClamp r t| ≤ |s - t| := by
  have h1 : |min s r - min t r| ≤ |s - t| := by
    have h := abs_min_sub_min_le_max (a := s) (b := r) (c := t) (d := r)
    simpa using h
  unfold safeClamp
  calc |max (-r) (min s r) - max (-r) (min t r)| ≤ |min s r - min t r| := by
        have h := abs_max_sub_max_le_max (-r) (min s r) (-r) (min t r)
        simpa using h
    _ ≤ |s - t| := h1

theorem continuous_safeClamp (r : ℝ) :
    Continuous fun s : ℝ => safeClamp r s := by
  unfold safeClamp
  exact (continuous_const.max (continuous_id.min continuous_const) :
    Continuous fun s : ℝ => max (-r) (min s r))

/-! ## 3 · the position clamp onto the annulus -/

/-- The clamp to `Icc u1 u2`: `max u1 (min X u2)`. -/
def safePos (u1 u2 : ℝ) (X : ℝ) : ℝ := max u1 (min X u2)

theorem safePos_eq {u1 u2 X : ℝ} (h : X ∈ Icc u1 u2) : safePos u1 u2 X = X := by
  unfold safePos
  rw [min_eq_left h.2, max_eq_right h.1]

theorem safePos_mem {u1 u2 : ℝ} (h : u1 ≤ u2) (X : ℝ) : safePos u1 u2 X ∈ Icc u1 u2 :=
  ⟨le_max_left _ _, max_le h (min_le_right _ _)⟩

theorem continuous_safePos (u1 u2 : ℝ) : Continuous fun X : ℝ => safePos u1 u2 X := by
  unfold safePos
  exact (continuous_const.max (continuous_id.min continuous_const) :
    Continuous fun X : ℝ => max u1 (min X u2))

theorem safePos_lipschitz (u1 u2 s t : ℝ) :
    |safePos u1 u2 s - safePos u1 u2 t| ≤ |s - t| := by
  have h1 : |min s u2 - min t u2| ≤ |s - t| := by
    have h := abs_min_sub_min_le_max (a := s) (b := u2) (c := t) (d := u2)
    simpa using h
  unfold safePos
  calc |max u1 (min s u2) - max u1 (min t u2)| ≤ |min s u2 - min t u2| := by
        have h := abs_max_sub_max_le_max u1 (min s u2) u1 (min t u2)
        simpa using h
    _ ≤ |s - t| := h1

/-! ## 4 · the two product-space facts Picard consumes -/

/-- The product norm in components. -/
theorem lag2_norm_def {u1 u2 : ℝ} (y : C(Icc u1 u2, ℝ) × C(Icc u1 u2, ℝ)) :
    ‖y‖ = max ‖y.1‖ ‖y.2‖ := Prod.norm_def y

/-- The first component is norm-controlled by the pair: the ball estimate `X >= X0 - 1`. -/
theorem lag2_fst_sub_le {u1 u2 : ℝ} (y z : C(Icc u1 u2, ℝ) × C(Icc u1 u2, ℝ)) :
    ‖y.1 - z.1‖ ≤ ‖y - z‖ := by
  rw [Prod.norm_def]
  exact le_max_left _ _

theorem lag2_snd_sub_le {u1 u2 : ℝ} (y z : C(Icc u1 u2, ℝ) × C(Icc u1 u2, ℝ)) :
    ‖y.2 - z.2‖ ≤ ‖y - z‖ := by
  rw [Prod.norm_def]
  exact le_max_right _ _

end QW6Lag

/-!
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
-/
