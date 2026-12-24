import LCC5_Leak
/-! Nothing that obeys the wave equation is faster than light: the energy inside light's cone can only shrink. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC5
open LCC1 LCC2 LCC3 LCC4

/-! ### two rules for slopes -/
lemma hasD_mul {c : Fin 4} {F F' : Event → ℝ} {v v' : ℝ} {e : Event} (h : HasD c F v e) (h' : HasD c F' v' e) : HasD c (fun z => F z * F' z) (v * F' e + F e * v') e :=
  ⟨h.d.fun_mul h'.d, by rw [D_mul h.d h'.d, h.v, h'.v]; ring⟩
lemma hasD_app {c : Fin 4} {F : Event → ℝ} {v : ℝ} {e : Event} {φ : ℝ → ℝ} {φ' : ℝ} (hφ : HasDerivAt φ φ' (F e)) (h : HasD c F v e) : HasD c (fun z => φ (F z)) (φ' * v) e := by
  have k := hφ.comp_hasFDerivAt e h.d.hasFDerivAt
  exact ⟨k.differentiableAt, by unfold D; rw [show (fun z => φ (F z)) = φ ∘ F from rfl, k.fderiv, ← h.v]; simp [D]⟩
lemma hasD_coord (c d : Fin 4) (e : Event) : HasD c (fun z => z d) (if d = c then 1 else 0) e := by
  have k := (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) d).hasFDerivAt (x := e)
  refine ⟨k.differentiableAt, ?_⟩
  unfold D; rw [show (fun z : Event => z d) = ⇑(ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) d) from rfl, k.fderiv]; simp [Pi.single_apply]

/-! ### light's reach -/
section
variable {a : ℝ → ℝ} {p q t0 : ℝ} (ca : ∀ t ∈ Ioo p q, ContDiffAt ℝ ∞ a t) (pa : ∀ t ∈ Ioo p q, 0 < a t) (h0 : t0 ∈ Ioo p q)
include ca pa

lemma inv_cont : ContinuousOn (fun s => (a s)⁻¹) (Ioo p q) := fun t ht => ((ca t ht).continuousAt.inv₀ (pa t ht).ne').continuousWithinAt
include h0
lemma reach_deriv : ∀ t ∈ Ioo p q, HasDerivAt (reach a t0) (a t)⁻¹ t := fun t ht => by
  have c := inv_cont ca pa
  exact intervalIntegral.integral_hasDerivAt_right ((c.mono (ordConnected_Ioo.uIcc_subset h0 ht)).intervalIntegrable) (c.stronglyMeasurableAtFilter isOpen_Ioo t ht) (c.continuousAt (isOpen_Ioo.mem_nhds ht))
lemma reach_cd : ∀ t ∈ Ioo p q, ContDiffAt ℝ 1 (reach a t0) t := fun t ht => by
  refine contDiffAt_one_iff.2 ⟨fun s => (a s)⁻¹ • ContinuousLinearMap.id ℝ ℝ, Ioo p q, isOpen_Ioo.mem_nhds ht, (inv_cont ca pa).smul continuousOn_const, fun s hs => ?_⟩
  refine (reach_deriv ca pa h0 s hs).hasFDerivAt.congr_fderiv ?_
  ext; simp
end

lemma room {T : Set ℝ} {t0 t1 : ℝ} (hO : IsOpen T) (h01 : t0 ≤ t1) (hI : Icc t0 t1 ⊆ T) : ∃ p q, p < t0 ∧ t1 < q ∧ Ioo p q ⊆ T := by
  obtain ⟨d, d0, hd⟩ := Metric.isOpen_iff.1 hO t0 (hI ⟨le_rfl, h01⟩)
  obtain ⟨f, f0, hf⟩ := Metric.isOpen_iff.1 hO t1 (hI ⟨h01, le_rfl⟩)
  refine ⟨t0 - d, t1 + f, by linarith, by linarith, fun t ht => ?_⟩
  by_cases l : t < t0
  · exact hd (by rw [Metric.mem_ball, Real.dist_eq, abs_lt]; constructor <;> linarith [ht.1])
  · by_cases r : t1 < t
    · exact hf (by rw [Metric.mem_ball, Real.dist_eq, abs_lt]; constructor <;> linarith [ht.2])
    · exact hI ⟨not_lt.1 l, not_lt.1 r⟩

/-! ### the inequality at one event -/
/-- energy spreads no faster than light and dies or grows no faster than C -/
lemma spend {A P C L X X' w x ut S2 m s : ℝ} (hA : 0 < A) (hL : 0 < L) (hC : 3 * |P| ≤ C * A) (hX : 0 ≤ X) (hX' : 0 ≤ X') (hw : 0 ≤ w) (hx : 0 < x) (hS : 0 ≤ S2)
    (hm : m ^ 2 ≤ s * S2) (hs : X' ≠ 0 → s ≤ L ^ 2) :
    let E := (A ^ 3 * ut ^ 2 + A * S2) / 2
    (-x - C * w) * (X * E) + w * (X' * (-(2 * L * A⁻¹)) * E + X * (-(3 / 2) * A ^ 2 * P * ut ^ 2 + 1 / 2 * P * S2)) + w * (X' * (2 * (A * ut * m))) ≤ -(x * (X * E)) := by
  intro E
  have q1 : -(3 / 2) * A ^ 2 * P * ut ^ 2 + 1 / 2 * P * S2 ≤ C * E := by
    have n : -|P| ≤ P := neg_abs_le P
    have n' : P ≤ |P| := le_abs_self P
    have b0 : 0 ≤ |P| := abs_nonneg P
    have u : 0 ≤ A ^ 2 * ut ^ 2 := by positivity
    have k1 : -(3 / 2) * A ^ 2 * P * ut ^ 2 ≤ 3 / 2 * |P| * (A ^ 2 * ut ^ 2) := by nlinarith
    have k2 : 1 / 2 * P * S2 ≤ 3 / 2 * |P| * S2 := by nlinarith
    have k3 : 3 * |P| * (A ^ 2 * ut ^ 2) ≤ C * A * (A ^ 2 * ut ^ 2) := mul_le_mul_of_nonneg_right hC u
    have k4 : 3 * |P| * S2 ≤ C * A * S2 := mul_le_mul_of_nonneg_right hC hS
    simp only [E]; nlinarith
  have q2 : X' * (-(2 * L * A⁻¹)) * E + X' * (2 * (A * ut * m)) ≤ 0 := by
    by_cases z : X' = 0
    · rw [z]; simp
    · have s1 : m ^ 2 ≤ L ^ 2 * S2 := hm.trans (mul_le_mul_of_nonneg_right (hs z) hS)
      have k : 2 * (A * ut * m) ≤ 2 * L * A⁻¹ * E := by
        have e : 2 * L * A⁻¹ * E - 2 * (A * ut * m) = ((A * L * ut - m) ^ 2 + (L ^ 2 * S2 - m ^ 2)) / L := by simp only [E]; field_simp; ring
        have : 0 ≤ ((A * L * ut - m) ^ 2 + (L ^ 2 * S2 - m ^ 2)) / L := div_nonneg (by nlinarith [sq_nonneg (A * L * ut - m)]) hL.le
        linarith
      nlinarith [mul_le_mul_of_nonneg_left k hX']
  have w1 := mul_le_mul_of_nonneg_left q1 (mul_nonneg hw hX)
  have w2 := mul_nonneg hw (neg_nonneg.2 q2)
  nlinarith
end LCC5
