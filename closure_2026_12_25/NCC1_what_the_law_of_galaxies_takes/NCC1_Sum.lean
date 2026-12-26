import NCC1_Law
/-! G2: the pull less the fluid's own is made up by the ordinary matter alone, but for 4 w^2/r. -/
open MeasureTheory Set Filter Topology
namespace NCC1

lemma climb {f f' : ℝ → ℝ} {r : ℝ} (h0 : 0 < r) (hc : ContinuousOn f (Icc 0 r)) (hd : ∀ s ∈ Ioo 0 r, HasDerivAt f (f' s) s) (hn : ∀ s ∈ Ioo 0 r, 0 ≤ f' s) : f 0 ≤ f r := by
  have m : MonotoneOn f (Icc 0 r) := by
    refine monotoneOn_of_deriv_nonneg (convex_Icc 0 r) hc ?_ ?_
    · rw [interior_Icc]; exact fun s hs => (hd s hs).differentiableAt.differentiableWithinAt
    · rw [interior_Icc]; intro s hs; rw [(hd s hs).deriv]; exact hn s hs
  exact m (left_mem_Icc.2 h0.le) (right_mem_Icc.2 h0.le) h0.le

lemma to_zero {f : ℝ → ℝ} {r : ℝ} (hc : ContinuousOn f (Ioc 0 r)) (h0 : Tendsto f (𝓝[>] 0) (𝓝 (f 0))) : ContinuousOn f (Icc 0 r) := by
  intro s hs
  rcases hs.1.eq_or_lt with e | e
  · subst e
    have : ContinuousWithinAt f (Ioi 0) 0 := h0
    exact (continuousWithinAt_Ioi_iff_Ici.1 this).mono fun x hx => hx.1
  · exact (hc s ⟨e, hs.2⟩).mono_of_mem_nhdsWithin (mem_nhdsWithin.2 ⟨Ioi 0, isOpen_Ioi, e, fun x hx => ⟨hx.1, hx.2.2⟩⟩)

lemma le_of_sq {a b : ℝ} (h : a ^ 2 ≤ b ^ 2) (hb : 0 ≤ b) : a ≤ b := (abs_le_of_sq_le_sq' h hb).2

lemma size_alg {A V y Y u w : ℝ} (a0 : 0 < A) (y0 : 0 < y) (yA : y * A ^ 2 = 1) (V0 : 0 ≤ V) (Vw : V ≤ w) (u0 : 0 ≤ u) (uw : u ≤ w) (w1 : w ≤ 1 / 10) (Y0 : 0 ≤ Y) (Y1 : Y ≤ ((1 + u) * V) ^ 2 * y) (mid : 1 - y = 2 * V * y + 2 * Y) :
    1 ≤ A ∧ A ≤ 1 + 9 / 8 * w ∧ Y ≤ 121 / 100 * w ^ 2 := by
  have w0 : 0 ≤ w := V0.trans Vw
  have ww : w ^ 2 ≤ w / 10 := by have := mul_nonneg w0 (sub_nonneg.2 w1); nlinarith
  have y1 : y ≤ 1 := by have := mul_nonneg V0 y0.le; linarith
  have T : (1 + u) * V ≤ 11 / 10 * w := mul_le_mul (by linarith) Vw V0 (by norm_num)
  have P1 : ((1 + u) * V) ^ 2 ≤ 121 / 100 * w ^ 2 := (pow_le_pow_left₀ (by positivity) T 2).trans_eq (by ring)
  have P0 : 0 ≤ ((1 + u) * V) ^ 2 := sq_nonneg _
  generalize ((1 + u) * V) ^ 2 = P at *
  have A2 : 1 ≤ A ^ 2 := by
    calc (1 : ℝ) = y * A ^ 2 := yA.symm
      _ ≤ 1 * A ^ 2 := mul_le_mul_of_nonneg_right y1 (sq_nonneg _)
      _ = A ^ 2 := one_mul _
  refine ⟨le_of_sq (by simpa using A2) a0.le, ?_, Y1.trans ((mul_le_of_le_one_right P0 y1).trans P1)⟩
  have s1 : 1 ≤ y * (1 + 2 * V + 2 * P) := by
    have : y * (1 + 2 * V + 2 * P) = y + 2 * V * y + 2 * (P * y) := by ring
    rw [this]; linarith
  have s2 : A ^ 2 ≤ 1 + 2 * V + 2 * P := by
    calc A ^ 2 = A ^ 2 * 1 := (mul_one _).symm
      _ ≤ A ^ 2 * (y * (1 + 2 * V + 2 * P)) := mul_le_mul_of_nonneg_left s1 (sq_nonneg _)
      _ = (y * A ^ 2) * (1 + 2 * V + 2 * P) := by ring
      _ = _ := by rw [yA, one_mul]
  refine le_of_sq ?_ (by linarith)
  have e : (1 + 9 / 8 * w) ^ 2 = 1 + 9 / 4 * w + 81 / 64 * w ^ 2 := by ring
  rw [e]; linarith

section
variable {G R : ℝ} {Q : ℝ → ℝ} {B : Body} (hG : 0 < G) (hQ : Fluid Q) (h : Galaxy G Q R B)
include hG hQ h

/-- how far space is bent and how much the field holds, in a slow galaxy -/
lemma sizes {r w : ℝ} (hr : r ∈ Ioo 0 R) (hc : 0 < B.rc r) (hE : Q (B.E r) ≤ B.E r) (hw : w ≤ 1 / 10) (hv : B.v r ^ 2 ≤ w) (hu : B.u r ≤ w) :
    1 ≤ B.A r ∧ B.A r ≤ 1 + 9 / 8 * w ∧ 0 ≤ r ^ 2 * en Q (B.E r) ∧ r ^ 2 * en Q (B.E r) ≤ 121 / 100 * w ^ 2 ∧ 1 - 1 / B.A r ^ 2 = 2 * B.v r ^ 2 * (1 / B.A r ^ 2) + 2 * (r ^ 2 * en Q (B.E r)) := by
  have a0 := (h.pos r hr).2.1
  have e0 := (h.pos r hr).2.2.1
  have u0 := (h.pos r hr).2.2.2.1
  have pp := push_pull hG hQ h hr hc
  have pv := g1a hG h hr
  have pn := (facts hG h hr).2.2
  have p2 := (plain hG h hr).2.1
  have er := en_range hQ e0
  have rE : r * B.E r * B.A r = (1 + B.u r) * B.v r ^ 2 := by rw [← pp, pv]; ring
  have pv' : B.v r ^ 2 = r * (deriv B.N r / B.N r) := by rw [pn]; ring
  have Y0 : 0 ≤ r ^ 2 * en Q (B.E r) := mul_nonneg (sq_nonneg _) er.1
  have mid : 1 - 1 / B.A r ^ 2 = 2 * B.v r ^ 2 * (1 / B.A r ^ 2) + 2 * (r ^ 2 * en Q (B.E r)) := by rw [pv']; linarith
  have Y1 : r ^ 2 * en Q (B.E r) ≤ ((1 + B.u r) * B.v r ^ 2) ^ 2 * (1 / B.A r ^ 2) := by
    have : r ^ 2 * en Q (B.E r) ≤ r ^ 2 * (B.E r * B.E r) := mul_le_mul_of_nonneg_left (er.2.trans (mul_le_mul_of_nonneg_left hE e0.le)) (sq_nonneg _)
    refine this.trans (le_of_eq ?_)
    rw [← rE]; field_simp
  obtain ⟨s1, s2, s3⟩ := size_alg a0 (by positivity) (by field_simp) (sq_nonneg _) hv u0 hu hw Y0 Y1 mid
  exact ⟨s1, s2, Y0, s3, mid⟩
end
end NCC1
