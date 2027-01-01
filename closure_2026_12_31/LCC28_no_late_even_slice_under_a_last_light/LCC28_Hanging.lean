import LCC28_Level

/-!
# LCC28, part 14: without the bound by the mass there is a slice for every T (T8 b)

Flat space-time again, and a round slice that hangs on the event (0, 0) and leans outward under its light r = t:
`f = λ G(r/λ)`, `G(σ) = Int_0^σ ds/√(1 + s⁴)`, with `λ` chosen so that `f -> T`. It is even everywhere but in the middle. Its lean is
`√(1 + (λ/r)⁴)`, its bending `√6 λ²/r³`. All of H1 to H8 hold, for every T > 0, but for the number that bounds the bending: that
has to grow with T.
Information only; adopts nothing; moves no gate word.
-/

open MeasureTheory Set Filter Topology Metric
open scoped Gradient InnerProductSpace

namespace LCC28

noncomputable section

/-! ## The shape G -/

/-- the slope of the shape -/
def g1 (s : ℝ) : ℝ := (√(1 + s ^ 4))⁻¹
/-- the shape of the hanging slice -/
def G (x : ℝ) : ℝ := ∫ s in (0 : ℝ)..x, g1 s

/-- the slope of the shape is positive -/
theorem g1_pos (s : ℝ) : 0 < g1 s := inv_pos.mpr (Real.sqrt_pos.mpr (by positivity))
/-- the slope of the shape is at most 1, the speed of light -/
theorem g1_le (s : ℝ) : g1 s ≤ 1 := inv_le_one_of_one_le₀ (Real.one_le_sqrt.mpr (by nlinarith [sq_nonneg (s ^ 2)]))
/-- the slope of the shape is continuous -/
theorem g1_cont : Continuous g1 := by
  refine Continuous.inv₀ (by fun_prop) fun s => (Real.sqrt_pos.mpr (by positivity)).ne'

/-- `g1` is the slope of `G` -/
theorem G_slope (x : ℝ) : HasDerivAt G (g1 x) x := (g1_cont.integral_hasStrictDerivAt 0 x).hasDerivAt
/-- the shape starts at nil -/
theorem G_zero : G 0 = 0 := intervalIntegral.integral_same
/-- the shape rises -/
theorem G_mono : StrictMono G := strictMono_of_deriv_pos fun x => by rw [(G_slope x).deriv]; exact g1_pos x

/-- the shape stays under the light: `G x ≤ x` -/
theorem G_le {x : ℝ} (hx : 0 ≤ x) : G x ≤ x := by
  have h0 : ∀ y, HasDerivAt (fun y => y - G y) (1 - g1 y) y := fun y => (hasDerivAt_id y).sub (G_slope y)
  have h : Monotone fun y => y - G y := monotone_of_deriv_nonneg (fun y => (h0 y).differentiableAt) fun y => by
    rw [(h0 y).deriv]; linarith [g1_le y]
  have := h hx
  simp only [G_zero, sub_zero] at this; linarith

/-- the shape stays below 2 pi, because its slope is at most twice that of the arc tangent -/
theorem G_bound (x : ℝ) : G x ≤ 2 * Real.pi := by
  have h : Monotone fun y => 2 * Real.arctan y - G y := monotone_of_deriv_nonneg
    (fun y => (((Real.hasDerivAt_arctan y).const_mul 2).sub (G_slope y)).differentiableAt) fun y => by
      have h1 : HasDerivAt (fun y => 2 * Real.arctan y - G y) (2 * (1 / (1 + y ^ 2)) - g1 y) y :=
        ((Real.hasDerivAt_arctan y).const_mul 2).sub (G_slope y)
      rw [h1.deriv, sub_nonneg, g1, mul_one_div, inv_eq_one_div, div_le_div_iff₀ (Real.sqrt_pos.mpr (by positivity)) (by positivity), one_mul]
      have h2 : (1 + y ^ 2) / 2 ≤ √(1 + y ^ 4) := Real.le_sqrt_of_sq_le (by nlinarith [sq_nonneg (y ^ 2 - 1)])
      linarith
  have hpi := Real.pi_pos
  rcases le_total 0 x with hx | hx
  · have h1 := h hx
    simp only [Real.arctan_zero, G_zero, mul_zero, sub_zero] at h1
    linarith [Real.arctan_lt_pi_div_two x]
  · have := G_mono.monotone hx
    rw [G_zero] at this; linarith

/-- how far the shape reaches: its value far away -/
def reach : ℝ := ⨆ x, G x

/-- far away the shape goes to `reach` -/
theorem G_far : Tendsto G atTop (𝓝 reach) :=
  tendsto_atTop_ciSup G_mono.monotone ⟨2 * Real.pi, by rintro _ ⟨x, rfl⟩; exact G_bound x⟩

/-- and `reach` is positive -/
theorem reach_pos : 0 < reach := by
  have h1 : G 1 ≤ reach := le_ciSup (f := G) ⟨2 * Real.pi, by rintro _ ⟨x, rfl⟩; exact G_bound x⟩ 1
  have h2 := G_mono one_pos
  rw [G_zero] at h2; linarith

/-! ## The hanging slice as a function of r² -/

/-- the hanging slice of size `a` as a function of r² -/
def hangH (a y : ℝ) : ℝ := a * G (√y / a)
/-- its slope in r² -/
def hangH1 (a y : ℝ) : ℝ := a ^ 2 / (2 * √y * √(a ^ 4 + y ^ 2))
/-- its second slope in r² -/
def hangH2 (a y : ℝ) : ℝ := -(hangH1 a y * (1 / (2 * y) + y / (a ^ 4 + y ^ 2)))

/-- the slope of the shape at r/a, without the quotient inside -/
theorem g1_scaled {a r : ℝ} (ha : 0 < a) : g1 (r / a) = a ^ 2 / √(a ^ 4 + r ^ 4) := by
  have h : √(1 + (r / a) ^ 4) = √(a ^ 4 + r ^ 4) / a ^ 2 := by
    rw [show 1 + (r / a) ^ 4 = (a ^ 4 + r ^ 4) / (a ^ 2) ^ 2 by field_simp, Real.sqrt_div (by positivity), Real.sqrt_sq (by positivity)]
  rw [g1, h, inv_div]

/-- `hangH1` is the slope of `hangH` -/
theorem hangH_slope {a y : ℝ} (ha : 0 < a) (hy : 0 < y) : HasDerivAt (hangH a) (hangH1 a y) y := by
  have h1 := ((G_slope (√y / a)).comp y ((Real.hasDerivAt_sqrt hy.ne').div_const a)).const_mul a
  refine h1.congr_deriv ?_
  have h2 : √y ^ 4 = y ^ 2 := by rw [show √y ^ 4 = (√y ^ 2) ^ 2 by ring, Real.sq_sqrt hy.le]
  have h3 := Real.sqrt_pos.mpr hy
  have h4 : 0 < √(a ^ 4 + y ^ 2) := Real.sqrt_pos.mpr (by positivity)
  rw [g1_scaled ha, h2, hangH1]; field_simp

/-- `hangH2` is the slope of `hangH1` -/
theorem hangH1_slope {a y : ℝ} (hy : 0 < y) : HasDerivAt (hangH1 a) (hangH2 a y) y := by
  have h3 := Real.sqrt_pos.mpr hy
  have hp : 0 < a ^ 4 + y ^ 2 := by positivity
  have h4 := Real.sqrt_pos.mpr hp
  have e1 := (Real.hasDerivAt_sqrt hy.ne').const_mul 2
  have e2 : HasDerivAt (fun y : ℝ => √(a ^ 4 + y ^ 2)) (1 / (2 * √(a ^ 4 + y ^ 2)) * (2 * y)) y := by
    have h5 : HasDerivAt (fun y : ℝ => a ^ 4 + y ^ 2) (2 * y) y := by simpa using (hasDerivAt_pow 2 y).const_add (a ^ 4)
    exact (Real.hasDerivAt_sqrt hp.ne').comp y h5
  have e3 := (hasDerivAt_const y (a ^ 2)).div (e1.mul e2) (show 2 * √y * √(a ^ 4 + y ^ 2) ≠ 0 by positivity)
  refine e3.congr_deriv ?_
  have q1 := Real.sq_sqrt hy.le
  have q2 := Real.sq_sqrt hp.le
  rw [hangH2, hangH1]
  have hq1 : y = √y ^ 2 := q1.symm
  have hq2 : a ^ 4 + y ^ 2 = √(a ^ 4 + y ^ 2) ^ 2 := q2.symm
  simp only [Pi.mul_apply]
  generalize hA : √(a ^ 4 + y ^ 2) = A at *
  generalize hB : √y = B at *
  rw [hq2]
  subst hq1
  field_simp
  ring

/-- **it is even everywhere but in the middle** -/
theorem hang_even {a : ℝ} (ha : 0 < a) {x : Space} (hx : 0 < ‖x‖) :
    ∑ i, ∑ j, A0 ((2 * hangH1 a (‖x‖ ^ 2)) • x) i j *
      ((if i = j then 2 * hangH1 a (‖x‖ ^ 2) else 0) + 4 * hangH2 a (‖x‖ ^ 2) * (x i * x j)) = 0 := by
  set y := ‖x‖ ^ 2 with hy
  have hy0 : 0 < y := by positivity
  have hp : 0 < a ^ 4 + y ^ 2 := by positivity
  have hs : 4 * hangH1 a y ^ 2 * y = a ^ 4 / (a ^ 4 + y ^ 2) := by
    rw [hangH1, div_pow, mul_pow, mul_pow, Real.sq_sqrt hy0.le, Real.sq_sqrt hp.le]; field_simp; norm_num
  have hs1 : a ^ 4 / (a ^ 4 + y ^ 2) ≠ 1 := by
    rw [Ne, div_eq_one_iff_eq hp.ne']; nlinarith [sq_pos_of_pos hy0]
  rw [round_equation (by rw [← hy, hs]; exact hs1), ← hy, hs, hangH2]
  have e : 1 - a ^ 4 / (a ^ 4 + y ^ 2) = y ^ 2 / (a ^ 4 + y ^ 2) := by field_simp; ring
  rw [e]
  field_simp
  ring

end

end LCC28
