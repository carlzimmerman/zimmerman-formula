import LCC17_Statement
/-! The two swings of empty space for a wave of this shape, as functions of z = distance times pace: S is regular in the middle, C is not. -/
open MeasureTheory Set Filter Topology
namespace LCC17
noncomputable def Sz (z : ℝ) : ℝ := (3 / z ^ 2 - 1) * Real.sin z - 3 * Real.cos z / z
noncomputable def Sd (z : ℝ) : ℝ := (-(6 / z ^ 3) + 3 / z) * Real.sin z + (6 / z ^ 2 - 1) * Real.cos z
noncomputable def Cz (z : ℝ) : ℝ := (3 / z ^ 2 - 1) * Real.cos z + 3 * Real.sin z / z
noncomputable def Cd (z : ℝ) : ℝ := (-(6 / z ^ 3) + 3 / z) * Real.cos z - (6 / z ^ 2 - 1) * Real.sin z
variable {z : ℝ}
lemma Sz_d (h : z ≠ 0) : HasDerivAt Sz (Sd z) z := by
  have a : HasDerivAt (fun z : ℝ => 3 / z ^ 2 - 1) (-(6 / z ^ 3)) z := by
    have := ((hasDerivAt_const z (3 : ℝ)).div (hasDerivAt_pow 2 z) (pow_ne_zero 2 h)).sub_const 1
    refine this.congr_deriv ?_; field_simp; ring
  have b : HasDerivAt (fun z : ℝ => 3 * Real.cos z / z) ((3 * -Real.sin z * z - 3 * Real.cos z * 1) / z ^ 2) z := ((Real.hasDerivAt_cos z).const_mul 3).div (hasDerivAt_id z) h
  refine ((a.mul (Real.hasDerivAt_sin z)).sub b).congr_deriv ?_
  unfold Sd; field_simp; ring
lemma Sd_d (h : z ≠ 0) : HasDerivAt Sd ((6 / z ^ 2 - 1) * Sz z) z := by
  have a : HasDerivAt (fun z : ℝ => -(6 / z ^ 3) + 3 / z) (18 / z ^ 4 - 3 / z ^ 2) z := by
    have := ((hasDerivAt_const z (6 : ℝ)).div (hasDerivAt_pow 3 z) (pow_ne_zero 3 h)).neg.add ((hasDerivAt_const z (3 : ℝ)).div (hasDerivAt_id z) h)
    refine this.congr_deriv ?_; simp; field_simp; ring
  have b : HasDerivAt (fun z : ℝ => 6 / z ^ 2 - 1) (-(12 / z ^ 3)) z := by
    have := ((hasDerivAt_const z (6 : ℝ)).div (hasDerivAt_pow 2 z) (pow_ne_zero 2 h)).sub_const 1
    refine this.congr_deriv ?_; field_simp; ring
  refine ((a.mul (Real.hasDerivAt_sin z)).add (b.mul (Real.hasDerivAt_cos z))).congr_deriv ?_
  unfold Sz; field_simp; ring
lemma Cz_d (h : z ≠ 0) : HasDerivAt Cz (Cd z) z := by
  have a : HasDerivAt (fun z : ℝ => 3 / z ^ 2 - 1) (-(6 / z ^ 3)) z := by
    have := ((hasDerivAt_const z (3 : ℝ)).div (hasDerivAt_pow 2 z) (pow_ne_zero 2 h)).sub_const 1
    refine this.congr_deriv ?_; field_simp; ring
  have b : HasDerivAt (fun z : ℝ => 3 * Real.sin z / z) ((3 * Real.cos z * z - 3 * Real.sin z * 1) / z ^ 2) z := ((Real.hasDerivAt_sin z).const_mul 3).div (hasDerivAt_id z) h
  refine ((a.mul (Real.hasDerivAt_cos z)).add b).congr_deriv ?_
  unfold Cd; field_simp; ring
lemma Cd_d (h : z ≠ 0) : HasDerivAt Cd ((6 / z ^ 2 - 1) * Cz z) z := by
  have a : HasDerivAt (fun z : ℝ => -(6 / z ^ 3) + 3 / z) (18 / z ^ 4 - 3 / z ^ 2) z := by
    have := ((hasDerivAt_const z (6 : ℝ)).div (hasDerivAt_pow 3 z) (pow_ne_zero 3 h)).neg.add ((hasDerivAt_const z (3 : ℝ)).div (hasDerivAt_id z) h)
    refine this.congr_deriv ?_; simp; field_simp; ring
  have b : HasDerivAt (fun z : ℝ => 6 / z ^ 2 - 1) (-(12 / z ^ 3)) z := by
    have := ((hasDerivAt_const z (6 : ℝ)).div (hasDerivAt_pow 2 z) (pow_ne_zero 2 h)).sub_const 1
    refine this.congr_deriv ?_; field_simp; ring
  refine ((a.mul (Real.hasDerivAt_cos z)).sub (b.mul (Real.hasDerivAt_sin z))).congr_deriv ?_
  unfold Cz; field_simp; ring
lemma wron (h : z ≠ 0) : Sz z * Cd z - Sd z * Cz z = -1 := by
  have := Real.sin_sq_add_cos_sq z
  unfold Sz Sd Cz Cd; field_simp; linear_combination (-(z ^ 5)) * this
/-! ### how large -/
/-- what starts at nothing and rises no faster than φ' is below φ -/
lemma below {f f' φ φ' : ℝ → ℝ} (h : ∀ z, HasDerivAt f (f' z) z) (k : ∀ z, HasDerivAt φ (φ' z) z) (f0 : f 0 = 0) (φ0 : φ 0 = 0) (b : ∀ z, 0 ≤ z → |f' z| ≤ φ' z) (hz : 0 ≤ z) : |f z| ≤ φ z := by
  have cont : ∀ {g g' : ℝ → ℝ}, (∀ z, HasDerivAt g (g' z) z) → ContinuousOn g (Ici 0) := fun h => fun z _ => (h z).continuousAt.continuousWithinAt
  have up : ∀ {g g' : ℝ → ℝ}, (∀ z, HasDerivAt g (g' z) z) → (∀ z, 0 ≤ z → 0 ≤ g' z) → g 0 ≤ g z := fun {g g'} h b =>
    (monotoneOn_of_deriv_nonneg (convex_Ici 0) (cont h) (fun z _ => (h z).differentiableAt.differentiableWithinAt) fun z hz => by
      rw [interior_Ici] at hz; rw [(h z).deriv]; exact b z (le_of_lt hz)) self_mem_Ici hz hz
  have a := up (fun z => (k z).sub (h z)) fun z hz => by linarith [(abs_le.1 (b z hz)).2]
  have c := up (fun z => (k z).add (h z)) fun z hz => by linarith [(abs_le.1 (b z hz)).1]
  simp only [Pi.sub_apply, Pi.add_apply, f0, φ0, sub_zero, add_zero] at a c
  rw [abs_le]; constructor <;> linarith
lemma g1_b (hz : 0 ≤ z) : |Real.sin z - z * Real.cos z| ≤ z ^ 3 / 3 := by
  refine below (f := fun z => Real.sin z - z * Real.cos z) (f' := fun z => z * Real.sin z) (φ := fun z => z ^ 3 / 3) (φ' := fun z => z ^ 2) (fun z => ?_) (fun z => ?_) (by simp) (by simp) (fun z hz => ?_) hz
  · refine ((Real.hasDerivAt_sin z).sub ((hasDerivAt_id z).mul (Real.hasDerivAt_cos z))).congr_deriv ?_; simp
  · refine ((hasDerivAt_pow 3 z).div_const 3).congr_deriv ?_; norm_num
  · rw [abs_mul, abs_of_nonneg hz, sq]
    exact mul_le_mul_of_nonneg_left ((Real.abs_sin_le_abs).trans (abs_of_nonneg hz).le) hz
lemma g2_b (hz : 0 ≤ z) : |3 * Real.sin z - 3 * z * Real.cos z - z ^ 2 * Real.sin z| ≤ z ^ 5 / 15 := by
  refine below (f := fun z => 3 * Real.sin z - 3 * z * Real.cos z - z ^ 2 * Real.sin z) (f' := fun z => z * (Real.sin z - z * Real.cos z)) (φ := fun z => z ^ 5 / 15) (φ' := fun z => z ^ 4 / 3) (fun z => ?_) (fun z => ?_) (by simp) (by simp) (fun z hz => ?_) hz
  · refine ((((Real.hasDerivAt_sin z).const_mul 3).sub (((hasDerivAt_id z).const_mul 3).mul (Real.hasDerivAt_cos z))).sub ((hasDerivAt_pow 2 z).mul (Real.hasDerivAt_sin z))).congr_deriv ?_; simp; ring
  · refine ((hasDerivAt_pow 5 z).div_const 15).congr_deriv ?_; norm_num; ring
  · rw [abs_mul, abs_of_nonneg hz]; refine (mul_le_mul_of_nonneg_left (g1_b hz) hz).trans (le_of_eq ?_); ring
lemma Sz_in (h : 0 < z) : |Sz z| ≤ z ^ 3 / 15 := by
  have e : Sz z = (3 * Real.sin z - 3 * z * Real.cos z - z ^ 2 * Real.sin z) / z ^ 2 := by unfold Sz; field_simp; ring
  rw [e, abs_div, abs_of_pos (by positivity : 0 < z ^ 2), div_le_iff₀ (by positivity)]
  exact (g2_b h.le).trans (le_of_eq (by ring))
lemma Sd_in (h : 0 < z) : |Sd z| ≤ 7 / 15 * z ^ 2 := by
  have e : Sd z = (Real.sin z - z * Real.cos z) / z - 2 * (3 * Real.sin z - 3 * z * Real.cos z - z ^ 2 * Real.sin z) / z ^ 3 := by unfold Sd; field_simp; ring
  have a := g1_b h.le; have b := g2_b h.le
  have a' : |(Real.sin z - z * Real.cos z) / z| ≤ z ^ 2 / 3 := by rw [abs_div, abs_of_pos h, div_le_iff₀ h]; exact a.trans (le_of_eq (by ring))
  have b' : |2 * (3 * Real.sin z - 3 * z * Real.cos z - z ^ 2 * Real.sin z) / z ^ 3| ≤ 2 * z ^ 2 / 15 := by
    rw [abs_div, abs_mul, abs_of_pos (by positivity : 0 < z ^ 3), abs_two, div_le_iff₀ (by positivity)]; exact (mul_le_mul_of_nonneg_left b zero_le_two).trans (le_of_eq (by ring))
  rw [e]; refine (abs_sub _ _).trans ((add_le_add a' b').trans (le_of_eq (by ring)))
lemma tri (p q a b : ℝ) (ha : |a| ≤ 1) (hb : |b| ≤ 1) : |p * a + q * b| ≤ |p| + |q| := by
  refine (abs_add_le _ _).trans ?_; rw [abs_mul, abs_mul]
  exact add_le_add (mul_le_of_le_one_right (abs_nonneg _) ha) (mul_le_of_le_one_right (abs_nonneg _) hb)
section
variable (h : 0 < z)
include h
lemma co1 : |3 / z ^ 2 - 1| + |3 / z| ≤ 1 + 3 / z + 3 / z ^ 2 := by
  have a : 0 < 3 / z := by positivity
  have b : 0 < 3 / z ^ 2 := by positivity
  rw [abs_of_pos a]; have : |3 / z ^ 2 - 1| ≤ 3 / z ^ 2 + 1 := by rw [abs_le]; constructor <;> linarith
  linarith
lemma co2 : |-(6 / z ^ 3) + 3 / z| + |6 / z ^ 2 - 1| ≤ 1 + 3 / z + 6 / z ^ 2 + 6 / z ^ 3 := by
  have a : 0 < 3 / z := by positivity
  have b : 0 < 6 / z ^ 2 := by positivity
  have c : 0 < 6 / z ^ 3 := by positivity
  have : |6 / z ^ 2 - 1| ≤ 6 / z ^ 2 + 1 := by rw [abs_le]; constructor <;> linarith
  have : |-(6 / z ^ 3) + 3 / z| ≤ 6 / z ^ 3 + 3 / z := by rw [abs_le]; constructor <;> linarith
  linarith
lemma Sz_all : |Sz z| ≤ 1 + 3 / z + 3 / z ^ 2 := by
  have := tri (3 / z ^ 2 - 1) (-(3 / z)) _ _ (Real.abs_sin_le_one z) (Real.abs_cos_le_one z)
  rw [abs_neg] at this; refine (le_of_eq ?_).trans (this.trans (co1 h)); congr 1; unfold Sz; ring
lemma Sd_all : |Sd z| ≤ 1 + 3 / z + 6 / z ^ 2 + 6 / z ^ 3 := (tri _ _ _ _ (Real.abs_sin_le_one z) (Real.abs_cos_le_one z)).trans (co2 h)
lemma Cz_all : |Cz z| ≤ 1 + 3 / z + 3 / z ^ 2 := by
  have := tri (3 / z ^ 2 - 1) (3 / z) _ _ (Real.abs_cos_le_one z) (Real.abs_sin_le_one z)
  refine (le_of_eq ?_).trans (this.trans (co1 h)); congr 1; unfold Cz; ring
lemma Cd_all : |Cd z| ≤ 1 + 3 / z + 6 / z ^ 2 + 6 / z ^ 3 := by
  have := tri (-(6 / z ^ 3) + 3 / z) (-(6 / z ^ 2 - 1)) _ _ (Real.abs_cos_le_one z) (Real.abs_sin_le_one z)
  rw [abs_neg] at this; refine (le_of_eq ?_).trans (this.trans (co2 h)); congr 1; unfold Cd; ring
end
/-! ### against the distance r, where r ≤ z ≤ 2.02 r. rh = r/(1+r) -/
section
variable {r : ℝ} (h : 0 < r) (l : r ≤ z) (m : z ≤ 2.02 * r)
include h l
lemma inv_l (k : ℕ) (c : ℝ) (c0 : 0 ≤ c) : c / z ^ k ≤ c / r ^ k := div_le_div_of_nonneg_left c0 (by positivity) (pow_le_pow_left₀ h.le l k)
lemma Cz_r : |Cz z| ≤ 3 / (r / (1 + r)) ^ 2 := by
  have z0 := h.trans_le l
  have a := inv_l h l 1 3 (by norm_num); have b := inv_l h l 2 3 (by norm_num); rw [pow_one, pow_one] at a
  refine (Cz_all z0).trans ((by linarith : _ ≤ 1 + 3 / r + 3 / r ^ 2).trans ?_)
  rw [div_pow, div_div_eq_mul_div, le_div_iff₀ (by positivity)]; field_simp; nlinarith
lemma Cd_r : |Cd z| ≤ 6 / (r / (1 + r)) ^ 3 := by
  have z0 := h.trans_le l
  have a := inv_l h l 1 3 (by norm_num); have b := inv_l h l 2 6 (by norm_num); have c := inv_l h l 3 6 (by norm_num); rw [pow_one, pow_one] at a
  refine (Cd_all z0).trans ((by linarith : _ ≤ 1 + 3 / r + 6 / r ^ 2 + 6 / r ^ 3).trans ?_)
  rw [div_pow, div_div_eq_mul_div, le_div_iff₀ (by positivity)]; field_simp; nlinarith [pow_pos h 2, pow_pos h 3]
include m
lemma Sz_r : |Sz z| ≤ 16 * (r / (1 + r)) ^ 3 := by
  have z0 := h.trans_le l
  rcases le_total r 2 with q | q
  · refine (Sz_in z0).trans ?_
    have a : z ^ 3 ≤ (2.02 * r) ^ 3 := pow_le_pow_left₀ z0.le m 3
    have b : (1 + r) ^ 3 ≤ 3 ^ 3 := pow_le_pow_left₀ (by linarith) (by linarith) 3
    rw [div_pow, mul_div_assoc', le_div_iff₀ (by positivity)]
    calc z ^ 3 / 15 * (1 + r) ^ 3 ≤ (2.02 * r) ^ 3 / 15 * 3 ^ 3 := by gcongr
      _ ≤ 16 * r ^ 3 := by have := pow_pos h 3; rw [mul_pow]; norm_num; linarith
  · have a := inv_l h l 1 3 (by norm_num); have b := inv_l h l 2 3 (by norm_num); rw [pow_one, pow_one] at a
    refine (Sz_all z0).trans ((by linarith : _ ≤ 1 + 3 / r + 3 / r ^ 2).trans ?_)
    have c : 3 / r ≤ 3 / 2 := by rw [div_le_iff₀ h]; linarith
    have d : 3 / r ^ 2 ≤ 3 / 4 := by rw [div_le_iff₀ (by positivity)]; nlinarith
    have e : 2 / 3 ≤ r / (1 + r) := by rw [le_div_iff₀ (by positivity)]; linarith
    have := pow_le_pow_left₀ (by norm_num) e 3; norm_num at this; linarith
lemma Sd_r : |Sd z| ≤ 18 * (r / (1 + r)) ^ 2 := by
  have z0 := h.trans_le l
  rcases le_total r 2 with q | q
  · refine (Sd_in z0).trans ?_
    have a : z ^ 2 ≤ (2.02 * r) ^ 2 := pow_le_pow_left₀ z0.le m 2
    have b : (1 + r) ^ 2 ≤ 3 ^ 2 := pow_le_pow_left₀ (by linarith) (by linarith) 2
    rw [div_pow, mul_div_assoc', le_div_iff₀ (by positivity)]
    calc 7 / 15 * z ^ 2 * (1 + r) ^ 2 ≤ 7 / 15 * (2.02 * r) ^ 2 * 3 ^ 2 := by gcongr
      _ ≤ 18 * r ^ 2 := by have := pow_pos h 2; rw [mul_pow]; norm_num; linarith
  · have a := inv_l h l 1 3 (by norm_num); have b := inv_l h l 2 6 (by norm_num); have c := inv_l h l 3 6 (by norm_num); rw [pow_one, pow_one] at a
    refine (Sd_all z0).trans ((by linarith : _ ≤ 1 + 3 / r + 6 / r ^ 2 + 6 / r ^ 3).trans ?_)
    have c : 3 / r ≤ 3 / 2 := by rw [div_le_iff₀ h]; linarith
    have d : 6 / r ^ 2 ≤ 3 / 2 := by rw [div_le_iff₀ (by positivity)]; nlinarith
    have d' : 6 / r ^ 3 ≤ 3 / 4 := by rw [div_le_iff₀ (by positivity)]; have := pow_le_pow_left₀ (by norm_num) q 3; linarith
    have e : 2 / 3 ≤ r / (1 + r) := by rw [le_div_iff₀ (by positivity)]; linarith
    have := pow_le_pow_left₀ (by norm_num) e 2; norm_num at this; linarith
end
end LCC17
