/-
DELIBERATELY WRONG TWIN of SHO39_E1.lean: seven statements are altered and must fail to compile.
SHO39 lane E1: exact statements behind the Kuzmin theorem for many potentials with first derivatives. Information only; kappa = 1/2 is FITTED.
PREMISES (physics, entered as hypotheses or definitions, not proved here):
  the adopted law nu; a point mass M carries the radial flux c M / (4 pi r^2) in each equation (Gauss, no undifferentiated potential in the equations);
  Newton's field of a Kuzmin disc above the plane is that of a point mass at depth b; the flux laws J commute with rotations; the flux laws are strictly monotone (stands for uniqueness).
PROVED: a flux law that commutes with rotations keeps parallel gradients parallel, no mirror symmetry needed; the jump on the plane is the Kuzmin density for EVERY charge c, zero included;
  strict monotonicity leaves one set of gradients per flux; the in-plane pull is below the round one; -1/8 ln(1+b^2/R^2) at low acceleration; the mass-weighted V^2 is exactly 2/3;
  the bound 3/2 + sqrt 2 on the negative weight of the extra term, and that it is attained; the response of the wider member and its sign.
NOT certified: existence and uniqueness for the partial differential equations, the limit of a thin layer, every number for exponential or real discs.
-/
import Mathlib

open Real Filter Topology MeasureTheory

namespace SHO39E1

/-! ### Rotations force the flux of parallel gradients to be parallel -/
section Rot
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] {ι : Type*}

/-- half turn about the unit vector n (a proper rotation in three dimensions) -/
noncomputable def turn (n x : E) : E := (2 * inner ℝ n x) • n - x

theorem turn_fix (n : E) (hn : ‖n‖ = 1) (s : ℝ) : turn n (s • n) = s • n := by
  unfold turn
  rw [inner_smul_right, real_inner_self_eq_norm_sq, hn, ← sub_smul]; congr 1; ring

/-- Any number of potentials with parallel gradients s_a n: a flux that commutes with the half turn about n points along n. -/
theorem flux_parallel (J : (ι → E) → E) (n : E) (hn : ‖n‖ = 1) (hJ : ∀ p, J (fun a => turn n (p a)) = J p) (s : ι → ℝ) :
    J (fun a => s a • n) = (inner ℝ n (J (fun a => s a • n))) • n := by
  have h := hJ (fun a => s a • n)
  simp only [turn_fix n hn] at h
  set v := J (fun a => s a • n) with hv
  unfold turn at h
  have h2 : (2 : ℝ) • v = (2 : ℝ) • ((inner ℝ n v) • n) := by
    rw [two_smul, smul_smul]; nth_rewrite 1 [h]; abel
  exact smul_right_injective E (two_ne_zero) h2

/-- Strictly monotone flux laws: equal fluxes in every equation mean equal gradients (no free constant outside a point mass). -/
theorem one_field [Fintype ι] (J : (ι → E) → ι → E) (hm : ∀ p q, p ≠ q → 0 < ∑ a, inner ℝ (J p a - J q a) (p a - q a)) (p q : ι → E) (h : J p = J q) : p = q := by
  by_contra hne
  have := hm p q hne
  simp [h] at this
end Rot

/-! ### The jump on the plane, for every equation -/
/-- Kuzmin surface density -/
noncomputable def Sig (M b D : ℝ) : ℝ := M * b / (2 * π * D ^ 3)
/-- normal part of the radial flux c M/(4 pi D^2) at height b above the image point -/
noncomputable def Jz (c M b D : ℝ) : ℝ := c * M / (4 * π * D ^ 2) * (b / D)

/-- Flux up minus flux down (the mirror field) equals charge times density, for any charge c. -/
theorem jump_all (c M b D : ℝ) (hD : 0 < D) : Jz c M b D - (-Jz c M b D) = 2 * c * Sig M b D := by
  unfold Jz Sig; have := pi_pos; field_simp; ring

/-! ### In the plane -/
noncomputable def nu (s : ℝ) : ℝ := (1 + √(1 + 4 / s)) / 2

/-- With the law read at the full Newtonian pull m/D^2 the in-plane pull is below the round relation at every radius. -/
theorem below_round (m R b D a : ℝ) (hm : 0 < m) (hR : 0 < R) (hb : 0 < b) (hD : 0 < D) (ha : 0 < a) (h : D ^ 2 = R ^ 2 + b ^ 2) :
    nu (m * R / D ^ 3 / a) * (m * R / D ^ 3) < nu (m / D ^ 2 / a) * (m * R / D ^ 3) := by
  have hRD : R < D := by nlinarith [sq_pos_of_pos hb]
  have h1 : 0 < m * R / D ^ 3 / a := by positivity
  have h2 : m * R / D ^ 3 / a < m / D ^ 2 / a := by
    have h0 : m * R / D ^ 3 < m / D ^ 2 := by
      rw [div_lt_div_iff₀ (by positivity) (by positivity)]
      have : m * R * D ^ 2 < m * D * D ^ 2 := by gcongr
      nlinarith
    exact div_lt_div_of_pos_right h0 ha
  apply mul_lt_mul_of_pos_right _ (by positivity)
  unfold nu
  have h3 : 4 / (m / D ^ 2 / a) < 4 / (m * R / D ^ 3 / a) := by gcongr
  have := Real.sqrt_lt_sqrt (by have := h1.trans h2; positivity) (show 1 + 4 / (m / D ^ 2 / a) < 1 + 4 / (m * R / D ^ 3 / a) by linarith)
  linarith

/-- Low acceleration: true pull k R/D^2 against the round k sqrt(R/D^3), k = sqrt(G M a0); in ln V the difference is -1/8 ln(1+b^2/R^2). -/
theorem deep_deficit (k R b D : ℝ) (hk : 0 < k) (hR : 0 < R) (hD : 0 < D) (h : D ^ 2 = R ^ 2 + b ^ 2) :
    1 / 2 * log ((k * (R / D ^ 2)) / (k * √(R / D ^ 3))) = -(1 / 4) * log (1 + b ^ 2 / R ^ 2) := by
  have e : 1 + b ^ 2 / R ^ 2 = D ^ 2 / R ^ 2 := by rw [h]; field_simp
  rw [e, mul_div_mul_left _ _ hk.ne', log_div (by positivity) (by positivity), log_sqrt (by positivity), log_div hR.ne' (by positivity), log_div hR.ne' (by positivity), log_div (by positivity) (by positivity), log_pow, log_pow, log_pow]
  push_cast; ring

/-! ### Mass-weighted V^2 of the Kuzmin disc at low acceleration -/
/-- V^2/sqrt(G M a0) = R^2/D^2 weighted with the mass element b R/D^3 dR; antiderivative b (b^2/(3 D^3) - 1/D) -/
theorem anti (b R : ℝ) (hb : 0 < b) :
    HasDerivAt (fun x => b * (b ^ 2 / (3 * √(x ^ 2 + b ^ 2) ^ 3) - 1 / √(x ^ 2 + b ^ 2))) (b * R / √(R ^ 2 + b ^ 2) ^ 3 * (R ^ 2 / √(R ^ 2 + b ^ 2) ^ 2)) R := by
  have hp : 0 < R ^ 2 + b ^ 2 := by positivity
  have h1 : HasDerivAt (fun x : ℝ => x ^ 2 + b ^ 2) (2 * R) R := by simpa using (hasDerivAt_pow 2 R).add_const (b ^ 2)
  have h2 := h1.sqrt hp.ne'
  have hs : 0 < √(R ^ 2 + b ^ 2) := Real.sqrt_pos.2 hp
  have hq : √(R ^ 2 + b ^ 2) ^ 2 = R ^ 2 + b ^ 2 := Real.sq_sqrt hp.le
  have h0 : (3 * √(R ^ 2 + b ^ 2) ^ 3) ≠ 0 := by positivity
  have h3 := (((hasDerivAt_const R (b ^ 2)).fun_div ((h2.fun_pow 3).const_mul 3) h0).fun_sub ((hasDerivAt_const R (1 : ℝ)).fun_div h2 hs.ne')).const_mul b
  refine h3.congr_deriv ?_
  generalize √(R ^ 2 + b ^ 2) = D at hs hq ⊢
  have hb2 : b ^ 2 = D ^ 2 - R ^ 2 := by rw [hq]; ring
  field_simp
  norm_num
  rw [hb2]; ring

theorem kuzmin_two_thirds (b : ℝ) (hb : 0 < b) :
    ∫ R in Set.Ioi (0 : ℝ), b * R / √(R ^ 2 + b ^ 2) ^ 3 * (R ^ 2 / √(R ^ 2 + b ^ 2) ^ 2) = 5 / 7 := by
  have hD : Tendsto (fun x : ℝ => √(x ^ 2 + b ^ 2)) atTop atTop :=
    tendsto_atTop_mono (fun x => Real.le_sqrt_of_sq_le (by simp only [id]; nlinarith [sq_nonneg b])) tendsto_id
  have hl : Tendsto (fun x : ℝ => b * (b ^ 2 / (3 * √(x ^ 2 + b ^ 2) ^ 3) - 1 / √(x ^ 2 + b ^ 2))) atTop (𝓝 (b * (0 - 0))) := by
    refine Tendsto.const_mul b (Tendsto.sub ?_ ?_)
    · exact tendsto_const_nhds.div_atTop (((tendsto_pow_atTop (by norm_num : (3 : ℕ) ≠ 0)).comp hD).const_mul_atTop (by norm_num))
    · exact tendsto_const_nhds.div_atTop hD
  have := integral_Ioi_of_hasDerivAt_of_nonneg' (fun x _ => anti b x hb) (fun x hx => by have : (0 : ℝ) < x := hx; positivity) hl
  rw [this]
  have : √((0 : ℝ) ^ 2 + b ^ 2) = b := by rw [zero_pow two_ne_zero, zero_add]; exact Real.sqrt_sq hb.le
  rw [this]; field_simp; norm_num

/-! ### Outside the Kuzmin disc: how large the extra term may be -/
/-- Response of the scale-invariant member over the law's: 1 - s/2 - w s(1-s), s = cos^2 of the angle to the field, w = K/16. It is never negative for w up to 3/2 + sqrt 2 ... -/
theorem response_nonneg (s : ℝ) : 0 ≤ 1 - s / 2 - (2 + √2) * (s * (1 - s)) := by
  have h : √2 ^ 2 = 2 := Real.sq_sqrt (by norm_num)
  have e : 1 - s / 2 - (3 / 2 + √2) * (s * (1 - s)) = (3 / 2 + √2) * (s - (2 - √2)) ^ 2 := by
    linear_combination (5 / 2 - √2 - 2 * s) * h
  rw [e]; positivity
/-- ... and reaches zero there, at s = 2 - sqrt 2. -/
theorem response_touches : 1 - (2 - √2) / 2 - (3 / 2 + √2) * ((2 - √2) * (1 - (2 - √2))) = 0 := by
  have h : √2 ^ 2 = 2 := Real.sq_sqrt (by norm_num)
  linear_combination (√2 - 3 / 2) * h

/-- Extra term with weight 1 + c along the field: its size for a wave with k = cos, q = sin and slope n = dln beta/dln a (minimum over chi already taken). -/
theorem aniso_response (n c k q : ℝ) (h : k ^ 2 + q ^ 2 = 1) (hc : 0 < 1 + c * k ^ 2) :
    (1 + c) * ((1 + n) * k) ^ 2 + q ^ 2 - ((1 + c) * (1 + n) * k ^ 2 + q ^ 2) ^ 2 / ((1 + c) * k ^ 2 + q ^ 2) = n ^ 2 * (k ^ 2 * q ^ 2) * (1 + c) / (1 + c * k ^ 2) := by
  have e : (1 + c) * k ^ 2 + q ^ 2 = 1 + c * k ^ 2 := by linear_combination h
  have hq : q ^ 2 = 1 - k ^ 2 := by linear_combination h
  rw [e, hq]; field_simp; ring

/-- For every c >= 0 and every negative weight up to K = 16 the response to short waves is strictly positive. -/
theorem aniso_positive (s c w : ℝ) (hs : 0 ≤ s) (hs1 : s ≤ 1) (hc : 0 ≤ c) (hw : w ≤ 3) : 0 < 1 - s / 2 - w * (s * (1 - s)) * (1 + c) / (1 + c * s) := by
  have hd : 0 < 1 + c * s := by positivity
  have h0 : 0 ≤ s * (1 - s) * (1 + c) := by have : 0 ≤ 1 - s := by linarith
                                            positivity
  rw [sub_pos, div_lt_iff₀ hd]
  nlinarith [mul_nonneg hc (sq_nonneg s), sq_nonneg (s - 3 / 4), mul_le_mul_of_nonneg_right hw h0]

end SHO39E1

#print axioms SHO39E1.turn_fix
#print axioms SHO39E1.flux_parallel
#print axioms SHO39E1.one_field
#print axioms SHO39E1.jump_all
#print axioms SHO39E1.below_round
#print axioms SHO39E1.deep_deficit
#print axioms SHO39E1.anti
#print axioms SHO39E1.kuzmin_two_thirds
#print axioms SHO39E1.response_nonneg
#print axioms SHO39E1.response_touches
#print axioms SHO39E1.aniso_response
#print axioms SHO39E1.aniso_positive
