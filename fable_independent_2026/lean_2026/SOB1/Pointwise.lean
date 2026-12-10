import DRV1.Lattice
import Mathlib.Analysis.Convex.Deriv

/-!
# SOB1.Pointwise — form B's AQUAL integrand on R^d

P(w) = c f(|w| / a0), f = DRV1.LAT.fB (f(t) = t^2 - 2t + 2 log(1 + t) = F(t^2)), c = a0^2/(8 pi G) in physics.
D(w) = (2c/a0^2) mu(|w|/a0) w, mu(x) = x/(1 + x) (DRV1.muB).
* growth: P(w) <= (c/a0^2)|w|^2 and P(w) >= (c/a0^2)|w|^2/2 - 2c (quadratic both ways: the deep regime's cubic
  small-field growth is BELOW quadratic, so no W^{1,3} is needed);
* `Pf_line`: t |-> P(a + t b) has derivative <D(a + t b), b> at every t (field nulls included, via ELV1's Fabs);
* `Pf_convex`, `Pf_subgrad`: P is convex and P(b) >= P(a) + <D a, b - a>;
* `Pf_strict_mid`: P(midpoint) < average for a != b (DRV1.LAT.mid_lt);
* `Df_bound`: |D w| <= (2c/a0^2)|w|.
-/

open Set DRV1 DRV1.LAT

namespace SOB1

/-- the coefficients c > 0, a0 > 0 -/
structure Coef where
  c : ℝ
  a0 : ℝ
  c_pos : 0 < c
  a0_pos : 0 < a0

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

namespace Coef

variable (K : Coef)

/-- P(w) = c fB(|w|/a0) -/
noncomputable def Pf (w : E) : ℝ := K.c * fB ‖K.a0⁻¹ • w‖

/-- D(w) = (2c/a0^2) muB(|w|/a0) w -/
noncomputable def Df (w : E) : E := (2 * K.c / K.a0 ^ 2 * muB ‖K.a0⁻¹ • w‖) • w

theorem norm_scale (w : E) : ‖K.a0⁻¹ • w‖ = ‖w‖ / K.a0 := by
  rw [norm_smul, Real.norm_eq_abs, abs_of_pos (inv_pos.2 K.a0_pos)]; field_simp

theorem fB_le_sq {t : ℝ} (ht : 0 ≤ t) : fB t ≤ t ^ 2 := by
  unfold fB
  have : Real.log (1 + t) ≤ t := by
    have := Real.log_le_sub_one_of_pos (by linarith : (0:ℝ) < 1 + t); linarith
  linarith

theorem fB_ge_half {t : ℝ} (ht : 0 ≤ t) : t ^ 2 / 2 - 2 ≤ fB t := by
  unfold fB
  have : 0 ≤ Real.log (1 + t) := Real.log_nonneg (by linarith)
  nlinarith [sq_nonneg (t - 2)]

theorem Pf_le (w : E) : K.Pf w ≤ K.c / K.a0 ^ 2 * ‖w‖ ^ 2 := by
  unfold Pf
  have h := fB_le_sq (norm_nonneg (K.a0⁻¹ • w))
  rw [K.norm_scale] at h ⊢
  have hc := K.c_pos; have ha := K.a0_pos
  calc K.c * fB (‖w‖ / K.a0) ≤ K.c * (‖w‖ / K.a0) ^ 2 := mul_le_mul_of_nonneg_left h hc.le
    _ = K.c / K.a0 ^ 2 * ‖w‖ ^ 2 := by field_simp

theorem Pf_ge (w : E) : K.c / K.a0 ^ 2 * ‖w‖ ^ 2 / 2 - 2 * K.c ≤ K.Pf w := by
  unfold Pf
  have h := fB_ge_half (norm_nonneg (K.a0⁻¹ • w))
  rw [K.norm_scale] at h ⊢
  have hc := K.c_pos; have ha := K.a0_pos
  have := mul_le_mul_of_nonneg_left h hc.le
  have e : K.c * ((‖w‖ / K.a0) ^ 2 / 2 - 2) = K.c / K.a0 ^ 2 * ‖w‖ ^ 2 / 2 - 2 * K.c := by field_simp
  linarith

theorem Pf_nonneg (w : E) : 0 ≤ K.Pf w := mul_nonneg K.c_pos.le (fB_nonneg (norm_nonneg _))

theorem Pf_abs_le (w : E) : |K.Pf w| ≤ K.c / K.a0 ^ 2 * ‖w‖ ^ 2 := by
  rw [abs_of_nonneg (K.Pf_nonneg w)]; exact K.Pf_le w

theorem Pf_eq_Fabs (w : E) : K.Pf w = K.c * ELV1.D3.Fabs (‖K.a0⁻¹ • w‖ ^ 2) := by
  unfold Pf; rw [fB_eq_Fabs]

theorem Pf_continuous : Continuous (K.Pf : E → ℝ) := by
  have : (K.Pf : E → ℝ) = fun w => K.c * ELV1.D3.Fabs (‖K.a0⁻¹ • w‖ ^ 2) := funext K.Pf_eq_Fabs
  rw [this]
  exact continuous_const.mul (ELV1.D3.Fabs_continuous.comp ((continuous_const_smul _).norm.pow 2))

theorem muB_nonneg {x : ℝ} (hx : 0 ≤ x) : 0 ≤ muB x := by unfold muB; positivity

theorem muB_le_one {x : ℝ} (hx : 0 ≤ x) : muB x ≤ 1 := by
  unfold muB; rw [div_le_one (by linarith)]; linarith

theorem muB_norm_continuous : Continuous fun w : E => muB ‖K.a0⁻¹ • w‖ := by
  unfold muB
  refine ((continuous_const_smul _).norm).div (continuous_const.add (continuous_const_smul _).norm) fun w => ?_
  have := norm_nonneg (K.a0⁻¹ • w); linarith

theorem Df_continuous : Continuous (K.Df : E → E) := by
  unfold Df
  exact (continuous_const.mul K.muB_norm_continuous).smul continuous_id

theorem Df_bound (w : E) : ‖K.Df w‖ ≤ 2 * K.c / K.a0 ^ 2 * ‖w‖ := by
  unfold Df
  have hc := K.c_pos; have ha := K.a0_pos
  have h0 := muB_nonneg (norm_nonneg (K.a0⁻¹ • w))
  have h1 := muB_le_one (norm_nonneg (K.a0⁻¹ • w))
  rw [norm_smul, Real.norm_eq_abs, abs_of_nonneg (by positivity)]
  have : 2 * K.c / K.a0 ^ 2 * muB ‖K.a0⁻¹ • w‖ ≤ 2 * K.c / K.a0 ^ 2 :=
    mul_le_of_le_one_right (by positivity) h1
  exact mul_le_mul_of_nonneg_right this (norm_nonneg _)

theorem normsq_line (u v : E) (t0 : ℝ) :
    HasDerivAt (fun t : ℝ => ‖u + t • v‖ ^ 2) (2 * inner ℝ (u + t0 • v) v) t0 := by
  have e : (fun t : ℝ => ‖u + t • v‖ ^ 2) = fun t => ‖u‖ ^ 2 + 2 * inner ℝ u v * t + ‖v‖ ^ 2 * t ^ 2 := by
    funext t
    rw [norm_add_sq_real, norm_smul, inner_smul_right, mul_pow, Real.norm_eq_abs, sq_abs]; ring
  rw [e]
  have h1 : HasDerivAt (fun t : ℝ => 2 * inner ℝ u v * t) (2 * inner ℝ u v) t0 := by
    simpa using (hasDerivAt_id t0).const_mul (2 * inner ℝ u v)
  have h2 : HasDerivAt (fun t : ℝ => ‖v‖ ^ 2 * t ^ 2) (‖v‖ ^ 2 * (2 * t0)) t0 := by
    simpa using (hasDerivAt_pow 2 t0).const_mul (‖v‖ ^ 2)
  refine ((h1.const_add (‖u‖ ^ 2)).add h2).congr_deriv ?_
  rw [inner_add_left, inner_smul_left, real_inner_self_eq_norm_sq]
  simp; ring

/-- the derivative of P along a line, at every point (nulls included) -/
theorem Pf_line (a b : E) (t0 : ℝ) :
    HasDerivAt (fun t : ℝ => K.Pf (a + t • b)) (inner ℝ (K.Df (a + t0 • b)) b) t0 := by
  have e : (fun t : ℝ => K.Pf (a + t • b)) =
      fun t => K.c * ELV1.D3.Fabs (‖K.a0⁻¹ • a + t • (K.a0⁻¹ • b)‖ ^ 2) := by
    funext t; rw [K.Pf_eq_Fabs, smul_add, smul_comm]
  rw [e]
  have hq := normsq_line (K.a0⁻¹ • a) (K.a0⁻¹ • b) t0
  have h := ((ELV1.D3.Fabs_hasDeriv _).comp t0 hq).const_mul K.c
  refine h.congr_deriv ?_
  rw [FdB_sq_eq_muB]
  unfold Df
  have ha := K.a0_pos
  have e2 : K.a0⁻¹ • a + t0 • K.a0⁻¹ • b = K.a0⁻¹ • (a + t0 • b) := by
    rw [smul_add, smul_comm]
  rw [e2, inner_smul_left, inner_smul_left, inner_smul_right]
  simp only [RCLike.conj_to_real]
  field_simp

/-- P is convex -/
theorem Pf_convex : ConvexOn ℝ univ (K.Pf : E → ℝ) := by
  refine ⟨convex_univ, fun x _ y _ p q hp hq hpq => ?_⟩
  unfold Pf
  have hc := K.c_pos
  have hfc : ConvexOn ℝ (Ici 0) fB := fB_strictConvexOn.convexOn
  have hfm : MonotoneOn fB (Ici 0) := fB_strictMonoOn.monotoneOn
  have hn : ‖K.a0⁻¹ • (p • x + q • y)‖ ≤ p * ‖K.a0⁻¹ • x‖ + q * ‖K.a0⁻¹ • y‖ := by
    rw [smul_add, smul_comm, smul_comm K.a0⁻¹ q]
    refine (norm_add_le _ _).trans (le_of_eq ?_)
    rw [norm_smul_of_nonneg hp, norm_smul_of_nonneg hq]
  have h1 : fB ‖K.a0⁻¹ • (p • x + q • y)‖ ≤ fB (p * ‖K.a0⁻¹ • x‖ + q * ‖K.a0⁻¹ • y‖) :=
    hfm (mem_Ici.2 (norm_nonneg _)) (mem_Ici.2 (by positivity)) hn
  have h2 := hfc.2 (mem_Ici.2 (norm_nonneg (K.a0⁻¹ • x))) (mem_Ici.2 (norm_nonneg (K.a0⁻¹ • y))) hp hq hpq
  simp only [smul_eq_mul] at h2 ⊢
  nlinarith

/-- the subgradient inequality P(b) >= P(a) + <D a, b - a> -/
theorem Pf_subgrad (a b : E) : K.Pf a + inner ℝ (K.Df a) (b - a) ≤ K.Pf b := by
  set φ : ℝ → ℝ := fun t => K.Pf (a + t • (b - a))
  have hφc : ConvexOn ℝ univ φ := by
    have := K.Pf_convex.comp_affineMap (AffineMap.lineMap a b : ℝ →ᵃ[ℝ] E)
    refine this.congr ?_ |>.subset (subset_univ _) convex_univ
    intro t _
    simp [φ, AffineMap.lineMap_apply, add_comm]
  have hd : HasDerivAt φ (inner ℝ (K.Df a) (b - a)) 0 := by
    have := K.Pf_line a (b - a) 0
    simpa using this
  have h := hφc.le_slope_of_hasDerivAt (mem_univ 0) (mem_univ 1) zero_lt_one hd
  rw [slope_def_field] at h
  simp only [φ, sub_zero, div_one, one_smul, zero_smul, add_zero, add_sub_cancel] at h
  linarith

/-- strict midpoint convexity of P -/
theorem Pf_strict_mid {a b : E} (hab : a ≠ b) : K.Pf ((1 / 2 : ℝ) • (a + b)) < (K.Pf a + K.Pf b) / 2 := by
  unfold Pf
  have hne : K.a0⁻¹ • a ≠ K.a0⁻¹ • b := fun h => hab (smul_right_injective E (inv_ne_zero K.a0_pos.ne') h)
  have h := mid_lt (h := fB) fB_strictConvexOn fB_strictMonoOn hne
  have e : K.a0⁻¹ • ((1 / 2 : ℝ) • (a + b)) = (1 / 2 : ℝ) • (K.a0⁻¹ • a + K.a0⁻¹ • b) := by
    rw [smul_comm, smul_add]
  rw [e]
  have hc := K.c_pos
  nlinarith

theorem Pf_mid_le (a b : E) : K.Pf ((1 / 2 : ℝ) • (a + b)) ≤ (K.Pf a + K.Pf b) / 2 := by
  by_cases h : a = b
  · subst h
    rw [show (1 / 2 : ℝ) • (a + a) = a by rw [← two_smul ℝ a, smul_smul]; norm_num]
    ring_nf; rfl
  · exact (K.Pf_strict_mid h).le

end Coef

end SOB1
