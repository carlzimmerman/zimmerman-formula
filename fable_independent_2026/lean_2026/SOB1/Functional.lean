import SOB1.Space
import SOB1.Pointwise
import Mathlib.Analysis.Calculus.ParametricIntegral
import Mathlib.Analysis.InnerProductSpace.Adjoint

/-!
# SOB1.Functional — continuum AQUAL on a box: existence (T7), uniqueness (T8), weak EL (T9)

S[a] = integral_Q c f(|Grad a + g| / a0) dx + <rho, U a>   (a in H^1_0(Q) = V, g in L^2(Q; R^d), rho in L^2(Q)).
* `Phi0` is finite on all of L^2(Q; R^d) (quadratic growth both ways), convex with the continuous-linear subgradient
  <D(w), .> (`Phi0_subgrad`), coercive (`Phi_coercive`), strictly midpoint-convex (`Phi_strictMid`), and Gateaux
  differentiable along lines (`Phi_line`, differentiation under the integral, nulls included).
* `aqual_exists`, `aqual_unique`, `aqual_existsUnique`, `aqual_weak_EL`.
-/

open MeasureTheory Real Set Filter Topology

namespace SOB1

namespace Box

variable {n : ℕ} (B : Box n) (K : Coef)

theorem integrable_normsq (y : B.Y) : Integrable (fun x => ‖y x‖ ^ 2) B.μ := by
  have h := L2.integrable_inner (𝕜 := ℝ) y y
  simpa using h

theorem norm_sq_eq_integral (y : B.Y) : ‖y‖ ^ 2 = ∫ x, ‖y x‖ ^ 2 ∂B.μ := by
  rw [← real_inner_self_eq_norm_sq, L2.inner_def]
  simp [real_inner_self_eq_norm_sq]

/-- the integral functional Phi0(y) = integral_Q P(y(x)) dx -/
noncomputable def Phi0 (y : B.Y) : ℝ := ∫ x, K.Pf (y x) ∂B.μ

theorem Pf_comp_integrable (y : B.Y) : Integrable (fun x => K.Pf (y x)) B.μ := by
  refine Integrable.mono' ((B.integrable_normsq y).const_mul (K.c / K.a0 ^ 2))
    (K.Pf_continuous.comp_aestronglyMeasurable (Lp.aestronglyMeasurable y)) ?_
  exact Eventually.of_forall fun x => by rw [Real.norm_eq_abs]; exact K.Pf_abs_le (y x)

/-- D(y) as an element of L^2(Q; R^d) -/
noncomputable def Dfield (y : B.Y) : B.Y :=
  (MemLp.of_le_mul (Lp.memLp y) (K.Df_continuous.comp_aestronglyMeasurable (Lp.aestronglyMeasurable y))
    (Eventually.of_forall fun x => K.Df_bound (y x))).toLp _

theorem Dfield_ae (y : B.Y) : B.Dfield K y =ᵐ[B.μ] fun x => K.Df (y x) := MemLp.coeFn_toLp _

/-- the subgradient inequality, integrated -/
theorem Phi0_subgrad (y z : B.Y) : B.Phi0 K y + inner ℝ (B.Dfield K y) (z - y) ≤ B.Phi0 K z := by
  unfold Phi0
  rw [L2.inner_def, ← integral_add (B.Pf_comp_integrable K y) (L2.integrable_inner _ _)]
  refine integral_mono_ae ((B.Pf_comp_integrable K y).add (L2.integrable_inner _ _))
    (B.Pf_comp_integrable K z) ?_
  filter_upwards [B.Dfield_ae K y, Lp.coeFn_sub z y] with x h1 h2
  rw [h1, h2, Pi.sub_apply]
  exact K.Pf_subgrad (y x) (z x)

/-- Phi(y) = Phi0(y + g) -/
noncomputable def Phi (g : B.Y) (y : B.Y) : ℝ := B.Phi0 K (y + g)

theorem Phi_subgrad (g : B.Y) : HasSubgrad (B.Phi K g) := by
  intro y
  refine ⟨innerSL ℝ (B.Dfield K (y + g)), fun z => ?_⟩
  have h := B.Phi0_subgrad K (y + g) (z + g)
  rw [show z + g - (y + g) = z - y by abel] at h
  simpa [Phi] using h

theorem Phi0_lower (y : B.Y) :
    K.c / K.a0 ^ 2 / 2 * ‖y‖ ^ 2 - 2 * K.c * B.μ.real univ ≤ B.Phi0 K y := by
  unfold Phi0
  have hi : Integrable (fun x => K.c / K.a0 ^ 2 * ‖y x‖ ^ 2 / 2 - 2 * K.c) B.μ :=
    (((B.integrable_normsq y).const_mul (K.c / K.a0 ^ 2)).div_const 2).sub (integrable_const _)
  have h := integral_mono hi (B.Pf_comp_integrable K y) fun x => K.Pf_ge (y x)
  rw [integral_sub (((B.integrable_normsq y).const_mul _).div_const 2) (integrable_const _),
    integral_div, integral_const_mul, ← B.norm_sq_eq_integral, integral_const, smul_eq_mul] at h
  linarith

/-- coercivity on V -/
theorem Phi_coercive (g : B.Y) (a : V n) :
    K.c / K.a0 ^ 2 / 4 * ‖a‖ ^ 2 - (K.c / K.a0 ^ 2 / 2 * ‖g‖ ^ 2 + 2 * K.c * B.μ.real univ)
      ≤ B.Phi K g (B.Grad a) := by
  have h := B.Phi0_lower K (B.Grad a + g)
  have hn : ‖a‖ ^ 2 ≤ 2 * ‖B.Grad a + g‖ ^ 2 + 2 * ‖g‖ ^ 2 := by
    rw [← B.Grad_norm a]
    have := norm_sub_le (B.Grad a + g) g
    rw [add_sub_cancel_right] at this
    have h2 := pow_le_pow_left₀ (norm_nonneg _) this 2
    nlinarith [sq_nonneg (‖B.Grad a + g‖ - ‖g‖)]
  have hc : 0 < K.c / K.a0 ^ 2 / 4 := by have := K.c_pos; have := K.a0_pos; positivity
  unfold Phi
  nlinarith

/-- strict midpoint convexity of Phi on L^2(Q; R^d) -/
theorem Phi_strictMid (g : B.Y) : StrictMid (B.Phi K g) := by
  intro y z hyz
  unfold Phi Phi0
  set Y1 := y + g
  set Z1 := z + g
  have hM : (1 / 2 : ℝ) • (y + z) + g = (1 / 2 : ℝ) • (Y1 + Z1) := by
    simp only [Y1, Z1, smul_add]; module
  rw [hM]
  have hMae : ∀ᵐ x ∂B.μ, ((1 / 2 : ℝ) • (Y1 + Z1) : B.Y) x = (1 / 2 : ℝ) • (Y1 x + Z1 x) := by
    filter_upwards [Lp.coeFn_smul (1 / 2 : ℝ) (Y1 + Z1), Lp.coeFn_add Y1 Z1] with x h1 h2
    rw [h1, Pi.smul_apply, h2, Pi.add_apply]
  set h : Pt n → ℝ := fun x => (K.Pf (Y1 x) + K.Pf (Z1 x)) / 2 - K.Pf ((1 / 2 : ℝ) • (Y1 x + Z1 x))
  have hint : Integrable h B.μ := by
    refine (((B.Pf_comp_integrable K Y1).add (B.Pf_comp_integrable K Z1)).div_const 2).sub ?_
    refine (B.Pf_comp_integrable K ((1 / 2 : ℝ) • (Y1 + Z1))).congr ?_
    filter_upwards [hMae] with x hx; rw [hx]
  have hnn : 0 ≤ᵐ[B.μ] h := Eventually.of_forall fun x => by
    have := K.Pf_mid_le (Y1 x) (Z1 x); simp only [Pi.zero_apply, h]; linarith
  have hY : Y1 ≠ Z1 := fun e => hyz (add_right_cancel e)
  have hpos : 0 < ∫ x, h x ∂B.μ := by
    rcases (integral_nonneg_of_ae hnn).lt_or_eq with hlt | heq
    · exact hlt
    · exfalso
      have h0 := (integral_eq_zero_iff_of_nonneg_ae hnn hint).1 heq.symm
      apply hY
      refine Lp.ext_iff.2 ?_
      filter_upwards [h0] with x hx
      by_contra hne
      have := K.Pf_strict_mid hne
      simp only [h, Pi.zero_apply] at hx
      linarith
  have e : ∫ x, h x ∂B.μ = (∫ x, K.Pf (Y1 x) ∂B.μ + ∫ x, K.Pf (Z1 x) ∂B.μ) / 2
      - ∫ x, K.Pf (((1 / 2 : ℝ) • (Y1 + Z1) : B.Y) x) ∂B.μ := by
    have hmid : ∫ x, K.Pf (((1 / 2 : ℝ) • (Y1 + Z1) : B.Y) x) ∂B.μ
        = ∫ x, K.Pf ((1 / 2 : ℝ) • (Y1 x + Z1 x)) ∂B.μ :=
      integral_congr_ae (by filter_upwards [hMae] with x hx; rw [hx])
    rw [hmid, ← integral_add (B.Pf_comp_integrable K Y1) (B.Pf_comp_integrable K Z1), ← integral_div,
      ← integral_sub]
    · exact (((B.Pf_comp_integrable K Y1).add (B.Pf_comp_integrable K Z1)).div_const 2)
    · refine (B.Pf_comp_integrable K ((1 / 2 : ℝ) • (Y1 + Z1))).congr ?_
      filter_upwards [hMae] with x hx; rw [hx]
  linarith

/-- the Gateaux derivative of Phi along a line, at t = 0 -/
theorem Phi_line (g y v : B.Y) :
    HasDerivAt (fun t : ℝ => B.Phi K g (y + t • v)) (inner ℝ (B.Dfield K (y + g)) v) 0 := by
  set W := y + g
  set C := 2 * K.c / K.a0 ^ 2
  have hC : 0 ≤ C := by have := K.c_pos; have := K.a0_pos; positivity
  set F : ℝ → Pt n → ℝ := fun t x => K.Pf (W x + t • v x)
  set F' : ℝ → Pt n → ℝ := fun t x => inner ℝ (K.Df (W x + t • v x)) (v x)
  have hPhi : ∀ t, B.Phi K g (y + t • v) = ∫ x, F t x ∂B.μ := by
    intro t
    unfold Phi Phi0
    refine integral_congr_ae ?_
    filter_upwards [Lp.coeFn_add (y + t • v) g, Lp.coeFn_add y (t • v), Lp.coeFn_smul t v,
      Lp.coeFn_add y g] with x h1 h2 h3 h4
    simp only [F, W]
    rw [h1, Pi.add_apply, h2, Pi.add_apply, h3, Pi.smul_apply, h4, Pi.add_apply]
    congr 1; abel
  have hmeas : ∀ t, AEStronglyMeasurable (F t) B.μ := fun t =>
    K.Pf_continuous.comp_aestronglyMeasurable
      ((Lp.aestronglyMeasurable W).add ((Lp.aestronglyMeasurable v).const_smul t))
  have hFint : Integrable (F 0) B.μ := by
    simpa [F] using B.Pf_comp_integrable K W
  have hF'meas : AEStronglyMeasurable (F' 0) B.μ := by
    simp only [F', zero_smul, add_zero]
    exact (K.Df_continuous.comp_aestronglyMeasurable (Lp.aestronglyMeasurable W)).inner
      (Lp.aestronglyMeasurable v)
  set bound : Pt n → ℝ := fun x => C * (‖W x‖ ^ 2 + 3 * ‖v x‖ ^ 2)
  have hbint : Integrable bound B.μ :=
    ((B.integrable_normsq W).add ((B.integrable_normsq v).const_mul 3)).const_mul C
  have hbound : ∀ᵐ x ∂B.μ, ∀ t ∈ Metric.ball (0:ℝ) 1, ‖F' t x‖ ≤ bound x := by
    refine Eventually.of_forall fun x t ht => ?_
    rw [Metric.mem_ball, dist_zero_right, Real.norm_eq_abs] at ht
    simp only [F', bound, Real.norm_eq_abs]
    have h1 := abs_real_inner_le_norm (K.Df (W x + t • v x)) (v x)
    have h2 := K.Df_bound (W x + t • v x)
    have h3 : ‖W x + t • v x‖ ≤ ‖W x‖ + ‖v x‖ := by
      refine (norm_add_le _ _).trans ?_
      rw [norm_smul, Real.norm_eq_abs]
      nlinarith [norm_nonneg (v x), abs_nonneg t]
    have h4 : ‖K.Df (W x + t • v x)‖ ≤ C * (‖W x‖ + ‖v x‖) :=
      h2.trans (mul_le_mul_of_nonneg_left h3 hC)
    have h5 : ‖K.Df (W x + t • v x)‖ * ‖v x‖ ≤ C * (‖W x‖ + ‖v x‖) * ‖v x‖ :=
      mul_le_mul_of_nonneg_right h4 (norm_nonneg _)
    nlinarith [sq_nonneg (‖W x‖ - ‖v x‖), norm_nonneg (W x), norm_nonneg (v x)]
  have hdiff : ∀ᵐ x ∂B.μ, ∀ t ∈ Metric.ball (0:ℝ) 1, HasDerivAt (fun s => F s x) (F' t x) t :=
    Eventually.of_forall fun x t _ => K.Pf_line (W x) (v x) t
  have hmain := (hasDerivAt_integral_of_dominated_loc_of_deriv_le (Metric.ball_mem_nhds 0 one_pos)
    (Eventually.of_forall hmeas) hFint hF'meas hbound hbint hdiff).2
  have e1 : (fun t : ℝ => B.Phi K g (y + t • v)) = fun t => ∫ x, F t x ∂B.μ := funext hPhi
  rw [e1]
  refine hmain.congr_deriv ?_
  rw [L2.inner_def]
  refine integral_congr_ae ?_
  filter_upwards [B.Dfield_ae K W] with x hx
  simp only [F', zero_smul, add_zero]
  rw [hx]

/-! ## The AQUAL functional on H^1_0(Q) -/

/-- r = U* rho, so that <r, a> = <rho, U a> -/
noncomputable def rvec (ρ : B.L2Q) : V n := (ContinuousLinearMap.adjoint B.U) ρ

theorem rvec_inner (ρ : B.L2Q) (a : V n) : inner ℝ (B.rvec ρ) a = inner ℝ ρ (B.U a) :=
  ContinuousLinearMap.adjoint_inner_left _ _ _

/-- THE CONTINUUM AQUAL FUNCTIONAL on H^1_0(Q):
    S[a] = integral_Q c f(|Grad a + g| / a0) dx + <rho, U a> -/
noncomputable def Saq (g : B.Y) (ρ : B.L2Q) (a : V n) : ℝ :=
  ∫ x, K.Pf ((B.Grad a + g) x) ∂B.μ + inner ℝ ρ (B.U a)

theorem Saq_eq (g : B.Y) (ρ : B.L2Q) (a : V n) :
    B.Saq K g ρ a = Sfun B.Grad (B.Phi K g) (B.rvec ρ) a := by
  unfold Saq Sfun Phi Phi0; rw [B.rvec_inner]

/-- T7 EXISTENCE: the continuum AQUAL functional has a global minimiser in H^1_0(Q). -/
theorem aqual_exists (g : B.Y) (ρ : B.L2Q) : ∃ a : V n, ∀ b, B.Saq K g ρ a ≤ B.Saq K g ρ b := by
  have hα : 0 < K.c / K.a0 ^ 2 / 4 := by have := K.c_pos; have := K.a0_pos; positivity
  obtain ⟨a, ha⟩ := exists_min B.Grad (B.Phi K g) (B.rvec ρ) (B.Phi_subgrad K g) hα (B.Phi_coercive K g)
  exact ⟨a, fun b => by rw [B.Saq_eq, B.Saq_eq]; exact ha b⟩

/-- T8 UNIQUENESS: two minimisers are equal. -/
theorem aqual_unique (g : B.Y) (ρ : B.L2Q) {a b : V n} (ha : ∀ c, B.Saq K g ρ a ≤ B.Saq K g ρ c)
    (hb : ∀ c, B.Saq K g ρ b ≤ B.Saq K g ρ c) : a = b := by
  refine unique_min B.Grad B.Grad_injective (B.Phi K g) (B.rvec ρ) (B.Phi_strictMid K g)
    (fun c => ?_) (fun c => ?_)
  · rw [← B.Saq_eq, ← B.Saq_eq]; exact ha c
  · rw [← B.Saq_eq, ← B.Saq_eq]; exact hb c

/-- T7 + T8: EXACTLY ONE MINIMISER -/
theorem aqual_existsUnique (g : B.Y) (ρ : B.L2Q) : ∃! a : V n, ∀ b, B.Saq K g ρ a ≤ B.Saq K g ρ b := by
  obtain ⟨a, ha⟩ := B.aqual_exists K g ρ
  exact ⟨a, ha, fun b hb => B.aqual_unique K g ρ hb ha⟩

/-- T9 THE WEAK EULER-LAGRANGE EQUATION of the minimiser: for every z in H^1_0(Q),
    integral_Q <D(Grad a + g), Grad z> dx + <rho, U z> = 0,  D(w) = (2c/a0^2) mu(|w|/a0) w -/
theorem aqual_weak_EL (g : B.Y) (ρ : B.L2Q) {a : V n} (ha : ∀ b, B.Saq K g ρ a ≤ B.Saq K g ρ b) (z : V n) :
    ∫ x, inner ℝ (K.Df ((B.Grad a + g) x)) ((B.Grad z) x) ∂B.μ + inner ℝ ρ (B.U z) = 0 := by
  have ha' : ∀ b, Sfun B.Grad (B.Phi K g) (B.rvec ρ) a ≤ Sfun B.Grad (B.Phi K g) (B.rvec ρ) b :=
    fun b => by rw [← B.Saq_eq, ← B.Saq_eq]; exact ha b
  have hD := B.Phi_line K g (B.Grad a) (B.Grad z)
  have h := EL_of_min B.Grad (B.Phi K g) (B.rvec ρ) ha' z hD
  rw [B.rvec_inner, L2.inner_def] at h
  rw [← h]
  congr 1
  refine integral_congr_ae ?_
  filter_upwards [B.Dfield_ae K (B.Grad a + g)] with x hx
  rw [hx]

end Box

end SOB1
