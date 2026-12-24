import LCC1_Tools
/-! T2, T3, T5: the static action, its equations, and the law for any shape. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC1
open Par
namespace Par
variable (c : Par)

/-! ### the four variations -/
variable {rb rc phi y : Space → ℝ} {P : Space → Space}

lemma sq_int {V : Space → Space} (h : Continuous V) (h2 : HasCompactSupport V) (B : ℝ) : Integrable fun x => B * ‖V x‖ ^ 2 := by
  have c1 : Continuous fun x => B * ‖V x‖ ^ 2 := by fun_prop
  refine c1.integrable_of_hasCompactSupport (h2.mono fun x hx => ?_)
  intro z; apply hx; simp [z]

lemma four_pi : 0 < 4 * Real.pi * c.G := by have := c.hG; positivity

lemma gravity_start (hc : Class rb rc phi y P) {f : Space → ℝ} (hf : Test f) :
    HasDerivAt (fun t : ℝ => c.change rb rc phi y P (fun x => phi x + t * f x) y P id)
      (∫ x, (-(4 * Real.pi * c.G)⁻¹ * ⟪gradient phi x, gradient f x⟫ - (rb x + rc x) * f x)) 0 := by
  obtain ⟨K, hK⟩ := hc.phi
  have i1 : Integrable fun x => ⟪gradient phi x, gradient f x⟫ := int_inner (grad_meas phi) (grad_bound hK) hf.grad_int
  have i2 : Integrable fun x => (rb x + rc x) * f x := int_mul (hc.rb.add hc.rc) hf
  have i3 : Integrable fun x => (8 * Real.pi * c.G)⁻¹ * ‖gradient f x‖ ^ 2 :=
    sq_int hf.grad_cont hf.grad_supp _
  have p : 0 < (8 * Real.pi * c.G)⁻¹ := by have := c.hG; positivity
  have key : ∀ t : ℝ, c.change rb rc phi y P (fun x => phi x + t * f x) y P id =
      ∫ x, (t * (-(4 * Real.pi * c.G)⁻¹ * ⟪gradient phi x, gradient f x⟫ - (rb x + rc x) * f x) - (8 * Real.pi * c.G)⁻¹ * ‖gradient f x‖ ^ 2 * t ^ 2) := fun t => by
    refine integral_congr_ae ?_
    filter_upwards [hK.ae_differentiableAt] with x hx
    have e : ‖gradient (fun z => phi z + t * f z) x‖ ^ 2 = ‖gradient phi x‖ ^ 2 + 2 * (t * ⟪gradient phi x, gradient f x⟫) + t ^ 2 * ‖gradient f x‖ ^ 2 := by
      rw [grad_add t hx (hf.diff x), norm_add_sq_real, norm_smul, real_inner_smul_right, mul_pow, Real.norm_eq_abs, sq_abs]
    simp only [density, e, id]
    have := c.hG; have := Real.pi_pos
    generalize ⟪gradient phi x, gradient f x⟫ = I
    generalize ‖gradient phi x‖ = A
    generalize ‖gradient f x‖ = B
    field_simp; ring
  have ia : Integrable fun x => -(4 * Real.pi * c.G)⁻¹ * ⟪gradient phi x, gradient f x⟫ - (rb x + rc x) * f x := (i1.const_mul _).sub i2
  have iR : ∀ t : ℝ, Integrable fun x => (8 * Real.pi * c.G)⁻¹ * ‖gradient f x‖ ^ 2 * t ^ 2 := fun t => i3.mul_const _
  have bR : ∀ (t : ℝ) (x : Space), |(8 * Real.pi * c.G)⁻¹ * ‖gradient f x‖ ^ 2 * t ^ 2| ≤ (8 * Real.pi * c.G)⁻¹ * ‖gradient f x‖ ^ 2 * t ^ 2 := fun t x =>
    (abs_of_nonneg (mul_nonneg (mul_nonneg p.le (sq_nonneg _)) (sq_nonneg _))).le
  exact lin_start ia i3 iR bR key

lemma potential_start (hc : Class rb rc phi y P) {f : Space → ℝ} (hf : Test f) :
    HasDerivAt (fun t : ℝ => c.change rb rc phi y P phi (fun x => y x + t * f x) P id) (∫ x, (⟪P x, gradient f x⟫ - rc x * f x)) 0 := by
  obtain ⟨K, hK⟩ := hc.y
  obtain ⟨B, hB⟩ := hc.P_bound
  have i1 : Integrable fun x => ⟪P x, gradient f x⟫ := int_inner hc.P_meas hB hf.grad_int
  refine lin_start (R := fun _ _ => 0) (q := fun _ => 0) (i1.sub (int_mul hc.rc hf)) (integrable_zero _ _ _) (fun t => integrable_zero _ _ _)
    (fun t x => by simp) fun t => ?_
  refine integral_congr_ae ?_
  filter_upwards [hK.ae_differentiableAt] with x hx
  simp only [density, grad_add t hx (hf.diff x), id, inner_add_right, real_inner_smul_right]; ring

lemma flux_start (hc : Class rb rc phi y P) {Q : Space → Space} (hQ : Test Q) :
    HasDerivAt (fun t : ℝ => c.change rb rc phi y P phi y (fun x => P x + t • Q x) id) (∫ x, ⟪Q x, gradient y x - c.w (P x)⟫) 0 := by
  obtain ⟨K, hK⟩ := hc.y
  obtain ⟨B, hB⟩ := hc.P_bound
  have iQ : Integrable Q := hQ.1.continuous.integrable_of_hasCompactSupport hQ.2
  have iQ2 : Integrable fun x => c.K * ‖Q x‖ ^ 2 :=
    sq_int hQ.1.continuous hQ.2 _
  have mw : Measurable fun x => c.w (P x) := c.w_lip.continuous.measurable.comp hc.P_meas
  have bw : ∀ x, ‖gradient y x - c.w (P x)‖ ≤ K + c.slope B := fun x =>
    (norm_sub_le _ _).trans (add_le_add (grad_bound hK x) (by rw [norm_w]; exact c.slope_mono (hB x)))
  have i1 : Integrable fun x => ⟪Q x, gradient y x - c.w (P x)⟫ := by
    have : Integrable fun x => ⟪gradient y x - c.w (P x), Q x⟫ := int_inner ((grad_meas y).sub mw) bw iQ
    exact this.congr (ae_of_all _ fun x => real_inner_comm _ _)
  have mQ := hQ.1.continuous.measurable
  have mR : ∀ t : ℝ, Measurable fun x => c.W ‖P x + t • Q x‖ - c.W ‖P x‖ - t * ⟪c.w (P x), Q x⟫ := fun t =>
    ((c.W_cont.measurable.comp (hc.P_meas.add (mQ.const_smul t)).norm).sub (c.W_cont.measurable.comp hc.P_meas.norm)).sub ((mw.inner mQ).const_mul t)
  have key : ∀ t : ℝ, c.change rb rc phi y P phi y (fun x => P x + t • Q x) id =
      ∫ x, (t * ⟪Q x, gradient y x - c.w (P x)⟫ - (c.W ‖P x + t • Q x‖ - c.W ‖P x‖ - t * ⟪c.w (P x), Q x⟫)) := fun t => by
    refine integral_congr_ae (ae_of_all _ fun x => ?_)
    have e : ⟪P x + t • Q x, gradient y x⟫ = ⟪P x, gradient y x⟫ + t * ⟪Q x, gradient y x⟫ := by rw [inner_add_left, real_inner_smul_left]
    have e' : ⟪Q x, gradient y x - c.w (P x)⟫ = ⟪Q x, gradient y x⟫ - ⟪c.w (P x), Q x⟫ := by rw [inner_sub_right, real_inner_comm (Q x)]
    simp only [density, e, e', id]; ring
  have iR : ∀ t : ℝ, Integrable fun x => c.W ‖P x + t • Q x‖ - c.W ‖P x‖ - t * ⟪c.w (P x), Q x⟫ := fun t =>
    (iQ2.mul_const (t ^ 2)).mono' (mR t).aestronglyMeasurable (ae_of_all _ fun x => by rw [Real.norm_eq_abs]; exact c.W_parabola _ _ t)
  have bR : ∀ (t : ℝ) (x : Space), |c.W ‖P x + t • Q x‖ - c.W ‖P x‖ - t * ⟪c.w (P x), Q x⟫| ≤ c.K * ‖Q x‖ ^ 2 * t ^ 2 := fun t x => c.W_parabola _ _ t
  exact lin_start i1 iQ2 iR bR key

lemma place_start (hc : Class rb rc phi y P) {v : Space → Space} (hv : Test v) :
    HasDerivAt (fun t : ℝ => c.change rb rc phi y P phi y P (fun x => x + t • v x)) (-∫ x, ⟪v x, rc x • (gradient phi x + gradient y x)⟫) 0 := by
  obtain ⟨K1, h1⟩ := hc.phi
  obtain ⟨K2, h2⟩ := hc.y
  let F : ℝ → Space → ℝ := fun t x => rc x * ((phi (x + t • v x) + y (x + t • v x)) - (phi x + y x))
  let F' : Space → ℝ := fun x => ⟪v x, rc x • (gradient phi x + gradient y x)⟫
  have hrc := hc.rc.aestronglyMeasurable
  have cv := hv.1.continuous
  have cF : ∀ t, AEStronglyMeasurable (F t) volume := fun t => by
    have : Continuous fun x => (phi (x + t • v x) + y (x + t • v x)) - (phi x + y x) := by
      have := h1.continuous; have := h2.continuous; fun_prop
    exact hrc.mul this.aestronglyMeasurable
  have ib : Integrable fun x => |rc x| * ((K1 + K2 : ℝ) * ‖v x‖) := by
    have : LocallyIntegrable fun x => |rc x| := by simpa using loc_abs hc.rc 1
    exact this.integrable_smul_right_of_hasCompactSupport (g := fun x => (K1 + K2 : ℝ) * ‖v x‖) (by fun_prop)
      (hv.2.comp_left (g := fun w => (K1 + K2 : ℝ) * ‖w‖) (by simp))
  have key := hasDerivAt_integral_of_dominated_loc_of_lip (μ := volume) (F := F) (F' := F') (x₀ := (0 : ℝ)) (s := univ)
    (bound := fun x => |rc x| * ((K1 + K2 : ℝ) * ‖v x‖)) univ_mem (Eventually.of_forall cF) (by
      have : F 0 = fun _ => 0 := by funext x; simp [F]
      rw [this]; exact integrable_zero _ _ _)
    (cv.aestronglyMeasurable.inner (hrc.smul ((grad_meas phi).add (grad_meas y)).aestronglyMeasurable))
    (ae_of_all _ fun x => ?_) ib ?_
  · have e : (fun t : ℝ => c.change rb rc phi y P phi y P (fun x => x + t • v x)) = fun t => -∫ x, F t x := by
      funext t; rw [← integral_neg]
      refine integral_congr_ae (ae_of_all _ fun x => ?_)
      simp only [density, F, id]; ring
    rw [e]; exact key.2.neg
  · refine LipschitzWith.lipschitzOnWith (LipschitzWith.of_dist_le_mul fun s t => ?_)
    have b1 := h1.dist_le_mul (x + s • v x) (x + t • v x)
    have b2 := h2.dist_le_mul (x + s • v x) (x + t • v x)
    have d : dist (x + s • v x) (x + t • v x) = |s - t| * ‖v x‖ := by
      rw [dist_eq_norm, show x + s • v x - (x + t • v x) = (s - t) • v x by module, norm_smul, Real.norm_eq_abs]
    rw [d, Real.dist_eq] at b1 b2
    have n : ((Real.nnabs (|rc x| * ((K1 + K2 : ℝ) * ‖v x‖)) : NNReal) : ℝ) = |rc x| * ((K1 + K2 : ℝ) * ‖v x‖) := by
      rw [Real.coe_nnabs, abs_of_nonneg (by positivity)]
    rw [n, Real.dist_eq, Real.dist_eq]
    have : F s x - F t x = rc x * ((phi (x + s • v x) - phi (x + t • v x)) + (y (x + s • v x) - y (x + t • v x))) := by simp only [F]; ring
    rw [this, abs_mul, mul_assoc]
    refine mul_le_mul_of_nonneg_left ((abs_add_le _ _).trans ?_) (abs_nonneg _)
    calc _ ≤ K1 * (|s - t| * ‖v x‖) + K2 * (|s - t| * ‖v x‖) := add_le_add b1 b2
      _ = _ := by ring
  · filter_upwards [h1.ae_differentiableAt, h2.ae_differentiableAt] with x d1 d2
    have hl : HasDerivAt (fun t : ℝ => x + t • v x) (v x) 0 := by simpa using ((hasDerivAt_id (0 : ℝ)).smul_const (v x)).const_add x
    have x0 : x + (0 : ℝ) • v x = x := by simp
    have g1 : HasFDerivAt phi (InnerProductSpace.toDual ℝ Space (gradient phi x)) (x + (0 : ℝ) • v x) := by rw [x0]; exact d1.hasGradientAt.hasFDerivAt
    have g2 : HasFDerivAt y (InnerProductSpace.toDual ℝ Space (gradient y x)) (x + (0 : ℝ) • v x) := by rw [x0]; exact d2.hasGradientAt.hasFDerivAt
    have := (((g1.comp_hasDerivAt (0 : ℝ) hl).add (g2.comp_hasDerivAt (0 : ℝ) hl)).sub_const (phi x + y x)).const_mul (rc x)
    refine (this.congr_deriv ?_)
    simp only [F', InnerProductSpace.toDual_apply_apply, real_inner_smul_right, inner_add_right, real_inner_comm (v x)]

theorem t2 : T2 := by
  intro c rb rc phi y P hc
  have p := c.four_pi
  have grav : ∀ f, Test f → ∫ x, (-(4 * Real.pi * c.G)⁻¹ * ⟪gradient phi x, gradient f x⟫ - (rb x + rc x) * f x) =
      -(4 * Real.pi * c.G)⁻¹ * (∫ x, ⟪gradient phi x, gradient f x⟫) - ∫ x, (rb x + rc x) * f x := fun f hf => by
    obtain ⟨K1, h1⟩ := hc.phi
    have i1 : Integrable fun x => ⟪gradient phi x, gradient f x⟫ := int_inner (grad_meas phi) (grad_bound h1) hf.grad_int
    have i2 : Integrable fun x => (rb x + rc x) * f x := int_mul (hc.rb.add hc.rc) hf
    rw [integral_sub (i1.const_mul _) i2, integral_const_mul]
  have pot : ∀ f, Test f → ∫ x, (⟪P x, gradient f x⟫ - rc x * f x) = (∫ x, ⟪P x, gradient f x⟫) - ∫ x, rc x * f x := fun f hf => by
    obtain ⟨B, hB⟩ := hc.P_bound
    exact integral_sub (int_inner hc.P_meas hB hf.grad_int) (int_mul hc.rc hf)
  constructor
  · intro s
    obtain ⟨K1, h1⟩ := hc.phi
    obtain ⟨K2, h2⟩ := hc.y
    obtain ⟨B, hB⟩ := hc.P_bound
    refine ⟨fun f hf => ?_, fun f hf => ?_, ?_, ?_⟩
    · have := (c.gravity_start hc hf).unique (s.vary_gravity f hf)
      rw [grav f hf] at this
      have e : (4 * Real.pi * c.G)⁻¹ * (∫ x, ⟪gradient phi x, gradient f x⟫) = -∫ x, (rb x + rc x) * f x := by linarith
      rw [inv_mul_eq_iff_eq_mul₀ p.ne'] at e; linarith
    · have := (c.potential_start hc hf).unique (s.vary_potential f hf)
      rw [pot f hf] at this; linarith
    · have mw : Measurable fun x => c.w (P x) := c.w_lip.continuous.measurable.comp hc.P_meas
      have := vec_zero (V := fun x => gradient y x - c.w (P x)) (loc_of_bound ((grad_meas y).sub mw) (B := K2 + c.slope B) fun x =>
        (norm_sub_le _ _).trans (add_le_add (grad_bound h2 x) (by rw [norm_w]; exact c.slope_mono (hB x))))
        fun Q hQ => (c.flux_start hc hQ).unique (s.vary_flux Q hQ)
      filter_upwards [this] with x hx; exact sub_eq_zero.1 hx
    · have hl : LocallyIntegrable fun x => rc x • (gradient phi x + gradient y x) := by
        have : LocallyIntegrable fun x => |rc x| * (K1 + K2 : ℝ) := loc_abs hc.rc _
        refine this.mono (hc.rc.aestronglyMeasurable.smul ((grad_meas phi).add (grad_meas y)).aestronglyMeasurable) (ae_of_all _ fun x => ?_)
        rw [norm_smul, Real.norm_eq_abs, Real.norm_eq_abs, abs_mul, abs_abs]
        refine mul_le_mul_of_nonneg_left ?_ (abs_nonneg _)
        exact ((norm_add_le _ _).trans (add_le_add (grad_bound h1 x) (grad_bound h2 x))).trans (le_abs_self _)
      have := vec_zero hl fun v hv => by linarith [(c.place_start hc hv).unique (s.vary_place v hv)]
      filter_upwards [this] with x hx h0; exact (smul_eq_zero.1 hx).resolve_left h0
  · intro h
    refine ⟨fun f hf => ?_, fun f hf => ?_, fun Q hQ => ?_, fun v hv => ?_⟩
    · convert c.gravity_start hc hf using 1
      rw [grav f hf, h.gravity f hf, ← mul_assoc, neg_mul_neg, inv_mul_cancel₀ p.ne', one_mul, sub_self]
    · convert c.potential_start hc hf using 1
      rw [pot f hf, h.source f hf, sub_self]
    · convert c.flux_start hc hQ using 1
      rw [eq_comm]; refine integral_eq_zero_of_ae ?_
      filter_upwards [h.slope_eq] with x hx; simp [hx]
    · convert c.place_start hc hv using 1
      rw [eq_comm, neg_eq_zero]; refine integral_eq_zero_of_ae ?_
      filter_upwards [h.rest] with x hx
      by_cases z : rc x = 0
      · simp [z]
      · simp [hx z]

/-! ### where calm charge rests -/

lemma edge_pos (h1 : c.D0 < 1) : 0 < c.edge := div_pos (mul_pos c.ha c.h0) (by linarith)

lemma share_ge (h1 : c.D0 < 1) {g : ℝ} (hg : c.edge ≤ g) : c.D0 ≤ g / (c.a0 + g) := by
  have ha := c.ha
  have g0 : 0 < g := (c.edge_pos h1).trans_le hg
  rw [edge, div_le_iff₀ (by linarith)] at hg
  rw [le_div_iff₀ (by linarith)]; linarith

lemma flux_law (h1 : c.D0 < 1) {g : ℝ} (hg : c.edge ≤ g) : c.a0 * flux c.D0 c.eps (g / c.a0) = c.a0 * g / (c.a0 + g) + c.eps * g := by
  have ha := c.ha
  have g0 : 0 < g := (c.edge_pos h1).trans_le hg
  have e : g / c.a0 / (1 + g / c.a0) = g / (c.a0 + g) := by field_simp
  rw [flux, e, max_eq_right (c.share_ge h1 hg)]; field_simp

/-- the balance at one place: the push holds the pull g, so the flux is known -/
lemma at_rest (h1 : c.D0 < 1) {g P : Space} (hg : c.edge ≤ ‖g‖) (h : c.w P = -g) :
    4 * Real.pi * c.G * ‖P‖ = c.a0 * ‖g‖ / (c.a0 + ‖g‖) + c.eps * ‖g‖ ∧ P = -((‖P‖ / ‖g‖) • g) := by
  have ha := c.ha
  have g0 : 0 < ‖g‖ := (c.edge_pos h1).trans_le hg
  have ne : c.w P ≠ 0 := by rw [h]; exact neg_ne_zero.2 (norm_pos_iff.1 g0)
  obtain ⟨a, b⟩ := c.flux_of_push ne
  rw [h, norm_neg] at a b
  refine ⟨?_, by rw [← smul_neg]; exact b⟩
  rw [← c.flux_law h1 hg, ← a, k]; field_simp

lemma mu_rest (h1 : c.D0 < 1) {g P : Space} (hg : c.edge ≤ ‖g‖) (h : c.w P = -g) :
    c.mu (‖g‖ / c.a0) • g = g + (4 * Real.pi * c.G) • P := by
  have ha := c.ha
  have g0 : 0 < ‖g‖ := (c.edge_pos h1).trans_le hg
  obtain ⟨a, b⟩ := c.at_rest h1 hg h
  have e : (4 * Real.pi * c.G) • P = -((c.a0 / (c.a0 + ‖g‖) + c.eps) • g) := by
    conv_lhs => rw [b]
    rw [smul_neg, smul_smul, ← mul_div_assoc, a]; congr 2; field_simp
  rw [e, mu]
  have : ‖g‖ / c.a0 / (1 + ‖g‖ / c.a0) - c.eps = 1 - (c.a0 / (c.a0 + ‖g‖) + c.eps) := by field_simp; ring
  rw [this]; module

theorem t3 : T3 := by
  intro c rb rc phi y P h1 hc hs U _ hU f hf hfU
  have hF := (t2 c rb rc phi y P hc).1 hs
  obtain ⟨K1, k1⟩ := hc.phi
  obtain ⟨B, hB⟩ := hc.P_bound
  have i1 := int_inner (grad_meas phi) (grad_bound k1) hf.grad_int
  have i2 := int_inner hc.P_meas hB hf.grad_int
  have e : ∫ x, ⟪c.mu (‖gradient phi x‖ / c.a0) • gradient phi x, gradient f x⟫ =
      ∫ x, (⟪gradient phi x, gradient f x⟫ + (4 * Real.pi * c.G) * ⟪P x, gradient f x⟫) := by
    refine integral_congr_ae ?_
    filter_upwards [hU, hF.slope_eq, hF.rest] with x a1 a2 a3
    by_cases hx : x ∈ U
    · obtain ⟨b1, b2⟩ := a1 hx
      have : c.w (P x) = -gradient phi x := by rw [← a2]; exact (neg_eq_of_add_eq_zero_right (a3 b1)).symm
      simp only [c.mu_rest h1 b2 this, inner_add_left, real_inner_smul_left]
    · have : gradient f x = 0 := image_eq_zero_of_notMem_tsupport fun z => hx (hfU (grad_support f z))
      simp [this]
  have j1 := int_mul hc.rb hf
  have j2 := int_mul hc.rc hf
  rw [e, integral_add i1 (i2.const_mul _), integral_const_mul, hF.gravity f hf, hF.source f hf]
  have : ∫ x, (rb x + rc x) * f x = (∫ x, rb x * f x) + ∫ x, rc x * f x := by
    rw [← integral_add j1 j2]; exact integral_congr_ae (ae_of_all _ fun x => by ring)
  rw [this]; ring

theorem t5 : T5 := by
  refine ⟨fun c h1 g hg => ?_, by norm_num⟩
  have ha := c.ha; have h0 := c.h0; have he := c.he
  have g0 : 0 < g := (c.edge_pos h1).trans_le hg
  have := c.share_ge h1 hg
  calc c.eps * g = c.eps / c.D0 * (c.D0 * g) := by field_simp
    _ ≤ c.eps / c.D0 * (g / (c.a0 + g) * g) := by gcongr
    _ = _ := by ring

end Par
end LCC1
