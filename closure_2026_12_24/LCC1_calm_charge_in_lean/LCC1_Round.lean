import LCC1_Tools
/-! Round bodies: Gauss's theorem for bounded radial fields in the weak sense, and the field of the unit vector. Used for T4 and T6. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC1.Round
open Par

lemma dim : Module.finrank ℝ Space = 3 := by simp
lemma ball1 : (volume : Measure Space).real (Metric.ball 0 1) = 4 * Real.pi / 3 := by
  rw [Measure.real, EuclideanSpace.volume_ball_fin_three]
  simp [ENNReal.toReal_ofReal (by positivity : (0:ℝ) ≤ Real.pi * 4 / 3)]; ring

lemma off_zero : ∀ᵐ x : Space, x ≠ 0 := by
  rw [ae_iff]; simp

/-- a null set of radii is a null set of places -/
lemma null_radii {p : ℝ → Prop} (h : ∀ᵐ s : ℝ, s ∈ Ioi (0 : ℝ) → p s) : ∀ᵐ x : Space, p ‖x‖ := by
  classical
  let f : ℝ → ℝ := fun s => if p s then 0 else 1
  have z : (fun y : ℝ => y ^ (Module.finrank ℝ Space - 1) • f y) =ᵐ[volume.restrict (Ioi 0)] fun _ => 0 := by
    rw [EventuallyEq, ae_restrict_iff' measurableSet_Ioi]
    filter_upwards [h] with s hs hs0; simp [f, hs hs0]
  have i : Integrable (fun x : Space => f ‖x‖) := (integrable_fun_norm_addHaar volume).2 ((integrable_zero _ _ _).congr z.symm)
  have e : ∫ x : Space, f ‖x‖ = 0 := by rw [integral_fun_norm_addHaar, integral_congr_ae z]; simp
  have := (integral_eq_zero_iff_of_nonneg (fun x : Space => by simp only [f, Pi.zero_apply]; split_ifs <;> simp) i).1 e
  filter_upwards [this] with x hx
  by_contra bad; simp [f, bad] at hx

lemma grad_norm_at {x : Space} (hx : x ≠ 0) : HasGradientAt (fun z : Space => ‖z‖) (‖x‖⁻¹ • x) x := by
  have n : ‖x‖ ≠ 0 := norm_ne_zero_iff.2 hx
  have h := (hasStrictFDerivAt_norm_sq x).hasFDerivAt.sqrt (pow_ne_zero 2 n)
  simp only [Real.sqrt_sq (norm_nonneg _)] at h
  rw [hasGradientAt_iff_hasFDerivAt]; refine h.congr_fderiv ?_
  ext z; simp only [smul_apply, innerSL_apply_apply, InnerProductSpace.toDual_apply_apply, real_inner_smul_left, smul_eq_mul, nsmul_eq_mul]
  field_simp; norm_num

lemma grad_rad {h : ℝ → ℝ} {a : ℝ} {x : Space} (hx : x ≠ 0) (d : HasDerivAt h a ‖x‖) : HasGradientAt (fun z : Space => h ‖z‖) ((a / ‖x‖) • x) x := by
  have := d.comp_hasFDerivAt x (grad_norm_at hx).hasFDerivAt
  rw [hasGradientAt_iff_hasFDerivAt]; refine this.congr_fderiv ?_
  ext z; simp only [smul_apply, InnerProductSpace.toDual_apply_apply, real_inner_smul_left, smul_eq_mul]; ring

section shell
variable {psi : ℝ → ℝ} (h1 : ContDiff ℝ ∞ psi) (h2 : HasCompactSupport psi) (h3 : tsupport psi ⊆ Ioi 0)

/-- what is left of psi beyond r, with a minus sign -/
noncomputable def rest (psi : ℝ → ℝ) (r : ℝ) : ℝ := -∫ s in Ioi r, psi s
include h1 h2

lemma rest_eq : rest psi = fun r => (∫ s in (0 : ℝ)..r, psi s) - ∫ s in Ioi 0, psi s := by
  funext r
  have i : Integrable psi := h1.continuous.integrable_of_hasCompactSupport h2
  rw [rest, ← intervalIntegral.integral_interval_add_Ioi (a := 0) (b := r) i.integrableOn i.integrableOn]; ring

lemma rest_deriv (r : ℝ) : HasDerivAt (rest psi) (psi r) r := by
  rw [rest_eq h1 h2]; exact (h1.continuous.integral_hasStrictDerivAt 0 r).hasDerivAt.sub_const _

lemma rest_smooth : ContDiff ℝ ∞ (rest psi) := by
  rw [contDiff_infty_iff_deriv]
  exact ⟨fun r => (rest_deriv h1 h2 r).differentiableAt, by rw [funext fun r => (rest_deriv h1 h2 r).deriv]; exact h1⟩

include h3
lemma shell_test : Test fun x : Space => rest psi ‖x‖ := by
  constructor
  · rw [contDiff_iff_contDiffAt]; intro x
    by_cases hx : x = 0
    · subst hx
      have o : (tsupport psi)ᶜ ∈ 𝓝 (0 : ℝ) := (isClosed_tsupport psi).isOpen_compl.mem_nhds fun z => lt_irrefl (0 : ℝ) (h3 z)
      obtain ⟨e, e0, he⟩ := Metric.mem_nhds_iff.1 o
      have z : ∀ s, s < e → psi s = 0 := fun s hs => by
        rcases lt_or_ge 0 s with p | p
        · exact image_eq_zero_of_notMem_tsupport (he (by simp [abs_of_pos p, hs]))
        · exact image_eq_zero_of_notMem_tsupport fun q => absurd (h3 q) (not_lt.2 p)
      have c : (fun x : Space => rest psi ‖x‖) =ᶠ[𝓝 0] fun _ => rest psi 0 := by
        filter_upwards [Metric.ball_mem_nhds (0 : Space) e0] with x hx
        rw [rest_eq h1 h2]; simp only [intervalIntegral.integral_same]
        rw [intervalIntegral.integral_zero_ae]
        refine ae_of_all _ fun s hs => z s ?_
        rw [uIoc_of_le (norm_nonneg _)] at hs
        exact hs.2.trans_lt (by simpa using hx)
      exact contDiffAt_const.congr_of_eventuallyEq c
    · exact (rest_smooth h1 h2).contDiffAt.comp x (contDiffAt_norm ℝ hx)
  · obtain ⟨R, hR⟩ := h2.isCompact.isBounded.subset_closedBall 0
    refine HasCompactSupport.intro (isCompact_closedBall (0 : Space) R) fun x hx => ?_
    simp only [Metric.mem_closedBall, dist_zero_right, not_le] at hx
    rw [rest, neg_eq_zero]
    refine setIntegral_eq_zero_of_forall_eq_zero fun s hs => image_eq_zero_of_notMem_tsupport fun q => ?_
    have := hR q; rw [Metric.mem_closedBall, dist_zero_right, Real.norm_eq_abs] at this
    have := le_abs_self s; have := mem_Ioi.1 hs; linarith
end shell

lemma ball_int {r : Space → ℝ} (hr : LocallyIntegrable r) (s : ℝ) : IntegrableOn r (Metric.ball 0 s) :=
  (hr.integrableOn_isCompact (isCompact_closedBall 0 s)).mono_set Metric.ball_subset_closedBall

lemma mass_loc {r : Space → ℝ} (hr : LocallyIntegrable r) : LocallyIntegrable fun s : ℝ => ∫ z in Metric.ball (0 : Space) s, r z := by
  have up : ∀ q : Space → ℝ, LocallyIntegrable q → (∀ x, 0 ≤ q x) → LocallyIntegrable fun s : ℝ => ∫ z in Metric.ball (0 : Space) s, q z := fun q hq q0 => by
    refine Monotone.locallyIntegrable fun s t hst => ?_
    exact setIntegral_mono_set (ball_int hq t) (ae_of_all _ q0) (Metric.ball_subset_ball hst).eventuallyLE
  have a : LocallyIntegrable fun x => |r x| := by simpa using loc_abs hr 1
  have b : LocallyIntegrable fun x => |r x| - r x := a.sub hr
  have := (up _ a fun x => abs_nonneg _).sub (up _ b fun x => sub_nonneg.2 (le_abs_self _))
  refine this.congr (ae_of_all _ fun s => ?_)
  simp only [Pi.sub_apply]
  rw [← integral_sub (ball_int a s) (ball_int b s)]; simp

/-- Gauss for a radial field whose size is bounded -/
lemma gauss_b {V : Space → Space} {v : ℝ → ℝ} {r : Space → ℝ} {B : ℝ} (hv : Measurable v) (hB : ∀ s, |v s| ≤ B)
    (hV : ∀ᵐ x, V x = (v ‖x‖ / ‖x‖) • x) (hr : LocallyIntegrable r) (h : ∀ f, Test f → ∫ x, ⟪V x, gradient f x⟫ = ∫ x, r x * f x) :
    ∀ᵐ x : Space, 4 * Real.pi * ‖x‖ ^ 2 * v ‖x‖ + ∫ z in Metric.ball (0 : Space) ‖x‖, r z = 0 := by
  have lv : LocallyIntegrable fun s : ℝ => 4 * Real.pi * s ^ 2 * v s := by
    have c : LocallyIntegrable fun s : ℝ => 4 * Real.pi * s ^ 2 * B := (by fun_prop : Continuous fun s : ℝ => 4 * Real.pi * s ^ 2 * B).locallyIntegrable
    refine c.mono (by fun_prop) (ae_of_all _ fun s => ?_)
    have p := Real.pi_pos
    have q : 0 ≤ 4 * Real.pi * s ^ 2 := by positivity
    rw [Real.norm_eq_abs, Real.norm_eq_abs, abs_mul _ (v s), abs_mul _ B, abs_of_nonneg q]
    exact mul_le_mul_of_nonneg_left ((hB s).trans (le_abs_self B)) q
  have lm := mass_loc hr
  refine null_radii (p := fun s => 4 * Real.pi * s ^ 2 * v s + ∫ z in Metric.ball (0 : Space) s, r z = 0) ?_
  refine isOpen_Ioi.ae_eq_zero_of_integral_contDiff_smul_eq_zero ((lv.add lm).locallyIntegrableOn _) fun psi h1 h2 h3 => ?_
  have t := h _ (shell_test h1 h2 h3)
  have off : ∀ s, s ∉ Ioi (0 : ℝ) → psi s = 0 := fun s hs => image_eq_zero_of_notMem_tsupport fun q => hs (h3 q)
  -- the left side in shells
  have l : ∫ x, ⟪V x, gradient (fun x : Space => rest psi ‖x‖) x⟫ = ∫ s, psi s * (4 * Real.pi * s ^ 2 * v s) := by
    have e : ∫ x, ⟪V x, gradient (fun x : Space => rest psi ‖x‖) x⟫ = ∫ x : Space, (fun s => v s * psi s) ‖x‖ := by
      refine integral_congr_ae ?_
      filter_upwards [hV, off_zero] with x a b
      have n : ‖x‖ ≠ 0 := norm_ne_zero_iff.2 b
      rw [a, (grad_rad b (rest_deriv h1 h2 ‖x‖)).gradient, real_inner_smul_left, real_inner_smul_right, real_inner_self_eq_norm_sq]; field_simp
    have z : ∫ s in Ioi 0, psi s * (4 * Real.pi * s ^ 2 * v s) = ∫ s, psi s * (4 * Real.pi * s ^ 2 * v s) :=
      setIntegral_eq_integral_of_forall_compl_eq_zero fun s hs => by rw [off s hs, zero_mul]
    rw [e, integral_fun_norm_addHaar volume (fun s => v s * psi s), dim, ball1, ← z,
      nsmul_eq_mul, smul_eq_mul, ← integral_const_mul, ← integral_const_mul]
    refine integral_congr_ae (ae_of_all _ fun s => ?_); simp only [smul_eq_mul]; push_cast; ring
  -- the right side: every shell counts what lies inside
  have rr : ∫ x, r x * rest psi ‖x‖ = -∫ s, psi s * ∫ z in Metric.ball (0 : Space) s, r z := by
    let T : Space → ℝ → ℝ := fun x s => {q : Space × ℝ | ‖q.1‖ < q.2}.indicator (fun q => r q.1 * psi q.2) (x, s)
    obtain ⟨R, hR⟩ := h2.isCompact.isBounded.subset_closedBall 0
    have far : ∀ s, R < s → psi s = 0 := fun s hs => image_eq_zero_of_notMem_tsupport fun q => by
      have := hR q; rw [Metric.mem_closedBall, dist_zero_right, Real.norm_eq_abs] at this
      have := le_abs_self s; linarith
    have mS : MeasurableSet {q : Space × ℝ | ‖q.1‖ < q.2} := measurableSet_lt (by fun_prop) (by fun_prop)
    have ip : Integrable psi := h1.continuous.integrable_of_hasCompactSupport h2
    have iT : Integrable (Function.uncurry T) (volume.prod volume) := by
      have i0 : Integrable ((Metric.ball (0 : Space) R).indicator r) := (integrable_indicator_iff measurableSet_ball).2 (ball_int hr R)
      refine (i0.mul_prod ip).mono (((hr.aestronglyMeasurable.comp_fst).mul (ip.aestronglyMeasurable.comp_snd)).indicator mS) (ae_of_all _ fun q => ?_)
      simp only [Function.uncurry, T, indicator, mem_ofPred_eq]
      split_ifs with a b
      · exact le_rfl
      · have : psi q.2 = 0 := far _ (lt_of_le_of_lt (by simpa using b) a)
        simp [this]
      · rw [norm_zero]; exact norm_nonneg _
      · simp
    have sw := integral_integral_swap iT
    have a1 : ∀ x, ∫ s, T x s = -(r x * rest psi ‖x‖) := fun x => by
      have : T x = (Ioi ‖x‖).indicator fun s => r x * psi s := by funext s; simp [T, indicator]
      rw [this, integral_indicator measurableSet_Ioi, integral_const_mul, rest]; ring
    have a2 : ∀ s, ∫ x, T x s = psi s * ∫ z in Metric.ball (0 : Space) s, r z := fun s => by
      have : (fun x => T x s) = (Metric.ball (0 : Space) s).indicator fun x => psi s * r x := by funext x; simp [T, indicator, mul_comm]
      rw [this, integral_indicator measurableSet_ball, integral_const_mul]
    simp only [a1, a2] at sw
    rw [integral_neg] at sw; linarith
  rw [l, rr] at t
  have i1 : Integrable fun s => psi s * (4 * Real.pi * s ^ 2 * v s) := lv.integrable_smul_left_of_hasCompactSupport h1.continuous h2
  have i2 : Integrable fun s => psi s * ∫ z in Metric.ball (0 : Space) s, r z := lm.integrable_smul_left_of_hasCompactSupport h1.continuous h2
  calc _ = ∫ s, (psi s * (4 * Real.pi * s ^ 2 * v s) + psi s * ∫ z in Metric.ball (0 : Space) s, r z) :=
        integral_congr_ae (ae_of_all _ fun s => by simp only [smul_eq_mul, mul_add])
    _ = _ := integral_add i1 i2
    _ = 0 := by rw [t]; ring

/-- Gauss for a bounded radial field -/
theorem gauss {V : Space → Space} {v : ℝ → ℝ} {r : Space → ℝ} {B : ℝ} (hv : Measurable v) (hB : ∀ x, ‖V x‖ ≤ B)
    (hV : ∀ᵐ x, V x = (v ‖x‖ / ‖x‖) • x) (hr : LocallyIntegrable r) (h : ∀ f, Test f → ∫ x, ⟪V x, gradient f x⟫ = ∫ x, r x * f x) :
    ∀ᵐ x : Space, 4 * Real.pi * ‖x‖ ^ 2 * v ‖x‖ + ∫ z in Metric.ball (0 : Space) ‖x‖, r z = 0 := by
  classical
  let v' : ℝ → ℝ := fun s => if |v s| ≤ B then v s else 0
  have B0 : 0 ≤ B := (norm_nonneg _).trans (hB 0)
  have same : ∀ᵐ x : Space, v' ‖x‖ = v ‖x‖ := by
    filter_upwards [hV, off_zero] with x a b
    have n : ‖x‖ ≠ 0 := norm_ne_zero_iff.2 b
    have : |v ‖x‖| ≤ B := by
      have := hB x; rwa [a, norm_smul, norm_div, norm_norm, div_mul_cancel₀ _ n] at this
    simp [v', this]
  have mv : Measurable v' := Measurable.ite (measurableSet_le (by fun_prop) measurable_const) hv measurable_const
  have := gauss_b (V := V) (v := v') (B := B) mv (fun s => by simp only [v']; split_ifs with q; exacts [q, by simpa using B0]) (by
    filter_upwards [hV, same] with x a b; rw [b, a]) hr h
  filter_upwards [this, same] with x a b; rwa [b] at a

/-! ### the unit vector field -/

lemma inv_loc : LocallyIntegrable fun x : Space => ‖x‖⁻¹ := by
  refine locallyIntegrable_of_norm_le_rpow (C := 1) (α := 1) (by simp) (by simp) (ae_of_all _ fun x => ?_) (by fun_prop)
  rw [Real.rpow_neg_one, one_mul, norm_inv, norm_norm]

/-- the unit vector field has the divergence 2/|x| in the weak sense, the centre included -/
lemma unit_field {f : Space → ℝ} (hf : Test f) : ∫ x, ⟪‖x‖⁻¹ • x, gradient f x⟫ = -∫ x, 2 * ‖x‖⁻¹ * f x := by
  obtain ⟨R, hR⟩ := hf.2.isCompact.isBounded.subset_closedBall 0
  obtain ⟨C, hC⟩ : ∃ C, ∀ x, ‖gradient f x‖ ≤ C := by
    obtain ⟨C, h⟩ := hf.grad_supp.exists_bound_of_continuous hf.grad_cont; exact ⟨C, h⟩
  have C0 : 0 ≤ C := (norm_nonneg _).trans (hC 0)
  let F : ℝ → Space → ℝ := fun t x => ‖x‖⁻¹ * f (t • x)
  let bd : Space → ℝ := (Metric.closedBall (0 : Space) (2 * |R|)).indicator fun _ => C
  have m0 : Measurable fun x : Space => ‖x‖⁻¹ := by fun_prop
  have cf := hf.1.continuous
  have key := hasDerivAt_integral_of_dominated_loc_of_lip (μ := (volume : Measure Space)) (F := F) (F' := fun x => ⟪‖x‖⁻¹ • x, gradient f x⟫) (x₀ := (1 : ℝ))
    (s := Ioo (1 / 2) 2) (bound := bd) (Ioo_mem_nhds (by norm_num) (by norm_num))
    (Eventually.of_forall fun t => (m0.mul (by fun_prop : Continuous fun x : Space => f (t • x)).measurable).aestronglyMeasurable)
    (by simpa [F] using int_mul inv_loc hf)
    (((m0.smul measurable_id).inner hf.grad_cont.measurable).aestronglyMeasurable) (ae_of_all _ fun x => ?_)
    ((integrable_indicator_iff measurableSet_closedBall).2 (integrableOn_const (by exact (isCompact_closedBall _ _).measure_lt_top.ne))) ?_
  · -- scaling gives the same derivative
    have sc : ∀ t : ℝ, 0 < t → ∫ x, F t x = (t ^ 2)⁻¹ * ∫ x, ‖x‖⁻¹ * f x := fun t ht => by
      have e := Measure.integral_comp_smul (volume : Measure Space) (fun x => ‖x‖⁻¹ * f x) t
      rw [dim, smul_eq_mul, abs_of_pos (by positivity)] at e
      have e2 : ∫ x : Space, ‖t • x‖⁻¹ * f (t • x) = t⁻¹ * ∫ x, F t x := by
        rw [← integral_const_mul]; refine integral_congr_ae (ae_of_all _ fun x => ?_)
        simp only [F, norm_smul, Real.norm_of_nonneg ht.le, mul_inv]; ring
      rw [e2] at e; field_simp at e ⊢; linarith
    have d2 : HasDerivAt (fun t => ∫ x, F t x) (-2 * ∫ x, ‖x‖⁻¹ * f x) 1 := by
      have : HasDerivAt (fun t : ℝ => (t ^ 2)⁻¹ * ∫ x, ‖x‖⁻¹ * f x) (-2 * ∫ x, ‖x‖⁻¹ * f x) 1 := by
        have := ((hasDerivAt_pow 2 (1 : ℝ)).inv (by norm_num)).mul_const (∫ x, ‖x‖⁻¹ * f x)
        simpa using this
      refine this.congr_of_eventuallyEq ?_
      filter_upwards [Ioi_mem_nhds (zero_lt_one : (0 : ℝ) < 1)] with t ht; exact sc t ht
    rw [key.2.unique d2, neg_mul, ← integral_const_mul]
    congr 1; exact integral_congr_ae (ae_of_all _ fun x => by simp only; ring)
  · -- bounded change
    refine LipschitzOnWith.of_dist_le_mul fun s hs t ht => ?_
    simp only [F, Real.coe_nnabs, Real.dist_eq, bd, indicator]
    split_ifs with hx
    · rw [← mul_sub, abs_mul, abs_of_nonneg (inv_nonneg.2 (norm_nonneg x)), abs_of_nonneg C0]
      have lf : LipschitzWith (Real.toNNReal C) f := lipschitzWith_of_nnnorm_fderiv_le hf.diff fun z => by
        rw [← NNReal.coe_le_coe, coe_nnnorm, ← grad_norm, Real.coe_toNNReal _ C0]; exact hC z
      have b := lf.dist_le_mul (s • x) (t • x)
      rw [Real.dist_eq, Real.coe_toNNReal _ C0, dist_eq_norm, ← sub_smul, norm_smul, Real.norm_eq_abs] at b
      by_cases z : ‖x‖ = 0
      · rw [z]; simp; positivity
      · calc ‖x‖⁻¹ * |f (s • x) - f (t • x)| ≤ ‖x‖⁻¹ * (C * (|s - t| * ‖x‖)) := mul_le_mul_of_nonneg_left b (by positivity)
          _ = C * |s - t| := by field_simp
    · have out : ∀ t ∈ Ioo (1 / 2 : ℝ) 2, f (t • x) = 0 := fun t ht => image_eq_zero_of_notMem_tsupport fun q => hx (by
        have := hR q
        rw [Metric.mem_closedBall, dist_zero_right, norm_smul, Real.norm_of_nonneg (by linarith [ht.1])] at this
        rw [Metric.mem_closedBall, dist_zero_right]
        have := le_abs_self R; nlinarith [ht.1, norm_nonneg x])
      simp [out s hs, out t ht]
  · refine ae_of_all _ fun x => ?_
    have hl : HasDerivAt (fun t : ℝ => t • x) x 1 := by simpa using (hasDerivAt_id (1 : ℝ)).smul_const x
    have g : HasFDerivAt f (InnerProductSpace.toDual ℝ Space (gradient f x)) ((1 : ℝ) • x) := by rw [one_smul]; exact (hf.diff x).hasGradientAt.hasFDerivAt
    have := (g.comp_hasDerivAt (1 : ℝ) hl).const_mul ‖x‖⁻¹
    refine this.congr_deriv ?_
    rw [InnerProductSpace.toDual_apply_apply, real_inner_smul_left, real_inner_comm]
end LCC1.Round
