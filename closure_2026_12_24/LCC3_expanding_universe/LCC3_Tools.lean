import LCC3_Statement
import LCC2_Curvature
/-! Tools: derivative of an integral over a bounded piece, what is zero outside a compact set, no net slope, the fundamental lemma for functions of time. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC3
open LCC1 LCC2

section general
variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] [MeasurableSpace E] [BorelSpace E] {μ : Measure E}

omit [NormedSpace ℝ E] in
/-- the derivative of an integral over a bounded piece K, where the integrand is a smooth function G of the parameter and of finitely many continuous fields q -/
lemma under [IsFiniteMeasureOnCompacts μ] {Q : Type*} [NormedAddCommGroup Q] [NormedSpace ℝ Q] {G : ℝ × Q → ℝ} {q : E → Q} {K : Set E} (hK : IsCompact K) (hq : ContinuousOn q K)
    (hG : ∀ e ∈ K, ContDiffAt ℝ 1 G (0, q e)) {f : ℝ → E → ℝ} (h1 : ∀ s, ∀ e ∈ K, f s e = G (s, q e) - G (0, q e)) (h0 : ∀ s, ∀ e ∉ K, f s e = 0)
    {c : E → ℝ} (hc : ∀ e ∈ K, HasDerivAt (fun s : ℝ => G (s, q e)) (c e) 0) :
    HasDerivAt (fun s => ∫ e, f s e ∂μ) (∫ e in K, c e ∂μ) 0 := by
  have cq : ∀ s : ℝ, ContinuousOn (fun e => (s, q e)) K := fun s => continuousOn_const.prodMk hq
  have cf : ∀ e ∈ K, ContinuousAt (fderiv ℝ G) (0, q e) := fun e he => ((hG e he).fderiv_right (m := 0) (by simp)).continuousAt
  have cd : ContinuousOn (fun e => fderiv ℝ G (0, q e)) K := fun e he => (cf e he).comp_continuousWithinAt (f := fun e => ((0 : ℝ), q e)) (cq 0 e he)
  obtain ⟨C, hC⟩ := hK.exists_bound_of_continuousOn cd
  have ev : ∀ᶠ s in 𝓝 (0 : ℝ), ∀ x ∈ q '' K, ContDiffAt ℝ 1 G (s, x) ∧ ‖fderiv ℝ G (s, x)‖ < C + 1 := by
    refine (hK.image_of_continuousOn hq).eventually_forall_of_forall_eventually (P := fun s x => ContDiffAt ℝ 1 G (s, x) ∧ ‖fderiv ℝ G (s, x)‖ < C + 1) ?_
    rintro _ ⟨e, he, rfl⟩
    exact ((hG e he).eventually (by simp)).and ((cf e he).norm.eventually_lt continuousAt_const (lt_of_le_of_lt (hC e he) (lt_add_one C)))
  obtain ⟨r, r0, hr⟩ := Metric.eventually_nhds_iff_ball.1 ev
  have hr' : ∀ s ∈ Metric.ball (0 : ℝ) r, ∀ e ∈ K, ContDiffAt ℝ 1 G (s, q e) ∧ ‖fderiv ℝ G (s, q e)‖ < C + 1 := fun s hs e he => hr s hs _ ⟨e, he, rfl⟩
  have mK := hK.measurableSet
  have cG : ∀ s ∈ Metric.ball (0 : ℝ) r, ContinuousOn (fun e => G (s, q e) - G (0, q e)) K := fun s hs e he =>
    ((hr' s hs e he).1.continuousAt.comp_continuousWithinAt (f := fun e => (s, q e)) (cq s e he)).sub ((hG e he).continuousAt.comp_continuousWithinAt (f := fun e => ((0 : ℝ), q e)) (cq 0 e he))
  have df : ∀ s ∈ Metric.ball (0 : ℝ) r, ∀ e ∈ K, HasDerivAt (fun s : ℝ => G (s, q e)) (fderiv ℝ G (s, q e) (1, 0)) s := fun s hs e he =>
    ((hr' s hs e he).1.differentiableAt (by simp)).hasFDerivAt.comp_hasDerivAt s ((hasDerivAt_id s).prodMk (hasDerivAt_const s (q e)))
  have b0 := Metric.ball_mem_nhds (0 : ℝ) r0
  have key := (hasDerivAt_integral_of_dominated_loc_of_deriv_le (μ := μ.restrict K) (F := fun s e => G (s, q e) - G (0, q e))
    (F' := fun s e => fderiv ℝ G (s, q e) (1, 0)) (x₀ := (0 : ℝ)) (s := Metric.ball 0 r) (bound := fun _ => C + 1) b0
    (by filter_upwards [b0] with s hs; exact (cG s hs).aestronglyMeasurable mK)
    (by simp)
    ((cd.clm_apply continuousOn_const).aestronglyMeasurable mK)
    ((ae_restrict_iff' mK).2 (ae_of_all _ fun e he s hs => by
      refine ((fderiv ℝ G (s, q e)).le_opNorm _).trans ?_
      have : ‖((1 : ℝ), (0 : Q))‖ = 1 := by simp [Prod.norm_def]
      rw [this, mul_one]; exact (hr' s hs e he).2.le))
    (integrableOn_const (hs := hK.measure_lt_top.ne))
    ((ae_restrict_iff' mK).2 (ae_of_all _ fun e he s hs => (df s hs e he).sub_const _))).2
  have e1 : (fun s => ∫ e, f s e ∂μ) = fun s => ∫ e in K, (G (s, q e) - G (0, q e)) ∂μ := by
    funext s
    rw [← setIntegral_eq_integral_of_forall_compl_eq_zero (h0 s)]
    exact setIntegral_congr_fun mK fun e he => h1 s e he
  rw [e1]
  refine key.congr_deriv (setIntegral_congr_fun mK fun e he => ?_)
  exact (df 0 (Metric.mem_ball_self r0) e he).unique (hc e he)

omit [NormedAddCommGroup E] [NormedSpace ℝ E] [BorelSpace E] in
/-- what grows no faster than the square of the parameter has no slope at zero -/
lemma flat {f : ℝ → E → ℝ} {b : E → ℝ} (hb : Integrable b μ) (h : ∀ s e, |f s e| ≤ s ^ 2 * b e) : HasDerivAt (fun s => ∫ e, f s e ∂μ) 0 0 := by
  have z : ∀ s, |∫ e, f s e ∂μ| ≤ (∫ e, b e ∂μ) * s ^ 2 := fun s => by
    rw [mul_comm, ← integral_const_mul]; exact norm_integral_le_of_norm_le (f := f s) (hb.const_mul (s ^ 2)) (ae_of_all _ fun e => h s e)
  have z0 : ∫ e, f 0 e ∂μ = 0 := abs_nonpos_iff.1 (by simpa using z 0)
  rw [hasDerivAt_iff_isLittleO_nhds_zero]
  simp only [zero_add, z0, sub_zero, smul_zero]
  refine Asymptotics.IsBigO.trans_isLittleO (Asymptotics.IsBigO.of_bound (∫ e, b e ∂μ) (Eventually.of_forall fun s => ?_)) (Asymptotics.isLittleO_pow_id (𝕜 := ℝ) (n := 2) (by norm_num))
  rw [Real.norm_eq_abs, Real.norm_eq_abs, abs_of_nonneg (sq_nonneg s)]; exact z s

omit [NormedAddCommGroup E] [NormedSpace ℝ E] [BorelSpace E] in
/-- a change that goes with the parameter -/
lemma linear (c : E → ℝ) : HasDerivAt (fun s : ℝ => ∫ e, s * c e ∂μ) 0 0 ↔ ∫ e, c e ∂μ = 0 := by
  have h : HasDerivAt (fun s : ℝ => ∫ e, s * c e ∂μ) (∫ e, c e ∂μ) 0 := by
    simp only [integral_const_mul]; simpa using (hasDerivAt_id (0 : ℝ)).mul_const (∫ e, c e ∂μ)
  exact ⟨fun k => h.unique k, fun k => k ▸ h⟩

omit [MeasurableSpace E] [BorelSpace E] in
/-- smooth on an open set, zero outside a compact piece of it: smooth everywhere -/
lemma glue {F : Type*} [NormedAddCommGroup F] [NormedSpace ℝ F] {f : E → F} {U C : Set E} {n : WithTop ℕ∞} (hC : IsCompact C) (hCU : C ⊆ U)
    (h1 : ∀ e ∈ U, ContDiffAt ℝ n f e) (h0 : ∀ e ∉ C, f e = 0) : ContDiff ℝ n f ∧ HasCompactSupport f := by
  refine ⟨contDiff_iff_contDiffAt.2 fun e => ?_, HasCompactSupport.intro hC h0⟩
  by_cases h : e ∈ C
  · exact h1 e (hCU h)
  · exact (contDiffAt_const (c := (0 : F))).congr_of_eventuallyEq (by filter_upwards [hC.isClosed.isOpen_compl.mem_nhds h] with z hz using h0 z hz)

/-- the slopes of what is zero far away add up to nothing -/
lemma no_net [FiniteDimensional ℝ E] [μ.IsAddHaarMeasure] {F : E → ℝ} (h : ContDiff ℝ 1 F) (hc : HasCompactSupport F) (v : E) :
    Integrable (fun x => fderiv ℝ F x v) μ ∧ ∫ x, fderiv ℝ F x v ∂μ = 0 := by
  have c1 : Continuous fun x => fderiv ℝ F x v := (h.continuous_fderiv (by simp)).clm_apply continuous_const
  have s1 : HasCompactSupport fun x => fderiv ℝ F x v := (hc.fderiv ℝ).comp_left (g := fun l : E →L[ℝ] ℝ => l v) rfl
  have i1 := c1.integrable_of_hasCompactSupport (μ := μ) s1
  refine ⟨i1, ?_⟩
  have := integral_mul_fderiv_eq_neg_fderiv_mul_of_integrable (μ := μ) (f := fun _ => (1 : ℝ)) (g := F) (v := v)
    (by simp) (by simpa using i1) (by simpa using h.continuous.integrable_of_hasCompactSupport hc) (fun x _ => differentiableAt_const _) (fun x _ => (h.differentiable (by simp)) x)
  simpa using this
end general

lemma cd_deriv {F : Type*} [NormedAddCommGroup F] [NormedSpace ℝ F] {f : ℝ → F} {t : ℝ} (h : ContDiffAt ℝ 2 f t) : ContDiffAt ℝ 1 (deriv f) t := by
  have : ContDiffAt ℝ 1 (fun t => fderiv ℝ f t 1) t := (h.fderiv_right (m := 1) (by norm_num)).clm_apply contDiffAt_const
  exact this

/-! ### space-time -/

lemma dD_const {F : Event → ℝ} (c : Fin 4) (h : ∀ z (s : ℝ), F (z + s • Pi.single c 1) = F z) (e : Event) : D c F e = 0 := by
  by_cases hd : DifferentiableAt ℝ F e
  · unfold D; rw [← hd.lineDeriv_eq_fderiv, lineDeriv]; simp only [h]; simp
  · unfold D; rw [fderiv_zero_of_not_differentiableAt hd]; rfl

lemma timeline (φ : ℝ → ℝ) (i : Fin 3) (e : Event) : D i.succ (fun z => φ (z 0)) e = 0 :=
  dD_const _ (fun z s => by simp [Fin.succ_ne_zero]) e

lemma time_at {φ : ℝ → ℝ} {φ' : ℝ} {e : Event} (h : HasDerivAt φ φ' (e 0)) : HasFDerivAt (fun z : Event => φ (z 0)) (φ' • (ContinuousLinearMap.proj 0 : Event →L[ℝ] ℝ)) e :=
  h.comp_hasFDerivAt (f := fun z : Event => z 0) e (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) 0).hasFDerivAt

lemma timeD {φ : ℝ → ℝ} {φ' : ℝ} {e : Event} (h : HasDerivAt φ φ' (e 0)) : D 0 (fun z => φ (z 0)) e = φ' := by
  unfold D; rw [(time_at h).fderiv]; simp

lemma D_mul {F G : Event → ℝ} {e : Event} (hF : DifferentiableAt ℝ F e) (hG : DifferentiableAt ℝ G e) (c : Fin 4) :
    D c (fun z => F z * G z) e = F e * D c G e + D c F e * G e := by
  unfold D; rw [(hF.hasFDerivAt.fun_mul hG.hasFDerivAt).fderiv]; simp [mul_comm]

lemma slab {T : Set ℝ} (hT : IsOpen T) : IsOpen {e : Event | e 0 ∈ T} := hT.preimage (continuous_apply 0)

/-- a function of time that gives nothing with any change of a field is zero -/
lemma found {T : Set ℝ} (hT : IsOpen T) {c : ℝ → ℝ} (hc : ContinuousOn c T) (h : ∀ f : Event → ℝ, Bump T f → ∫ e, c (e 0) * f e = 0) : ∀ t ∈ T, c t = 0 := by
  have hU := slab hT
  have cc : ContinuousOn (fun e : Event => c (e 0)) {e | e 0 ∈ T} := hc.comp (continuous_apply 0).continuousOn fun e he => he
  have a := hU.ae_eq_zero_of_integral_contDiff_smul_eq_zero (cc.locallyIntegrableOn hU.measurableSet) (μ := volume) fun g g1 g2 g3 => by
    rw [← h g ⟨g1, g2, fun e he => g3 he⟩]; exact integral_congr_ae (ae_of_all _ fun e => by simp only [smul_eq_mul]; ring)
  have a' : (fun e : Event => c (e 0)) =ᵐ[volume.restrict {e | e 0 ∈ T}] fun _ => 0 := (ae_restrict_iff' hU.measurableSet).2 a
  intro t ht
  exact Measure.eqOn_open_of_ae_eq a' hU cc continuousOn_const (x := fun _ => t) ht

/-- continuous on the slab, zero outside a compact piece of it: integrable -/
lemma slab_int {T : Set ℝ} {c : ℝ → ℝ} (hc : ContinuousOn c T) {φ : Event → ℝ} {C : Set Event} (hC : IsCompact C) (hCT : ∀ e ∈ C, e 0 ∈ T)
    (hφ : Continuous φ) (h0 : ∀ e ∉ C, φ e = 0) : Integrable fun e => c (e 0) * φ e := by
  have cc : ContinuousOn (fun e : Event => c (e 0) * φ e) C := (hc.comp (continuous_apply 0).continuousOn hCT).mul hφ.continuousOn
  refine (integrableOn_iff_integrable_of_support_subset fun e he => ?_).1 (cc.integrableOn_compact hC)
  by_contra h; exact he (by simp only [h0 e h, mul_zero])

lemma bump_zero {T : Set ℝ} {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] {f : Event → E} (h : Bump T f) {e : Event} (he : e 0 ∉ T) : f e = 0 :=
  image_eq_zero_of_notMem_tsupport fun z => he (h.2.2 e z)

/-! ### smoothness of the pieces of the action -/
section smooth
variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] {g : E → Tab} {k : E → Slopes} {x : E} {n : WithTop ℕ∞}

lemma cd_vol (hg : ∀ a b, ContDiffAt ℝ n (fun z => g z a b) x) (d : (g x).det < 0) : ContDiffAt ℝ n (fun z => vol (g z)) x :=
  (cd_det hg).neg.sqrt (by simpa using d.ne)

lemma cd_gam (hg : ∀ a b, ContDiffAt ℝ n (fun z => g z a b) x) (d : (g x).det ≠ 0) (hk : ∀ c a b, ContDiffAt ℝ n (fun z => k z c a b) x) (c a b : Fin 4) :
    ContDiffAt ℝ n (fun z => Gam (g z) (k z) c a b) x := by
  unfold Gam
  exact contDiffAt_const.mul (ContDiffAt.sum fun e _ => (cd_inv hg d c e).mul (((hk a e b).add (hk b e a)).sub (hk e a b)))

lemma cd_lag (hg : ∀ a b, ContDiffAt ℝ n (fun z => g z a b) x) (d : (g x).det < 0) (hk : ∀ c a b, ContDiffAt ℝ n (fun z => k z c a b) x) :
    ContDiffAt ℝ n (fun z => Lag (g z) (k z)) x := by
  have G := cd_gam hg d.ne hk
  unfold Lag
  exact (cd_vol hg d).mul (ContDiffAt.sum fun a _ => ContDiffAt.sum fun b _ => ContDiffAt.sum fun c _ => ContDiffAt.sum fun e _ =>
    (cd_inv hg d.ne a b).mul (((G c a e).mul (G e b c)).sub ((G c a b).mul (G e c e))))

lemma cd_lapse (hg : ∀ a b, ContDiffAt ℝ n (fun z => g z a b) x) (d : (g x).det ≠ 0) (i : (g x)⁻¹ 0 0 < 0) : ContDiffAt ℝ n (fun z => lapse (g z)) x := by
  have p : 0 < -(g x)⁻¹ 0 0 := by linarith
  unfold lapse
  exact contDiffAt_const.div ((cd_inv hg d 0 0).neg.sqrt p.ne') (Real.sqrt_pos.2 p).ne'

lemma cd_theta (hg : ∀ a b, ContDiffAt ℝ n (fun z => g z a b) x) (d : (g x).det ≠ 0) (i : (g x)⁻¹ 0 0 < 0) (hk : ∀ c a b, ContDiffAt ℝ n (fun z => k z c a b) x) :
    ContDiffAt ℝ n (fun z => Theta (g z) (k z)) x := by
  have G := cd_gam hg d hk
  have I := cd_inv hg d
  have L := cd_lapse hg d i
  have J : ∀ c a b, ContDiffAt ℝ n (fun z => dinv (g z) (k z) c a b) x := fun c a b => by
    unfold dinv; exact (ContDiffAt.sum fun e _ => ContDiffAt.sum fun f _ => ((I a e).mul (hk c e f)).mul (I f b)).neg
  unfold Theta clock
  exact (ContDiffAt.sum fun a _ => (((((L.pow 3).div_const 2).mul (J a 0 0)).neg).mul (I a 0)).sub (L.mul (J a a 0))).add
    (ContDiffAt.sum fun a _ => ContDiffAt.sum fun b _ => (G a a b).mul (L.mul (I b 0)).neg)
end smooth

end LCC3
