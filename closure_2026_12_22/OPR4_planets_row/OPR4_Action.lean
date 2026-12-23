import OPR4_Defs

/-!
# OPR4_Action: ordinary matter in action (A), the field equations it gives, the free-falling clock (T1)

Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* are FITTED.
-/

noncomputable section
namespace OPR4
open BHS1.A5 BHS1.A6 HIL1 FEQ1
open scoped ContDiff

/-! ## differentiation under the integral for a density with a compactly supported variation -/

/-- A jointly smooth family of densities L(eps, x) that does not move off a compact Kc: the derivative of the action
difference is the integral of the pointwise derivative D. -/
lemma family_variation {W : Set (ℝ × X)} (hW : IsOpen W) {L : ℝ → X → ℝ} {D : X → ℝ} {Kc : Set X}
    (hK : IsCompact Kc) (hL : JS W L) (hwin : ∃ e0 > 0, ∀ ε : ℝ, |ε| ≤ e0 → ∀ x ∈ Kc, (ε, x) ∈ W)
    (h0 : ∀ ε y, (ε, y) ∈ W → ((0 : ℝ), y) ∈ W) (hoff : ∀ x, x ∉ Kc → ∀ ε, L ε x = L 0 x)
    (hD : ∀ x ∈ Kc, HasDerivAt (fun ε => L ε x) (D x) 0) (hD0 : ∀ x, x ∉ Kc → D x = 0) (hDc : Continuous D) :
    HasDerivAt (fun ε => ∫ x, (L ε x - L 0 x)) (∫ x, D x) 0 := by
  obtain ⟨e0, he0, hwin⟩ := hwin
  have hfun_off : ∀ x, x ∉ Kc → (fun t => L t x - L 0 x) = fun _ => 0 :=
    fun x hx => funext fun ε => by rw [hoff x hx ε, sub_self]
  have hball : ∀ ε ∈ Metric.ball (0:ℝ) e0, |ε| ≤ e0 := fun ε hε => by
    rw [Metric.mem_ball, Real.dist_eq, sub_zero] at hε; exact hε.le
  have hsub : Metric.closedBall (0:ℝ) e0 ×ˢ Kc ⊆ W := by
    rintro ⟨ε, x⟩ ⟨hε, hx⟩
    refine hwin ε ?_ x hx
    rw [Metric.mem_closedBall, Real.dist_eq, sub_zero] at hε; exact hε
  have hΨ : ContinuousOn (fun q : ℝ × X => deriv (fun t => L t q.2) q.1) W :=
    fun q hq => (JS_deriv hW hL q hq).continuousAt.continuousWithinAt
  obtain ⟨C, hC⟩ := ((isCompact_closedBall (0:ℝ) e0).prod hK).exists_bound_of_continuousOn (hΨ.mono hsub)
  have hderiv_off : ∀ x, x ∉ Kc → ∀ ε, deriv (fun t => L t x - L 0 x) ε = 0 := by
    intro x hx ε
    rw [hfun_off x hx]; exact deriv_const _ _
  have hT : ∀ x, deriv (fun t => L t x - L 0 x) 0 = D x := by
    intro x
    by_cases hx : x ∈ Kc
    · rw [deriv_sub_const]; exact (hD x hx).deriv
    · rw [hderiv_off x hx 0, hD0 x hx]
  have hdiff : ∀ x, ∀ ε ∈ Metric.ball (0:ℝ) e0, DifferentiableAt ℝ (fun t => L t x - L 0 x) ε := by
    intro x ε hε
    by_cases hx : x ∈ Kc
    · exact (JS_hasDerivAt hL (hwin ε (hball ε hε) x hx)).differentiableAt.sub_const _
    · rw [hfun_off x hx]; exact differentiableAt_const _
  have hFcont : ∀ ε, |ε| ≤ e0 → Continuous (fun x => L ε x - L 0 x) := by
    intro ε hε
    have hO : IsOpen {y : X | (ε, y) ∈ W} := hW.preimage (continuous_const.prodMk continuous_id)
    have hco : ContinuousOn (fun x => L ε x - L 0 x) {y : X | (ε, y) ∈ W} :=
      (JS_slice hL (ε0 := ε) (O := {y : X | (ε, y) ∈ W}) (fun y hy => hy)).continuousOn.sub
        (JS_slice hL (ε0 := 0) (O := {y : X | (ε, y) ∈ W}) (fun y hy => h0 ε y hy)).continuousOn
    refine hco.continuous_of_tsupport_subset hO ?_
    refine (closure_minimal (fun y hy => ?_) hK.isClosed).trans fun y hy => hwin ε hε y hy
    by_contra hyK
    exact hy (by simp only [hoff y hyK ε, sub_self])
  have hmeas : ∀ᶠ ε in nhds (0:ℝ), MeasureTheory.AEStronglyMeasurable (fun x => L ε x - L 0 x) :=
    Filter.eventually_of_mem (Metric.ball_mem_nhds 0 he0) fun ε hε => (hFcont ε (hball ε hε)).aestronglyMeasurable
  have hint0 : MeasureTheory.Integrable (fun x => L 0 x - L 0 x) := by
    simp only [sub_self]; exact MeasureTheory.integrable_zero _ _ _
  have hmeas' : MeasureTheory.AEStronglyMeasurable (fun x => deriv (fun t => L t x - L 0 x) 0) :=
    (hDc.congr fun x => (hT x).symm).aestronglyMeasurable
  have hbint : MeasureTheory.Integrable (Kc.indicator fun _ => C) :=
    (continuousOn_const.integrableOn_compact hK).integrable_indicator hK.measurableSet
  obtain ⟨-, key⟩ := hasDerivAt_integral_of_dominated_loc_of_deriv_le (μ := MeasureTheory.volume)
    (F := fun ε x => L ε x - L 0 x) (F' := fun ε x => deriv (fun t => L t x - L 0 x) ε)
    (x₀ := (0:ℝ)) (bound := Kc.indicator fun _ => C) (s := Metric.ball 0 e0) (Metric.ball_mem_nhds 0 he0)
    hmeas hint0 hmeas'
    (Filter.Eventually.of_forall fun x ε hε => by
      by_cases hx : x ∈ Kc
      · rw [Set.indicator_of_mem hx, deriv_sub_const]
        refine hC (ε, x) ⟨?_, hx⟩
        rw [Metric.mem_closedBall, Real.dist_eq, sub_zero]; exact hball ε hε
      · rw [Set.indicator_of_notMem hx, hderiv_off x hx ε, norm_zero])
    hbint
    (Filter.Eventually.of_forall fun x ε hε => (hdiff x ε hε).hasDerivAt)
  simp only [hT] at key
  exact key

/-! ## the fluid along the varied metric -/

section fluid
variable {U : Set X} {Gf dG : Field} {Kc : Set X} {e : ℝ → ℝ} {r0 : X → ℝ} {v : Fin 4 → X → ℝ}

/-- the open set of (eps, x) on which the varied metric is Lorentzian and the flow timelike. -/
def FW (U : Set X) (Gf dG : Field) (v : Fin 4 → X → ℝ) : Set (ℝ × X) :=
  VW U Gf dG ∩ (fun q : ℝ × X => vsq (vary Gf dG q.1) v q.2) ⁻¹' Set.Ioi 0

lemma JS_of_bg {f : X → ℝ} (hU : IsOpen U) (hf : ContDiffOn ℝ ∞ f U) {W : Set (ℝ × X)} (hW : ∀ q ∈ W, q.2 ∈ U) :
    JS W (fun _ => f) := fun p hp =>
  (hf.contDiffAt (hU.mem_nhds (hW p hp))).comp p contDiffAt_snd

lemma vsq_JS (hB : Background U Gf) (hd : ∀ a b, ContDiff ℝ ∞ (dG a b)) (hf : FluidOK U Gf e r0 v) :
    JS (VW U Gf dG) (fun ε => vsq (vary Gf dG ε) v) := by
  have hF := vary_fam hB hd
  have hv : ∀ a, JS (VW U Gf dG) (fun _ => v a) := fun a => JS_of_bg hB.hU (hf.hv a) fun q hq => hq.1
  have h : JS (VW U Gf dG) (fun ε y => ∑ a, ∑ b, low (vary Gf dG ε) a b y * v a y * v b y) :=
    JS_sum _ fun a => JS_sum _ fun b => JS_mul (JS_mul (fam_low hF a b) (hv a)) (hv b)
  exact fun p hp => (h p hp).neg

lemma FW_open (hB : Background U Gf) (hd : ∀ a b, ContDiff ℝ ∞ (dG a b)) (hf : FluidOK U Gf e r0 v) :
    IsOpen (FW U Gf dG v) := by
  refine ContinuousOn.isOpen_inter_preimage ?_ (vary_fam hB hd).hW isOpen_Ioi
  exact fun p hp => (vsq_JS hB hd hf p hp).continuousAt.continuousWithinAt

lemma FW_zero (hB : Background U Gf) (hf : FluidOK U Gf e r0 v) {x : X} (hx : x ∈ U) : ((0:ℝ), x) ∈ FW U Gf dG v := by
  refine ⟨mem_VW_zero hB hx, ?_⟩
  show 0 < vsq (vary Gf dG 0) v x
  rw [vary_zero]; exact hf.tl x hx

lemma Lfl_JS (hB : Background U Gf) (hd : ∀ a b, ContDiff ℝ ∞ (dG a b)) (hf : FluidOK U Gf e r0 v) :
    JS (FW U Gf dG v) (fun ε => Lfl e r0 v (vary Gf dG ε)) := by
  have hF := vary_fam hB hd
  intro p hp
  have hs := fam_sq hF p hp.1
  have hs0 : HIL1.sq (vary Gf dG p.1) p.2 ≠ 0 := (Sg_pos (hF.det p hp.1)).ne'
  have hvs := (vsq_JS hB hd hf p hp.1).sqrt (ne_of_gt hp.2)
  have hr := JS_of_bg hB.hU hf.hr (W := FW U Gf dG v) (fun q hq => hq.1.1) p hp
  have hn : ContDiffAt ℝ ∞ (fun q : ℝ × X => nF (vary Gf dG q.1) r0 v q.2) p := (hr.mul hvs).div hs hs0
  exact (hs.mul (hf.he.contDiffAt.comp p hn)).neg

/-- g_ab v^b. -/
def wF (Gf : Field) (v : Fin 4 → X → ℝ) (a : Fin 4) (x : X) : ℝ := ∑ b, low Gf a b x * v b x

lemma low_vary_deriv (hB : Background U Gf) (hd : ∀ a b, ContDiff ℝ ∞ (dG a b)) {x : X} (hx : x ∈ U) (a d : Fin 4) :
    HasDerivAt (fun ε => low (vary Gf dG ε) a d x) (-∑ b, ∑ c, low Gf a b x * dG b c x * low Gf c d x) 0 := by
  have hF := vary_fam hB hd
  have h0 := mem_VW_zero (dG := dG) hB hx
  have hl : ∀ a b, HasDerivAt (fun ε => low (vary Gf dG ε) a b x) (deriv (fun ε => low (vary Gf dG ε) a b x) 0) 0 :=
    fun a b => JS_hasDerivAt (fam_low hF a b) h0
  have hv : ∀ a b, HasDerivAt (fun ε => vary Gf dG ε a b x) (dG a b x) 0 := fun a b =>
    (((hasDerivAt_id' (0:ℝ)).mul_const (dG a b x)).const_add (Gf a b x)).congr_deriv (one_mul _)
  have hnear : ∀ᶠ ε in nhds (0:ℝ), (ε, x) ∈ VW U Gf dG :=
    (continuous_id.prodMk continuous_const : Continuous fun ε : ℝ => (ε, x)).continuousAt.eventually_mem (hF.hW.mem_nhds h0)
  have key := dG_of_inv (mat Gf x |> gl) (mat Gf x) (fun _ => fun b c => dG b c x)
    (fun _ a b => deriv (fun ε => low (vary Gf dG ε) a b x) 0) (gl_inverse _ (hB.det x hx).ne) (fun _ a c => by
      have h := HasDerivAt.fun_sum (u := Finset.univ) fun b _ => (hl a b).mul (hv b c)
      have h2 : (fun ε => ∑ b, ((fun ε => low (vary Gf dG ε) a b x) * fun ε => vary Gf dG ε b c x) ε) =ᶠ[nhds 0]
          fun _ => if a = c then (1:ℝ) else 0 := by
        filter_upwards [hnear] with ε hε
        exact gl_left (mat (vary Gf dG ε) x) (hF.det _ hε).ne a c
      have h3 := (h.congr_of_eventuallyEq h2.symm).unique (hasDerivAt_const _ _)
      simp only [vary_zero] at h3
      exact h3) 0 a d
  exact (hl a d).congr_deriv key

lemma vsq_vary_deriv (hB : Background U Gf) (hd : ∀ a b, ContDiff ℝ ∞ (dG a b)) {x : X} (hx : x ∈ U) :
    HasDerivAt (fun ε => vsq (vary Gf dG ε) v x) (∑ m, ∑ k, wF Gf v m x * wF Gf v k x * dG m k x) 0 := by
  have h := (HasDerivAt.fun_sum (u := Finset.univ) fun a _ => HasDerivAt.fun_sum (u := Finset.univ) fun b _ =>
    ((low_vary_deriv hB hd hx a b).mul_const (v a x)).mul_const (v b x)).neg
  refine h.congr_deriv ?_
  have hs : ∀ a b, low Gf a b x = low Gf b a x := low_symm hB hx
  unfold wF
  calc -∑ a, ∑ b, (-∑ m, ∑ k, low Gf a m x * dG m k x * low Gf k b x) * v a x * v b x
      = ∑ a, ∑ b, ∑ m, ∑ k, low Gf m a x * v a x * (low Gf k b x * v b x) * dG m k x := by
        simp only [neg_mul, Finset.sum_neg_distrib, neg_neg, Finset.sum_mul]
        refine Finset.sum_congr rfl fun a _ => Finset.sum_congr rfl fun b _ => Finset.sum_congr rfl fun m _ =>
          Finset.sum_congr rfl fun k _ => ?_
        rw [hs a m]; ring
    _ = ∑ m, ∑ k, ∑ a, ∑ b, low Gf m a x * v a x * (low Gf k b x * v b x) * dG m k x := by
        rw [Finset.sum_congr rfl fun a _ => Finset.sum_comm, Finset.sum_comm]
        refine Finset.sum_congr rfl fun m _ => ?_
        rw [Finset.sum_congr rfl fun a _ => Finset.sum_comm, Finset.sum_comm]
    _ = _ := by
        refine Finset.sum_congr rfl fun m _ => Finset.sum_congr rfl fun k _ => ?_
        rw [Finset.sum_mul_sum, Finset.sum_mul]
        refine Finset.sum_congr rfl fun a _ => ?_
        rw [Finset.sum_mul]

/-- the pointwise metric variation of the fluid's density. -/
lemma fluid_pointwise (hB : Background U Gf) (hd : ∀ a b, ContDiff ℝ ∞ (dG a b)) (hf : FluidOK U Gf e r0 v) {x : X}
    (hx : x ∈ U) :
    HasDerivAt (fun ε => Lfl e r0 v (vary Gf dG ε) x)
      (∑ m, ∑ n, -(1 / 2) * HIL1.sq Gf x * Tfl e r0 v Gf m n x * dG m n x) 0 := by
  have hdet := hB.det x hx
  have hs0 : 0 < HIL1.sq Gf x := Sg_pos hdet
  have hv0 := hf.tl x hx
  set S := HIL1.sq Gf x with hS
  set q := vsq Gf v x with hq
  set R := Real.sqrt q with hR
  have hR0 : 0 < R := Real.sqrt_pos.mpr hv0
  have hRR : R * R = q := Real.mul_self_sqrt hv0.le
  set tr := ∑ m, ∑ n, low Gf m n x * dG m n x with htr
  set ww := ∑ m, ∑ k, wF Gf v m x * wF Gf v k x * dG m k x with hww
  have d1 : HasDerivAt (fun ε => HIL1.sq (vary Gf dG ε) x) (-(1 / 2) * S * tr) 0 := by
    have h := Sg_line (mat Gf x) (mat dG x) hdet
    refine h.congr_deriv ?_
    have : (∑ m, ∑ n, gl (mat Gf x) n m * mat dG x m n) = tr :=
      Finset.sum_congr rfl fun m _ => Finset.sum_congr rfl fun n _ => by
        rw [show gl (mat Gf x) n m = low Gf n m x from rfl, low_symm hB hx n m]; rfl
    rw [this]; rfl
  have d2 : HasDerivAt (fun ε => vsq (vary Gf dG ε) v x) ww 0 := vsq_vary_deriv hB hd hx
  have z1 : HIL1.sq (vary Gf dG 0) x = S := by rw [vary_zero]
  have z2 : vsq (vary Gf dG 0) v x = q := by rw [vary_zero]
  have d3 := d2.sqrt (by rw [z2]; exact hv0.ne')
  rw [z2] at d3
  have d4 := (d3.const_mul (r0 x)).div d1 (by rw [z1]; exact hs0.ne')
  simp only [z1, z2] at d4
  set N := nF Gf r0 v x with hN
  have hNv : N = r0 x * R / S := rfl
  have he : HasDerivAt e (deriv e N) (r0 x * Real.sqrt (vsq (vary Gf dG 0) v x) / HIL1.sq (vary Gf dG 0) x) := by
    rw [z1, z2]; exact ((hf.he.differentiable (by simp)) N).hasDerivAt
  have d5 := (d1.mul (he.comp (0:ℝ) d4)).neg
  refine d5.congr_deriv ?_
  simp only [Function.comp, Pi.div_apply, z1, z2]
  have hT : (∑ m, ∑ n, -(1 / 2) * S * Tfl e r0 v Gf m n x * dG m n x) =
      -(1 / 2) * S * (N * deriv e N * (ww / q) + (N * deriv e N - e N) * tr) := by
    rw [hww, htr, Finset.sum_div, Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib, Finset.mul_sum]
    refine Finset.sum_congr rfl fun m _ => ?_
    rw [Finset.sum_div, Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib, Finset.mul_sum]
    refine Finset.sum_congr rfl fun k _ => ?_
    have hu : uF Gf v m x * uF Gf v k x = wF Gf v m x * wF Gf v k x / q := by
      unfold uF wF; rw [div_mul_div_comm, ← hq, ← hR, hRR]
    unfold Tfl rhoF prF
    rw [← hN, mul_assoc (_ + _) (uF Gf v m x), hu]
    ring
  rw [hT, ← hR, ← hNv]
  have hr0 : r0 x = N * S / R := by rw [hNv]; field_simp
  rw [← hRR, hr0]
  field_simp
  ring

/-- the stress is continuous on U. -/
lemma Tfl_cont (hB : Background U Gf) (hf : FluidOK U Gf e r0 v) (m n : Fin 4) : ContinuousOn (Tfl e r0 v Gf m n) U := by
  have cl : ∀ a b, ContinuousOn (low Gf a b) U := fun a b => (low_contDiffOn hB a b).continuousOn
  have cv : ∀ a, ContinuousOn (v a) U := fun a => (hf.hv a).continuousOn
  have cs := (sq_contDiffOn hB).continuousOn
  have cq : ContinuousOn (vsq Gf v) U := by
    unfold vsq
    exact (continuousOn_finsetSum _ fun a _ => continuousOn_finsetSum _ fun b _ => ((cl a b).mul (cv a)).mul (cv b)).neg
  have cR : ContinuousOn (fun x => Real.sqrt (vsq Gf v x)) U := cq.sqrt
  have cN : ContinuousOn (nF Gf r0 v) U := (hf.hr.continuousOn.mul cR).div cs fun x hx => (Sg_pos (hB.det x hx)).ne'
  have cu : ∀ a, ContinuousOn (uF Gf v a) U := fun a =>
    (continuousOn_finsetSum _ fun b _ => (cl a b).mul (cv b)).div cR fun x hx => (Real.sqrt_pos.mpr (hf.tl x hx)).ne'
  have ce : Continuous e := hf.he.continuous
  have ce' : Continuous (deriv e) := hf.he.continuous_deriv (by simp)
  have crho : ContinuousOn (rhoF e r0 v Gf) U := ce.comp_continuousOn cN
  have cp : ContinuousOn (prF e r0 v Gf) U := (cN.mul (ce'.comp_continuousOn cN)).sub (ce.comp_continuousOn cN)
  exact (((crho.add cp).mul (cu m)).mul (cu n)).add (cp.mul (cl m n))

/-- the fluid's first-variation integrand. -/
def DflVal (e : ℝ → ℝ) (r0 : X → ℝ) (v : Fin 4 → X → ℝ) (Gf dG : Field) (x : X) : ℝ :=
  ∑ m, ∑ n, -(1 / 2) * HIL1.sq Gf x * Tfl e r0 v Gf m n x * dG m n x

lemma DflVal_off (hV : Variation U dG Kc) {x : X} (hx : x ∉ Kc) : DflVal e r0 v Gf dG x = 0 := by
  simp [DflVal, dG_off hV hx]

lemma DflVal_cont (hB : Background U Gf) (hV : Variation U dG Kc) (hf : FluidOK U Gf e r0 v) :
    Continuous (DflVal e r0 v Gf dG) := by
  have hco : ContinuousOn (DflVal e r0 v Gf dG) U :=
    continuousOn_finsetSum _ fun m _ => continuousOn_finsetSum _ fun n _ =>
      ((continuousOn_const.mul (sq_contDiffOn hB).continuousOn).mul (Tfl_cont hB hf m n)).mul
        (hV.smooth m n).continuous.continuousOn
  exact hco.continuous_of_tsupport_subset hB.hU
    ((tsupport_sub_of_off hV.hK.isClosed fun x hx => DflVal_off hV hx).trans hV.hKU)

theorem fluid_variation (hB : Background U Gf) (hV : Variation U dG Kc) (hf : FluidOK U Gf e r0 v) :
    HasDerivAt (dSfl e r0 v Gf dG)
      (∫ x, ∑ m, ∑ n, -(1 / 2) * HIL1.sq Gf x * Tfl e r0 v Gf m n x * dG m n x) 0 := by
  have hWo := FW_open (dG := dG) hB hV.smooth hf
  have hwin : ∃ e0 > 0, ∀ ε : ℝ, |ε| ≤ e0 → ∀ x ∈ Kc, (ε, x) ∈ FW U Gf dG v := by
    have hev : ∀ᶠ ε in nhds (0:ℝ), ∀ x ∈ Kc, (ε, x) ∈ FW U Gf dG v :=
      hV.hK.eventually_forall_of_forall_eventually fun x hx =>
        (hWo.eventually_mem (FW_zero hB hf (hV.hKU hx))).mono fun z hz => by exact hz
    obtain ⟨e, he, h⟩ := Metric.eventually_nhds_iff.mp hev
    refine ⟨e / 2, by positivity, fun ε hε x hx => h ?_ x hx⟩
    rw [Real.dist_eq, sub_zero]; linarith
  have h := family_variation hWo (L := fun ε => Lfl e r0 v (vary Gf dG ε)) (D := DflVal e r0 v Gf dG) hV.hK
    (Lfl_JS hB hV.smooth hf) hwin (fun ε y hy => FW_zero hB hf hy.1.1) (fun x hx ε => by
      have hm : mat (vary Gf dG ε) x = mat (vary Gf dG 0) x := by
        funext a b; simp [mat, vary, dG_off hV hx]
      have hl : ∀ a b, low (vary Gf dG ε) a b x = low (vary Gf dG 0) a b x := fun a b => by unfold low; rw [hm]
      have hs : HIL1.sq (vary Gf dG ε) x = HIL1.sq (vary Gf dG 0) x := by unfold HIL1.sq; rw [hm]
      simp only [Lfl, nF, vsq, hl, hs])
    (fun x hx => fluid_pointwise hB hV.smooth hf (hV.hKU hx)) (fun x hx => DflVal_off hV hx) (DflVal_cont hB hV hf)
  simp only [vary_zero] at h
  exact h

end fluid

/-! ## the total field equations -/

section total
variable {U : Set X} {Gf : Field} {tau lam : X → ℝ} {δ : BHS1.A7.Var} {Kc : Set X} {W F e : ℝ → ℝ} {dF0 : ℝ}
  {r0 : X → ℝ} {v : Fin 4 → X → ℝ}

/-- the metric equation's density with ordinary matter. -/
def EGm (Lam mu gam K : ℝ) (W F e : ℝ → ℝ) (Gf : Field) (tau lam r0 : X → ℝ) (v : Fin 4 → X → ℝ) (m n : Fin 4) (x : X) :
    ℝ := EG Lam mu gam K W F Gf tau lam m n x + -(1 / 2) * HIL1.sq Gf x * Tfl e r0 v Gf m n x

theorem total_matter_variation (Lam mu gam K : ℝ) (hWc : Continuous W) (hFc : Continuous F)
    (hW : HasDerivAt W 0 0) (hW0 : W 0 = 0) (hF : HasDerivAt F dF0 0) (hF0 : F 0 = 0)
    (hbg : MBg U Gf tau lam) (hf : FluidOK U Gf e r0 v) (hV : MVar U δ Kc) :
    HasDerivAt (dSA Lam mu gam K W F e Gf tau lam r0 v δ)
      (∫ x, (DVal Lam mu gam K W F dF0 Gf tau lam δ x + DflVal e r0 v Gf δ.G x)) 0 := by
  have h1 := total_variation Lam mu gam K hWc hFc hW hW0 hF hF0 hbg hV
  have h2 := fluid_variation hbg.bg hV.hG hf
  refine (h1.add h2).congr_deriv ?_
  have i1 := integrable_of_cont_off (DVal_cont Lam mu gam K W F dF0 hbg hV) hV.hG.hK
    fun x hx => DVal_off Lam mu gam K W F dF0 hV hx
  have i2 := integrable_of_cont_off (DflVal_cont hbg.bg hV.hG hf) hV.hG.hK fun x hx => DflVal_off hV.hG hx
  exact (MeasureTheory.integral_add i1 i2).symm

lemma Dtot_split (Lam mu gam K : ℝ) (x : X) :
    DVal Lam mu gam K W F dF0 Gf tau lam δ x + DflVal e r0 v Gf δ.G x =
      (∑ m, ∑ n, EGm Lam mu gam K W F e Gf tau lam r0 v m n x * δ.G m n x) + Etau mu K Gf tau x * δ.T x +
        ∑ c, EP gam dF0 Gf tau lam c x * δ.P c x := by
  simp only [DVal, DflVal, EGm, add_mul, Finset.sum_add_distrib]; ring

lemma Tfl_symm (hB : Background U Gf) {x : X} (hx : x ∈ U) (m n : Fin 4) : Tfl e r0 v Gf m n x = Tfl e r0 v Gf n m x := by
  unfold Tfl; rw [low_symm hB hx m n]; ring

lemma EGm_symm (Lam mu gam K : ℝ) (hbg : MBg U Gf tau lam) {x : X} (hx : x ∈ U) (m n : Fin 4) :
    EGm Lam mu gam K W F e Gf tau lam r0 v m n x = EGm Lam mu gam K W F e Gf tau lam r0 v n m x := by
  unfold EGm; rw [EG_symm Lam mu gam K W F hbg hx m n, Tfl_symm hbg.bg hx m n]

lemma EGm_zero_iff (Lam mu gam K : ℝ) (hK : K ≠ 0) (hB : Background U Gf) {x : X} (hx : x ∈ U) (m n : Fin 4) :
    EGm Lam mu gam K W F e Gf tau lam r0 v m n x = 0 ↔
      EinG Gf Lam m n x + 4 * K * TmF mu gam K W F Gf tau lam m n x = 2 * K * Tfl e r0 v Gf m n x := by
  have hs : HIL1.sq Gf x ≠ 0 := (Sg_pos (hB.det x hx)).ne'
  have e : EGm Lam mu gam K W F e Gf tau lam r0 v m n x = HIL1.sq Gf x / (4 * K) *
      (EinG Gf Lam m n x + 4 * K * TmF mu gam K W F Gf tau lam m n x - 2 * K * Tfl e r0 v Gf m n x) := by
    unfold EGm EG; field_simp; ring
  rw [e, mul_eq_zero, sub_eq_zero]
  exact or_iff_right (div_ne_zero hs (by simpa using hK))

/-- the metric and clock equations follow from the variations with P held at zero. -/
lemma metric_clock_of_stationary (Lam mu gam K : ℝ) (hK : K ≠ 0) (hWc : Continuous W) (hFc : Continuous F)
    (hW : HasDerivAt W 0 0) (hW0 : W 0 = 0) (hF : HasDerivAt F dF0 0) (hF0 : F 0 = 0)
    (hbg : MBg U Gf tau lam) (hf : FluidOK U Gf e r0 v)
    (hst : ∀ (δ : BHS1.A7.Var) (Kc : Set X), MVar U δ Kc → (∀ c, δ.P c = 0) →
        HasDerivAt (dSA Lam mu gam K W F e Gf tau lam r0 v δ) 0 0) :
    ∀ x ∈ U, (∀ m n, EinG Gf Lam m n x + 4 * K * TmF mu gam K W F Gf tau lam m n x = 2 * K * Tfl e r0 v Gf m n x) ∧
        Etau mu K Gf tau x = 0 := by
  intro x0 hx0
  have hU := hbg.bg.hU
  have hd := densities_continuousOn Lam mu gam K W F dF0 hbg
  have hint0 : ∀ δ Kc, MVar U δ Kc → (∀ c, δ.P c = 0) →
      ∫ x, (DVal Lam mu gam K W F dF0 Gf tau lam δ x + DflVal e r0 v Gf δ.G x) = 0 := fun δ Kc hV hP =>
    (total_matter_variation Lam mu gam K hWc hFc hW hW0 hF hF0 hbg hf hV).unique (hst δ Kc hV hP)
  have cE : ∀ m n, ContinuousOn (EGm Lam mu gam K W F e Gf tau lam r0 v m n) U := fun m n =>
    (hd.1 m n).add ((continuousOn_const.mul (sq_contDiffOn hbg.bg).continuousOn).mul (Tfl_cont hbg.bg hf m n))
  refine ⟨fun m n => ?_, ?_⟩
  · rw [← EGm_zero_iff Lam mu gam K hK hbg.bg hx0]
    have h2 : EGm Lam mu gam K W F e Gf tau lam r0 v m n x0 + EGm Lam mu gam K W F e Gf tau lam r0 v n m x0 = 0 := by
      refine fund_lemma (g := fun x => EGm Lam mu gam K W F e Gf tau lam r0 v m n x +
        EGm Lam mu gam K W F e Gf tau lam r0 v n m x) hU ((cE m n).add (cE n m)) (fun φ hφ hcs hsU => ?_) x0 hx0
      have h1 := hint0 _ _ (mvar_varG hφ hcs hsU m n) (fun _ => rfl)
      rw [← h1]
      congr 1; funext x
      rw [Dtot_split]
      simp only [varG, Pi.zero_apply, mul_zero, Finset.sum_const_zero, add_zero]
      rw [← sum_upair m n (fun a b => EGm Lam mu gam K W F e Gf tau lam r0 v a b x), Finset.mul_sum]
      refine Finset.sum_congr rfl fun a _ => ?_
      rw [Finset.mul_sum]
      exact Finset.sum_congr rfl fun b _ => by ring
    rw [EGm_symm Lam mu gam K hbg hx0 n m] at h2
    linarith
  · refine fund_lemma (g := fun x => Etau mu K Gf tau x) hU hd.2.1 (fun φ hφ hcs hsU => ?_) x0 hx0
    have h1 := hint0 _ _ (mvar_varT hφ hcs hsU) (fun _ => rfl)
    rw [← h1]
    congr 1; funext x
    rw [Dtot_split]
    simp only [varT, Pi.zero_apply, mul_zero, Finset.sum_const_zero, add_zero, zero_add]
    ring

theorem field_equations_screened (Lam mu gam K : ℝ) (hK : K ≠ 0) (hWc : Continuous W) (hFc : Continuous F)
    (hW : HasDerivAt W 0 0) (hW0 : W 0 = 0) (hF : HasDerivAt F dF0 0) (hF0 : F 0 = 0) (hbg : MBg U Gf tau lam)
    (hf : FluidOK U Gf e r0 v) :
    (∀ (δ : BHS1.A7.Var) (Kc : Set X), MVar U δ Kc → (∀ c, δ.P c = 0) →
        HasDerivAt (dSA Lam mu gam K W F e Gf tau lam r0 v δ) 0 0) ↔
      ∀ x ∈ U, (∀ m n, EinG Gf Lam m n x + 4 * K * TmF mu gam K W F Gf tau lam m n x = 2 * K * Tfl e r0 v Gf m n x) ∧
        Etau mu K Gf tau x = 0 := by
  refine ⟨metric_clock_of_stationary Lam mu gam K hK hWc hFc hW hW0 hF hF0 hbg hf, fun h δ Kc hV hP => ?_⟩
  refine (total_matter_variation Lam mu gam K hWc hFc hW hW0 hF hF0 hbg hf hV).congr_deriv ?_
  rw [← MeasureTheory.integral_zero X ℝ (μ := MeasureTheory.volume)]
  congr 1; funext x
  by_cases hx : x ∈ U
  · rw [Dtot_split]
    have h1 : ∀ m n, EGm Lam mu gam K W F e Gf tau lam r0 v m n x = 0 := fun m n =>
      (EGm_zero_iff Lam mu gam K hK hbg.bg hx m n).mpr ((h x hx).1 m n)
    simp [h1, (h x hx).2, hP]
  · have hxK : x ∉ Kc := fun h' => hx (hV.hG.hKU h')
    rw [DVal_off Lam mu gam K W F dF0 hV hxK, DflVal_off hV.hG hxK, add_zero]

theorem field_equations_matter (Lam mu gam K : ℝ) (hK : K ≠ 0) (hWc : Continuous W) (hFc : Continuous F)
    (hW : HasDerivAt W 0 0) (hW0 : W 0 = 0) (hF : HasDerivAt F dF0 0) (hF0 : F 0 = 0) (hbg : MBg U Gf tau lam)
    (hf : FluidOK U Gf e r0 v) :
    (∀ (δ : BHS1.A7.Var) (Kc : Set X), MVar U δ Kc →
        HasDerivAt (dSA Lam mu gam K W F e Gf tau lam r0 v δ) 0 0) ↔
      ∀ x ∈ U, (∀ m n, EinG Gf Lam m n x + 4 * K * TmF mu gam K W F Gf tau lam m n x = 2 * K * Tfl e r0 v Gf m n x) ∧
        Etau mu K Gf tau x = 0 ∧ ∀ c, EP gam dF0 Gf tau lam c x = 0 := by
  constructor
  · intro hst x0 hx0
    obtain ⟨h1, h2⟩ := metric_clock_of_stationary Lam mu gam K hK hWc hFc hW hW0 hF hF0 hbg hf
      (fun δ Kc hV _ => hst δ Kc hV) x0 hx0
    refine ⟨h1, h2, fun c => ?_⟩
    have hd := densities_continuousOn Lam mu gam K W F dF0 hbg
    refine fund_lemma (g := fun x => EP gam dF0 Gf tau lam c x) hbg.bg.hU (hd.2.2 c) (fun φ hφ hcs hsU => ?_) x0 hx0
    have hV := mvar_varP hφ hcs hsU c
    have h3 := (total_matter_variation Lam mu gam K hWc hFc hW hW0 hF hF0 hbg hf hV).unique (hst _ _ hV)
    rw [← h3]
    congr 1; funext x
    rw [DVal_varP]
    simp [DflVal, varP]
  · intro h δ Kc hV
    refine (total_matter_variation Lam mu gam K hWc hFc hW hW0 hF hF0 hbg hf hV).congr_deriv ?_
    rw [← MeasureTheory.integral_zero X ℝ (μ := MeasureTheory.volume)]
    congr 1; funext x
    by_cases hx : x ∈ U
    · rw [Dtot_split]
      have h1 : ∀ m n, EGm Lam mu gam K W F e Gf tau lam r0 v m n x = 0 := fun m n =>
        (EGm_zero_iff Lam mu gam K hK hbg.bg hx m n).mpr ((h x hx).1 m n)
      simp [h1, (h x hx).2.1, (h x hx).2.2]
    · have hxK : x ∉ Kc := fun h' => hx (hV.hG.hKU h')
      rw [DVal_off Lam mu gam K W F dF0 hV hxK, DflVal_off hV.hG hxK, add_zero]

/-! ## the free-falling clock -/

lemma pd_sum' {ι : Type*} (s : Finset ι) {Φ : ι → X → ℝ} {x : X} (h : ∀ j, DifferentiableAt ℝ (Φ j) x) (i : Fin 4) :
    pd i (fun y => ∑ j ∈ s, Φ j y) x = ∑ j ∈ s, pd i (Φ j) x :=
  pd_of_hasDerivAt (HasDerivAt.fun_sum fun j _ => line_hasDerivAt (h j) i)

lemma pd_mul3 {f g h : X → ℝ} {x : X} (hf : DifferentiableAt ℝ f x) (hg : DifferentiableAt ℝ g x)
    (hh : DifferentiableAt ℝ h x) (i : Fin 4) :
    pd i (fun y => f y * g y * h y) x = pd i f x * g x * h x + f x * (pd i g x * h x + g x * pd i h x) := by
  have h1 := ((line_hasDerivAt hf i).mul (line_hasDerivAt hg i)).mul (line_hasDerivAt hh i)
  simp only [Function.update_eq_self, Pi.mul_apply] at h1
  exact pd_of_hasDerivAt (h1.congr_deriv (by ring))

/-- algebra: a unit covector field with symmetric second derivatives has zero acceleration. -/
lemma accel_alg (G g : M4) (T : Fin 4 → ℝ) (T2 dGm : M4) (dl : Fin 4 → M4)
    (hG : ∀ a b, G a b = G b a) (hTs : ∀ a b, T2 a b = T2 b a) (m : Fin 4) (up : Fin 4 → ℝ)
    (hup : ∀ a, up a = ∑ b, G a b * T b) (hlow : ∀ d, ∑ a, up a * g a d = T d) (hlow' : ∀ d, ∑ a, g d a * up a = T d)
    (hdl : ∀ a b, dl m a b = -∑ d, ∑ e, g a d * dGm d e * g e b)
    (hQ : (∑ c, ∑ d, dGm c d * T c * T d) + ∑ c, ∑ d, G c d * (T2 m c * T d + T c * T2 m d) = 0) :
    ∑ a, up a * (T2 a m - ∑ c, (∑ d, G c d * (dl a d m + dl m d a - dl d a m) / 2) * T c) = 0 := by
  have s1 : ∑ a, ∑ b, up a * up b * dl m b a = -∑ c, ∑ d, dGm c d * T c * T d := by
    calc ∑ a, ∑ b, up a * up b * dl m b a
        = -∑ a, ∑ b, ∑ d, ∑ e, (up b * g b d) * dGm d e * (g e a * up a) := by
          simp only [hdl, mul_neg, Finset.sum_neg_distrib, Finset.mul_sum]
          congr 1
          refine Finset.sum_congr rfl fun a _ => Finset.sum_congr rfl fun b _ => Finset.sum_congr rfl fun d _ =>
            Finset.sum_congr rfl fun e _ => by ring
      _ = -∑ d, ∑ e, (∑ b, up b * g b d) * dGm d e * (∑ a, g e a * up a) := by
          congr 1
          simp only [Fin.sum_univ_four]; ring
      _ = _ := by
          simp only [hlow, hlow']
          congr 1
          refine Finset.sum_congr rfl fun d _ => Finset.sum_congr rfl fun e _ => by ring
  have s2 : ∀ a, ∑ c, (∑ d, G c d * (dl a d m + dl m d a - dl d a m) / 2) * T c =
      ∑ d, up d * (dl a d m + dl m d a - dl d a m) / 2 := by
    intro a
    simp only [hup, Fin.sum_univ_four, hG 1 0, hG 2 0, hG 3 0, hG 2 1, hG 3 1, hG 3 2]; ring
  have s3 : ∑ c, ∑ d, G c d * (T2 m c * T d + T c * T2 m d) = 2 * ∑ a, up a * T2 a m := by
    simp only [hup, hTs _ m, Fin.sum_univ_four, hG 1 0, hG 2 0, hG 3 0, hG 2 1, hG 3 1, hG 3 2]; ring
  simp only [s2]
  have s4 : ∑ a, up a * (T2 a m - ∑ d, up d * (dl a d m + dl m d a - dl d a m) / 2) =
      (∑ a, up a * T2 a m) - (∑ a, ∑ b, up a * up b * dl m b a) / 2 := by
    simp only [Fin.sum_univ_four]; ring
  rw [s4, s1]
  rw [s3] at hQ
  linarith

theorem A_zero_of_Q_one (hbg : MBg U Gf tau lam) (hQ : ∀ x ∈ U, FEQ1.Qc Gf tau x = 1) {x : X} (hx : x ∈ U) (m : Fin 4) :
    (bj Gf tau lam x).A m = 0 := by
  have hU := hbg.bg.hU
  have hq1 : ∀ y ∈ U, ∑ a, ∑ b, Gf a b y * pd a tau y * pd b tau y = -1 := by
    intro y hy
    have h1 := hQ y hy
    unfold FEQ1.Qc Qf at h1
    have h2 := Real.sqrt_eq_one.mp h1
    simp only [mat] at h2; linarith
  have dGf : ∀ a b, DifferentiableAt ℝ (Gf a b) x := fun a b => diff_of_contDiffOn hU (hbg.bg.smooth a b) hx
  have dT : ∀ a, DifferentiableAt ℝ (fun y => pd a tau y) x := fun a =>
    diff_of_contDiffOn hU (pd_contDiffOn hU hbg.tau_smooth a) hx
  have dP : ∀ a b, DifferentiableAt ℝ (fun y => Gf a b y * pd a tau y * pd b tau y) x := fun a b =>
    ((dGf a b).mul (dT a)).mul (dT b)
  have hprod : ∀ i, (∑ c, ∑ d, pd i (Gf c d) x * pd c tau x * pd d tau x) +
      ∑ c, ∑ d, Gf c d x * (pd i (fun y => pd c tau y) x * pd d tau x + pd c tau x * pd i (fun y => pd d tau y) x) = 0 := by
    intro i
    have h1 : pd i (fun y => ∑ a, ∑ b, Gf a b y * pd a tau y * pd b tau y) x = 0 := by
      rw [pd_congr hU (G := fun _ => (-1 : ℝ)) hq1 hx i]; exact pd_const _ i x
    rw [pd_sum' _ (fun a => DifferentiableAt.fun_sum fun b _ => dP a b)] at h1
    rw [← h1, ← Finset.sum_add_distrib]
    refine Finset.sum_congr rfl fun a _ => ?_
    rw [pd_sum' _ (fun b => dP a b), ← Finset.sum_add_distrib]
    exact Finset.sum_congr rfl fun b _ => (pd_mul3 (dGf a b) (dT a) (dT b) i).symm
  set j := bj Gf tau lam x with hj
  have jQ : j.Q = 1 := hQ x hx
  have jdQ : ∀ a, j.dQ a = 0 := by
    intro a
    have h := hprod a
    unfold Jet.dQ
    rw [show ∑ c, ∑ d, j.dG a c d * j.T1 c * j.T1 d + ∑ c, ∑ d, j.G c d * (j.T2 a c * j.T1 d + j.T1 c * j.T2 a d) = 0 from h]
    simp
  have hnl : ∀ a, j.nl a = -j.T1 a := fun a => by unfold Jet.nl; rw [jQ, div_one]
  have hdnl : ∀ a b, j.dnl a b = -j.T2 a b := fun a b => by unfold Jet.dnl; rw [jQ, jdQ]; simp
  have hGs : ∀ a b, j.G a b = j.G b a := fun a b => hbg.bg.symm a b x hx
  have hdet : det4 j.G ≠ 0 := (hbg.bg.det x hx).ne
  have hgs : ∀ a b, gl j.G a b = gl j.G b a := gl_symm _ hGs
  set up : Fin 4 → ℝ := fun a => ∑ b, j.G a b * j.T1 b with hup
  have hlow' : ∀ d, ∑ a, gl j.G d a * up a = j.T1 d := by
    intro d
    have h1 : ∑ a, gl j.G d a * up a = ∑ b, (∑ a, gl j.G d a * j.G a b) * j.T1 b := by
      simp only [hup, Finset.mul_sum, Finset.sum_mul]
      rw [Finset.sum_comm]
      exact Finset.sum_congr rfl fun b _ => Finset.sum_congr rfl fun a _ => by ring
    rw [h1]; simp [gl_left _ hdet]
  have hlow : ∀ d, ∑ a, up a * gl j.G a d = j.T1 d := fun d => by
    rw [← hlow' d]; exact Finset.sum_congr rfl fun a _ => by rw [hgs a d]; ring
  have key := accel_alg j.G (gl j.G) j.T1 j.T2 (j.dG m) j.dgl hGs
    (fun a b => pd_pd_comm hU hbg.tau_smooth hx a b) m up (fun _ => rfl) hlow hlow' (fun _ _ => rfl) (hprod m)
  unfold Jet.A
  rw [← key]
  refine Finset.sum_congr rfl fun a _ => ?_
  have hnu : j.nu a = -up a := by
    unfold Jet.nu; simp only [hnl, hup, mul_neg, Finset.sum_neg_distrib]
  rw [hnu, hdnl]
  simp only [hnl, Jet.Gm, mul_neg, Finset.sum_neg_distrib]
  ring

theorem screened_is_einstein (Lam mu gam K : ℝ) (hK : K ≠ 0) (hWc : Continuous W) (hFc : Continuous F)
    (hW : HasDerivAt W 0 0) (hW0 : W 0 = 0) (hF : HasDerivAt F dF0 0) (hF0 : F 0 = 0) (hbg : MBg U Gf tau lam0)
    (hf : FluidOK U Gf e r0 v) (hQ : ∀ x ∈ U, FEQ1.Qc Gf tau x = 1) :
    (∀ (δ : BHS1.A7.Var) (Kc : Set X), MVar U δ Kc →
        HasDerivAt (dSA Lam mu gam K W F e Gf tau lam0 r0 v δ) 0 0) ↔
      ∀ x ∈ U, ∀ m n, EinG Gf Lam m n x = 2 * K * Tfl e r0 v Gf m n x := by
  rw [field_equations_matter Lam mu gam K hK hWc hFc hW hW0 hF hF0 hbg hf]
  have hT : ∀ x ∈ U, ∀ m n, TmF mu gam K W F Gf tau lam0 m n x = 0 := by
    intro x hx m n
    have : (bj Gf tau lam0 x).Q = 1 := hQ x hx
    unfold TmF Tm; rw [this, hW0, hF0]; simp
  have hE : ∀ x ∈ U, Etau mu K Gf tau x = 0 := by
    intro x hx
    unfold Etau
    refine Finset.sum_eq_zero fun m _ => ?_
    rw [pd_congr hbg.bg.hU (G := fun _ => (0 : ℝ)) (fun y hy => by unfold clockCur; rw [hQ y hy]; simp) hx m]
    exact pd_const _ m x
  have hP : ∀ x ∈ U, ∀ c, EP gam dF0 Gf tau lam0 c x = 0 := by
    intro x hx c
    unfold FEQ1.EP
    simp [A_zero_of_Q_one hbg hQ hx, lam0]
  exact forall₂_congr fun x hx => ⟨fun h m n => by simpa [hT x hx] using h.1 m n, fun h =>
    ⟨fun m n => by simpa [hT x hx] using h m n, hE x hx, hP x hx⟩⟩

end total

end OPR4
end
