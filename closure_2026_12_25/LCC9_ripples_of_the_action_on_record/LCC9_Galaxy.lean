import LCC9_Law
import LCC9_Box
import LCC1_Tools
/-! Q4: a whole galaxy at rest costs least. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC9
open LCC1 LCC2 LCC3

/-! ### fields that do not change in time -/
abbrev up (x : Space) : Event := Fin.cons 0 fun i => x i
lemma place_up (x : Space) : place (up x) = x := by ext i; simp [place, up]
lemma up_cont : Continuous up := continuous_pi fun c => by
  refine Fin.cases ?_ (fun i => ?_) c
  · simpa [up] using continuous_const
  · simpa [up] using (EuclideanSpace.proj i : Space →L[ℝ] ℝ).continuous
noncomputable def pl : Event →L[ℝ] Space := LinearMap.toContinuousLinearMap ⟨⟨place, fun a b => by ext i; simp [place]⟩, fun r a => by ext i; simp [place]⟩
lemma pl_eq (e : Event) : pl e = place e := rfl
lemma pl_unit (i : Fin 3) : pl (Pi.single i.succ 1) = EuclideanSpace.single i 1 := by
  rw [pl_eq]; ext k; simp [place, Pi.single_apply, Fin.succ_inj]
lemma flat_cd {T : Space → ℝ} (h : ContDiff ℝ ∞ T) : ContDiff ℝ ∞ fun e => T (place e) := h.comp pl.contDiff
lemma flat_D {f : Space → ℝ} {e : Event} (h : DifferentiableAt ℝ f (place e)) (i : Fin 3) : D i.succ (fun e => f (place e)) e = fderiv ℝ f (place e) (EuclideanSpace.single i 1) := by
  have q : HasFDerivAt (fun e => f (place e)) ((fderiv ℝ f (place e)).comp pl) e := h.hasFDerivAt.comp e pl.hasFDerivAt
  unfold D; rw [q.fderiv, ContinuousLinearMap.comp_apply, pl_unit]
lemma grad_at (f : Space → ℝ) (x : Space) (i : Fin 3) : gradient f x i = fderiv ℝ f x (EuclideanSpace.single i 1) := by
  have h : ⟪gradient f x, EuclideanSpace.single i 1⟫ = fderiv ℝ f x (EuclideanSpace.single i 1) := by
    unfold gradient; exact InnerProductSpace.toDual_symm_apply
  rw [← h, real_inner_comm, EuclideanSpace.inner_single_left]; simp
lemma flat_grad {T : Space → ℝ} (h : ContDiff ℝ ∞ T) (e : Event) : grad (fun e => T (place e)) e = gradient T (place e) := by
  ext i; rw [grad_at]; exact flat_D ((h.differentiable (by simp)) _) i

lemma dotg (x y : Space) : ⟪x, y⟫ = ∑ i : Fin 3, x i * y i := by simp [PiLp.inner_apply, mul_comm]

/-- Lipschitz potential, flux that brings no charge anywhere: nothing in the sum -/
lemma no_work {Y : Space → ℝ} {K : NNReal} (hY : LipschitzWith K Y) {V : Space → Space} (hV : Par.Test V) (h0 : ∀ x, ∑ i : Fin 3, fderiv ℝ (fun z => V z i) x (EuclideanSpace.single i 1) = 0) :
    ∫ x, ⟪gradient Y x, V x⟫ = 0 := by
  have Vi : ∀ i : Fin 3, ContDiff ℝ ∞ fun z => V z i := fun i => contDiff_euclidean.1 hV.1 i
  have Si : ∀ i : Fin 3, HasCompactSupport fun z => V z i := fun i => hV.2.comp_left (g := fun v : Space => v i) rfl
  have Li : ∀ i : Fin 3, ∃ C, LipschitzWith C fun z => V z i := fun i => ((Vi i).of_le one_le_inf).lipschitzWith_of_hasCompactSupport (Si i) (by simp)
  have dI : ∀ i : Fin 3, Continuous fun x => fderiv ℝ (fun z => V z i) x (EuclideanSpace.single i 1) := fun i => ((Vi i).continuous_fderiv (by simp)).clm_apply continuous_const
  have cS : ∀ i : Fin 3, HasCompactSupport fun x => fderiv ℝ (fun z => V z i) x (EuclideanSpace.single i 1) := fun i => (Si i).fderiv_apply ℝ _
  have part : ∀ i : Fin 3, ∫ x, lineDeriv ℝ Y x (EuclideanSpace.single i 1) * V x i = -∫ x, fderiv ℝ (fun z => V z i) x (EuclideanSpace.single i 1) * Y x := fun i => by
    obtain ⟨C, hC⟩ := Li i
    rw [hY.integral_lineDeriv_mul_eq hC (Si i), ← integral_neg]
    refine integral_congr_ae (ae_of_all _ fun x => ?_)
    have d := (Vi i).differentiable (by simp) x
    simp only [d.lineDeriv_eq_fderiv, map_neg, neg_mul]
  have iY : ∀ i : Fin 3, Integrable fun x => fderiv ℝ (fun z => V z i) x (EuclideanSpace.single i 1) * Y x := fun i => ((dI i).mul hY.continuous).integrable_of_hasCompactSupport (cS i).mul_right
  have iV : ∀ i : Fin 3, Integrable fun x => lineDeriv ℝ Y x (EuclideanSpace.single i 1) * V x i := fun i => by
    have m : Measurable fun x => lineDeriv ℝ Y x (EuclideanSpace.single i 1) := measurable_lineDeriv hY.continuous
    refine ((Vi i).continuous.integrable_of_hasCompactSupport (Si i)).bdd_mul m.aestronglyMeasurable (c := K * ‖(EuclideanSpace.single i 1 : Space)‖) (ae_of_all _ fun x => ?_)
    exact norm_lineDeriv_le_of_lipschitz ℝ hY
  have e1 : (fun x => ⟪gradient Y x, V x⟫) =ᵐ[volume] fun x => ∑ i : Fin 3, lineDeriv ℝ Y x (EuclideanSpace.single i 1) * V x i := by
    filter_upwards [hY.ae_differentiableAt] with x hx
    rw [dotg]
    exact Finset.sum_congr rfl fun i _ => by rw [grad_at, hx.lineDeriv_eq_fderiv]
  rw [integral_congr_ae e1, integral_finsetSum _ fun i _ => iV i, Finset.sum_congr rfl fun i _ => part i, Finset.sum_neg_distrib, ← integral_finsetSum _ fun i _ => iY i]
  simp only [← Finset.sum_mul, h0, zero_mul, integral_zero, neg_zero]

/-- bounded, measurable, nothing outside a bounded piece: it can be summed -/
lemma sums {f : Space → ℝ} (hf : Measurable f) {K : Set Space} (hK : IsCompact K) (h0 : ∀ x ∉ K, f x = 0) {B : ℝ} (hB : ∀ x, |f x| ≤ B) : Integrable f := by
  rw [← integrableOn_iff_integrable_of_support_subset (s := K) fun x hx => by by_contra k; exact hx (h0 x k)]
  exact Measure.integrableOn_of_bounded hK.measure_lt_top.ne hf.aestronglyMeasurable (M := B) (ae_of_all _ hB)

lemma size_up {F : Rip} {e : Event} (h : ‖grad F.T e‖ < 1) : ‖F.P e‖ ≤ size F e ∧ size F e ≤ ‖F.P e‖ / root F e := by
  have k : 0 < 1 - ‖grad F.T e‖ ^ 2 := by nlinarith [norm_nonneg (grad F.T e)]
  have r0 : 0 < root F e := Real.sqrt_pos.2 k
  have r2 : root F e ^ 2 = 1 - ‖grad F.T e‖ ^ 2 := Real.sq_sqrt k.le
  have q : ⟪F.P e, grad F.T e⟫ ^ 2 ≤ (‖F.P e‖ * ‖grad F.T e‖) ^ 2 := by rw [← sq_abs]; exact pow_le_pow_left₀ (abs_nonneg _) (abs_real_inner_le_norm (F.P e) (grad F.T e)) 2
  unfold size
  constructor
  · rw [le_div_iff₀ r0]; refine Real.le_sqrt_of_sq_le ?_
    rw [mul_pow, r2]; nlinarith
  · refine div_le_div_of_nonneg_right ?_ r0.le
    refine (Real.sqrt_le_sqrt (sub_le_self _ (sq_nonneg _))).trans (Real.sqrt_sq (norm_nonneg _)).le

theorem q4 : Q4 := by
  intro c lam Y0 T P0 V hl hY hP hB hw hV hV0 hT hT0 ht
  obtain ⟨K, hY⟩ := hY; obtain ⟨B, hB⟩ := hB; obtain ⟨t0, hT0⟩ := hT0
  have B0 : 0 ≤ B := (norm_nonneg _).trans (hB 0)
  have hG := c.hG; have hpi := Real.pi_pos; have he := c.he
  let F : Rip := ⟨fun e => T (place e), 0, fun e => P0 (place e) + V (place e)⟩
  let F0 : Rip := ⟨fun e => T (place e), 0, 0⟩
  have fT := flat_cd hT
  have gT : ∀ x, grad F.T (up x) = gradient T x := fun x => by rw [show grad F.T (up x) = _ from flat_grad hT _, place_up]
  have rT : ∀ x, root F (up x) = √(1 - ‖gradient T x‖ ^ 2) := fun x => by unfold root; rw [gT]
  have tl : ∀ x, ‖grad F.T (up x)‖ < 1 := fun x => by rw [gT]; exact ht x
  -- the bounded piece of space outside which nothing is changed
  have dT : gradient T = gradient fun x => T x - t0 := funext fun x => by unfold gradient; rw [fderiv_sub_const]
  let S : Set Space := tsupport V ∪ tsupport fun x => T x - t0
  have hS : IsCompact S := hV.2.isCompact.union hT0.isCompact
  have oV : ∀ x ∉ S, V x = 0 := fun x hx => image_eq_zero_of_notMem_tsupport fun k => hx (Or.inl k)
  have nT : ∀ x ∉ S, T =ᶠ[𝓝 x] fun _ => t0 := fun x hx => by
    have : (fun x => T x - t0) =ᶠ[𝓝 x] 0 := notMem_tsupport_iff_eventuallyEq.1 fun k => hx (Or.inr k)
    exact this.mono fun z hz => sub_eq_zero.1 hz
  have oT : ∀ x ∉ S, gradient T x = 0 := fun x hx => by unfold gradient; rw [(nT x hx).fderiv_eq]; simp
  have cgT : Continuous (gradient T) := (InnerProductSpace.toDual ℝ Space).symm.continuous.comp (hT.continuous_fderiv (by simp))
  have crT : Continuous fun x => √(1 - ‖gradient T x‖ ^ 2) := (continuous_const.sub (cgT.norm.pow 2)).sqrt
  have rp : ∀ x, 0 < √(1 - ‖gradient T x‖ ^ 2) := fun x => Real.sqrt_pos.2 (by nlinarith [ht x, norm_nonneg (gradient T x)])
  -- the spreading: smooth, nothing outside
  have cth : Continuous fun x => theta F0 (up x) := by
    have cD : ∀ i : Fin 3, ContDiff ℝ ∞ (D i.succ F0.T) := fun i => (fT.fderiv_right (m := ∞) (by simp)).clm_apply contDiff_const
    have cg : ContDiff ℝ ∞ (grad F0.T) := contDiff_euclidean.2 cD
    have pg : ∀ e, 0 < 1 - ‖grad F0.T e‖ ^ 2 := fun e => by
      have := ht (place e); rw [← flat_grad hT e] at this; nlinarith [norm_nonneg (grad F0.T e)]
    have cr : ContDiff ℝ ∞ fun e => (root F0 e)⁻¹ := ((contDiff_const.sub (cg.norm_sq ℝ)).sqrt fun e => (pg e).ne').inv fun e => (Real.sqrt_pos.2 (pg e)).ne'
    have cv : ∀ i : Fin 3, ContDiff ℝ ∞ fun z => ((root F0 z)⁻¹ • grad F0.T z) i := fun i => cr.mul (cD i)
    have : Continuous fun e => ∑ i : Fin 3, D i.succ (fun z => ((root F0 z)⁻¹ • grad F0.T z) i) e := continuous_finsetSum _ fun i _ => ((cv i).continuous_fderiv (by simp)).clm_apply continuous_const
    exact this.comp up_cont
  have oth : ∀ x ∉ S, theta F0 (up x) = 0 := fun x hx => by
    have n : ∀ᶠ e in 𝓝 (up x), T (place e) = t0 := by
      have c1 : Tendsto place (𝓝 (up x)) (𝓝 x) := by have := pl.continuous.tendsto (up x); rwa [pl_eq, place_up] at this
      exact c1.eventually (nT x hx)
    have g : ∀ᶠ e in 𝓝 (up x), grad F0.T e = 0 := n.eventually_nhds.mono fun e he => by
      ext i; show D i.succ (fun e => T (place e)) e = 0
      unfold D; rw [Filter.EventuallyEq.fderiv_eq (f := fun _ => t0) he]; simp
    unfold theta spread; refine Finset.sum_eq_zero fun i _ => ?_
    unfold D; rw [Filter.EventuallyEq.fderiv_eq (f := fun _ => (0 : ℝ)) (g.mono fun e he => by simp [he])]; simp
  have ith : Integrable fun x => theta F0 (up x) ^ 2 := by
    refine (cth.pow 2).integrable_of_hasCompactSupport (HasCompactSupport.intro hS fun x hx => ?_)
    simp only [Pi.pow_apply]; rw [oth x hx]; simp
  -- the flux
  have cV := hV.1.continuous
  obtain ⟨Bv, hBv⟩ := hV.2.exists_bound_of_continuous cV
  have Bv0 : 0 ≤ Bv := (norm_nonneg _).trans (hBv 0)
  have wB : ∀ x, ‖c.w (P0 x)‖ ≤ c.slope B := fun x => by
    have n : ‖c.w (P0 x)‖ ≤ c.slope ‖P0 x‖ := by
      have s0 : 0 ≤ c.slope ‖P0 x‖ := by
        rcases le_total ‖P0 x‖ (door c) with h | h
        · rw [slope_under c h]
        · have := steep c le_rfl h; rw [slope_door] at this
          have k : 0 ≤ 4 * Real.pi * c.G / (1 + c.eps) * (‖P0 x‖ - door c) := mul_nonneg (div_nonneg (fpg c).le (by linarith)) (sub_nonneg.2 h)
          linarith
      unfold Par.w; rw [norm_smul, norm_div, norm_norm, Real.norm_of_nonneg s0]
      by_cases z : ‖P0 x‖ = 0
      · rw [z, mul_zero]; rw [z] at s0; exact s0
      · rw [div_mul_cancel₀ _ z]
    refine n.trans ?_
    rcases le_total ‖P0 x‖ (door c) with h | h
    · rw [slope_under c h]
      rcases le_total B (door c) with h' | h'
      · rw [slope_under c h']
      · have := steep c le_rfl h'; rw [slope_door] at this
        have k : 0 ≤ 4 * Real.pi * c.G / (1 + c.eps) * (B - door c) := mul_nonneg (div_nonneg (fpg c).le (by linarith)) (sub_nonneg.2 h')
        linarith
    · have := steep c h (hB x)
      have k : 0 ≤ 4 * Real.pi * c.G / (1 + c.eps) * (B - ‖P0 x‖) := mul_nonneg (div_nonneg (fpg c).le (by linarith)) (sub_nonneg.2 (hB x))
      linarith
  have mw : Measurable fun x => c.w (P0 x) := by
    unfold Par.w; exact ((c.slope_cont.measurable.comp hP.norm).div hP.norm).smul hP
  have iw : Integrable fun x => ⟪c.w (P0 x), V x⟫ := int_inner mw wB (cV.integrable_of_hasCompactSupport hV.2)
  have zw : ∫ x, ⟪c.w (P0 x), V x⟫ = 0 := by
    rw [← no_work hY hV hV0]; exact integral_congr_ae (hw.mono fun x hx => by simp only [hx])
  -- how strongly the flux is held: measurable and bounded
  have hb : ∀ p, 0 ≤ p → max 0 (hold c p) ≤ 4 * Real.pi * c.G / (1 + c.eps) := fun p hp => by
    have k0 : 0 < 4 * Real.pi * c.G / (1 + c.eps) := div_pos (fpg c) (by linarith)
    refine max_le k0.le ?_
    unfold hold
    refine mul_le_of_le_one_right k0.le ?_
    rcases hp.eq_or_lt with h | h
    · rw [← h, div_zero]; exact zero_le_one
    · rw [div_le_one h]; linarith [door_pos c]
  have ih : Integrable fun x => max 0 (hold c ‖P0 x‖) / 2 * ‖V x‖ ^ 2 := by
    refine sums ?_ hS (fun x hx => by rw [oV x hx]; simp) (B := 4 * Real.pi * c.G / (1 + c.eps) / 2 * Bv ^ 2) fun x => ?_
    · have : Measurable fun x => hold c ‖P0 x‖ := by unfold hold; exact ((hP.norm.sub_const _).div hP.norm).const_mul _
      exact ((measurable_const.max this).div_const 2).mul (cV.norm.pow 2).measurable
    · have m0 : 0 ≤ max 0 (hold c ‖P0 x‖) := le_max_left _ _
      rw [abs_of_nonneg (by positivity)]
      exact mul_le_mul (div_le_div_of_nonneg_right (hb _ (norm_nonneg _)) (by norm_num)) (pow_le_pow_left₀ (norm_nonneg _) (hBv x) 2) (by positivity) (div_nonneg (m0.trans (hb _ (norm_nonneg (P0 x)))) (by norm_num))
  -- the push's energy: measurable, bounded, nothing outside
  have szx : ∀ x, size F (up x) = √(‖P0 x + V x‖ ^ 2 - ⟪P0 x + V x, gradient T x⟫ ^ 2) / √(1 - ‖gradient T x‖ ^ 2) := fun x => by
    unfold size; rw [rT, gT]; simp only [F, place_up]
  obtain ⟨r0, hr0, hr⟩ : ∃ r0 : ℝ, 0 < r0 ∧ ∀ x, r0 ≤ √(1 - ‖gradient T x‖ ^ 2) := by
    rcases S.eq_empty_or_nonempty with z | z
    · exact ⟨1, one_pos, fun x => by rw [oT x (by rw [z]; exact notMem_empty x)]; simp⟩
    · obtain ⟨x1, _, h1⟩ := hS.exists_isMinOn z crT.continuousOn
      refine ⟨min 1 √(1 - ‖gradient T x1‖ ^ 2), lt_min one_pos (rp x1), fun x => ?_⟩
      by_cases hx : x ∈ S
      · exact (min_le_right _ _).trans (h1 hx)
      · rw [oT x hx]; simp
  have iW : Integrable fun x => c.W (size F (up x)) - c.W ‖P0 x‖ := by
    refine sums ?_ hS (fun x hx => ?_) (B := c.W ((B + Bv) / r0) + c.W B) fun x => ?_
    · simp only [szx]
      have m1 : Measurable fun x => P0 x + V x := hP.add cV.measurable
      exact (c.W_cont.measurable.comp ((((m1.norm.pow_const 2).sub ((m1.inner cgT.measurable).pow_const 2)).sqrt).div crT.measurable)).sub (c.W_cont.measurable.comp hP.norm)
    · rw [szx, oV x hx, oT x hx]; simp
    · have s1 : size F (up x) ≤ (B + Bv) / r0 := by
        refine (size_up (tl x)).2.trans ?_
        rw [rT]; simp only [F, place_up]
        exact div_le_div₀ (by linarith) ((norm_add_le _ _).trans (add_le_add (hB x) (hBv x))) hr0 (hr x)
      have a1 := W_mono c s1; have a2 := W_mono c (hB x)
      have b1 := W_nonneg c (size F (up x)); have b2 := W_nonneg c ‖P0 x‖
      rw [abs_le]; constructor <;> linarith
  -- place by place
  have ca : ∀ x, costAt c lam T (fun x => P0 x + V x) x - c.W ‖P0 x‖ = (c.W (size F (up x)) - c.W ‖P0 x‖) + lam / (16 * Real.pi * c.G) * theta F0 (up x) ^ 2 := fun x => by
    have : costAt c lam T (fun x => P0 x + V x) x = c.W (size F (up x)) + lam / (16 * Real.pi * c.G) * theta F0 (up x) ^ 2 := rfl
    rw [this]; ring
  have pt : ∀ x, max 0 (hold c ‖P0 x‖) / 2 * ‖V x‖ ^ 2 + lam / (16 * Real.pi * c.G) * theta F0 (up x) ^ 2 + ⟪c.w (P0 x), V x⟫ ≤ costAt c lam T (fun x => P0 x + V x) x - c.W ‖P0 x‖ := fun x => by
    have h1 := W_hold' c (P0 x) (P0 x + V x)
    rw [add_sub_cancel_left] at h1
    have h2 := W_mono c (size_up (tl x)).1
    simp only [F, place_up] at h2
    rw [ca]; linarith
  have il := ih.add (ith.const_mul (lam / (16 * Real.pi * c.G)))
  have ir : Integrable fun x => costAt c lam T (fun x => P0 x + V x) x - c.W ‖P0 x‖ := by simp only [ca]; exact iW.add (ith.const_mul _)
  have m := integral_mono (il.add iw) ir pt
  have s := integral_add il iw
  rw [zw, add_zero] at s
  exact le_trans (le_of_eq s.symm) m
end LCC9
