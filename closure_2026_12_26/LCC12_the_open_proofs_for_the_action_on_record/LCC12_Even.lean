import LCC12_Statement
/-! Two facts of plain analysis: a bounded field does not spread evenly over all of space, and a bounded function whose second slopes add up to a positive number times itself is zero. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC12
open LCC1 LCC2 LCC3 LCC4 LCC5 LCC6

lemma parts {χ m : Space → ℝ} (hχ : ContDiff ℝ 1 χ) (cχ : HasCompactSupport χ) (hm : ContDiff ℝ 1 m) (v : Space) :
    Integrable (fun x => χ x * fderiv ℝ m x v) ∧ Integrable (fun x => fderiv ℝ χ x v * m x) ∧ ∫ x, χ x * fderiv ℝ m x v = -∫ x, fderiv ℝ χ x v * m x := by
  have c1 : Continuous fun x => fderiv ℝ m x v := (hm.continuous_fderiv (by simp)).clm_apply continuous_const
  have c2 : Continuous fun x => fderiv ℝ χ x v := (hχ.continuous_fderiv (by simp)).clm_apply continuous_const
  have s2 : HasCompactSupport fun x => fderiv ℝ χ x v := (cχ.fderiv ℝ).comp_left (g := fun l : Space →L[ℝ] ℝ => l v) rfl
  have i1 : Integrable fun x => χ x * fderiv ℝ m x v := (hχ.continuous.mul c1).integrable_of_hasCompactSupport cχ.mul_right
  have i2 : Integrable fun x => fderiv ℝ χ x v * m x := (c2.mul hm.continuous).integrable_of_hasCompactSupport s2.mul_right
  have i3 : Integrable fun x => χ x * m x := (hχ.continuous.mul hm.continuous).integrable_of_hasCompactSupport cχ.mul_right
  exact ⟨i1, i2, integral_mul_fderiv_eq_neg_fderiv_mul_of_integrable i2 i1 i3 (fun x _ => hχ.differentiable (by simp) x) (fun x _ => hm.differentiable (by simp) x)⟩

/-- the spreading of a bounded field does not stay above a number > 0 -/
theorem no_even {l : Space → Space} (h : ∀ i : Fin 3, ContDiff ℝ 1 fun x => l x i) {B c : ℝ} (hB : ∀ x, ‖l x‖ ≤ B) (hc : ∀ x, c ≤ vent l x) : c ≤ 0 := by
  let b : ContDiffBump (0 : Space) := ⟨1, 2, one_pos, one_lt_two⟩
  have χs : ContDiff ℝ 1 (b : Space → ℝ) := b.contDiff
  have χc : HasCompactSupport (b : Space → ℝ) := b.hasCompactSupport
  have J0 : 0 < ∫ x, b x := b.integral_pos
  have iχ : Integrable (b : Space → ℝ) := χs.continuous.integrable_of_hasCompactSupport χc
  let g : Fin 3 → Space → ℝ := fun i x => fderiv ℝ b x (EuclideanSpace.single i 1)
  have gi : ∀ i, Integrable (g i) := fun i => ((χs.continuous_fderiv (by simp)).clm_apply continuous_const).integrable_of_hasCompactSupport
    ((χc.fderiv ℝ).comp_left (g := fun l : Space →L[ℝ] ℝ => l (EuclideanSpace.single i 1)) rfl)
  let S := ∑ i : Fin 3, ∫ x, |g i x|
  have S0 : 0 ≤ S := Finset.sum_nonneg fun i _ => integral_nonneg fun x => abs_nonneg _
  have B0 : 0 ≤ B := (norm_nonneg _).trans (hB 0)
  have key : ∀ R : ℝ, 0 < R → R * (c * ∫ x, b x) ≤ B * S := fun R hR => by
    let m : Fin 3 → Space → ℝ := fun i z => l (R • z) i
    have ms : ∀ i, ContDiff ℝ 1 (m i) := fun i => (h i).comp (contDiff_const_smul R)
    have md : ∀ i z v, fderiv ℝ (m i) z v = R * fderiv ℝ (fun x => l x i) (R • z) v := fun i z v => by
      have d1 := ((h i).differentiable (by simp) (R • z)).hasFDerivAt
      have d2 : HasFDerivAt (fun z : Space => R • z) (R • ContinuousLinearMap.id ℝ Space) z := (hasFDerivAt_id z).const_smul R
      have := (d1.comp z d2).fderiv
      rw [show m i = (fun x => l x i) ∘ fun z => R • z from rfl, this]; simp
    have p := fun i => parts χs χc (ms i) (EuclideanSpace.single i 1)
    have sum : ∀ z, ∑ i, b z * fderiv ℝ (m i) z (EuclideanSpace.single i 1) = b z * (R * vent l (R • z)) := fun z => by
      simp only [vent, md, Finset.mul_sum]
    have is := integrable_finsetSum Finset.univ fun i _ => (p i).1
    simp only [sum] at is
    have e1 : ∫ z, b z * (R * vent l (R • z)) = ∑ i, ∫ z, b z * fderiv ℝ (m i) z (EuclideanSpace.single i 1) := by
      rw [← integral_finsetSum _ fun i _ => (p i).1]
      exact integral_congr_ae (ae_of_all _ fun z => (sum z).symm)
    have lo : R * (c * ∫ x, b x) ≤ ∫ z, b z * (R * vent l (R • z)) := by
      have : R * (c * ∫ x, b x) = ∫ z, b z * (R * c) := by rw [integral_mul_const]; ring
      rw [this]
      exact integral_mono (iχ.mul_const _) is fun z => mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left (hc _) hR.le) b.nonneg
    have hi : ∀ i, ∫ z, b z * fderiv ℝ (m i) z (EuclideanSpace.single i 1) ≤ B * ∫ x, |g i x| := fun i => by
      rw [(p i).2.2, ← integral_neg, ← integral_const_mul]
      refine integral_mono (p i).2.1.neg ((gi i).abs.const_mul B) fun z => ?_
      have a : |m i z| ≤ B := (PiLp.norm_apply_le (l (R • z)) i).trans (hB _)
      have t := neg_le_abs (g i z * m i z)
      rw [abs_mul] at t
      have t2 := mul_le_mul_of_nonneg_left a (abs_nonneg (g i z))
      change -(g i z * m i z) ≤ B * |g i z|
      linarith
    calc _ ≤ _ := lo
      _ = _ := e1
      _ ≤ ∑ i, B * ∫ x, |g i x| := Finset.sum_le_sum fun i _ => hi i
      _ = _ := by rw [← Finset.mul_sum]
  by_contra n
  push Not at n
  have q : 0 < c * ∫ x, b x := mul_pos n J0
  have := key ((B * S + 1) / (c * ∫ x, b x)) (div_pos (by positivity) q)
  rw [div_mul_cancel₀ _ q.ne'] at this
  linarith

/-- where a function of one number is greatest its second slope is not above 0 -/
lemma second_max {g g1 : ℝ → ℝ} {g2 : ℝ} (h1 : ∀ s, HasDerivAt g (g1 s) s) (h2 : HasDerivAt g1 g2 0) (m : ∀ s, g s ≤ g 0) : g2 ≤ 0 := by
  by_contra n
  push Not at n
  have e : deriv g = g1 := funext fun s => (h1 s).deriv
  have lm : IsLocalMax g 0 := Eventually.of_forall m
  have z : g1 0 = 0 := by rw [← e]; exact lm.deriv_eq_zero
  have mn := isLocalMin_of_deriv_deriv_pos (f := g) (x₀ := 0) (by rw [e, h2.deriv]; exact n) (by rw [e]; exact z) (h1 0).continuousAt
  have c : g =ᶠ[𝓝 0] fun _ => g 0 := by filter_upwards [mn] with s hs using le_antisymm (m s) hs
  have c1 : g1 =ᶠ[𝓝 0] fun _ => 0 := by
    filter_upwards [c.eventually_nhds] with s hs
    have := (show g =ᶠ[𝓝 s] fun _ => g 0 from hs).deriv_eq; rw [(h1 s).deriv] at this; simpa using this
  exact n.ne' (h2.unique ((hasDerivAt_const _ _).congr_of_eventuallyEq c1))

/-- the second slopes, summed -/
noncomputable def lap3 (u : Space → ℝ) (x : Space) : ℝ := ∑ i : Fin 3, fderiv ℝ (fun z => fderiv ℝ u z (EuclideanSpace.single i 1)) x (EuclideanSpace.single i 1)

lemma not_above {u : Space → ℝ} (h : ContDiff ℝ 2 u) {K B : ℝ} (hK : 0 < K) (hB : ∀ x, |u x| ≤ B) (e : ∀ x, lap3 u x = K * u x) (x : Space) : u x ≤ 0 := by
  have main : ∀ ε : ℝ, 0 < ε → u x ≤ ε * (6 / K + ‖x‖ ^ 2) := fun ε hε => by
    let w : Space → ℝ := fun z => u z - ε * ‖z‖ ^ 2
    have cw : Continuous w := h.continuous.sub (by fun_prop)
    obtain ⟨x1, hx1⟩ : ∃ x1, ∀ z, w z ≤ w x1 := by
      refine cw.exists_forall_ge' 0 ?_
      have t : Tendsto (fun z : Space => ε * ‖z‖ ^ 2) (cocompact Space) atTop := ((tendsto_pow_atTop two_ne_zero).comp tendsto_norm_cocompact_atTop).const_mul_atTop hε
      filter_upwards [t.eventually_ge_atTop (2 * B)] with z hz
      have a1 := (abs_le.1 (hB z)).2; have a2 := (abs_le.1 (hB 0)).1
      simp only [w, norm_zero]; linarith
    have s2 : ∀ i : Fin 3, fderiv ℝ (fun z => fderiv ℝ u z (EuclideanSpace.single i 1)) x1 (EuclideanSpace.single i 1) ≤ 2 * ε := fun i => by
      obtain ⟨v, hv⟩ : ∃ v : Space, v = EuclideanSpace.single i 1 := ⟨_, rfl⟩
      have nv : ⟪v, v⟫ = 1 := by rw [hv]; simp
      rw [← hv]
      have line : ∀ s : ℝ, HasDerivAt (fun s : ℝ => x1 + s • v) v s := fun s => by simpa using ((hasDerivAt_id s).smul_const v).const_add x1
      have q : ∀ s : ℝ, ‖x1 + s • v‖ ^ 2 = ‖x1‖ ^ 2 + s * (2 * ⟪x1, v⟫) + s ^ 2 := fun s => by
        rw [norm_add_sq_real, real_inner_smul_right, norm_smul, mul_pow, ← real_inner_self_eq_norm_sq v, nv, Real.norm_eq_abs, sq_abs]; ring
      have d1 : ∀ s, HasDerivAt (fun s : ℝ => w (x1 + s • v)) (fderiv ℝ u (x1 + s • v) v - ε * (2 * ⟪x1, v⟫ + 2 * s)) s := fun s => by
        have a := ((h.differentiable (by simp) (x1 + s • v)).hasFDerivAt).comp_hasDerivAt s (line s)
        have b : HasDerivAt (fun s : ℝ => ε * (‖x1‖ ^ 2 + s * (2 * ⟪x1, v⟫) + s ^ 2)) (ε * (2 * ⟪x1, v⟫ + 2 * s)) s := by
          have := ((((hasDerivAt_id s).mul_const (2 * ⟪x1, v⟫)).const_add (‖x1‖ ^ 2)).fun_add ((hasDerivAt_id s).fun_pow 2)).const_mul ε
          refine this.congr_deriv ?_; simp
        refine (a.sub b).congr_of_eventuallyEq (Eventually.of_forall fun s => ?_)
        simp only [w, q, Pi.sub_apply, Function.comp_apply]
      have hv1 : ContDiff ℝ 1 fun z => fderiv ℝ u z v := (h.fderiv_right (m := 1) (by norm_num)).clm_apply contDiff_const
      have d2 : HasDerivAt (fun s : ℝ => fderiv ℝ u (x1 + s • v) v - ε * (2 * ⟪x1, v⟫ + 2 * s)) (fderiv ℝ (fun z => fderiv ℝ u z v) x1 v - ε * 2) 0 := by
        have a := HasFDerivAt.comp_hasDerivAt (f := fun s : ℝ => x1 + s • v) (0 : ℝ) (by rw [zero_smul, add_zero]; exact (hv1.differentiable (by simp) x1).hasFDerivAt) (line 0)
        have b : HasDerivAt (fun s : ℝ => ε * (2 * ⟪x1, v⟫ + 2 * s)) (ε * 2) 0 := by
          have := (((hasDerivAt_id (0 : ℝ)).const_mul 2).const_add (2 * ⟪x1, v⟫)).const_mul ε
          refine this.congr_deriv ?_; simp
        exact a.sub b
      have := second_max d1 d2 fun s => by simpa using hx1 (x1 + s • v)
      linarith
    have l : lap3 u x1 ≤ 6 * ε := by
      unfold lap3; rw [Fin.sum_univ_three]; linarith [s2 0, s2 1, s2 2]
    rw [e] at l
    have a : u x1 ≤ 6 * ε / K := by rw [le_div_iff₀ hK]; linarith
    have b := hx1 x
    simp only [w] at b
    have p : 0 ≤ ε * ‖x1‖ ^ 2 := by positivity
    calc u x ≤ 6 * ε / K + ε * ‖x‖ ^ 2 := by linarith
      _ = _ := by ring
  refine le_of_forall_pos_le_add fun d hd => ?_
  have p : 0 < 6 / K + ‖x‖ ^ 2 := by positivity
  have := main (d / (6 / K + ‖x‖ ^ 2)) (div_pos hd p)
  rw [div_mul_cancel₀ _ p.ne'] at this
  linarith

/-- bounded, and the second slopes add up to K u with K > 0: then u = 0 -/
theorem calm_zero' {u : Space → ℝ} (h : ContDiff ℝ 2 u) {K B : ℝ} (hK : 0 < K) (hB : ∀ x, |u x| ≤ B) (e : ∀ x, lap3 u x = K * u x) (x : Space) : u x = 0 := by
  have a := not_above h hK hB e x
  have b := not_above (u := fun z => -u z) h.neg hK (fun x => by rw [abs_neg]; exact hB x) (fun x => by
    have := e x
    unfold lap3 at this ⊢
    simp only [fderiv_fun_neg, neg_apply, Finset.sum_neg_distrib, this]; ring) x
  linarith
end LCC12
