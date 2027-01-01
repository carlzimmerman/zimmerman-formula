import LCC25_EveryEnergy

/-! LCC25, part 17: laws that depend on the length of the flux only, `Ψ = W(|P|)`, as on record. If `W`
rises and its slope rises at the host's flux, part 16 applies. -/
namespace LCC25
open Finset MeasureTheory Set Filter Topology

theorem len_sq (v : V) : len v ^ 2 = dot v v := by
  unfold len dot
  rw [Real.sq_sqrt (by positivity)]
  exact sum_congr rfl fun k _ => by ring

theorem len_pos {v : V} (h : v ≠ 0) : 0 < len v := by
  have h1 := dot_self_pos h
  rw [← len_sq] at h1
  have h2 : 0 ≤ len v := Real.sqrt_nonneg _
  exact lt_of_le_of_ne h2 fun h3 => by rw [← h3] at h1; norm_num at h1

/-- the inner product as a linear map of both triples -/
noncomputable def dotLL : V →L[ℝ] V →L[ℝ] ℝ :=
  ∑ k, (ContinuousLinearMap.proj k : V →L[ℝ] ℝ).smulRight (ContinuousLinearMap.proj k : V →L[ℝ] ℝ)

theorem dotLL_apply (v : V) : dotLL v = dotL v := by
  unfold dotLL dotL
  rw [_root_.sum_apply]; rfl

theorem contDiffAt_len {n : WithTop ℕ∞} {v : V} (h : v ≠ 0) : ContDiffAt ℝ n len v := by
  have h1 : ContDiffAt ℝ n (fun v : V => ∑ i, v i ^ 2) v :=
    (ContDiff.sum fun k _ => (contDiff_apply ℝ ℝ k).pow 2).contDiffAt
  refine h1.sqrt ?_
  have h2 := len_pos h
  have h3 := len_sq v
  have h4 : (∑ i, v i ^ 2) = len v ^ 2 := by rw [h3]; exact sum_congr rfl fun k _ => by ring
  rw [h4]; positivity

/-- the slope of the length -/
theorem hasFDerivAt_len {v : V} (h : v ≠ 0) : HasFDerivAt len ((len v)⁻¹ • dotL v) v := by
  have h1 : HasFDerivAt (fun z : V => ∑ k, z k ^ 2) (∑ k, (2 * v k) • (ContinuousLinearMap.proj k : V →L[ℝ] ℝ)) v :=
    hasFDerivAt_sumsq v
  have h2 := len_pos h
  have h4 : (∑ i, v i ^ 2) = len v ^ 2 := by rw [len_sq]; exact sum_congr rfl fun k _ => by ring
  have h5 := h1.sqrt (by rw [h4]; positivity)
  refine h5.congr_fderiv ?_
  apply ContinuousLinearMap.ext
  intro u
  have h6 : √(∑ i, v i ^ 2) = len v := rfl
  rw [h6, smul_apply, smul_apply, dotL_apply, _root_.sum_apply]
  simp only [smul_apply, ContinuousLinearMap.proj_apply, smul_eq_mul, dot, mul_sum]
  refine sum_congr rfl fun k _ => ?_
  field_simp

/-- **Laws of the length of the flux.** If near the host's flux the energy is `W(|P|)`, `W` three times
continuously differentiable, rising and with a rising slope, then part 16 applies. The push is then
`W'(|P|)` along the flux. -/
theorem stiff_of_law {Ψ : V → ℝ} {W : ℝ → ℝ} {P0 : V} (hP : P0 ≠ 0) (hΨ : Ψ =ᶠ[𝓝 P0] fun v => W (len v))
    (hW : ContDiffAt ℝ 3 W (len P0)) (h1 : 0 < deriv W (len P0)) (h2 : 0 < deriv (deriv W) (len P0)) :
    ContDiffAt ℝ 3 Ψ P0 ∧ (∃ m : ℝ, 0 < m ∧ ∀ v, m * ‖v‖ ^ 2 ≤ fderiv ℝ (fderiv ℝ Ψ) P0 v v) ∧
      ∀ i, D i Ψ P0 = deriv W (len P0) * (P0 i / len P0) := by
  have p0 := len_pos hP
  set p := len P0 with hp
  have c3 : ContDiffAt ℝ 3 Ψ P0 := (hW.comp P0 (contDiffAt_len hP)).congr_of_eventuallyEq hΨ
  -- the first slope, near `P0`
  have first : ∀ᶠ v in 𝓝 P0, fderiv ℝ Ψ v = (deriv W (len v) / len v) • dotL v := by
    have e1 : ∀ᶠ v in 𝓝 P0, ContDiffAt ℝ 3 W (len v) :=
      (contDiffAt_len (n := 3) hP).continuousAt.eventually (hW.eventually (by simp))
    have e2 : ∀ᶠ v in 𝓝 P0, v ≠ 0 := isOpen_ne.eventually_mem hP
    filter_upwards [e1, e2, hΨ.eventuallyEq_nhds] with v h3 h4 h5
    have h6 := (h3.differentiableAt (by norm_num)).hasDerivAt.comp_hasFDerivAt v (hasFDerivAt_len h4)
    rw [h5.fderiv_eq, show (fun v => W (len v)) = W ∘ len from rfl, h6.fderiv, smul_smul]; rfl
  have dW : HasDerivAt (deriv W) (deriv (deriv W) p) p := by
    have h3 : ContDiffAt ℝ 2 (fun x => fderiv ℝ W x 1) p := (hW.fderiv_right (m := 2) (by norm_num)).clm_apply contDiffAt_const
    have h4 : (fun x => fderiv ℝ W x 1) = deriv W := by funext x; exact fderiv_apply_one_eq_deriv
    rw [h4] at h3
    exact (h3.differentiableAt (by norm_num)).hasDerivAt
  have dc := (dW.div (hasDerivAt_id p) p0.ne').comp_hasFDerivAt P0 (hasFDerivAt_len hP)
  have hl : HasFDerivAt (fun v : V => dotL v) dotLL P0 := by
    have : (fun v : V => dotL v) = ⇑dotLL := by funext v; exact (dotLL_apply v).symm
    rw [this]; exact ContinuousLinearMap.hasFDerivAt _
  have second' := (dc.smul hl).congr_of_eventuallyEq (f₁ := fderiv ℝ Ψ) first
  refine ⟨c3, ⟨min (deriv W p / p) (deriv (deriv W) p), lt_min (div_pos h1 p0) h2, fun u => ?_⟩, fun i => ?_⟩
  · rw [second'.fderiv]
    simp only [add_apply, smul_apply, ContinuousLinearMap.smulRight_apply, dotLL_apply, dotL_apply, smul_eq_mul,
      Function.comp_apply, Pi.div_apply, id]
    set a := deriv W p
    set b := deriv (deriv W) p
    have cs : dot P0 u ^ 2 ≤ p ^ 2 * dot u u := by
      rw [hp, len_sq]
      have := Finset.sum_mul_sq_le_sq_mul_sq univ P0 u
      unfold dot
      calc _ ≤ _ := this
        _ = _ := by congr 1 <;> exact sum_congr rfl fun k _ => by ring
    have nu : ‖u‖ ^ 2 ≤ dot u u := (norm_sq_le_sumsq u).trans (le_of_eq (sum_congr rfl fun k _ => by ring))
    set t := dot P0 u ^ 2 / p ^ 2 with ht
    have t0 : 0 ≤ t := by positivity
    have t1 : t ≤ dot u u := by rw [ht, div_le_iff₀ (by positivity)]; linarith
    have e : a / len P0 * dot u u + (b * len P0 - a * 1) / len P0 ^ 2 * ((len P0)⁻¹ * dot P0 u) * dot P0 u
        = a / p * (dot u u - t) + b * t := by
      rw [ht, ← hp]; field_simp; ring
    have m1 : min (a / p) b ≤ a / p := min_le_left _ _
    have m2 : min (a / p) b ≤ b := min_le_right _ _
    have m0 : 0 < min (a / p) b := lt_min (div_pos h1 p0) h2
    calc min (a / p) b * ‖u‖ ^ 2 ≤ min (a / p) b * dot u u := by gcongr
      _ = min (a / p) b * (dot u u - t) + min (a / p) b * t := by ring
      _ ≤ a / p * (dot u u - t) + b * t := by
          gcongr
      _ = _ := by rw [← e]
  · have h3 := first.self_of_nhds
    unfold D
    rw [h3, smul_apply, dotL_apply, dot_single, smul_eq_mul]; ring

/-- the energy of the push `P/(1-P)` along the flux, in units of `a0`: the law at rest on record, above its
threshold -/
noncomputable def recordEnergy (p : ℝ) : ℝ := -p - Real.log (1 - p)

theorem recordEnergy_facts {p : ℝ} (h : p < 1) : ContDiffAt ℝ 3 recordEnergy p ∧
    deriv recordEnergy p = p / (1 - p) ∧ deriv (deriv recordEnergy) p = 1 / (1 - p) ^ 2 := by
  have h0 : (1 : ℝ) - p ≠ 0 := by linarith
  have d (q : ℝ) (hq : q < 1) : HasDerivAt recordEnergy (q / (1 - q)) q := by
    have h1 : (1 : ℝ) - q ≠ 0 := by linarith
    have := (hasDerivAt_id q).fun_neg.fun_sub (((hasDerivAt_id q).const_sub 1).log h1)
    refine this.congr_deriv ?_
    simp only [id]; field_simp; ring
  have near : deriv recordEnergy =ᶠ[𝓝 p] fun q => q / (1 - q) := by
    filter_upwards [(isOpen_gt' (1 : ℝ)).mem_nhds h] with q hq using (d q hq).deriv
  refine ⟨?_, (d p h).deriv, ?_⟩
  · exact contDiffAt_id.neg.sub ((contDiffAt_const.sub contDiffAt_id).log h0)
  · rw [near.deriv_eq]
    have := (hasDerivAt_id p).fun_div ((hasDerivAt_id p).const_sub 1) h0
    rw [show (fun q : ℝ => q / (1 - q)) = fun q => id q / (1 - id q) from rfl, this.deriv]
    simp only [id]; field_simp; ring

/-- **The law at rest on record is covered, and not in an empty way.** Let the energy near the host's flux
be the one of the push `P/(1-P)`, as it is above the threshold; the host's flux is between nil and 1, in
units of `a0`. Then there is a satellite with charge positive everywhere that meets all hypotheses of
`no_shared_push`, with the host's pull `g0 = -P0/(1-|P0|)`. -/
theorem record_law_not_empty {Ψ : V → ℝ} {P0 : V} (hP : P0 ≠ 0) (h1 : len P0 < 1)
    (hΨ : Ψ =ᶠ[𝓝 P0] fun v => recordEnergy (len v)) :
    ∃ (g0 : V) (U : Set V) (P : V → V) (ρ : V → ℝ) (K : ℝ),
      Setting Ψ U P ρ P0 K ∧ (0 < ∫ x, ρ x) ∧ (∀ i, g0 i + D i Ψ P0 = 0) ∧ (∀ x, 0 < ρ x) ∧
        ∀ i, g0 i = -(P0 i / (1 - len P0)) := by
  have p0 := len_pos hP
  obtain ⟨f1, f2, f3⟩ := recordEnergy_facts h1
  have q0 : 0 < 1 - len P0 := by linarith
  obtain ⟨c, ⟨m, hm, stiff⟩, slope⟩ := stiff_of_law hP hΨ f1 (by rw [f2]; positivity) (by rw [f3]; positivity)
  obtain ⟨g0, U, P, ρ, K, a1, a2, a3, a4, a5⟩ := no_shared_push_not_empty_for c hm stiff
  refine ⟨g0, U, P, ρ, K, a1, a2, a3, a4, fun i => ?_⟩
  have := a3 i
  rw [slope i, f2] at this
  have e : len P0 / (1 - len P0) * (P0 i / len P0) = P0 i / (1 - len P0) := by field_simp
  rw [e] at this
  linarith

end LCC25
#print axioms LCC25.hasFDerivAt_len
#print axioms LCC25.stiff_of_law
#print axioms LCC25.recordEnergy_facts
#print axioms LCC25.record_law_not_empty
