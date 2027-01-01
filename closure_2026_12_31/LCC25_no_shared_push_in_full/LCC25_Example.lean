import LCC25_NoSharedPush

/-! LCC25, part 6: the setting is not empty. An explicit satellite with smooth, positive charge in any
host's flux, for the plainest energy `|v|²/2`. -/
namespace LCC25
open Finset MeasureTheory Set

/-- the plainest energy, half the square of the flux; its push is the flux itself -/
noncomputable def E2 (v : V) : ℝ := (∑ k, v k ^ 2) / 2

theorem contDiff_E2 : ContDiff ℝ 2 E2 := by
  unfold E2
  exact (ContDiff.sum fun k _ => (contDiff_apply ℝ ℝ k).pow 2).div_const 2

theorem hasFDerivAt_sq (k : Fin 3) (x : V) :
    HasFDerivAt (fun z : V => z k ^ 2) ((2 * x k) • (ContinuousLinearMap.proj k : V →L[ℝ] ℝ)) x := by
  have h := ((ContinuousLinearMap.proj k : V →L[ℝ] ℝ).hasFDerivAt (x := x)).pow 2
  simpa using h

theorem hasFDerivAt_sumsq (x : V) :
    HasFDerivAt (fun z : V => ∑ k, z k ^ 2) (∑ k, (2 * x k) • (ContinuousLinearMap.proj k : V →L[ℝ] ℝ)) x :=
  HasFDerivAt.fun_sum fun k _ => hasFDerivAt_sq k x

theorem sum_proj_single (c : V) (j : Fin 3) :
    (∑ k, c k • (ContinuousLinearMap.proj k : V →L[ℝ] ℝ)) (Pi.single j 1) = c j := by
  simp [Pi.single_apply]

theorem D_E2 (i : Fin 3) (v : V) : D i E2 v = v i := by
  have h : HasFDerivAt E2 ((2 : ℝ)⁻¹ • ∑ k, (2 * v k) • (ContinuousLinearMap.proj k : V →L[ℝ] ℝ)) v := by
    have := (hasFDerivAt_sumsq v).const_mul (2 : ℝ)⁻¹
    refine this.congr_of_eventuallyEq (Filter.Eventually.of_forall fun z => ?_)
    simp [E2]; ring
  unfold D
  rw [h.fderiv, smul_apply, sum_proj_single (fun k => 2 * v k)]
  simp

theorem push_E2 (P : V → V) : push E2 P = P := by
  funext x i; exact D_E2 i (P x)

/-- `1 + |x|²`, Euclid's length -/
noncomputable def s1 (x : V) : ℝ := 1 + ∑ k, x k ^ 2

theorem s1_pos (x : V) : 0 < s1 x := by unfold s1; positivity

theorem norm_sq_le_sumsq (x : V) : ‖x‖ ^ 2 ≤ ∑ k, x k ^ 2 := by
  have h : ‖x‖ ≤ √(∑ k, x k ^ 2) := by
    rw [pi_norm_le_iff_of_nonneg (Real.sqrt_nonneg _)]
    intro i
    rw [Real.norm_eq_abs]
    exact Real.abs_le_sqrt (single_le_sum (f := fun k => x k ^ 2) (fun k _ => sq_nonneg _) (mem_univ i))
  calc ‖x‖ ^ 2 ≤ √(∑ k, x k ^ 2) ^ 2 := by gcongr
    _ = _ := Real.sq_sqrt (by positivity)

/-- powers of `1 + |x|²` and their slopes -/
theorem hasFDerivAt_s1_rpow (r : ℝ) (x : V) :
    HasFDerivAt (fun z => s1 z ^ r)
      ((r * s1 x ^ (r - 1)) • ∑ k, (2 * x k) • (ContinuousLinearMap.proj k : V →L[ℝ] ℝ)) x := by
  have h1 : HasFDerivAt s1 (∑ k, (2 * x k) • (ContinuousLinearMap.proj k : V →L[ℝ] ℝ)) x :=
    (hasFDerivAt_sumsq x).const_add 1
  exact (Real.hasDerivAt_rpow_const (p := r) (Or.inl (s1_pos x).ne')).comp_hasFDerivAt x h1

/-- the flux of a round satellite of charge `4π Q` in the host's flux `P0` -/
noncomputable def roundFlux (Q : ℝ) (P0 : V) (x : V) : V := fun i => P0 i + Q * (s1 x ^ (-3 / 2 : ℝ) * x i)

/-- its charge: smooth, positive, falling off like `1/|x|^5` -/
noncomputable def roundCharge (Q : ℝ) (x : V) : ℝ := 3 * Q * s1 x ^ (-5 / 2 : ℝ)

theorem hasFDerivAt_roundFlux (Q : ℝ) (P0 : V) (i : Fin 3) (x : V) :
    HasFDerivAt (fun z => roundFlux Q P0 z i)
      (Q • (s1 x ^ (-3 / 2 : ℝ) • (ContinuousLinearMap.proj i : V →L[ℝ] ℝ)
        + x i • ((-3 / 2 * s1 x ^ (-3 / 2 - 1 : ℝ)) • ∑ k, (2 * x k) • (ContinuousLinearMap.proj k : V →L[ℝ] ℝ)))) x := by
  have h := ((hasFDerivAt_s1_rpow (-3 / 2) x).mul ((ContinuousLinearMap.proj i : V →L[ℝ] ℝ).hasFDerivAt (x := x)))
  exact (h.const_mul Q).const_add (P0 i)

theorem D_roundFlux (Q : ℝ) (P0 : V) (i j : Fin 3) (x : V) :
    D j (fun z => roundFlux Q P0 z i) x
      = Q * ((if i = j then s1 x ^ (-3 / 2 : ℝ) else 0) - 3 * (x i * x j) * s1 x ^ (-5 / 2 : ℝ)) := by
  unfold D
  rw [(hasFDerivAt_roundFlux Q P0 i x).fderiv]
  simp only [smul_apply, add_apply, sum_proj_single (fun k => 2 * x k), smul_eq_mul,
    ContinuousLinearMap.proj_apply, Pi.single_apply]
  rw [show (-3 / 2 - 1 : ℝ) = -5 / 2 by norm_num]
  split_ifs <;> ring

theorem integrable_s1 : Integrable fun x : V => s1 x ^ (-5 / 2 : ℝ) := by
  have h := integrable_rpow_neg_one_add_norm_sq (E := V) (μ := volume) (r := 5) (by simp; norm_num)
  refine h.mono' ?_ (ae_of_all _ fun x => ?_)
  · have : Continuous fun x : V => s1 x ^ (-5 / 2 : ℝ) := by
      refine Continuous.rpow_const (by unfold s1; fun_prop) fun x => Or.inl (s1_pos x).ne'
    exact this.aestronglyMeasurable
  · rw [Real.norm_of_nonneg (Real.rpow_nonneg (s1_pos x).le _)]
    have h1 : 1 + ‖x‖ ^ 2 ≤ s1 x := by unfold s1; linarith [norm_sq_le_sumsq x]
    rw [show (-5 / 2 : ℝ) = -(5 / 2) by norm_num]
    exact Real.rpow_le_rpow_of_nonpos (by positivity) h1 (by norm_num)

/-- **T5, not empty.** For the energy `|v|²/2`, every host's flux `P0` and every `Q > 0`, the round
satellite meets every line of `Setting`. -/
theorem setting_round (Q : ℝ) (P0 : V) : Setting E2 univ (roundFlux Q P0) (roundCharge Q) P0 |Q| where
  open_U := isOpen_univ
  energy := (contDiff_E2.of_le (by norm_num)).contDiffOn
  values _ := trivial
  value0 := trivial
  flux := differentiable_pi.2 fun i x => (hasFDerivAt_roundFlux Q P0 i x).differentiableAt
  pushes := by
    rw [push_E2]
    exact differentiable_pi.2 fun i x => (hasFDerivAt_roundFlux Q P0 i x).differentiableAt
  source x := by
    simp only [D_roundFlux, Fin.sum_univ_three, ite_true]
    have h1 : s1 x ^ (-3 / 2 : ℝ) = s1 x * s1 x ^ (-5 / 2 : ℝ) := by
      rw [show (-3 / 2 : ℝ) = 1 + -5 / 2 by norm_num, Real.rpow_add (s1_pos x), Real.rpow_one]
    rw [h1]
    unfold roundCharge
    have h2 : s1 x = 1 + (x 0 ^ 2 + x 1 ^ 2 + x 2 ^ 2) := by simp [s1, Fin.sum_univ_three]
    have h3 : s1 x - (x 0 ^ 2 + x 1 ^ 2 + x 2 ^ 2) = 1 := by rw [h2]; ring
    linear_combination (3 * Q * s1 x ^ (-5 / 2 : ℝ)) * h3
  no_curl x i j := by
    rw [push_E2, D_roundFlux, D_roundFlux]
    have : (i = j) = (j = i) := propext eq_comm
    simp only [this, mul_comm (x i)]
  far x hx := by
    have hx0 : 0 < ‖x‖ := by linarith
    have h1 : roundFlux Q P0 x - P0 = (Q * s1 x ^ (-3 / 2 : ℝ)) • x := by
      funext i; simp [roundFlux]; ring
    rw [h1, norm_smul, norm_mul, Real.norm_eq_abs Q, Real.norm_of_nonneg (Real.rpow_nonneg (s1_pos x).le _)]
    have h2 : s1 x ^ (-3 / 2 : ℝ) ≤ (‖x‖ ^ 2) ^ (-3 / 2 : ℝ) := by
      refine Real.rpow_le_rpow_of_nonpos (by positivity) ?_ (by norm_num)
      unfold s1; linarith [norm_sq_le_sumsq x]
    have h3 : (‖x‖ ^ 2) ^ (-3 / 2 : ℝ) = (‖x‖ ^ 3)⁻¹ := by
      rw [← Real.rpow_natCast ‖x‖ 2, ← Real.rpow_mul hx0.le, ← Real.rpow_natCast ‖x‖ 3, ← Real.rpow_neg hx0.le]
      norm_num
    rw [h3] at h2
    calc |Q| * s1 x ^ (-3 / 2 : ℝ) * ‖x‖ ≤ |Q| * (‖x‖ ^ 3)⁻¹ * ‖x‖ := by gcongr
      _ = |Q| / ‖x‖ ^ 2 := by field_simp
  charge := integrable_s1.const_mul _

theorem roundCharge_pos {Q : ℝ} (hQ : 0 < Q) (x : V) : 0 < roundCharge Q x := by
  unfold roundCharge
  have := Real.rpow_pos_of_pos (s1_pos x) (-5 / 2)
  positivity

/-- a positive integrable charge adds up to more than nothing -/
theorem integral_pos_of_pos {ρ : V → ℝ} (hi : Integrable ρ) (hp : ∀ x, 0 < ρ x) : 0 < ∫ x, ρ x := by
  rw [integral_pos_iff_support_of_nonneg (fun x => (hp x).le) hi]
  have : Function.support ρ = univ := by ext x; simp [(hp x).ne']
  rw [this]; simp

/-- **T4 is not empty:** for every host's flux `P0` there are a pull `g0` of the host and a satellite with
positive charge that meet all hypotheses of `no_shared_push`. With `P0 ≠ 0` pull and push are not nil. -/
theorem no_shared_push_not_empty (P0 : V) : ∃ (g0 : V) (Ψ : V → ℝ) (U : Set V) (P : V → V) (ρ : V → ℝ) (K : ℝ),
    Setting Ψ U P ρ P0 K ∧ (0 < ∫ x, ρ x) ∧ (∀ i, g0 i + D i Ψ P0 = 0) ∧ (∀ x, 0 < ρ x) ∧ g0 = -P0 :=
  ⟨-P0, E2, univ, roundFlux 1 P0, roundCharge 1, |1|, setting_round 1 P0,
    integral_pos_of_pos (setting_round 1 P0).charge (roundCharge_pos one_pos),
    fun i => by rw [D_E2]; simp, roundCharge_pos one_pos, rfl⟩

end LCC25
#print axioms LCC25.contDiff_E2
#print axioms LCC25.D_E2
#print axioms LCC25.D_roundFlux
#print axioms LCC25.integrable_s1
#print axioms LCC25.setting_round
#print axioms LCC25.roundCharge_pos
#print axioms LCC25.integral_pos_of_pos
#print axioms LCC25.no_shared_push_not_empty
