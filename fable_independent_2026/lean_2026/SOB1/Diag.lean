import SOB1.Direct
import Mathlib.Analysis.Normed.Operator.Compact.Basic

/-!
# SOB1.Diag — diagonal operators on l^2: Poincare (T5) and Rellich (T6)

The embedding H^1_0 -> L^2 in gradient coordinates a_k = sqrt(lambda_k) c_k is the diagonal operator
J a = (lambda_k^-1/2 a_k)_k. With lambda_k >= lambda_min > 0:
* `diag_norm_le`, `poincare_l2`: ||J a|| <= lambda_min^-1/2 ||a|| (Poincare, T5 in coefficient form);
* `diag_finite_compact`: finite-support diagonal operators are compact (sums of rank-one maps);
* `rellich_l2`: if every sublevel set {k : lambda_k <= M} is finite, J is a COMPACT operator, as the operator-norm
  limit of its finite truncations J_M with ||J - J_M|| <= M^-1/2 (T6 in coefficient form).
-/

open Filter Topology

namespace SOB1

variable {ι : Type*}

theorem sq_toReal (x : ℝ) : x ^ (2 : ENNReal).toReal = x ^ 2 := by
  rw [two_toReal]; exact Real.rpow_two x

theorem diag_memℓp (m : ι → ℝ) {M : ℝ} (hm : ∀ k, |m k| ≤ M) (a : L2 ι) :
    Memℓp (fun k => m k * a k) 2 := by
  refine memℓp_gen ?_
  have hs := (lp.memℓp a).summable (by norm_num : 0 < (2 : ENNReal).toReal)
  simp only [sq_toReal, Real.norm_eq_abs, sq_abs] at hs ⊢
  refine Summable.of_nonneg_of_le (fun k => sq_nonneg _) (fun k => ?_) (hs.mul_left (M ^ 2))
  rw [mul_pow]
  have : m k ^ 2 ≤ M ^ 2 := by rw [← sq_abs]; exact pow_le_pow_left₀ (abs_nonneg _) (hm k) 2
  exact mul_le_mul_of_nonneg_right this (sq_nonneg _)

/-- the diagonal map a |-> (m_k a_k) -/
noncomputable def diagFun (m : ι → ℝ) {M : ℝ} (hm : ∀ k, |m k| ≤ M) (a : L2 ι) : L2 ι :=
  ⟨fun k => m k * a k, diag_memℓp m hm a⟩

theorem diagFun_apply (m : ι → ℝ) {M : ℝ} (hm : ∀ k, |m k| ≤ M) (a : L2 ι) (k : ι) :
    diagFun m hm a k = m k * a k := rfl

theorem diag_norm_le (m : ι → ℝ) {M : ℝ} (hM : 0 ≤ M) (hm : ∀ k, |m k| ≤ M) (a : L2 ι) :
    ‖diagFun m hm a‖ ≤ M * ‖a‖ := by
  refine lp.norm_le_of_forall_sum_le (by norm_num) (by positivity) fun s => ?_
  have h := lp.sum_rpow_le_norm_rpow (by norm_num : 0 < (2 : ENNReal).toReal) a s
  simp only [sq_toReal, diagFun_apply, Real.norm_eq_abs, sq_abs] at h ⊢
  calc ∑ k ∈ s, (m k * a k) ^ 2 ≤ ∑ k ∈ s, M ^ 2 * a k ^ 2 := by
        refine Finset.sum_le_sum fun k _ => ?_
        rw [mul_pow]
        have : m k ^ 2 ≤ M ^ 2 := by rw [← sq_abs]; exact pow_le_pow_left₀ (abs_nonneg _) (hm k) 2
        exact mul_le_mul_of_nonneg_right this (sq_nonneg _)
    _ = M ^ 2 * ∑ k ∈ s, a k ^ 2 := by rw [Finset.mul_sum]
    _ ≤ M ^ 2 * ‖a‖ ^ 2 := mul_le_mul_of_nonneg_left h (sq_nonneg _)
    _ = (M * ‖a‖) ^ 2 := by ring

/-- the diagonal operator as a continuous linear map -/
noncomputable def diag (m : ι → ℝ) {M : ℝ} (hM : 0 ≤ M) (hm : ∀ k, |m k| ≤ M) : L2 ι →L[ℝ] L2 ι :=
  LinearMap.mkContinuous
    { toFun := diagFun m hm
      map_add' := fun a b => by
        ext k; simp only [diagFun_apply, lp.coeFn_add, Pi.add_apply]; ring
      map_smul' := fun c a => by
        ext k; simp only [diagFun_apply, lp.coeFn_smul, Pi.smul_apply, smul_eq_mul, RingHom.id_apply]; ring }
    M (diag_norm_le m hM hm)

theorem diag_apply (m : ι → ℝ) {M : ℝ} (hM : 0 ≤ M) (hm : ∀ k, |m k| ≤ M) (a : L2 ι) (k : ι) :
    diag m hM hm a k = m k * a k := rfl

theorem diag_sub (m m' : ι → ℝ) {M M' D : ℝ} (hM : 0 ≤ M) (hm : ∀ k, |m k| ≤ M) (hM' : 0 ≤ M')
    (hm' : ∀ k, |m' k| ≤ M') (hD : 0 ≤ D) (hd : ∀ k, |m k - m' k| ≤ D) :
    ‖diag m hM hm - diag m' hM' hm'‖ ≤ D := by
  refine ContinuousLinearMap.opNorm_le_bound _ hD fun a => ?_
  have e : (diag m hM hm - diag m' hM' hm') a = diag (fun k => m k - m' k) hD hd a := by
    ext k; simp only [sub_apply, lp.coeFn_sub, Pi.sub_apply, diag_apply]; ring
  rw [e]; exact diag_norm_le _ hD hd a

/-- the unit vector e_k -/
noncomputable def unitv [DecidableEq ι] (k : ι) : L2 ι := lp.single 2 k (1 : ℝ)

theorem unitv_apply [DecidableEq ι] (k j : ι) : unitv k j = if j = k then (1 : ℝ) else 0 := by
  unfold unitv; rw [lp.single_apply, Pi.single_apply]

/-- rank-one map a |-> (c a_k) e_k is compact -/
theorem rankOne_compact [DecidableEq ι] (k : ι) (c : ℝ) :
    IsCompactOperator (fun a : L2 ι => (c * a k) • (unitv k : L2 ι)) := by
  set P : L2 ι →L[ℝ] ℝ := c • lp.evalCLM ℝ (fun _ : ι => ℝ) 2 k
  set Q : ℝ →L[ℝ] L2 ι := (1 : ℝ →L[ℝ] ℝ).smulRight (unitv k : L2 ι)
  have hQ : IsCompactOperator Q := isCompactOperator_of_locallyCompactSpace_rng Q
  have h := hQ.comp_clm P
  have e : (fun a : L2 ι => (c * a k) • (unitv k : L2 ι)) = Q ∘ P := by
    funext a; simp [P, Q, lp.evalCLM]
  rw [e]; exact h

theorem sum_rankOne_compact [DecidableEq ι] (m : ι → ℝ) (s : Finset ι) :
    IsCompactOperator (fun a : L2 ι => ∑ k ∈ s, (m k * a k) • (unitv k : L2 ι)) := by
  induction s using Finset.induction_on with
  | empty => exact isCompactOperator_zero
  | @insert k s hk ih =>
    have e : (fun a : L2 ι => ∑ j ∈ insert k s, (m j * a j) • (unitv j : L2 ι)) =
        fun a => (m k * a k) • (unitv k : L2 ι) + ∑ j ∈ s, (m j * a j) • (unitv j : L2 ι) := by
      funext a; rw [Finset.sum_insert hk]
    rw [e]; exact (rankOne_compact k (m k)).add ih

theorem diag_finite_compact [DecidableEq ι] (m : ι → ℝ) {M : ℝ} (hM : 0 ≤ M) (hm : ∀ k, |m k| ≤ M)
    (s : Finset ι) (hs : ∀ k, k ∉ s → m k = 0) : IsCompactOperator (diag m hM hm) := by
  have e : (diag m hM hm : L2 ι → L2 ι) = fun a => ∑ k ∈ s, (m k * a k) • (unitv k : L2 ι) := by
    funext a
    ext j
    rw [diag_apply]
    rw [lp.coeFn_sum, Finset.sum_apply]
    simp only [lp.coeFn_smul, Pi.smul_apply, unitv_apply, smul_eq_mul]
    by_cases hj : j ∈ s
    · rw [Finset.sum_eq_single j]
      · simp
      · intro b _ hb; simp [Ne.symm hb]
      · intro h; exact absurd hj h
    · rw [hs j hj, zero_mul]
      symm
      refine Finset.sum_eq_zero fun b hb => ?_
      have : j ≠ b := fun h => hj (h ▸ hb)
      simp [this]
  rw [e]
  exact sum_rankOne_compact m s

/-- weights: lambda_k >= lambda_min > 0 -/
structure Weights (ι : Type*) where
  lam : ι → ℝ
  lmin : ℝ
  lmin_pos : 0 < lmin
  lam_ge : ∀ k, lmin ≤ lam k

/-- m_k = lambda_k^-1/2 -/
noncomputable def Weights.m (W : Weights ι) (k : ι) : ℝ := 1 / Real.sqrt (W.lam k)

theorem Weights.lam_pos (W : Weights ι) (k : ι) : 0 < W.lam k := W.lmin_pos.trans_le (W.lam_ge k)

theorem Weights.m_bound (W : Weights ι) (k : ι) : |W.m k| ≤ 1 / Real.sqrt W.lmin := by
  unfold Weights.m
  rw [abs_of_pos (by have := W.lam_pos k; positivity)]
  exact one_div_le_one_div_of_le (Real.sqrt_pos.2 W.lmin_pos) (Real.sqrt_le_sqrt (W.lam_ge k))

/-- J : H^1_0 -> L^2 in coefficients -/
noncomputable def Weights.J (W : Weights ι) : L2 ι →L[ℝ] L2 ι :=
  diag W.m (by have := W.lmin_pos; positivity) W.m_bound

/-- T5 POINCARE (coefficient form): ||J a||^2 <= lambda_min^-1 ||a||^2 -/
theorem poincare_l2 (W : Weights ι) (a : L2 ι) : ‖W.J a‖ ^ 2 ≤ W.lmin⁻¹ * ‖a‖ ^ 2 := by
  have h := diag_norm_le W.m (by have := W.lmin_pos; positivity) W.m_bound a
  have h0 : 0 ≤ ‖W.J a‖ := norm_nonneg _
  have h1 : ‖W.J a‖ ^ 2 ≤ (1 / Real.sqrt W.lmin * ‖a‖) ^ 2 := pow_le_pow_left₀ h0 h 2
  rw [mul_pow, div_pow, Real.sq_sqrt W.lmin_pos.le, one_pow, one_div] at h1
  exact h1

/-- truncation at level M -/
noncomputable def Weights.mT (W : Weights ι) (M : ℝ) (k : ι) : ℝ := by
  classical exact if W.lam k ≤ M then W.m k else 0

theorem Weights.mT_bound (W : Weights ι) (M : ℝ) (k : ι) : |W.mT M k| ≤ 1 / Real.sqrt W.lmin := by
  unfold Weights.mT; split_ifs
  · exact W.m_bound k
  · simp only [abs_zero]; positivity

theorem Weights.tail_bound (W : Weights ι) {M : ℝ} (hM : 0 < M) (k : ι) :
    |W.m k - W.mT M k| ≤ 1 / Real.sqrt M := by
  unfold Weights.mT; split_ifs with h
  · simp only [sub_self, abs_zero]; positivity
  · push Not at h
    rw [sub_zero]
    unfold Weights.m
    rw [abs_of_pos (by have := W.lam_pos k; positivity)]
    exact one_div_le_one_div_of_le (Real.sqrt_pos.2 hM) (Real.sqrt_le_sqrt h.le)

/-- T6 RELLICH (coefficient form): J is compact when lambda_k -> infinity (finite sublevel sets). -/
theorem rellich_l2 (W : Weights ι) (hfin : ∀ M : ℝ, {k | W.lam k ≤ M}.Finite) : IsCompactOperator W.J := by
  classical
  have h0 : 0 ≤ 1 / Real.sqrt W.lmin := by have := W.lmin_pos; positivity
  set JT : ℕ → L2 ι →L[ℝ] L2 ι := fun N => diag (W.mT ((N : ℝ) + 1)) h0 (W.mT_bound _)
  refine isCompactOperator_of_tendsto (l := atTop) (F := JT) ?_ (Eventually.of_forall fun N => ?_)
  · rw [tendsto_iff_norm_sub_tendsto_zero]
    have hlim : Tendsto (fun N : ℕ => 1 / Real.sqrt ((N : ℝ) + 1)) atTop (𝓝 0) := by
      have h1 : Tendsto (fun N : ℕ => Real.sqrt ((N : ℝ) + 1)) atTop atTop :=
        Real.tendsto_sqrt_atTop.comp (tendsto_atTop_add_const_right _ 1 tendsto_natCast_atTop_atTop)
      refine h1.inv_tendsto_atTop.congr fun N => ?_
      simp [one_div]
    refine squeeze_zero (fun N => norm_nonneg _) (fun N => ?_) hlim
    rw [norm_sub_rev]
    exact diag_sub _ _ _ _ _ _ (by positivity) (W.tail_bound (by positivity))
  · set s := (hfin ((N : ℝ) + 1)).toFinset
    refine diag_finite_compact _ h0 _ s fun k hk => ?_
    simp only [s, Set.Finite.mem_toFinset, Set.mem_ofPred_eq] at hk
    unfold Weights.mT; rw [ite_eq_right_iff.mpr (fun h => absurd h hk)]

end SOB1
