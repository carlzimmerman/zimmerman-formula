import Mathlib
/-! A nonlinear equation in a Hilbert space, solved by contraction and one limit. Used for T7. -/
open Filter Topology
open scoped RealInnerProductSpace
namespace LCC1.Hil
variable {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℝ H] [CompleteSpace H]

/-- with a little extra stiffness d the equation has a solution -/
lemma stiff {F : H → H} {K d : ℝ} (hK : 0 < K) (hd : 0 < d) (hF : ∀ a b, ‖F a - F b‖ ^ 2 ≤ K * ⟪F a - F b, a - b⟫)
    (A : Submodule ℝ H) [A.HasOrthogonalProjection] (N : H) : ∃ P, P - N ∈ A ∧ ∀ a ∈ A, ⟪F P + d • P, a⟫ = 0 := by
  set t : ℝ := 1 / (K + 2 * d) with ht
  have t0 : 0 < t := by positivity
  have tk : t * K + 2 * (t * d) = 1 := by rw [ht]; field_simp
  have td : 0 < t * d := by positivity
  have tk0 : 0 < t * K := by positivity
  let f : H → H := fun q => A.starProjection (q - t • (F (N + q) + d • (N + q)))
  have hf : ContractingWith (Real.toNNReal (1 - t * d)) f := by
    refine ⟨by rw [← NNReal.coe_lt_coe, Real.coe_toNNReal _ (by linarith)]; simp; exact td, LipschitzWith.of_dist_le_mul fun p q => ?_⟩
    rw [Real.coe_toNNReal _ (by linarith), dist_eq_norm, dist_eq_norm]
    simp only [f]; rw [← map_sub]
    refine (A.norm_starProjection_apply_le _).trans ?_
    set D := p - q with hD
    set E := F (N + p) - F (N + q) with hE
    have h := hF (N + p) (N + q)
    rw [← hE, show N + p - (N + q) = D by rw [hD]; abel] at h
    have e : p - t • (F (N + p) + d • (N + p)) - (q - t • (F (N + q) + d • (N + q))) = (1 - t * d) • D - t • E := by rw [hD, hE]; module
    rw [e]
    apply le_of_sq_le_sq _ (by have := norm_nonneg D; exact mul_nonneg (by linarith) this)
    rw [norm_sub_sq_real, norm_smul, norm_smul, real_inner_smul_left, real_inner_smul_right, Real.norm_of_nonneg (by linarith : 0 ≤ 1 - t * d), Real.norm_of_nonneg t0.le,
      real_inner_comm E D, mul_pow, mul_pow]
    have h0 : 0 ≤ ⟪E, D⟫ := by
      have : 0 ≤ K * ⟪E, D⟫ := (sq_nonneg _).trans h
      exact nonneg_of_mul_nonneg_right this hK
    have h1 : t ^ 2 * ‖E‖ ^ 2 ≤ t * (t * K) * ⟪E, D⟫ := by
      have := mul_le_mul_of_nonneg_left h (sq_nonneg t); linarith [this, show t ^ 2 * (K * ⟪E, D⟫) = t * (t * K) * ⟪E, D⟫ by ring]
    have h2 : 0 ≤ t * ⟪E, D⟫ := mul_nonneg t0.le h0
    nlinarith
  set q := hf.fixedPoint f with hq
  have fix : A.starProjection (q - t • (F (N + q) + d • (N + q))) = q := hf.fixedPoint_isFixedPt
  have qA : q ∈ A := by rw [← fix]; exact A.starProjection_apply_mem _
  refine ⟨N + q, by rw [add_sub_cancel_left]; exact qA, fun a ha => ?_⟩
  have := A.starProjection_inner_eq_zero (q - t • (F (N + q) + d • (N + q))) a ha
  rw [fix, sub_sub_cancel_left, inner_neg_left, neg_eq_zero, real_inner_smul_left] at this
  exact (mul_eq_zero.1 this).resolve_left t0.ne'

/-- and without it: a solution whose push lies in the closed space S -/
theorem solve {F : H → H} {K k C : ℝ} (hK : 0 < K) (hk : 0 < k) (hF : ∀ a b, ‖F a - F b‖ ^ 2 ≤ K * ⟪F a - F b, a - b⟫)
    (hL : LipschitzWith (Real.toNNReal K) F) (hc : ∀ a, k * ‖a‖ ^ 2 - C ≤ ⟪F a, a⟫) (S : Submodule ℝ H) [S.HasOrthogonalProjection] (N : H) :
    ∃ P, P - N ∈ Sᗮ ∧ F P ∈ S := by
  have dp : ∀ n : ℕ, (0 : ℝ) < 1 / ((n : ℝ) + 1) := fun n => by positivity
  have d1 : ∀ n : ℕ, 1 / ((n : ℝ) + 1) ≤ 1 := fun n => by rw [div_le_one (by positivity)]; linarith [(Nat.cast_nonneg n : (0:ℝ) ≤ n)]
  choose P hP hE using fun n : ℕ => stiff hK (dp n) hF Sᗮ N
  -- the solutions stay in one ball
  set M := ‖F 0‖ with hM
  have FP : ∀ p, ‖F p‖ ≤ M + K * ‖p‖ := fun p => by
    have := hL.dist_le_mul p 0
    rw [dist_eq_norm, dist_zero_right, Real.coe_toNNReal _ hK.le] at this
    have := norm_sub_norm_le (F p) (F 0); linarith
  have bd : ∃ R, ∀ n, ‖P n‖ ≤ R := by
    refine ⟨1 + (|C| + M * ‖N‖ + (K + 1) * ‖N‖) / k, fun n => ?_⟩
    have e := hE n _ (hP n)
    rw [inner_sub_right, inner_add_left, inner_add_left, real_inner_smul_left, real_inner_smul_left, real_inner_self_eq_norm_sq] at e
    have a1 := hc (P n)
    have a2 := (real_inner_le_norm (F (P n)) N).trans (mul_le_mul_of_nonneg_right (FP (P n)) (norm_nonneg _))
    have a3 := real_inner_le_norm (P n) N
    have a4 : 1 / ((n : ℝ) + 1) * ⟪P n, N⟫ ≤ ‖P n‖ * ‖N‖ := by
      have := mul_le_mul_of_nonneg_left a3 (dp n).le
      have := mul_le_mul_of_nonneg_right (d1 n) (mul_nonneg (norm_nonneg (P n)) (norm_nonneg N)); linarith
    have a5 := mul_nonneg (dp n).le (sq_nonneg ‖P n‖)
    have a6 := le_abs_self C
    set p := ‖P n‖
    set m := ‖N‖
    have p0 : 0 ≤ p := norm_nonneg _
    have m0 : 0 ≤ m := norm_nonneg _
    have M0 : 0 ≤ M := norm_nonneg _
    have key : k * p ^ 2 ≤ |C| + M * m + (K + 1) * m * p := by nlinarith
    set a := |C| + M * m
    have aa : 0 ≤ a := by positivity
    have bb : 0 ≤ (K + 1) * m := by positivity
    set b := (K + 1) * m
    by_contra bad; push Not at bad
    have q1 : 1 ≤ p := by have : 0 ≤ (a + b) / k := by positivity
                          linarith
    have q2 : a + b < k * (p - 1) := by
      have : (a + b) / k < p - 1 := by linarith
      rwa [div_lt_iff₀ hk, mul_comm] at this
    nlinarith [mul_le_mul_of_nonneg_left q1 aa, mul_lt_mul_of_pos_right q2 (by linarith : 0 < p)]
  -- they move closer and closer: the squares of their sizes rise by at least the square of the step
  have step : ∀ n m, n ≤ m → ‖P m - P n‖ ^ 2 ≤ ‖P m‖ ^ 2 - ‖P n‖ ^ 2 := by
    intro n m hnm
    have mem : P m - P n ∈ Sᗮ := by
      have := Sᗮ.sub_mem (hP m) (hP n); rwa [sub_sub_sub_cancel_right] at this
    have e1 := hE m _ mem
    have e2 := hE n _ mem
    have mon : 0 ≤ ⟪F (P m) - F (P n), P m - P n⟫ := nonneg_of_mul_nonneg_right ((sq_nonneg _).trans (hF (P m) (P n))) hK
    set d := 1 / ((m : ℝ) + 1)
    set d' := 1 / ((n : ℝ) + 1)
    have dd : d ≤ d' := one_div_le_one_div_of_le (by positivity) (by have : (n : ℝ) ≤ m := by exact_mod_cast hnm
                                                                     linarith)
    have d0 : 0 < d := dp m
    have e3 : d * ⟪P m, P m - P n⟫ - d' * ⟪P n, P m - P n⟫ ≤ 0 := by
      rw [inner_add_left, real_inner_smul_left] at e1 e2
      rw [inner_sub_left] at mon; linarith
    have s1 : ‖P m - P n‖ ^ 2 = ‖P m‖ ^ 2 - 2 * ⟪P m, P n⟫ + ‖P n‖ ^ 2 := norm_sub_sq_real _ _
    rw [inner_sub_right, inner_sub_right, real_inner_self_eq_norm_sq, real_inner_self_eq_norm_sq, real_inner_comm (P m) (P n)] at e3
    have e4 : (d + d') * ‖P m - P n‖ ^ 2 ≤ (d' - d) * (‖P m‖ ^ 2 - ‖P n‖ ^ 2) := by rw [s1]; linarith
    have s0 := sq_nonneg ‖P m - P n‖
    have grow : 0 ≤ ‖P m‖ ^ 2 - ‖P n‖ ^ 2 := by
      by_contra bad; push Not at bad
      have h1 : 0 ≤ (d' - d) * (‖P m‖ ^ 2 - ‖P n‖ ^ 2) := (mul_nonneg (by linarith) s0).trans e4
      have h2 : ‖P m - P n‖ ^ 2 = 0 := by
        have : (d' - d) * (‖P m‖ ^ 2 - ‖P n‖ ^ 2) ≤ 0 := mul_nonpos_of_nonneg_of_nonpos (by linarith) bad.le
        nlinarith
      have h3 : P m = P n := sub_eq_zero.1 (norm_eq_zero.1 (pow_eq_zero_iff two_ne_zero |>.1 h2))
      rw [h3] at bad; linarith
    have : (d + d') * ‖P m - P n‖ ^ 2 ≤ (d + d') * (‖P m‖ ^ 2 - ‖P n‖ ^ 2) := e4.trans (mul_le_mul_of_nonneg_right (by linarith) grow)
    exact le_of_mul_le_mul_left this (by linarith)
  obtain ⟨R, hR⟩ := bd
  have mono : Monotone fun n => ‖P n‖ ^ 2 := fun n m h => by have := step n m h; have := sq_nonneg ‖P m - P n‖; simp only; linarith
  have bdd : BddAbove (Set.range fun n => ‖P n‖ ^ 2) := ⟨R ^ 2, by
    rintro _ ⟨n, rfl⟩; exact pow_le_pow_left₀ (norm_nonneg _) (hR n) 2⟩
  have cau : CauchySeq P := by
    have hc := (tendsto_atTop_ciSup mono bdd).cauchySeq
    rw [Metric.cauchySeq_iff'] at hc ⊢
    intro e he
    obtain ⟨n0, h⟩ := hc (e ^ 2) (by positivity)
    refine ⟨n0, fun n hn => ?_⟩
    have := h n hn
    rw [Real.dist_eq] at this
    rw [dist_eq_norm]
    exact lt_of_pow_lt_pow_left₀ 2 he.le ((step n0 n hn).trans_lt ((le_abs_self _).trans_lt this))
  obtain ⟨p, hp⟩ := cauchySeq_tendsto_of_complete cau
  refine ⟨p, ?_, ?_⟩
  · exact (Submodule.isClosed_orthogonal S).mem_of_tendsto (hp.sub_const N) (Eventually.of_forall hP)
  · rw [← S.orthogonal_orthogonal, Submodule.mem_orthogonal]
    intro a ha
    have l1 : Tendsto (fun n : ℕ => ⟪F (P n) + (1 / ((n : ℝ) + 1)) • P n, a⟫) atTop (𝓝 ⟪F p + (0 : ℝ) • p, a⟫) :=
      (((hL.continuous.tendsto p).comp hp).add (tendsto_one_div_add_atTop_nhds_zero_nat.smul hp)).inner tendsto_const_nhds
    have l2 : (fun n : ℕ => ⟪F (P n) + (1 / ((n : ℝ) + 1)) • P n, a⟫) = fun _ => 0 := funext fun n => hE n a ha
    rw [l2, zero_smul, add_zero] at l1
    rw [real_inner_comm]; exact (tendsto_nhds_unique l1 tendsto_const_nhds)
end LCC1.Hil
