import ELV1.Integrate5
import ELV1.IdentityG5
import ELV1.NoGo5

open Set Filter Topology MeasureTheory Finset

namespace ELV1.D3

variable {A B R ε : ℝ} {ψ : (Fin 4 → ℝ) → ℝ} {Ks : Set (Fin 3 → ℝ)}

theorem capacity_zero_control {W : (Fin 3 → ℝ) → ℝ} (hW : Continuous W) {C0 : ℝ} (hC0 : 0 ≤ C0)
    (hWb : ∀ x, 1 ≤ sq3 x → W x ≤ C0 / Real.sqrt (sq3 x)) {δ : ℝ} (hδ : 0 < δ) :
    ∃ ψ : (Fin 3 → ℝ) → ℝ, ContDiff ℝ 1 ψ ∧ HasCompactSupport ψ ∧ (∀ x, sq3 x ≤ 1 → ψ x = 1) ∧
      ∫ x, W x * gsq ψ x < δ := by
  set I := ∫ y, hF y
  have hI : 0 ≤ I := integral_nonneg hF_nonneg
  set N : ℕ := ⌈C0 * I / δ⌉₊ + 1
  have hN : 0 < N := Nat.succ_pos _
  have hNr : (0 : ℝ) < N := by exact_mod_cast hN
  have hNbig : C0 * I / δ < N := by
    have := Nat.le_ceil (C0 * I / δ); simp only [N]; push_cast; linarith
  refine ⟨psiN N, contDiff_psiN N, ?_, fun x hx => psiN_one hN hx, ?_⟩
  · refine HasCompactSupport.intro (isCompact_sq3_le (4 ^ N)) fun x hx => ?_
    simp only [Set.mem_setOf_eq, not_le] at hx
    unfold psiN
    rw [Finset.sum_eq_zero fun k hk => phiC_zero ?_, mul_zero]
    rw [sq3_smul, cK_sq, inv_mul_eq_div, le_div_iff₀ (by positivity)]
    have hk : k + 1 ≤ N := Finset.mem_range.1 hk
    have : (4 : ℝ) ^ (k + 1) ≤ 4 ^ N := pow_le_pow_right₀ (by norm_num) hk
    rw [pow_succ] at this; linarith
  -- each shell
  have hshell : ∀ k, ∫ x, W x * gsq phiC (cK k • x) ≤ C0 * cK k * (8 : ℝ) ^ k * I := by
    intro k
    have hc := cK_pos k
    have i1 : Integrable fun x => W x * gsq phiC (cK k • x) :=
      integrable_of_zero_off (isCompact_sq3_le (4 * 4 ^ k))
        (hW.mul (continuous_gsq_phiC.comp (continuous_id.const_smul (cK k)))).continuousOn fun x hx => by
          simp only [Set.mem_setOf_eq, not_le] at hx
          rw [gsq_phiC_zero (Or.inr ?_), mul_zero]
          rw [sq3_smul, cK_sq, inv_mul_eq_div, le_div_iff₀ (by positivity)]; linarith
    have i2 : Integrable fun x => C0 * cK k * hF (cK k • x) :=
      (integrable_hF.comp_smul hc.ne').const_mul _
    have hpt : ∀ x, W x * gsq phiC (cK k • x) ≤ C0 * cK k * hF (cK k • x) := by
      intro x
      by_cases h0 : gsq phiC (cK k • x) = 0
      · rw [h0, mul_zero]; exact mul_nonneg (mul_nonneg hC0 hc.le) (hF_nonneg _)
      · have hsh : 1 < sq3 (cK k • x) := by
          by_contra hle
          exact h0 (gsq_phiC_zero (Or.inl (not_lt.1 hle)))
        have hx1 : 1 ≤ sq3 x := by
          rw [sq3_smul, cK_sq] at hsh
          have : ((4 : ℝ) ^ k)⁻¹ ≤ 1 := inv_le_one_of_one_le₀ (one_le_pow₀ (by norm_num))
          nlinarith [sq3_nonneg x]
        have hgs : 0 ≤ gsq phiC (cK k • x) := Finset.sum_nonneg fun _ _ => sq_nonneg _
        have hsq : Real.sqrt (sq3 (cK k • x)) = cK k * Real.sqrt (sq3 x) := by
          rw [sq3_smul, Real.sqrt_mul (sq_nonneg _), Real.sqrt_sq hc.le]
        have hxpos : 0 < Real.sqrt (sq3 x) := Real.sqrt_pos.2 (by linarith)
        calc W x * gsq phiC (cK k • x) ≤ C0 / Real.sqrt (sq3 x) * gsq phiC (cK k • x) :=
              mul_le_mul_of_nonneg_right (hWb x hx1) hgs
          _ = C0 * cK k * hF (cK k • x) := by
              unfold hF; rw [hsq]; field_simp
    calc ∫ x, W x * gsq phiC (cK k • x) ≤ ∫ x, C0 * cK k * hF (cK k • x) := integral_mono i1 i2 hpt
      _ = C0 * cK k * ((8 : ℝ) ^ k * I) := by
          rw [integral_const_mul, Measure.integral_comp_smul, Module.finrank_fin_fun]
          congr 2
          have hc3 : 0 < (cK k ^ 3)⁻¹ := by positivity
          rw [abs_of_pos hc3]
          unfold cK; rw [inv_pow, inv_inv, ← pow_mul, mul_comm, pow_mul]; norm_num
      _ = C0 * cK k * (8 : ℝ) ^ k * I := by ring
  -- total
  have hint : ∀ k ∈ range N, Integrable fun x => W x * ((1 / (N : ℝ)) ^ 2 * (cK k ^ 2 * gsq phiC (cK k • x))) := by
    intro k _
    have := integrable_of_zero_off (isCompact_sq3_le (4 * 4 ^ k))
      (hW.mul (continuous_gsq_phiC.comp (continuous_id.const_smul (cK k)))).continuousOn
      (f := fun x => W x * gsq phiC (cK k • x)) fun x hx => by
        simp only [Set.mem_setOf_eq, not_le] at hx
        rw [gsq_phiC_zero (Or.inr ?_), mul_zero]
        rw [sq3_smul, cK_sq, inv_mul_eq_div, le_div_iff₀ (by positivity)]; linarith
    exact (this.const_mul ((1 / (N : ℝ)) ^ 2 * cK k ^ 2)).congr (Eventually.of_forall fun x => by ring)
  have htot : ∫ x, W x * gsq (psiN N) x ≤ C0 * I / N := by
    simp only [gsq_psiN, Finset.mul_sum]
    rw [integral_finsetSum _ hint]
    calc ∑ k ∈ range N, ∫ x, W x * ((1 / (N : ℝ)) ^ 2 * (cK k ^ 2 * gsq phiC (cK k • x)))
        = ∑ k ∈ range N, (1 / (N : ℝ)) ^ 2 * cK k ^ 2 * ∫ x, W x * gsq phiC (cK k • x) := by
          refine Finset.sum_congr rfl fun k _ => ?_
          rw [← integral_const_mul]; congr 1; funext x; ring
      _ ≤ ∑ k ∈ range N, (1 / (N : ℝ)) ^ 2 * cK k ^ 2 * (C0 * cK k * (8 : ℝ) ^ k * I) :=
          Finset.sum_le_sum fun k _ => mul_le_mul_of_nonneg_left (hshell k) (by positivity)
      _ = ∑ k ∈ range N, (1 / (N : ℝ)) ^ 2 * (C0 * I) := by
          refine Finset.sum_congr rfl fun k _ => ?_
          have : cK k ^ 3 * (8 : ℝ) ^ k = 1 := by
            unfold cK; rw [inv_pow, ← pow_mul, show (8 : ℝ) = 2 ^ 3 by norm_num, ← pow_mul, mul_comm 3 k]
            exact inv_mul_cancel₀ (by positivity)
          calc (1 / (N : ℝ)) ^ 2 * cK k ^ 2 * (C0 * cK k * 8 ^ k * I) =
              (1 / (N : ℝ)) ^ 2 * (C0 * I) * (cK k ^ 3 * 8 ^ k) := by ring
            _ = _ := by rw [this, mul_one]
      _ = C0 * I / N := by
          rw [Finset.sum_const, Finset.card_range, nsmul_eq_mul]; field_simp
  calc ∫ x, W x * gsq (psiN N) x ≤ C0 * I / N := htot
    _ < δ := by rw [div_lt_iff₀ hNr]; rw [div_lt_iff₀ hδ] at hNbig; linarith

end ELV1.D3
