import ELV1.Galaxy5
import Mathlib.Analysis.SpecialFunctions.SmoothTransition

/-!
# ELV1.NoGo5 — the galaxy medium has zero capacity on R^3 (addendum A4, item 2, H-NG)

Lane ELV1, addendum A4 (closure_2026_12_10/ELV1_variation_and_bianchi/FROZEN_CRITERIA_A4.md). Carl's decision
(2026-12-11). Information only; kappa = 1/2, 5.41 and L* FITTED.

* `capacity_zero` (H-NG): let W be continuous with W(x) <= C0/|x| for |x| >= 1. Then for every delta > 0 there is a
  C^1 compactly supported psi with psi = 1 on the unit ball and int W |grad psi|^2 < delta. The construction is
  psi_N = (1/N) sum_{k<N} phi(x/2^k), with phi a smooth radial cutoff (1 for r <= 1, 0 for r >= 2). The gradients
  sit in disjoint shells 2^k < r < 2^{k+1}; by scaling each shell costs the same C0 int |grad phi|^2/r, so the total
  is C0 int |grad phi|^2/r / N.
* `galaxy_hardy_fails` (corollary): for form B linearised about the monopole there is no constant C with
  int_{r<=1} psi^2 <= C int G grad psi . grad psi for all C^1 compactly supported psi. A weighted Hardy inequality
  with any potential bounded below on the unit ball therefore FAILS on R^3. The cause is the deep-MOND far field
  (G <= 2k/(a0 r)), not the centre.
-/

open Set Filter Topology MeasureTheory Finset

namespace ELV1.D3

/-- the smooth cutoff: 1 for |x| <= 1, 0 for |x| >= 2 -/
noncomputable def phiC (x : Fin 3 → ℝ) : ℝ := 1 - Real.smoothTransition ((sq3 x - 1) / 3)

theorem contDiff_phiC : ContDiff ℝ 1 phiC := by
  unfold phiC
  exact contDiff_const.sub ((Real.smoothTransition.contDiff (n := 1)).comp
    ((contDiff_sq3.sub contDiff_const).div_const _))

theorem phiC_le_one (x : Fin 3 → ℝ) : phiC x ≤ 1 := by
  unfold phiC; linarith [Real.smoothTransition.nonneg ((sq3 x - 1) / 3)]

theorem phiC_nonneg (x : Fin 3 → ℝ) : 0 ≤ phiC x := by
  unfold phiC; linarith [Real.smoothTransition.le_one ((sq3 x - 1) / 3)]

theorem phiC_one {x : Fin 3 → ℝ} (h : sq3 x ≤ 1) : phiC x = 1 := by
  unfold phiC; rw [Real.smoothTransition.zero_of_nonpos (by linarith)]; ring

theorem phiC_zero {x : Fin 3 → ℝ} (h : 4 ≤ sq3 x) : phiC x = 0 := by
  unfold phiC; rw [Real.smoothTransition.one_of_one_le (by linarith)]; ring

/-- the gradient of the cutoff lives in the open shell 1 < r^2 < 4 -/
theorem pdi_phiC_shell {y : Fin 3 → ℝ} {i : Fin 3} (h : pdi phiC i y ≠ 0) : 1 < sq3 y ∧ sq3 y < 4 := by
  by_contra hc
  rw [not_and_or, not_lt, not_lt] at hc
  apply h
  rcases hc with h1 | h4
  · have hm : IsLocalMax phiC y := Eventually.of_forall fun z => by rw [phiC_one h1]; exact phiC_le_one z
    simp [pdi, hm.fderiv_eq_zero]
  · have hm : IsLocalMin phiC y := Eventually.of_forall fun z => by rw [phiC_zero h4]; exact phiC_nonneg z
    simp [pdi, hm.fderiv_eq_zero]

theorem sq3_smul (c : ℝ) (x : Fin 3 → ℝ) : sq3 (c • x) = c ^ 2 * sq3 x := by
  simp only [sq3, Pi.smul_apply, smul_eq_mul, mul_pow, ← Finset.mul_sum]

theorem pdi_comp_smul {f : (Fin 3 → ℝ) → ℝ} (hf : Differentiable ℝ f) (c : ℝ) (i : Fin 3) (x : Fin 3 → ℝ) :
    pdi (fun x => f (c • x)) i x = c * pdi f i (c • x) := by
  have hl : HasFDerivAt (fun x : Fin 3 → ℝ => c • x) (c • ContinuousLinearMap.id ℝ (Fin 3 → ℝ)) x :=
    (hasFDerivAt_id x).const_smul c
  have h := (hf (c • x)).hasFDerivAt.comp x hl
  unfold pdi
  rw [show (fun x => f (c • x)) = f ∘ fun x => c • x from rfl, h.fderiv]
  simp [map_smul]

/-- the square of a sum with pairwise vanishing products is the sum of squares -/
theorem sq_sum_disjoint {ι : Type*} (s : Finset ι) (a : ι → ℝ)
    (h : ∀ k ∈ s, ∀ l ∈ s, k ≠ l → a k * a l = 0) : (∑ k ∈ s, a k) ^ 2 = ∑ k ∈ s, a k ^ 2 := by
  rw [sq, Finset.sum_mul_sum]
  refine Finset.sum_congr rfl fun k hk => ?_
  rw [Finset.sum_eq_single k (fun l hl hlk => h k hk l hl (Ne.symm hlk)) (fun hk' => absurd hk hk'), sq]

/-- the scale factors 2^-k -/
noncomputable def cK (k : ℕ) : ℝ := ((2 : ℝ) ^ k)⁻¹

theorem cK_pos (k : ℕ) : 0 < cK k := by unfold cK; positivity

theorem cK_sq (k : ℕ) : cK k ^ 2 = ((4 : ℝ) ^ k)⁻¹ := by
  unfold cK; rw [inv_pow, ← pow_mul, show (4 : ℝ) = 2 ^ 2 by norm_num, ← pow_mul, mul_comm]

/-- shells are disjoint -/
theorem shell_unique {x : Fin 3 → ℝ} {k l : ℕ} (hk : 1 < sq3 (cK k • x) ∧ sq3 (cK k • x) < 4)
    (hl : 1 < sq3 (cK l • x) ∧ sq3 (cK l • x) < 4) : k = l := by
  rw [sq3_smul, cK_sq] at hk hl
  have h4 : ∀ m : ℕ, (0 : ℝ) < 4 ^ m := fun m => by positivity
  have ek := hk; have el := hl
  rw [inv_mul_eq_div, lt_div_iff₀ (h4 k), div_lt_iff₀ (h4 k)] at ek
  rw [inv_mul_eq_div, lt_div_iff₀ (h4 l), div_lt_iff₀ (h4 l)] at el
  by_contra hne
  rcases Nat.lt_or_gt_of_ne hne with hkl | hkl
  · have : (4 : ℝ) ^ (k + 1) ≤ 4 ^ l := pow_le_pow_right₀ (by norm_num) hkl
    rw [pow_succ] at this; linarith [ek.2, el.1]
  · have : (4 : ℝ) ^ (l + 1) ≤ 4 ^ k := pow_le_pow_right₀ (by norm_num) hkl
    rw [pow_succ] at this; linarith [ek.1, el.2]

/-- psi_N = (1/N) sum_{k<N} phi(x/2^k) -/
noncomputable def psiN (N : ℕ) (x : Fin 3 → ℝ) : ℝ := (1 / (N : ℝ)) * ∑ k ∈ range N, phiC (cK k • x)

theorem contDiff_psiN (N : ℕ) : ContDiff ℝ 1 (psiN N) := by
  unfold psiN
  exact contDiff_const.mul (ContDiff.sum fun k _ => contDiff_phiC.comp (contDiff_id.const_smul (cK k)))

theorem psiN_one {N : ℕ} (hN : 0 < N) {x : Fin 3 → ℝ} (hx : sq3 x ≤ 1) : psiN N x = 1 := by
  unfold psiN
  have : ∀ k ∈ range N, phiC (cK k • x) = 1 := fun k _ => phiC_one (by
    rw [sq3_smul, cK_sq]
    have : (1 : ℝ) ≤ 4 ^ k := one_le_pow₀ (by norm_num)
    rw [inv_mul_eq_div, div_le_one (by positivity)]
    linarith)
  rw [Finset.sum_congr rfl this]
  simp; field_simp

theorem pdi_psiN (N : ℕ) (i : Fin 3) (x : Fin 3 → ℝ) :
    pdi (psiN N) i x = ∑ k ∈ range N, (1 / (N : ℝ)) * (cK k * pdi phiC i (cK k • x)) := by
  have hd : Differentiable ℝ phiC := contDiff_phiC.differentiable one_ne_zero
  have hk : ∀ k, DifferentiableAt ℝ (fun x : Fin 3 → ℝ => phiC (cK k • x)) x := fun k =>
    (hd _).comp x ((differentiableAt_id).const_smul (cK k))
  unfold psiN
  rw [pdi_const_mul _ (DifferentiableAt.fun_sum fun k _ => hk k), pdi_sum _ (fun k _ => hk k), Finset.mul_sum]
  exact Finset.sum_congr rfl fun k _ => by rw [pdi_comp_smul hd]

theorem gsq_psiN (N : ℕ) (x : Fin 3 → ℝ) :
    gsq (psiN N) x = ∑ k ∈ range N, (1 / (N : ℝ)) ^ 2 * (cK k ^ 2 * gsq phiC (cK k • x)) := by
  unfold gsq
  simp only [pdi_psiN]
  have hdis : ∀ i : Fin 3, (∑ k ∈ range N, (1 / (N : ℝ)) * (cK k * pdi phiC i (cK k • x))) ^ 2 =
      ∑ k ∈ range N, ((1 / (N : ℝ)) * (cK k * pdi phiC i (cK k • x))) ^ 2 := by
    intro i
    refine sq_sum_disjoint _ _ fun k _ l _ hkl => ?_
    by_contra hne
    have hk : pdi phiC i (cK k • x) ≠ 0 := fun h0 => hne (by rw [h0]; ring)
    have hl : pdi phiC i (cK l • x) ≠ 0 := fun h0 => hne (by rw [h0]; ring)
    exact hkl (shell_unique (pdi_phiC_shell hk) (pdi_phiC_shell hl))
  simp only [hdis]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun k _ => ?_
  rw [Finset.mul_sum, Finset.mul_sum]
  exact Finset.sum_congr rfl fun i _ => by ring

/-- the set r^2 <= M is compact -/
theorem isCompact_sq3_le (M : ℝ) : IsCompact {x : Fin 3 → ℝ | sq3 x ≤ M} := by
  refine (isCompact_Icc (a := fun _ : Fin 3 => -Real.sqrt M) (b := fun _ => Real.sqrt M)).of_isClosed_subset
    (isClosed_le continuous_sq3 continuous_const) fun x hx => ?_
  have hi : ∀ i, |x i| ≤ Real.sqrt M := fun i => Real.abs_le_sqrt (le_trans (Finset.single_le_sum
    (f := fun i => x i ^ 2) (fun _ _ => sq_nonneg _) (Finset.mem_univ i)) hx)
  exact ⟨fun i => by linarith [neg_abs_le (x i), hi i], fun i => by linarith [le_abs_self (x i), hi i]⟩

theorem gsq_phiC_zero {y : Fin 3 → ℝ} (h : sq3 y ≤ 1 ∨ 4 ≤ sq3 y) : gsq phiC y = 0 := by
  unfold gsq
  refine Finset.sum_eq_zero fun i _ => ?_
  by_contra hne
  have := pdi_phiC_shell (y := y) (i := i) (fun h0 => hne (by rw [h0]; ring))
  rcases h with h | h <;> linarith [this.1, this.2]

/-- the shell cost |grad phi|^2/r -/
noncomputable def hF (y : Fin 3 → ℝ) : ℝ := gsq phiC y * (Real.sqrt (sq3 y))⁻¹

theorem continuous_gsq_phiC : Continuous (gsq phiC) := by
  unfold gsq
  exact continuous_finset_sum _ fun i _ => (continuous_pdi contDiff_phiC i).pow 2

theorem continuous_hF : Continuous hF := by
  rw [continuous_iff_continuousAt]
  intro y
  by_cases hy : 0 < sq3 y
  · exact continuous_gsq_phiC.continuousAt.mul
      ((Real.continuous_sqrt.comp continuous_sq3).continuousAt.inv₀ (Real.sqrt_pos.2 hy).ne')
  · have hy1 : sq3 y < 1 := by linarith
    have hev : hF =ᶠ[𝓝 y] fun _ => 0 :=
      eventually_of_mem ((isOpen_lt continuous_sq3 continuous_const).mem_nhds hy1) fun z hz => by
        simp [hF, gsq_phiC_zero (Or.inl (le_of_lt hz))]
    exact continuousAt_const.congr hev.symm

theorem integrable_hF : Integrable hF :=
  integrable_of_zero_off (isCompact_sq3_le 4) continuous_hF.continuousOn fun y hy => by
    simp only [Set.mem_setOf_eq, not_le] at hy
    simp [hF, gsq_phiC_zero (Or.inr hy.le)]

theorem hF_nonneg (y : Fin 3 → ℝ) : 0 ≤ hF y :=
  mul_nonneg (Finset.sum_nonneg fun _ _ => sq_nonneg _) (inv_nonneg.2 (Real.sqrt_nonneg _))

/-- H-NG: ZERO CAPACITY. For W <= C0/|x| outside the unit ball, the unit ball can be cut off at arbitrarily small
    weighted Dirichlet cost -/
theorem capacity_zero {W : (Fin 3 → ℝ) → ℝ} (hW : Continuous W) {C0 : ℝ} (hC0 : 0 ≤ C0)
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

/-- the unit ball has positive, finite volume -/
theorem unitBall_measure : 0 < volume.real {x : Fin 3 → ℝ | sq3 x ≤ 1} := by
  have hsub : Icc (fun _ : Fin 3 => (-1 / 2 : ℝ)) (fun _ => 1 / 2) ⊆ {x : Fin 3 → ℝ | sq3 x ≤ 1} := by
    intro x hx
    simp only [Set.mem_setOf_eq, sq3, Fin.sum_univ_three]
    have h := fun i => abs_le.2 ⟨by linarith [(hx.1 i : -1/2 ≤ x i)], (hx.2 i : x i ≤ 1/2)⟩
    have hi : ∀ i, x i ^ 2 ≤ 1 / 4 := fun i => by
      have := h i; nlinarith [abs_nonneg (x i), sq_abs (x i)]
    linarith [hi 0, hi 1, hi 2]
  have h1 : volume (Icc (fun _ : Fin 3 => (-1 / 2 : ℝ)) (fun _ => 1 / 2)) = 1 := by
    rw [Real.volume_Icc_pi]; norm_num
  have hpos : 0 < volume {x : Fin 3 → ℝ | sq3 x ≤ 1} := lt_of_lt_of_le (by rw [h1]; norm_num) (measure_mono hsub)
  exact ENNReal.toReal_pos hpos.ne' (isCompact_sq3_le 1).measure_lt_top.ne

/-- COROLLARY: NO WEIGHTED HARDY FOR THE GALAXY MEDIUM ON R^3 -/
theorem galaxy_hardy_fails {a0 k R0 : ℝ} (ha : 0 < a0) (hk : 0 ≤ k) (hR0 : 0 < R0) :
    ¬ ∃ C : ℝ, ∀ ψ : (Fin 3 → ℝ) → ℝ, ContDiff ℝ 1 ψ → HasCompactSupport ψ →
      ∫ x in {x | sq3 x ≤ 1}, ψ x ^ 2 ≤ C * ∫ x, ∑ i, ∑ j, galG a0 k R0 i j x * pdi ψ i x * pdi ψ j x := by
  rintro ⟨C, hC⟩
  set m := volume.real {x : Fin 3 → ℝ | sq3 x ≤ 1}
  have hm := unitBall_measure
  have hWc : Continuous (WGal a0 k R0) := by unfold WGal; exact ((continuous_gGal hR0).const_mul 2).div_const _
  have hWb : ∀ x, 1 ≤ sq3 x → WGal a0 k R0 x ≤ 2 * k / a0 / Real.sqrt (sq3 x) := by
    intro x hx
    have hr : 0 < Real.sqrt (sq3 x) := Real.sqrt_pos.2 (by linarith)
    have hr2 := Real.sq_sqrt (sq3_nonneg x)
    have hg : gGal k R0 x ≤ k / Real.sqrt (sq3 x) := by
      unfold gGal
      rw [div_le_div_iff₀ (by have := sq3_nonneg x; positivity) hr]
      nlinarith [mul_nonneg hk (sq_nonneg R0)]
    unfold WGal
    calc 2 * gGal k R0 x / a0 ≤ 2 * (k / Real.sqrt (sq3 x)) / a0 := by gcongr
      _ = 2 * k / a0 / Real.sqrt (sq3 x) := by ring
  obtain ⟨ψ, hψ1, hψc, hψ1b, hψW⟩ := capacity_zero hWc (by positivity) hWb
    (δ := m / (2 * (|C| + 1))) (by positivity)
  have hgp := continuous_pdi hψ1
  have hK : IsCompact (tsupport ψ) := hψc
  have iG : Integrable fun x => ∑ i, ∑ j, galG a0 k R0 i j x * pdi ψ i x * pdi ψ j x :=
    integrable_of_zero_off hK (continuousOn_finset_sum _ fun i _ => continuousOn_finset_sum _ fun j _ =>
      ((((continuous_galG ha hR0 i j).mul (hgp i)).mul (hgp j)).continuousOn)) fun x hx => by
        simp [pdi_zero_off hx]
  have iW : Integrable fun x => WGal a0 k R0 x * gsq ψ x :=
    integrable_of_zero_off hK ((hWc.mul (continuous_finset_sum _ fun i _ => (hgp i).pow 2)).continuousOn)
      fun x hx => by simp [gsq, pdi_zero_off hx]
  have hGW : ∫ x, ∑ i, ∑ j, galG a0 k R0 i j x * pdi ψ i x * pdi ψ j x ≤ ∫ x, WGal a0 k R0 x * gsq ψ x :=
    integral_mono iG iW fun x => galG_upper ha hk hR0 x (fun i => pdi ψ i x)
  have hG0 : 0 ≤ ∫ x, ∑ i, ∑ j, galG a0 k R0 i j x * pdi ψ i x * pdi ψ j x :=
    integral_nonneg fun x => le_trans (mul_nonneg (by unfold wGal; have := gGal_nonneg (R0 := R0) hk x; positivity)
      (Finset.sum_nonneg fun _ _ => sq_nonneg _)) (galG_lower ha hk hR0 x (fun i => pdi ψ i x))
  have hL : ∫ x in {x | sq3 x ≤ 1}, ψ x ^ 2 = m := by
    rw [setIntegral_congr_fun (measurableSet_le continuous_sq3.measurable measurable_const)
      (fun x hx => by simp [hψ1b x hx] : EqOn (fun x => ψ x ^ 2) (fun _ => (1 : ℝ)) _),
      setIntegral_const, smul_eq_mul, mul_one]
  have h := hC ψ hψ1 hψc
  rw [hL] at h
  have hCG : C * ∫ x, ∑ i, ∑ j, galG a0 k R0 i j x * pdi ψ i x * pdi ψ j x ≤
      |C| * (m / (2 * (|C| + 1))) := by
    calc C * _ ≤ |C| * _ := mul_le_mul_of_nonneg_right (le_abs_self C) hG0
      _ ≤ |C| * (m / (2 * (|C| + 1))) := mul_le_mul_of_nonneg_left (hGW.trans hψW.le) (abs_nonneg C)
  have : |C| * (m / (2 * (|C| + 1))) < m := by
    rw [mul_div_assoc', div_lt_iff₀ (by positivity)]
    nlinarith [abs_nonneg C]
  linarith

end ELV1.D3
