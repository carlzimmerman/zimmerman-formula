import QWMD_WLSC

/-!
# QW5_S2B_MULTID — the direct method over `Omega` (F6)

`ExistsUniqueMin` is carried out in full from `PoincareTest` and `WeakSeqCompact`:

* `Jfun_coercive`: `J = Qfun - ell` dominates `A ||y||^2 - ||ell|| ||y|| - B` with `A > 0`
  (coercivity F4b + Poincare on `H`);
* a minimising sequence, bounded by coercivity;
* the extraction step is the *caller's* weak-compactness input: this module proves the direct
  method `existsUniqueMin_of_weakSeqCompact` modulo `WeakSeqCompact`, and `QWMD_Wseq` supplies
  `WeakSeqCompact` unconditionally;
* `Qfun_subgrad` (used at a fixed `y`, not through `liminf`) makes the limit minimal, and
  `StrictConvexQ` (from `GradInj`, itself from `PoincareTest`) makes it unique.

Nothing here uses dimension 1. The offset `B = 2 c vol(Omega)` is `(muOmega Omega).real univ`.
-/

noncomputable section

open MeasureTheory Filter Topology
open scoped ContDiff ENNReal InnerProductSpace RealInnerProductSpace

namespace QW5.S2bMulti

set_option maxHeartbeats 3200000

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]
  [MeasurableSpace E] [BorelSpace E]

variable {Ω : Set E} {C : ℝ}

/-- The direct-method functional `J = Qfun - ell`. -/
def Jfun (K : SOB1.Coef) (ell : H Ω →L[ℝ] ℝ) (y : H Ω) : ℝ := Qfun K y - ell y

/-- The coercivity constant `A = (c/a0^2)/(2(1+C)) > 0`, `C` the Poincare constant. -/
def coercA (K : SOB1.Coef) (C : ℝ) : ℝ := K.c / K.a0 ^ 2 / (2 * (1 + C))

theorem coercA_pos (K : SOB1.Coef) (hC0 : 0 ≤ C) : 0 < coercA K C := by
  have h1 : (0 : ℝ) < K.c / K.a0 ^ 2 := div_pos K.c_pos (pow_pos K.a0_pos 2)
  have h2 : (0 : ℝ) < 2 * (1 + C) := by linarith
  exact div_pos h1 h2

/-- **Coercivity of `J`**: `J y >= A ||y||^2 - ||ell|| ||y|| - B`. -/
theorem Jfun_coercive (K : SOB1.Coef) (hC : PoincareTest C Ω) (hC0 : 0 ≤ C)
    (hΩ : IsFiniteMeasure (μΩ Ω)) (ell : H Ω →L[ℝ] ℝ) (y : H Ω) :
    coercA K C * ‖y‖ ^ 2 - ‖ell‖ * ‖y‖ - 2 * K.c * (μΩ Ω).real Set.univ ≤ Jfun K ell y := by
  have hA : 0 < coercA K C := coercA_pos K hC0
  have hpa : ‖y‖ ^ 2 ≤ (1 + C) * ‖grad Ω y‖ ^ 2 := by
    have h1 := norm_sq_decomp y
    have h2 := poincare_H hC hC0 y
    nlinarith [norm_nonneg (incl Ω y), norm_nonneg (grad Ω y)]
  have hco := Qfun_coercive K hΩ y
  have hell : -‖ell‖ * ‖y‖ ≤ -ell y := by
    have h1 := opNorm_apply_le ell y
    have h2 : ell y ≤ ‖ell y‖ := by
      simpa [Real.norm_eq_abs] using le_abs_self (ell y)
    linarith
  have hmul : coercA K C * ‖y‖ ^ 2 ≤ K.c / K.a0 ^ 2 * (‖grad Ω y‖ ^ 2 / 2) := by
    have hc : 0 ≤ K.c / K.a0 ^ 2 := (div_pos K.c_pos (pow_pos K.a0_pos 2)).le
    have h1 : 2 * (1 + C) * coercA K C = K.c / K.a0 ^ 2 := by
      rw [coercA]
      field_simp
    rw [← h1]
    nlinarith [norm_nonneg (grad Ω y), hpa]
  simp only [Jfun]
  linarith [hco, hmul, hell]

/-! ## The direct method -/

/-- **F6, PROVED MODULO `WeakSeqCompact`**: existence and uniqueness of the minimiser. -/
theorem existsUniqueMin_of_weakSeqCompact (K : SOB1.Coef) (hC : PoincareTest C Ω) (hC0 : 0 ≤ C)
    (hΩ : IsFiniteMeasure (μΩ Ω)) (ell : H Ω →L[ℝ] ℝ) (h : WeakSeqCompact Ω) :
    ExistsUniqueMin K Ω ell := by
  have hInj : GradInj Ω := gradInj_of_poincare hC hC0
  have hA : 0 < coercA K C := coercA_pos K hC0
  have hB0 : 0 ≤ 2 * K.c * (μΩ Ω).real Set.univ := by
    have h1 : 0 ≤ (μΩ Ω).real Set.univ := by
      rw [Measure.real_def]
      exact ENNReal.toReal_nonneg
    have h2 : 0 < K.c := K.c_pos
    positivity
  have hmain0 := Jfun_coercive K hC hC0 hΩ ell
  have hBdd : BddBelow (Set.range (Jfun K ell)) := by
    refine ⟨-(‖ell‖ ^ 2) / (4 * coercA K C) - 2 * K.c * (μΩ Ω).real Set.univ, ?_⟩
    rintro _ ⟨y, rfl⟩
    have hc := hmain0 y
    have h4 : 4 * coercA K C * (coercA K C * ‖y‖ ^ 2 - ‖ell‖ * ‖y‖) =
        (2 * coercA K C * ‖y‖ - ‖ell‖) ^ 2 - ‖ell‖ ^ 2 := by ring
    have h6 : (-‖ell‖ ^ 2) / (4 * coercA K C) ≤
        coercA K C * ‖y‖ ^ 2 - ‖ell‖ * ‖y‖ := by
      rw [div_le_iff₀ (by positivity : (0:ℝ) < 4 * coercA K C)]
      nlinarith [h4, sq_nonneg (2 * coercA K C * ‖y‖ - ‖ell‖)]
    linarith [hc, h6]
  have hm_le : ∀ y : H Ω, sInf (Set.range (Jfun K ell)) ≤ Jfun K ell y :=
    fun y => csInf_le hBdd ⟨y, rfl⟩
  have hm0 : sInf (Set.range (Jfun K ell)) ≤ 0 := by
    have h := hm_le 0
    simpa [Jfun, Qfun_eq_zero] using h
  -- a minimising sequence
  have hex : ∀ n : ℕ, ∃ y : H Ω,
      Jfun K ell y < sInf (Set.range (Jfun K ell)) + 1 / (n + 1) := by
    intro n
    have hlt : sInf (Set.range (Jfun K ell)) < sInf (Set.range (Jfun K ell)) + 1 / ((n : ℝ) + 1) := by
      have hpos : (0:ℝ) < 1 / ((n : ℝ) + 1) := by
        apply one_div_pos.mpr
        have : (0:ℝ) ≤ (n : ℝ) := Nat.cast_nonneg n
        linarith
      linarith
    obtain ⟨v, hv, hylt⟩ := exists_lt_of_csInf_lt (Set.range_nonempty _) hlt
    obtain ⟨y, rfl⟩ := hv
    exact ⟨y, hylt⟩
  choose xn hxn using hex
  -- it is bounded, by coercivity
  have hbound : ∃ R : ℝ, ∀ n, ‖xn n‖ ≤ R := by
    refine ⟨max 1 ((‖ell‖ + 2 * K.c * (μΩ Ω).real Set.univ + 1) / coercA K C), fun n => ?_⟩
    by_contra hn
    push_neg at hn
    set B : ℝ := 2 * K.c * (μΩ Ω).real Set.univ with hBdef
    set R : ℝ := max 1 ((‖ell‖ + B + 1) / coercA K C) with hRdef
    have hR1 : (1:ℝ) ≤ R := le_max_left _ _
    have hRpos : 0 < R := by linarith
    have hnR : R < ‖xn n‖ := hn
    have hn1 : (1:ℝ) ≤ ‖xn n‖ := le_trans hR1 hnR.le
    have hle : (‖ell‖ + B + 1) / coercA K C ≤ R := le_max_right _ _
    have hRA : ‖ell‖ + B + 1 ≤ coercA K C * R := by
      have h3 : coercA K C * ((‖ell‖ + B + 1) / coercA K C) ≤ coercA K C * R :=
        mul_le_mul_of_nonneg_left hle hA.le
      have h4 : coercA K C * ((‖ell‖ + B + 1) / coercA K C) = ‖ell‖ + B + 1 := by
        field_simp
      linarith
    have hmonoA : coercA K C * R ≤ coercA K C * ‖xn n‖ :=
      mul_le_mul_of_nonneg_left hnR.le hA.le
    have h1 : Jfun K ell (xn n) < sInf (Set.range (Jfun K ell)) + 1 := by
      have h2 := hxn n
      have hstep : (1:ℝ) / (n + 1) ≤ 1 := by
        rw [div_le_one (by positivity)]
        push_cast
        linarith
      linarith
    have h2 : sInf (Set.range (Jfun K ell)) ≤ 0 := hm0
    have h3 := hmain0 (xn n)
    have h4 : coercA K C * ‖xn n‖ ^ 2 - ‖ell‖ * ‖xn n‖ - B < 1 := by linarith
    -- `B + 1 <= (B+1) * ||xn||` and `||ell|| * 1 <= ||ell|| * ||xn||`
    have h5 : B + 1 ≤ (B + 1) * ‖xn n‖ := by
      have : (0:ℝ) ≤ B + 1 := by linarith
      nlinarith
    have h6 : ‖ell‖ ≤ ‖ell‖ * ‖xn n‖ := by
      have : (0:ℝ) ≤ ‖ell‖ :=
        @ContinuousLinearMap.opNorm_nonneg ℝ ℝ (H Ω) ℝ _ _ _ _
          (UniformSpace.Completion.instNormedSpace ℝ (GraphSpace Ω)) _ (RingHom.id ℝ) ell
      nlinarith
    have h7 : coercA K C * ‖xn n‖ ^ 2 = ‖xn n‖ * (coercA K C * ‖xn n‖) := by ring
    nlinarith [h4, h5, h6, h7, hRA, hmonoA, hn1]
  obtain ⟨x, phi, hphi, hconv⟩ := h xn hbound
  -- the functional converges to the infimum along the subsequence
  have hJtend : Tendsto (fun k => Jfun K ell (xn (phi k))) atTop
      (𝓝 (sInf (Set.range (Jfun K ell)))) := by
    have hupper : Tendsto (fun k : ℕ => sInf (Set.range (Jfun K ell)) + 1 / (k + 1)) atTop
        (𝓝 (sInf (Set.range (Jfun K ell)) + 0)) :=
      tendsto_const_nhds.add tendsto_one_div_add_atTop_nhds_zero_nat
    rw [add_zero] at hupper
    have hlow : ∀ k, sInf (Set.range (Jfun K ell)) ≤ Jfun K ell (xn (phi k)) :=
      fun k => hm_le _
    have hup : ∀ k, Jfun K ell (xn (phi k)) ≤
        sInf (Set.range (Jfun K ell)) + 1 / (k + 1) := by
      intro k
      have h1 := hxn (phi k)
      have h2 : (1:ℝ) / (phi k + 1) ≤ 1 / (k + 1) := by
        refine one_div_le_one_div_of_le (by positivity) ?_
        have hm : k + 1 ≤ phi k + 1 := Nat.succ_le_succ (hphi.id_le k)
        exact_mod_cast hm
      linarith
    exact tendsto_of_tendsto_of_tendsto_of_le_of_le tendsto_const_nhds hupper hlow hup
  -- minimality, from the subgradient inequality at every fixed `y`
  have hkey : ∀ y : H Ω, Jfun K ell y + subgradFun K y (x - y) - ell (x - y) ≤
      sInf (Set.range (Jfun K ell)) := by
    intro y
    have hseq : ∀ k, Jfun K ell y + subgradFun K y (xn (phi k) - y) -
        ell (xn (phi k) - y) ≤ Jfun K ell (xn (phi k)) := by
      intro k
      have hq := Qfun_subgrad K y (xn (phi k))
      have hlin : ell (xn (phi k)) - ell y = ell (xn (phi k) - y) := (map_sub ell _ _).symm
      simp only [Jfun]
      linarith
    have htend : Tendsto (fun k => Jfun K ell y + subgradFun K y (xn (phi k) - y) -
        ell (xn (phi k) - y)) atTop
        (𝓝 (Jfun K ell y + subgradFun K y (x - y) - ell (x - y))) := by
      have h1 := hconv (subgradFun K y)
      have h2 := hconv ell
      have hy : ∀ k, subgradFun K y (xn (phi k) - y) =
          subgradFun K y (xn (phi k)) - subgradFun K y y := fun k => map_sub ..
      have hz : ∀ k, ell (xn (phi k) - y) = ell (xn (phi k)) - ell y := fun k => map_sub ..
      have h3 : subgradFun K y x - subgradFun K y y = subgradFun K y (x - y) := (map_sub ..).symm
      have h4 : ell x - ell y = ell (x - y) := (map_sub ..).symm
      have h5 : Tendsto (fun k => (Jfun K ell y +
          (subgradFun K y (xn (phi k)) - subgradFun K y y)) -
            (ell (xn (phi k)) - ell y)) atTop
          (𝓝 (Jfun K ell y + (subgradFun K y x - subgradFun K y y) - (ell x - ell y))) :=
        ((h1.sub_const _).const_add _).sub (h2.sub_const _)
      rw [h3, h4] at h5
      simpa only [hy, hz] using h5
    exact le_of_tendsto_of_tendsto htend hJtend (Filter.Eventually.of_forall hseq)
  have hxmin : Jfun K ell x ≤ sInf (Set.range (Jfun K ell)) := by
    have h := hkey x
    simpa [sub_self] using h
  have hxe : Jfun K ell x = sInf (Set.range (Jfun K ell)) :=
    le_antisymm hxmin (hm_le x)
  refine ⟨x, fun y => le_trans hxmin (hm_le y), ?_⟩
  intro y hy
  by_contra hne
  have hne' : x ≠ y := fun hxy => hne hxy.symm
  have hstrict := strictConvexQ_of_gradInj K hInj x y hne'
  have hye : Jfun K ell y = sInf (Set.range (Jfun K ell)) :=
    le_antisymm (le_trans (hy x) hxe.le) (hm_le y)
  have hmid : Jfun K ell ((1 / 2 : ℝ) • (x + y)) <
      (Jfun K ell x + Jfun K ell y) / 2 := by
    have hell : ell ((1 / 2 : ℝ) • (x + y)) = (ell x + ell y) / 2 := by
      rw [map_smul, map_add]
      simp only [smul_eq_mul]
      ring
    simp only [Jfun, hell]
    linarith [hstrict]
  have hle := hm_le ((1 / 2 : ℝ) • (x + y))
  linarith [hmid, hle, hxe, hye]

end QW5.S2bMulti
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
