import OWH16_Statement_2
/-! OWH16, proofs, part 6: the sizes of the conditions (W4), the count (W5), the two and two are pairs (A1). Information only; adopts nothing; kappa = 1/2 and 5.41 are FITTED; footings never pooled. -/
open Set
namespace OWH16

theorem w4 : W4 := by
  refine ⟨fun r c A B hc hA hB h => ⟨by norm_num, fun μ μ' h0 h1 => ?_⟩, ?_, ?_⟩
  · rw [h μ h0, h μ' (h0.trans h1)]
    have a0 : 0 < A * μ + B := by positivity
    have a1 : 0 ≤ A * μ' + B := by have := h0.trans h1; positivity
    set s := √(A * μ + B)
    set s' := √(A * μ' + B)
    have s0 : 0 < s := Real.sqrt_pos.2 a0
    have s2 : s ^ 2 = A * μ + B := Real.sq_sqrt a0.le
    have s2' : s' ^ 2 = A * μ' + B := Real.sq_sqrt a1
    have d : 0 ≤ μ' - μ := sub_nonneg.2 h1
    -- the root lies below its tangent
    have k : s' * (2 * s) ≤ 2 * s ^ 2 + A * (μ' - μ) := by nlinarith [sq_nonneg (s' - s)]
    refine le_of_mul_le_mul_right ?_ (show 0 < 2 * s by positivity)
    have k1 := mul_le_mul_of_nonneg_left k (mul_nonneg hc.le h0)
    have k2 : 0 ≤ c * (μ' - μ) * B := by positivity
    calc (c * s' - c * s) * μ * (2 * s) = c * μ * (s' * (2 * s)) - c * μ * (2 * s ^ 2) := by ring
      _ ≤ c * (μ' - μ) * (A * μ) := by linarith
      _ ≤ c * (μ' - μ) * s ^ 2 := by rw [s2]; linarith
      _ = _ := by ring
  all_goals
    intro be anu aD D y m M hD b0 b1 n0 n1 a0 a1 y0 y1 m0 m1 M1
    have mp : 0 < m := by linarith
    have yy : y ^ 2 ≤ (1 / 10000) ^ 2 := pow_le_pow_left₀ y0 y1 2
    have mm : (9 / 10 : ℝ) ^ 2 ≤ m ^ 2 := pow_le_pow_left₀ (by norm_num) (by linarith) 2
    have p1 : anu * y ≤ D / 2 * (1 / 10000) := mul_le_mul n1 y1 y0 (by linarith)
    have p2 : aD * y ^ 2 ≤ D / 1000 * (1 / 10000) ^ 2 := mul_le_mul a1 yy (by positivity) (by linarith)
    have p3 := mul_le_mul b1 (show M - m ≤ 21 / 20 - 19 / 20 by linarith) (sub_nonneg.2 m1) (by linarith)
    simp only [toll]
  · have p4 := mul_le_mul_of_nonneg_right m0 hD.le
    refine ⟨by nlinarith, ?_⟩
    have : 64 * aD * y ^ 2 * 10 ^ 2 * (1 + 2 * (1 / 2) * 10 ^ 3) ^ 2 / m ≤ D * (7 / 100) := by
      rw [div_le_iff₀ mp]
      have := mul_le_mul_of_nonneg_left m0 hD.le
      nlinarith
    linarith
  · have p5 := mul_le_mul b1 (show M - m ≤ 101 / 100 - 99 / 100 by linarith) (sub_nonneg.2 m1) (by linarith)
    have p4 := mul_le_mul_of_nonneg_right m0 hD.le
    refine ⟨by nlinarith, ?_⟩
    have : 64 * aD * y ^ 2 * 1000 ^ 2 * (1 + 2 * 0 * 1000 ^ 3) ^ 2 / m ≤ D * (1 / 100) := by
      rw [div_le_iff₀ mp]
      have := mul_le_mul_of_nonneg_left m0 hD.le
      nlinarith
    linarith

/-! ### two and two -/

/-- a table without trace told by five numbers -/
noncomputable def five : flat3 ≃ₗ[ℝ] (Fin 5 → ℝ) where
  toFun A := ![(A : Fin 3 → Fin 3 → ℝ) 0 0, (A : Fin 3 → Fin 3 → ℝ) 1 1, (A : Fin 3 → Fin 3 → ℝ) 0 1, (A : Fin 3 → Fin 3 → ℝ) 0 2, (A : Fin 3 → Fin 3 → ℝ) 1 2]
  map_add' A B := by ext i; fin_cases i <;> rfl
  map_smul' c A := by ext i; fin_cases i <;> rfl
  invFun v := ⟨![![v 0, v 2, v 3], ![v 2, v 1, v 4], ![v 3, v 4, -v 0 - v 1]], by
    refine ⟨fun i j => ?_, ?_⟩
    · fin_cases i <;> fin_cases j <;> rfl
    · rw [Fin.sum_univ_three]; show v 0 + v 1 + (-v 0 - v 1) = 0; ring⟩
  left_inv A := by
    obtain ⟨A, hs, ht⟩ := A
    rw [Fin.sum_univ_three] at ht
    apply Subtype.ext; funext i j
    fin_cases i <;> fin_cases j
    · rfl
    · rfl
    · rfl
    · exact hs 0 1
    · rfl
    · rfl
    · exact hs 0 2
    · exact hs 1 2
    · show -A 0 0 - A 1 1 = A 2 2; linarith
  right_inv v := by ext i; fin_cases i <;> rfl

instance : FiniteDimensional ℝ flat3 := Module.Finite.equiv five.symm
lemma flat_five : Module.finrank ℝ flat3 = 5 := by rw [five.finrank_eq, Module.finrank_fin_fun]

lemma sq3 {q : Fin 3 → ℝ} (h : q ≠ 0) : 0 < q 0 ^ 2 + q 1 ^ 2 + q 2 ^ 2 := by
  by_contra c
  have : ∀ i, q i = 0 := fun i => by
    have h0 := sq_nonneg (q 0); have h1 := sq_nonneg (q 1); have h2 := sq_nonneg (q 2)
    have : q i ^ 2 = 0 := by fin_cases i <;> [show q 0 ^ 2 = 0; show q 1 ^ 2 = 0; show q 2 ^ 2 = 0] <;> linarith
    exact pow_eq_zero_iff two_ne_zero |>.1 this
  exact h (funext this)

/-- what a wave of new coordinates makes -/
noncomputable def make (q : Fin 3 → ℝ) : (Fin 3 → ℝ) →ₗ[ℝ] flat3 where
  toFun v := ⟨fun i j => q i * v j + v i * q j - (if i = j then 2 / 3 * ∑ l, q l * v l else 0), fun i j => by
      by_cases h : i = j
      · rw [h]
      · simp only [h, Ne.symm h, ite_false]; ring, by
      simp only [Fin.sum_univ_three, ite_true]; ring⟩
  map_add' v w := by
    apply Subtype.ext; funext i j
    show q i * (v j + w j) + (v i + w i) * q j - (if i = j then 2 / 3 * ∑ l, q l * (v l + w l) else 0) = (q i * v j + v i * q j - (if i = j then 2 / 3 * ∑ l, q l * v l else 0)) + (q i * w j + w i * q j - (if i = j then 2 / 3 * ∑ l, q l * w l else 0))
    by_cases h : i = j
    · simp only [h, ite_true, Fin.sum_univ_three]; ring
    · simp only [h, ite_false]; ring
  map_smul' c v := by
    apply Subtype.ext; funext i j
    show q i * (c * v j) + (c * v i) * q j - (if i = j then 2 / 3 * ∑ l, q l * (c * v l) else 0) = c * (q i * v j + v i * q j - (if i = j then 2 / 3 * ∑ l, q l * v l else 0))
    by_cases h : i = j
    · simp only [h, ite_true, Fin.sum_univ_three]; ring
    · simp only [h, ite_false]; ring

/-- what stands along q -/
noncomputable def along (q : Fin 3 → ℝ) : flat3 →ₗ[ℝ] (Fin 3 → ℝ) where
  toFun A j := ∑ i, q i * (A : Fin 3 → Fin 3 → ℝ) i j
  map_add' A B := by funext j; simp only [Submodule.coe_add, Pi.add_apply, mul_add, Finset.sum_add_distrib]
  map_smul' c A := by funext j; simp only [Submodule.coe_smul, Pi.smul_apply, smul_eq_mul, RingHom.id_apply, Finset.mul_sum]; exact Finset.sum_congr rfl fun i _ => by ring

/-- the one after the other loses nothing -/
lemma both {q : Fin 3 → ℝ} (h : q ≠ 0) : Function.Injective (along q ∘ₗ make q) := by
  rw [← LinearMap.ker_eq_bot, LinearMap.ker_eq_bot']
  intro v hv
  have p := sq3 h
  have e : ∀ j, ∑ i, q i * (q i * v j + v i * q j - (if i = j then 2 / 3 * ∑ l, q l * v l else 0)) = 0 := fun j => congrFun hv j
  have f : ∀ j, (q 0 ^ 2 + q 1 ^ 2 + q 2 ^ 2) * v j + (q 0 * v 0 + q 1 * v 1 + q 2 * v 2) * q j / 3 = 0 := fun j => by
    have := e j
    fin_cases j <;> simp [Fin.sum_univ_three] at this ⊢ <;> linarith
  have d : q 0 * v 0 + q 1 * v 1 + q 2 * v 2 = 0 := by
    have : (q 0 ^ 2 + q 1 ^ 2 + q 2 ^ 2) * (q 0 * v 0 + q 1 * v 1 + q 2 * v 2) = 0 := by linear_combination 3 / 4 * (q 0 * f 0 + q 1 * f 1 + q 2 * f 2)
    exact (mul_eq_zero.1 this).resolve_left p.ne'
  funext j
  have := f j
  rw [d, zero_mul, zero_div, add_zero] at this
  exact (mul_eq_zero.1 this).resolve_left p.ne'

theorem w5 : W5 := by
  intro q hq
  have b := both hq
  rw [LinearMap.coe_comp] at b
  have mi : Function.Injective (make q) := b.of_comp
  have al : Function.Surjective (along q) := by
    have : Function.Surjective (along q ∘ₗ make q) := LinearMap.injective_iff_surjective.1 (both hq)
    rw [LinearMap.coe_comp] at this; exact this.of_comp
  constructor
  · have k : across q = LinearMap.ker (along q) := by
      ext A; rw [LinearMap.mem_ker]
      exact ⟨fun h => funext h, fun h j => congrFun h j⟩
    have r := (along q).finrank_range_add_finrank_ker
    rw [LinearMap.range_eq_top.2 al, finrank_top, Module.finrank_fin_fun, flat_five] at r
    rw [k]; omega
  · have k : named q = LinearMap.range (make q) := by
      refine le_antisymm (Submodule.span_le.2 ?_) ?_
      · rintro A ⟨v, hv⟩; exact ⟨v, Subtype.ext (funext fun i => funext fun j => (hv i j).symm)⟩
      · rintro _ ⟨v, rfl⟩; exact Submodule.subset_span ⟨v, fun i j => rfl⟩
    have r := (named q).finrank_quotient_add_finrank
    rw [k, LinearMap.finrank_range_of_inj mi, Module.finrank_fin_fun, flat_five] at r
    rw [k]; omega

/-! ### pairs -/

lemma meet_make {q : Fin 3 → ℝ} (B : flat3) (v : Fin 3 → ℝ) : meet B (make q v) = 2 * ∑ j, along q B j * v j := by
  obtain ⟨B, hs, ht⟩ := B
  rw [Fin.sum_univ_three] at ht
  show ∑ i, ∑ j, B i j * (q i * v j + v i * q j - (if i = j then 2 / 3 * ∑ l, q l * v l else 0)) = 2 * ∑ j, (∑ i, q i * B i j) * v j
  have h1 := hs 1 0; have h2 := hs 2 0; have h3 := hs 2 1
  have h0 : B 2 2 = -B 0 0 - B 1 1 := by linarith
  simp [Fin.sum_univ_three, h0, h1, h2, h3]
  ring

lemma named_make (q : Fin 3 → ℝ) : named q = LinearMap.range (make q) := by
  refine le_antisymm (Submodule.span_le.2 ?_) ?_
  · rintro A ⟨v, hv⟩; exact ⟨v, Subtype.ext (funext fun i => funext fun j => (hv i j).symm)⟩
  · rintro _ ⟨v, rfl⟩; exact Submodule.subset_span ⟨v, fun i j => rfl⟩

lemma meet_self {B : flat3} (h : meet B B = 0) : B = 0 := by
  have e : ∀ i j, (B : Fin 3 → Fin 3 → ℝ) i j = 0 := by
    have n : ∀ i j, 0 ≤ (B : Fin 3 → Fin 3 → ℝ) i j * (B : Fin 3 → Fin 3 → ℝ) i j := fun i j => mul_self_nonneg _
    intro i j
    have a := (Finset.sum_eq_zero_iff_of_nonneg fun i _ => Finset.sum_nonneg fun j _ => n i j).1 h i (Finset.mem_univ i)
    exact mul_self_eq_zero.1 ((Finset.sum_eq_zero_iff_of_nonneg fun j _ => n i j).1 a j (Finset.mem_univ j))
  exact Subtype.ext (funext fun i => funext fun j => e i j)

theorem a1 : A1 := by
  intro q hq
  refine ⟨fun B hB A hA => ?_, fun B _ h => meet_self (h B), fun A h => ?_⟩
  · rw [named_make] at hA
    obtain ⟨v, rfl⟩ := hA
    rw [meet_make]
    have : ∀ j, along q B j = 0 := hB
    simp [this]
  · -- take from A what coordinates make, so that nothing is left along q
    have su : Function.Surjective (along q ∘ₗ make q) := LinearMap.injective_iff_surjective.1 (both hq)
    obtain ⟨v, hv⟩ := su (along q A)
    have hB : A - make q v ∈ across q := fun j => by
      have : along q (A - make q v) = 0 := by rw [map_sub]; exact sub_eq_zero.2 hv.symm
      exact congrFun this j
    have z1 := h _ hB
    have z2 : meet (A - make q v : flat3) (make q v) = 0 := by
      rw [meet_make]
      have : ∀ j, along q (A - make q v) j = 0 := hB
      simp [this]
    have z3 : meet (A - make q v : flat3) (A - make q v : flat3) = 0 := by
      have : meet (A - make q v : flat3) (A - make q v : flat3) = meet (A - make q v : flat3) A - meet (A - make q v : flat3) (make q v) := by
        simp only [meet, ← Finset.sum_sub_distrib, ← mul_sub]; rfl
      rw [this, z1, z2, sub_zero]
    have := sub_eq_zero.1 (meet_self z3)
    rw [named_make, this]; exact ⟨v, rfl⟩

end OWH16
