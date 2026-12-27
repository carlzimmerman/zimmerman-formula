import LCC13_Sums
/-! What is zero on the mean in a flat box, summed in squares, against its slopes: C^2 = 3/2 A^2 will do. One coordinate at a time. -/
open MeasureTheory Set Filter Topology
namespace LCC13.LongFlat
open LCC9 (cube cube_compact)

variable {A : ℝ}

/-- one coordinate split off -/
lemma split {n : ℕ} (A : ℝ) {F : (Fin (n + 1) → ℝ) → ℝ} (hF : Continuous F) :
    ∫ x in Icc (0 : Fin (n + 1) → ℝ) (fun _ => A), F x = ∫ a in Icc 0 A, ∫ y in Icc (0 : Fin n → ℝ) (fun _ => A), F (Fin.cons a y) := by
  have e := (volume_preserving_piFinSuccAbove (fun _ : Fin (n + 1) => ℝ) 0).symm
  have ec : ∀ (a : ℝ) (y : Fin n → ℝ), (MeasurableEquiv.piFinSuccAbove (fun _ : Fin (n + 1) => ℝ) 0).symm (a, y) = (Fin.cons a y : Fin (n + 1) → ℝ) := fun a y => by
    funext c; refine Fin.cases ?_ (fun i => ?_) c
    · rfl
    · rfl
  have pre : (MeasurableEquiv.piFinSuccAbove (fun _ : Fin (n + 1) => ℝ) 0).symm ⁻¹' Icc (0 : Fin (n + 1) → ℝ) (fun _ => A) = Icc (0 : ℝ) A ×ˢ Icc (0 : Fin n → ℝ) (fun _ => A) := by
    ext ⟨a, y⟩
    simp only [mem_preimage, mem_prod, mem_Icc, Pi.le_def, MeasurableEquiv.piFinSuccAbove_symm_apply, Fin.forall_fin_succ, Fin.insertNthEquiv_zero, Fin.consEquiv_apply, Fin.cons_zero, Fin.cons_succ, Pi.zero_apply]
    tauto
  have c : Continuous fun p : ℝ × (Fin n → ℝ) => F (Fin.cons p.1 p.2) := hF.comp (continuous_pi fun c => by
    refine Fin.cases ?_ (fun i => ?_) c
    · exact continuous_fst
    · exact (continuous_apply i).comp continuous_snd)
  rw [← e.setIntegral_preimage_emb (MeasurableEquiv.measurableEmbedding _), pre, Measure.volume_eq_prod, setIntegral_prod]
  · simp only [ec]
  · refine ContinuousOn.integrableOn_compact (isCompact_Icc.prod isCompact_Icc) ?_
    rw [show (fun x : ℝ × (Fin n → ℝ) => F ((MeasurableEquiv.piFinSuccAbove (fun _ : Fin (n + 1) => ℝ) 0).symm x)) = fun p => F (Fin.cons p.1 p.2) from funext fun p => congrArg F (ec p.1 p.2)]
    exact c.continuousOn

lemma vec_cont : Continuous fun p : ℝ × ℝ × ℝ => (![p.1, p.2.1, p.2.2] : Fin 3 → ℝ) := by
  refine continuous_pi fun i => ?_
  fin_cases i <;> simp <;> fun_prop

lemma three (A : ℝ) {F : (Fin 3 → ℝ) → ℝ} (hF : Continuous F) : ∫ x in cube A, F x = ∫ a in Icc 0 A, ∫ b in Icc 0 A, ∫ c in Icc 0 A, F ![a, b, c] := by
  have cc : ∀ (n : ℕ) (a : ℝ), Continuous fun y : Fin n → ℝ => (Fin.cons a y : Fin (n + 1) → ℝ) := fun n a => continuous_pi fun c => by
    refine Fin.cases ?_ (fun i => ?_) c
    · exact continuous_const
    · exact continuous_apply i
  unfold cube
  rw [split A hF]
  refine integral_congr_ae (ae_of_all _ fun a => ?_)
  refine (split A (hF.comp (cc 2 a))).trans ?_
  refine integral_congr_ae (ae_of_all _ fun b => ?_)
  refine (split A (hF.comp ((cc 2 a).comp (cc 1 b)))).trans ?_
  refine integral_congr_ae (ae_of_all _ fun c => ?_)
  change ∫ y in _, F (Fin.cons a (Fin.cons b (Fin.cons c y))) = _
  have : Icc (0 : Fin 0 → ℝ) (fun _ => A) = univ := by ext y; simp
  rw [this, Measure.restrict_univ, integral_unique]
  have v : (volume : Measure (Fin 0 → ℝ)).real univ = 1 := by simp [Measure.real, volume_pi]
  rw [v, one_smul]; congr 1

lemma line (hA : 0 < A) (c : ℝ) : ∫ _x in Icc 0 A, c = A * c := by
  rw [setIntegral_const]; simp [Measure.real, hA.le]

lemma swap (A : ℝ) {F : ℝ → ℝ → ℝ} (h : Continuous fun p : ℝ × ℝ => F p.1 p.2) : ∫ a in Icc 0 A, ∫ b in Icc 0 A, F a b = ∫ b in Icc 0 A, ∫ a in Icc 0 A, F a b := by
  refine integral_integral_swap ?_
  rw [Measure.prod_restrict]
  exact h.continuousOn.integrableOn_compact (isCompact_Icc.prod isCompact_Icc)

/-- one dimension: two values differ, squared, by at most A times the sum of the slope squared -/
lemma step (hA : 0 < A) {u v : ℝ → ℝ} (hd : ∀ s, HasDerivAt u (v s) s) (hv : Continuous v) {a b : ℝ} (ha : a ∈ Icc 0 A) (hb : b ∈ Icc 0 A) :
    (u a - u b) ^ 2 ≤ A * ∫ s in Icc 0 A, v s ^ 2 := by
  wlog h : b ≤ a generalizing a b
  · rw [show (u a - u b) ^ 2 = (u b - u a) ^ 2 by ring]; exact this hb ha (le_of_not_ge h)
  have i1 : ∀ x y, IntervalIntegrable v volume x y := fun x y => hv.intervalIntegrable x y
  have i2 : ∀ x y, IntervalIntegrable (fun s => v s ^ 2) volume x y := fun x y => (hv.pow 2).intervalIntegrable x y
  have f : ∫ s in b..a, v s = u a - u b := intervalIntegral.integral_eq_sub_of_hasDerivAt (fun s _ => hd s) (i1 _ _)
  set d := u a - u b
  have p : 0 ≤ ∫ s in b..a, (A * v s - d) ^ 2 := intervalIntegral.integral_nonneg h fun s _ => sq_nonneg _
  have e : ∫ s in b..a, (A * v s - d) ^ 2 = A ^ 2 * (∫ s in b..a, v s ^ 2) - 2 * A * d * d + (a - b) * d ^ 2 := by
    have : (fun s => (A * v s - d) ^ 2) = fun s => (A ^ 2 * v s ^ 2 - 2 * A * d * v s) + d ^ 2 := by funext s; ring
    rw [this, intervalIntegral.integral_add (((i2 _ _).const_mul _).sub ((i1 _ _).const_mul _)) intervalIntegrable_const, intervalIntegral.integral_sub ((i2 _ _).const_mul _) ((i1 _ _).const_mul _),
      intervalIntegral.integral_const_mul, intervalIntegral.integral_const_mul, f, intervalIntegral.integral_const, smul_eq_mul]
  have m : ∫ s in b..a, v s ^ 2 ≤ ∫ s in Icc 0 A, v s ^ 2 := by
    rw [intervalIntegral.integral_of_le h]
    exact setIntegral_mono_set ((hv.pow 2).continuousOn.integrableOn_compact isCompact_Icc) (ae_of_all _ fun s => sq_nonneg _) (ae_of_all _ fun s hs => ⟨hb.1.trans hs.1.le, hs.2.trans ha.2⟩)
  rw [e] at p
  have w : (a - b) * d ^ 2 ≤ A * d ^ 2 := mul_le_mul_of_nonneg_right (by linarith [ha.2, hb.1]) (sq_nonneg d)
  have : A * d ^ 2 ≤ A * (A * ∫ s in Icc 0 A, v s ^ 2) := by nlinarith [mul_le_mul_of_nonneg_left m (sq_nonneg A)]
  exact le_of_mul_le_mul_left this hA

end LCC13.LongFlat
