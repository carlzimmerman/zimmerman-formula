import Mathlib
/-! CKP1 LABEL, P1. Push energy of charge rho with unit directions n on a finite lattice:
W(n) = sup over Y of [ sum_i rho_i <n_i, Y_i> - sum_c F_c( sqrt( sum_(e in c) |Y_(a e) - Y_(b e)|^2 ) ) - sum_i U_i(|Y_i|) ].
F_c: any response that does not fall with the gradient (form B's is one). U_i: any restoring energy, zero included.
Whatever Y does for directions n, the field |Y| along ONE direction does at least as well.
So the push energy is highest when all directions agree: the push scrambles, it never lines up. -/
open Finset
variable {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V]
variable {I C E : Type*} [Fintype I] [Fintype C]

/-- the bracket for directions `n` and field `Y` -/
noncomputable def pushE (ρ : I → ℝ) (F : C → ℝ → ℝ) (U : I → ℝ → ℝ) (ce : C → Finset E) (a b : E → I)
    (n Y : I → V) : ℝ :=
  ∑ i, ρ i * inner ℝ (n i) (Y i) - ∑ c, F c (Real.sqrt (∑ e ∈ ce c, ‖Y (a e) - Y (b e)‖ ^ 2)) - ∑ i, U i ‖Y i‖

/-- P1: one direction `m` everywhere, with the field `|Y| m`, does at least as well -/
theorem aligned_is_highest (ρ : I → ℝ) (hρ : ∀ i, 0 ≤ ρ i) (F : C → ℝ → ℝ)
    (hF : ∀ c x y, 0 ≤ x → x ≤ y → F c x ≤ F c y) (U : I → ℝ → ℝ) (ce : C → Finset E) (a b : E → I)
    (n Y : I → V) (hn : ∀ i, ‖n i‖ = 1) (m : V) (hm : ‖m‖ = 1) :
    pushE ρ F U ce a b n Y ≤ pushE ρ F U ce a b (fun _ => m) (fun i => ‖Y i‖ • m) := by
  unfold pushE
  have h1 : ∑ i, ρ i * inner ℝ (n i) (Y i) ≤ ∑ i, ρ i * inner ℝ m (‖Y i‖ • m) := by
    refine sum_le_sum fun i _ => mul_le_mul_of_nonneg_left ?_ (hρ i)
    have h := real_inner_le_norm (n i) (Y i)
    rw [hn i, one_mul] at h
    rw [real_inner_smul_right, real_inner_self_eq_norm_sq, hm]; simpa using h
  have h2 : ∑ c, F c (Real.sqrt (∑ e ∈ ce c, ‖‖Y (a e)‖ • m - ‖Y (b e)‖ • m‖ ^ 2))
      ≤ ∑ c, F c (Real.sqrt (∑ e ∈ ce c, ‖Y (a e) - Y (b e)‖ ^ 2)) := by
    refine sum_le_sum fun c _ => hF c _ _ (Real.sqrt_nonneg _) (Real.sqrt_le_sqrt (sum_le_sum fun e _ => ?_))
    rw [← sub_smul, norm_smul, hm, mul_one, Real.norm_eq_abs]
    exact pow_le_pow_left₀ (abs_nonneg _) (abs_norm_sub_norm_le _ _) 2
  have h3 : ∑ i, U i ‖‖Y i‖ • m‖ = ∑ i, U i ‖Y i‖ := by
    refine sum_congr rfl fun i _ => ?_
    rw [norm_smul, hm, mul_one, norm_norm]
  rw [h3]; linarith

/-- form B's response energy per a0^2, x - ln(1+x), does not fall with the gradient -/
theorem formB_response_monotone (x y : ℝ) (hx : 0 ≤ x) (h : x ≤ y) :
    x - Real.log (1 + x) ≤ y - Real.log (1 + y) := by
  have h1 : 0 < 1 + x := by linarith
  have h2 : 0 < 1 + y := by linarith
  have h3 := Real.log_le_sub_one_of_pos (div_pos h2 h1)
  rw [Real.log_div h2.ne' h1.ne'] at h3
  have h4 : (1 + y) / (1 + x) - 1 = (y - x) / (1 + x) := by field_simp; ring
  have h5 : (y - x) / (1 + x) ≤ y - x := div_le_self (by linarith) (by linarith)
  linarith

/-- two halos, push energy u s with u > 0 and s = n1 . n2: opposed is lowest, aligned is highest -/
theorem opposed_is_lowest (u : ℝ) (hu : 0 < u) (n m : V) (hn : ‖n‖ = 1) (hm : ‖m‖ = 1) :
    -u ≤ u * inner ℝ n m ∧ u * inner ℝ n m ≤ u := by
  have h := abs_real_inner_le_norm n m
  rw [hn, hm, one_mul, abs_le] at h
  constructor <;> nlinarith [h.1, h.2]

/-- the altered statement, that agreeing directions are the lowest, is false -/
theorem twin_aligned_lowest_false : ¬ ∀ (u : ℝ) (n m : ℝ), 0 < u → |n| = 1 → |m| = 1 → u ≤ u * (n * m) := by
  intro h; have := h 1 1 (-1) one_pos (by simp) (by simp); norm_num at this

#print axioms aligned_is_highest
#print axioms formB_response_monotone
#print axioms opposed_is_lowest
#print axioms twin_aligned_lowest_false
