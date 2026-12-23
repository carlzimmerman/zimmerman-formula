import Mathlib
/-! # CXC1, altered copies: Lean must REFUSE each of the four theorems (i) to (iv) below (exit 1)
The helper lemmas `shrink` and `stays_negative` are unchanged and must pass. The proofs are those of `CXC1.lean`; in (iii), where no
Lipschitz constant is left, the number 1 is put in its place so that the refusal comes from the missing Lipschitz bound.
A refused proof does not show that a statement is false; `CXC1.lean` proves that these four are
(`T1_plus_false`, `T2_reversed_false`, `T2_continuous_false`, `T4_no_n_false`). -/
open Real Set Filter Topology
open scoped NNReal
namespace CXC1F

variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]
variable {F : Type*} [NormedAddCommGroup F] [NormedSpace ℝ F]

/-- The tool: a quantity whose rate is at most `K` times its size cannot shrink faster than `exp (-K t)`.
(Gronwall's inequality, run backwards in time from `t` to `0`.) -/
theorem shrink {f f' : ℝ → E} {K T : ℝ} (hf : ∀ t ∈ Icc 0 T, HasDerivWithinAt f (f' t) (Icc 0 T) t)
    (hb : ∀ t ∈ Icc 0 T, ‖f' t‖ ≤ K * ‖f t‖) {t : ℝ} (ht : t ∈ Icc 0 T) : ‖f 0‖ * exp (-(K * t)) ≤ ‖f t‖ := by
  have hmaps : MapsTo (fun s : ℝ => t - s) (Icc 0 t) (Icc 0 T) := fun s hs =>
    ⟨by linarith [hs.2], by linarith [hs.1, ht.2]⟩
  have hd : ∀ s ∈ Icc 0 t, HasDerivWithinAt (fun s => f (t - s)) (-f' (t - s)) (Icc 0 t) s := by
    intro s hs
    have h1 : HasDerivWithinAt (fun s : ℝ => t - s) (-1) (Icc 0 t) s := ((hasDerivAt_id s).const_sub t).hasDerivWithinAt
    have h2 := HasDerivWithinAt.scomp s (hf (t - s) (hmaps hs)) h1 hmaps
    rw [neg_one_smul] at h2
    exact h2
  have h := norm_le_gronwallBound_of_norm_deriv_right_le (K := K) (ε := 0) (δ := ‖f t‖)
    (fun s hs => (hd s hs).continuousWithinAt)
    (fun s hs => (hd s ⟨hs.1, hs.2.le⟩).mono_of_mem_nhdsWithin (Icc_mem_nhdsGE_of_mem hs)) (by simp)
    (fun s hs => by rw [norm_neg, add_zero]; exact hb _ (hmaps ⟨hs.1, hs.2.le⟩)) t ⟨ht.1, le_rfl⟩
  rw [gronwallBound_ε0, sub_self, sub_zero] at h
  rw [exp_neg, ← div_eq_mul_inv, div_le_iff₀ (exp_pos _)]
  exact h

/-- The tool on a line: such a quantity cannot change its sign. -/
theorem stays_negative {f f' : ℝ → ℝ} {K T : ℝ} (hf : ∀ t ∈ Icc 0 T, HasDerivWithinAt f (f' t) (Icc 0 T) t)
    (hb : ∀ t ∈ Icc 0 T, |f' t| ≤ K * |f t|) (h0 : f 0 < 0) {t : ℝ} (ht : t ∈ Icc 0 T) : f t < 0 := by
  by_contra hcon
  have hc : ContinuousOn f (Icc 0 t) := fun s hs =>
    (hf s ⟨hs.1, hs.2.trans ht.2⟩).continuousWithinAt.mono (Icc_subset_Icc_right ht.2)
  obtain ⟨s, hs, e⟩ := intermediate_value_Icc ht.1 hc ⟨h0.le, not_lt.1 hcon⟩
  have h := shrink hf hb (t := s) ⟨hs.1, hs.2.trans ht.2⟩
  rw [e, norm_zero] at h
  exact absurd h (not_le.2 (mul_pos (norm_pos_iff.2 h0.ne) (exp_pos _)))

/-- (i) T1 with `exp (+K t)` in place of `exp (-K t)` -/
theorem no_meeting_dist_plus {v : ℝ → E → E} {K : ℝ≥0} {T : ℝ} {x y : ℝ → E}
    (hv : ∀ t ∈ Icc 0 T, LipschitzWith K (v t))
    (hx : ∀ t ∈ Icc 0 T, HasDerivWithinAt x (v t (x t)) (Icc 0 T) t)
    (hy : ∀ t ∈ Icc 0 T, HasDerivWithinAt y (v t (y t)) (Icc 0 T) t) :
    ∀ t ∈ Icc 0 T, dist (x 0) (y 0) * exp (K * t) ≤ dist (x t) (y t) := by
  intro t ht
  have h := shrink (f := fun t => x t - y t) (fun s hs => (hx s hs).fun_sub (hy s hs))
    (fun s hs => by simpa only [dist_eq_norm] using (hv s hs).dist_le_mul (x s) (y s)) ht
  simpa only [dist_eq_norm] using h

/-- (ii) T2 with the order reversed at the end -/
theorem order_line_reversed {v : ℝ → ℝ → ℝ} {K : ℝ≥0} {T : ℝ} {x y : ℝ → ℝ}
    (hv : ∀ t ∈ Icc 0 T, LipschitzWith K (v t))
    (hx : ∀ t ∈ Icc 0 T, HasDerivWithinAt x (v t (x t)) (Icc 0 T) t)
    (hy : ∀ t ∈ Icc 0 T, HasDerivWithinAt y (v t (y t)) (Icc 0 T) t) (h0 : x 0 < y 0) :
    ∀ t ∈ Icc 0 T, y t < x t := fun t ht =>
  sub_neg.1 (stays_negative (f := fun t => x t - y t) (fun s hs => (hx s hs).fun_sub (hy s hs))
    (fun s hs => by simpa only [Real.dist_eq] using (hv s hs).dist_le_mul (x s) (y s)) (sub_neg.2 h0) ht)

/-- (iii) T2 with a velocity that is only continuous in place, not Lipschitz -/
theorem order_line_continuous {v : ℝ → ℝ → ℝ} {T : ℝ} {x y : ℝ → ℝ}
    (hv : ∀ t ∈ Icc 0 T, Continuous (v t))
    (hx : ∀ t ∈ Icc 0 T, HasDerivWithinAt x (v t (x t)) (Icc 0 T) t)
    (hy : ∀ t ∈ Icc 0 T, HasDerivWithinAt y (v t (y t)) (Icc 0 T) t) (h0 : x 0 < y 0) :
    ∀ t ∈ Icc 0 T, x t < y t := fun t ht =>
  sub_neg.1 (stays_negative (K := 1) (f := fun t => x t - y t) (fun s hs => (hx s hs).fun_sub (hy s hs))
    (fun s hs => by simpa only [Real.dist_eq] using (hv s hs).dist_le_mul (x s) (y s)) (sub_neg.2 h0) ht)

variable {ι : Type*} [Fintype ι] [DecidableEq ι]

/-- the rate in time of `f` at the place `x` -/
noncomputable def dt (f : ℝ → (ι → ℝ) → ℝ) (t : ℝ) (x : ι → ℝ) : ℝ := deriv (fun s => f s x) t
/-- the slope of `f` along the direction `i` at time `t` -/
noncomputable def dx (f : ℝ → (ι → ℝ) → ℝ) (i : ι) (t : ℝ) (x : ι → ℝ) : ℝ := deriv (fun s => f t (Function.update x i s)) (x i)
/-- the divergence of the velocity -/
noncomputable def dv (v : ℝ → (ι → ℝ) → ι → ℝ) (t : ℝ) (x : ι → ℝ) : ℝ := ∑ i, dx (fun s y => v s y i) i t x

/-- matter is conserved at `(t, x)`: `d_t rho + sum v_i d_i rho + rho div v = 0` -/
def Conserved (ρ : ℝ → (ι → ℝ) → ℝ) (v : ℝ → (ι → ℝ) → ι → ℝ) (t : ℝ) (x : ι → ℝ) : Prop :=
  dt ρ t x + ∑ i, v t x i * dx ρ i t x + ρ t x * dv v t x = 0
/-- ALTERED: `h div v` in place of `(h / n) div v` -/
def DepthLaw (n : ℝ) (h : ℝ → (ι → ℝ) → ℝ) (v : ℝ → (ι → ℝ) → ι → ℝ) (t : ℝ) (x : ι → ℝ) : Prop :=
  dt h t x + ∑ i, v t x i * dx h i t x + h t x * dv v t x = 0

/-- (iv) T4 with `h div v` in place of `(h / n) div v` -/
theorem twin_no_n {C n : ℝ} (hC : 0 < C) (hn : 0 < n) {h : ℝ → (ι → ℝ) → ℝ} (v : ℝ → (ι → ℝ) → ι → ℝ) {t : ℝ} {x : ι → ℝ}
    (hh : 0 < h t x) (ht : DifferentiableAt ℝ (fun s => h s x) t)
    (hx : ∀ i, DifferentiableAt ℝ (fun s => h t (Function.update x i s)) (x i)) :
    Conserved (fun s y => C * h s y ^ n) v t x ↔ DepthLaw n h v t x := by
  have e1 : dt (fun s y => C * h s y ^ n) t x = C * n * h t x ^ (n - 1) * dt h t x := by
    have := ((ht.hasDerivAt.rpow_const (p := n) (Or.inl hh.ne')).const_mul C).deriv
    unfold dt; rw [this]; ring
  have e2 : ∀ i, dx (fun s y => C * h s y ^ n) i t x = C * n * h t x ^ (n - 1) * dx h i t x := by
    intro i
    have h0 : h t (Function.update x i (x i)) ≠ 0 := by rw [Function.update_eq_self]; exact hh.ne'
    have := (((hx i).hasDerivAt.rpow_const (p := n) (Or.inl h0)).const_mul C).deriv
    unfold dx; rw [this, Function.update_eq_self]; ring
  have e3 : h t x ^ n = h t x ^ (n - 1) * h t x := by rw [rpow_sub_one hh.ne', div_mul_cancel₀ _ hh.ne']
  have e4 : dt (fun s y => C * h s y ^ n) t x + ∑ i, v t x i * dx (fun s y => C * h s y ^ n) i t x + C * h t x ^ n * dv v t x
      = C * n * h t x ^ (n - 1) * (dt h t x + ∑ i, v t x i * dx h i t x + h t x * dv v t x) := by
    have e5 : ∑ i, v t x i * dx (fun s y => C * h s y ^ n) i t x = C * n * h t x ^ (n - 1) * ∑ i, v t x i * dx h i t x := by
      rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun i _ => by rw [e2]; ring
    rw [e1, e5, e3]; field_simp
  unfold Conserved DepthLaw
  rw [e4]
  exact mul_eq_zero.trans (or_iff_right (mul_pos (mul_pos hC hn) (rpow_pos_of_pos hh _)).ne')

end CXC1F
