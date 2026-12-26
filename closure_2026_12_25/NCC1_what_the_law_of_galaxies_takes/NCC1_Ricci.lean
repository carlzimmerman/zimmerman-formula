import NCC1_Curv
/-! Ricci's and Einstein's tensor of the round metric. -/
open MeasureTheory Set Filter Topology
namespace NCC1

section
variable {N A : ℝ → ℝ} {R : ℝ} (hN : ContDiffOn ℝ 2 N (Ioo 0 R)) (hA : ContDiffOn ℝ 1 A (Ioo 0 R)) (hn : ∀ r ∈ Ioo 0 R, 0 < N r) (ha : ∀ r ∈ Ioo 0 R, 0 < A r)

include hN in
lemma N_diff {r : ℝ} (h : r ∈ Ioo 0 R) : DifferentiableAt ℝ N r := ((hN.contDiffAt (isOpen_Ioo.mem_nhds h)).differentiableAt (by simp))
include hA in
lemma A_diff {r : ℝ} (h : r ∈ Ioo 0 R) : DifferentiableAt ℝ A r := ((hA.contDiffAt (isOpen_Ioo.mem_nhds h)).differentiableAt (by simp))
include hN in
lemma N1_diff {r : ℝ} (h : r ∈ Ioo 0 R) : HasDerivAt (deriv N) (deriv (deriv N) r) r := by
  have k : ContDiffOn ℝ (1 + 1) N (Ioo 0 R) := by simpa [one_add_one_eq_two] using hN
  have := ((contDiffOn_succ_iff_deriv_of_isOpen isOpen_Ioo).1 k).2.2
  exact ((this.contDiffAt (isOpen_Ioo.mem_nhds h)).differentiableAt (by simp)).hasDerivAt

/-- the four parts of Ricci's tensor -/
noncomputable def ricT (n n1 n2 a a1 r s : ℝ) : Fin 4 → ℝ :=
  ![n * n2 / a ^ 2 - n * n1 * a1 / a ^ 3 + 2 * n * n1 / (r * a ^ 2), -(n2 / n) + n1 * a1 / (n * a) + 2 * a1 / (r * a), 1 - 1 / a ^ 2 + r * a1 / a ^ 3 - r * n1 / (n * a ^ 2),
    s ^ 2 * (1 - 1 / a ^ 2 + r * a1 / a ^ 3 - r * n1 / (n * a ^ 2))]

include hN hA hn ha
lemma gam_near {x : Event} (h1 : x 1 ∈ Ioo 0 R) (h2 : x 2 ∈ Ioo 0 Real.pi) (k i j : Fin 4) : Gam (round N A) k i j =ᶠ[𝓝 x] chr N A k i j := by
  have c1 : ∀ᶠ z : Event in 𝓝 x, z 1 ∈ Ioo 0 R := (continuous_apply (1 : Fin 4)).continuousAt.eventually (isOpen_Ioo.mem_nhds h1)
  have c2 : ∀ᶠ z : Event in 𝓝 x, z 2 ∈ Ioo 0 Real.pi := (continuous_apply (2 : Fin 4)).continuousAt.eventually (isOpen_Ioo.mem_nhds h2)
  filter_upwards [c1, c2] with z z1 z2
  exact gam_round (N_diff hN z1) (A_diff hA z1) (hn _ z1).ne' (ha _ z1).ne' z1.1.ne' (Real.sin_pos_of_mem_Ioo z2).ne' k i j

lemma ric_round {x : Event} (h1 : x 1 ∈ Ioo 0 R) (h2 : x 2 ∈ Ioo 0 Real.pi) (i j : Fin 4) :
    Ric (round N A) i j x = Matrix.diagonal (ricT (N (x 1)) (deriv N (x 1)) (deriv (deriv N) (x 1)) (A (x 1)) (deriv A (x 1)) (x 1) (Real.sin (x 2))) i j := by
  have n0 := (hn _ h1).ne'
  have a0 := (ha _ h1).ne'
  have r0 := h1.1.ne'
  have s0 := (Real.sin_pos_of_mem_Ioo h2).ne'
  have g := fun k i j => gam_near hN hA hn ha h1 h2 k i j
  have e1 : ∀ k i j, Gam (round N A) k i j x = chr N A k i j x := fun k i j => (g k i j).eq_of_nhds
  have e2 : ∀ e k i j, D e (Gam (round N A) k i j) x = _ := fun e k i j => (D_congr (g k i j) e).trans (D_chr (N_diff hN h1) (N1_diff hN h1) (A_diff hA h1) n0 a0 r0 s0 e k i j)
  unfold Ric; simp only [e1, e2]
  generalize D 1 (fun z => deriv A (z 1) / A (z 1)) x = J
  unfold chr
  generalize N (x 1) = n at *
  generalize deriv N (x 1) = n1 at *
  generalize deriv (deriv N) (x 1) = n2 at *
  generalize A (x 1) = a at *
  generalize deriv A (x 1) = a1 at *
  generalize Real.sin (x 2) = s at *
  generalize Real.cos (x 2) = c at *
  generalize x 1 = r at *
  fin_cases i <;> fin_cases j <;> simp [Fin.sum_univ_four, dchr, ricT, Matrix.diagonal] <;> field_simp <;> ring

/-- the four parts of Einstein's tensor -/
noncomputable def einT (n n1 n2 a a1 r s : ℝ) : Fin 4 → ℝ :=
  ![n ^ 2 * ((1 - 1 / a ^ 2) / r ^ 2 + 2 * a1 / (r * a ^ 3)), a ^ 2 * (2 * n1 / (n * r * a ^ 2) - (1 - 1 / a ^ 2) / r ^ 2),
    r ^ 2 * ((n2 / n - n1 * a1 / (n * a) + n1 / (n * r) - a1 / (r * a)) / a ^ 2), (r * s) ^ 2 * ((n2 / n - n1 * a1 / (n * a) + n1 / (n * r) - a1 / (r * a)) / a ^ 2)]

lemma round_ne {x : Event} (h1 : x 1 ∈ Ioo 0 R) (h2 : x 2 ∈ Ioo 0 Real.pi) (i : Fin 4) : (![-(N (x 1)) ^ 2, A (x 1) ^ 2, x 1 ^ 2, (x 1 * Real.sin (x 2)) ^ 2] : Fin 4 → ℝ) i ≠ 0 := by
  have n0 := (hn _ h1).ne'
  have a0 := (ha _ h1).ne'
  have r0 := h1.1.ne'
  have s0 := (Real.sin_pos_of_mem_Ioo h2).ne'
  fin_cases i <;> simp [n0, a0, r0, s0]

theorem ein_round {x : Event} (h1 : x 1 ∈ Ioo 0 R) (h2 : x 2 ∈ Ioo 0 Real.pi) (i j : Fin 4) :
    Ric (round N A) i j x - Scal (round N A) x / 2 * round N A x i j =
      Matrix.diagonal (einT (N (x 1)) (deriv N (x 1)) (deriv (deriv N) (x 1)) (A (x 1)) (deriv A (x 1)) (x 1) (Real.sin (x 2))) i j := by
  have n0 := (hn _ h1).ne'
  have a0 := (ha _ h1).ne'
  have r0 := h1.1.ne'
  have s0 := (Real.sin_pos_of_mem_Ioo h2).ne'
  have e := ric_round hN hA hn ha h1 h2
  have S : Scal (round N A) x = ∑ k, (![-(N (x 1)) ^ 2, A (x 1) ^ 2, x 1 ^ 2, (x 1 * Real.sin (x 2)) ^ 2] k)⁻¹ * ricT (N (x 1)) (deriv N (x 1)) (deriv (deriv N) (x 1)) (A (x 1)) (deriv A (x 1)) (x 1) (Real.sin (x 2)) k := by
    unfold Scal
    refine Finset.sum_congr rfl fun k _ => ?_
    rw [Finset.sum_eq_single k]
    · rw [e, round, diag_inv (round_ne hN hA hn ha h1 h2), Matrix.diagonal_apply_eq, Matrix.diagonal_apply_eq]
    · intro l _ hl; rw [e, Matrix.diagonal_apply_ne _ hl.symm, mul_zero]
    · simp
  rw [S, e, round]
  generalize N (x 1) = n at *
  generalize deriv N (x 1) = n1 at *
  generalize deriv (deriv N) (x 1) = n2 at *
  generalize A (x 1) = a at *
  generalize deriv A (x 1) = a1 at *
  generalize Real.sin (x 2) = s at *
  generalize x 1 = r at *
  by_cases h : i = j
  · subst h
    simp only [Matrix.diagonal_apply_eq, Fin.sum_univ_four]
    fin_cases i <;> simp [ricT, einT] <;> field_simp <;> ring
  · simp [Matrix.diagonal_apply_ne _ h]
end
end NCC1
