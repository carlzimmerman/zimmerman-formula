import WPW1_Curv
/-! Ricci's curvature, the scalar curvature and Einstein's tensor of the metric `ball`, at a place near which its three functions are smooth. -/
open MeasureTheory Set Filter Topology
namespace WPW1
open NCC1

/-- the four parts of Ricci's tensor -/
noncomputable def ric3 (n n1 n2 p p1 q q1 q2 s : ℝ) : Fin 4 → ℝ :=
  ![n * n2 / p ^ 2 - n * n1 * p1 / p ^ 3 + 2 * n * n1 * q1 / (q * p ^ 2), -(n2 / n) + n1 * p1 / (n * p) - 2 * q2 / q + 2 * q1 * p1 / (q * p),
    1 - q1 ^ 2 / p ^ 2 - q * q2 / p ^ 2 + q * q1 * p1 / p ^ 3 - q * q1 * n1 / (n * p ^ 2), s ^ 2 * (1 - q1 ^ 2 / p ^ 2 - q * q2 / p ^ 2 + q * q1 * p1 / p ^ 3 - q * q1 * n1 / (n * p ^ 2))]

lemma slope2 {f : ℝ → ℝ} {r : ℝ} (h : ContDiffAt ℝ 2 f r) : HasDerivAt (deriv f) (deriv (deriv f) r) r := by
  have h1 : ContDiffAt ℝ 1 (fderiv ℝ f) r := h.fderiv_right (by norm_num)
  have h2 : ContDiffAt ℝ 1 (fun s => fderiv ℝ f s 1) r := h1.clm_apply contDiffAt_const
  exact (h2.differentiableAt (by simp)).hasDerivAt

section
variable {n p q : ℝ → ℝ} {x : Event} (hn : ContDiffAt ℝ 2 n (x 1)) (hp : ContDiffAt ℝ 1 p (x 1)) (hq : ContDiffAt ℝ 2 q (x 1)) (n0 : n (x 1) ≠ 0) (p0 : p (x 1) ≠ 0) (q0 : q (x 1) ≠ 0) (h2 : x 2 ∈ Ioo 0 Real.pi)
include hn hp hq n0 p0 q0 h2

lemma ball_near (k i j : Fin 4) : Gam (ball n p q) k i j =ᶠ[𝓝 x] chr3 n p q k i j := by
  have go : ∀ {P : ℝ → Prop}, (∀ᶠ r in 𝓝 (x 1), P r) → ∀ᶠ z : Event in 𝓝 x, P (z 1) := fun {P} h => (continuous_apply (1 : Fin 4)).continuousAt.eventually h
  have s2 : ∀ᶠ z : Event in 𝓝 x, z 2 ∈ Ioo 0 Real.pi := (continuous_apply (2 : Fin 4)).continuousAt.eventually (isOpen_Ioo.mem_nhds h2)
  have e1 := go ((hn.eventually (by simp)).mono fun r h => h.differentiableAt (by simp))
  have e2 := go ((hp.eventually (by simp)).mono fun r h => h.differentiableAt (by simp))
  have e3 := go ((hq.eventually (by simp)).mono fun r h => h.differentiableAt (by simp))
  have z1 := go (hn.continuousAt.eventually_ne n0)
  have z2 := go (hp.continuousAt.eventually_ne p0)
  have z3 := go (hq.continuousAt.eventually_ne q0)
  filter_upwards [e1, e2, e3, z1, z2, z3, s2] with z a1 a2 a3 b1 b2 b3 c
  exact gam_ball a1 a2 a3 b1 b2 b3 (Real.sin_pos_of_mem_Ioo c).ne' k i j

lemma ric_ball (i j : Fin 4) : Ric (ball n p q) i j x =
    Matrix.diagonal (ric3 (n (x 1)) (deriv n (x 1)) (deriv (deriv n) (x 1)) (p (x 1)) (deriv p (x 1)) (q (x 1)) (deriv q (x 1)) (deriv (deriv q) (x 1)) (Real.sin (x 2))) i j := by
  have s0 := (Real.sin_pos_of_mem_Ioo h2).ne'
  have g := fun k i j => ball_near hn hp hq n0 p0 q0 h2 k i j
  have e1 : ∀ k i j, Gam (ball n p q) k i j x = chr3 n p q k i j x := fun k i j => (g k i j).eq_of_nhds
  have e2 : ∀ e k i j, D e (Gam (ball n p q) k i j) x = _ := fun e k i j => (D_congr (g k i j) e).trans
    (D_chr3 (hn.differentiableAt (by simp)) (slope2 hn) (hp.differentiableAt (by simp)) (hq.differentiableAt (by simp)) (slope2 hq) n0 p0 q0 s0 e k i j)
  unfold Ric; simp only [e1, e2]
  generalize D 1 (fun z => deriv p (z 1) / p (z 1)) x = J
  unfold chr3
  generalize deriv (deriv n) (x 1) = n2 at *
  generalize deriv n (x 1) = n1 at *
  generalize n (x 1) = n at *
  generalize deriv p (x 1) = p1 at *
  generalize p (x 1) = p at *
  generalize deriv (deriv q) (x 1) = q2 at *
  generalize deriv q (x 1) = q1 at *
  generalize q (x 1) = q at *
  generalize Real.sin (x 2) = s at *
  generalize Real.cos (x 2) = c at *
  clear g e1 e2 hn hp hq h2
  fin_cases i <;> fin_cases j <;> simp [Fin.sum_univ_four, dchr3, ric3, Matrix.diagonal] <;> field_simp <;> ring

lemma scal_ball : Scal (ball n p q) x = ∑ k, (![-(n (x 1)) ^ 2, p (x 1) ^ 2, q (x 1) ^ 2, (q (x 1) * Real.sin (x 2)) ^ 2] k)⁻¹ *
    ric3 (n (x 1)) (deriv n (x 1)) (deriv (deriv n) (x 1)) (p (x 1)) (deriv p (x 1)) (q (x 1)) (deriv q (x 1)) (deriv (deriv q) (x 1)) (Real.sin (x 2)) k := by
  have s0 := (Real.sin_pos_of_mem_Ioo h2).ne'
  have h : ∀ i, (![-(n (x 1)) ^ 2, p (x 1) ^ 2, q (x 1) ^ 2, (q (x 1) * Real.sin (x 2)) ^ 2] : Fin 4 → ℝ) i ≠ 0 := by
    intro i; fin_cases i <;> simp [n0, p0, q0, s0]
  unfold Scal
  refine Finset.sum_congr rfl fun k _ => ?_
  rw [Finset.sum_eq_single k]
  · rw [ric_ball hn hp hq n0 p0 q0 h2, ball, diag_inv h, Matrix.diagonal_apply_eq, Matrix.diagonal_apply_eq]
  · intro l _ hl; rw [ric_ball hn hp hq n0 p0 q0 h2, Matrix.diagonal_apply_ne _ hl.symm, mul_zero]
  · simp
end
end WPW1
