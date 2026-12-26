import WPW1_Ricci
/-! Einstein's tensor of -f dt^2 + dr^2/f + r^2 dOmega^2, for any function f that is twice smooth near the place and positive there. Not a target. -/
open MeasureTheory Set Filter Topology
namespace WPW1
open NCC1

lemma root_slopes {f : ℝ → ℝ} {r : ℝ} (hf : ContDiffAt ℝ 2 f r) (f0 : 0 < f r) :
    ContDiffAt ℝ 2 (fun s => √(f s)) r ∧ ContDiffAt ℝ 1 (fun s => 1 / √(f s)) r ∧ deriv (fun s => √(f s)) r = deriv f r / (2 * √(f r)) ∧
    deriv (deriv fun s => √(f s)) r = deriv (deriv f) r / (2 * √(f r)) - deriv f r ^ 2 / (4 * √(f r) ^ 3) ∧ deriv (fun s => 1 / √(f s)) r = -(deriv f r / (2 * √(f r) ^ 3)) := by
  have w0 : 0 < √(f r) := Real.sqrt_pos.2 f0
  have c2 : ContDiffAt ℝ 2 (fun s => √(f s)) r := hf.sqrt f0.ne'
  have near : ∀ᶠ s in 𝓝 r, DifferentiableAt ℝ f s ∧ f s ≠ 0 := ((hf.eventually (by simp)).mono fun s h => h.differentiableAt (by simp)).and (hf.continuousAt.eventually_ne f0.ne')
  have d1 : deriv (fun s => √(f s)) =ᶠ[𝓝 r] fun s => deriv f s / (2 * √(f s)) := by
    filter_upwards [near] with s hs; exact (hs.1.hasDerivAt.sqrt hs.2).deriv
  have e1 := d1.eq_of_nhds
  have h1 : HasDerivAt (fun s => √(f s)) (deriv f r / (2 * √(f r))) r := (hf.differentiableAt (by simp)).hasDerivAt.sqrt f0.ne'
  refine ⟨c2, (contDiffAt_const.div (c2.of_le (by norm_num)) w0.ne'), e1, ?_, ?_⟩
  · rw [d1.deriv_eq]
    refine ((slope2 hf).fun_div (h1.const_mul 2) (by positivity)).deriv.trans ?_
    field_simp; ring
  · refine ((hasDerivAt_const r (1 : ℝ)).fun_div h1 w0.ne').deriv.trans ?_
    field_simp; ring

lemma ein_clock {f : ℝ → ℝ} {x : Event} (hf : ContDiffAt ℝ 2 f (x 1)) (f0 : 0 < f (x 1)) (r0 : 0 < x 1) (h2 : x 2 ∈ Ioo 0 Real.pi) (i j : Fin 4) :
    Ric (round (fun s => √(f s)) fun s => 1 / √(f s)) i j x - Scal (round (fun s => √(f s)) fun s => 1 / √(f s)) x / 2 * round (fun s => √(f s)) (fun s => 1 / √(f s)) x i j =
      Matrix.diagonal ![f (x 1) * ((1 - f (x 1)) / x 1 ^ 2 - deriv f (x 1) / x 1), -((1 - f (x 1)) / x 1 ^ 2 - deriv f (x 1) / x 1) / f (x 1),
        x 1 ^ 2 * (deriv (deriv f) (x 1) / 2 + deriv f (x 1) / x 1), (x 1 * Real.sin (x 2)) ^ 2 * (deriv (deriv f) (x 1) / 2 + deriv f (x 1) / x 1)] i j := by
  obtain ⟨c2, c1, n1, n2, p1⟩ := root_slopes hf f0
  have w0 : 0 < √(f (x 1)) := Real.sqrt_pos.2 f0
  have ws : f (x 1) = √(f (x 1)) ^ 2 := (Real.sq_sqrt f0.le).symm
  have s0 := (Real.sin_pos_of_mem_Ioo h2).ne'
  have same : round (fun s => √(f s)) (fun s => 1 / √(f s)) = ball (fun s => √(f s)) (fun s => 1 / √(f s)) (fun s => s) := rfl
  have q1 : deriv (fun s : ℝ => s) = fun _ => 1 := by funext s; exact (hasDerivAt_id' s).deriv
  have q2 : deriv (deriv fun s : ℝ => s) (x 1) = 0 := by rw [q1]; simp
  have p0 : (1 : ℝ) / √(f (x 1)) ≠ 0 := by positivity
  have ci : ContDiffAt ℝ 2 (fun s : ℝ => s) (x 1) := contDiffAt_id
  rw [same, ric_ball c2 c1 ci w0.ne' p0 r0.ne' h2, scal_ball c2 c1 ci w0.ne' p0 r0.ne' h2, ball]
  simp only [n1, n2, p1, q2, q1]
  rw [ws, Real.sqrt_sq w0.le]
  generalize √(f (x 1)) = w at *
  generalize deriv (deriv f) (x 1) = f2 at *
  generalize deriv f (x 1) = f1 at *
  generalize Real.sin (x 2) = s at *
  have r0' := r0.ne'
  have w0' := w0.ne'
  clear ws ci c2 c1 n1 n2 p1 q2 q1 same h2 p0 hf f0 w0
  generalize x 1 = r at *
  by_cases h : i = j
  · subst h
    simp only [Matrix.diagonal_apply_eq, Fin.sum_univ_four]
    fin_cases i <;> simp [ric3] <;> field_simp <;> ring
  · simp [Matrix.diagonal_apply_ne _ h]
end WPW1
