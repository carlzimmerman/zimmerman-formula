import Mathlib

/-!
# BLW5: logic of the relativistic window law
Lean certifies that conclusions follow from premises, not the premises. `E i` is d[u(H-1)]/du in window `i`, `d i` the change of mass in
it, `S` the extra part's second variation over Newton's. The wave equations and the reduced static equations are premises (sympy, `blw5.py`).
-/
namespace BLW5
open Real

/-- Every window non-negative, so the extra part's second variation is non-negative on any background. -/
theorem S_nonneg {ι : Type*} (s : Finset ι) (E d : ι → ℝ) (h : ∀ i ∈ s, 0 ≤ E i) : 0 ≤ ∑ i ∈ s, E i * d i ^ 2 :=
  Finset.sum_nonneg fun i hi => mul_nonneg (h i hi) (sq_nonneg _)

/-- Leaving windows out (the cut at L*) keeps it. -/
theorem S_nonneg_cut {ι : Type*} (s t : Finset ι) (E d : ι → ℝ) (hts : t ⊆ s) (h : ∀ i ∈ s, 0 ≤ E i) : 0 ≤ ∑ i ∈ t, E i * d i ^ 2 :=
  S_nonneg t E d fun i hi => h i (hts hi)

/-- W1's wave, 3 S w2 = k^2: S < 0 forces w2 < 0 (runaway); S > 0 forces w2 > 0. -/
theorem wave_runaway (S k w2 : ℝ) (hk : k ≠ 0) (hw : 3 * S * w2 = k ^ 2) (hS : S < 0) : w2 < 0 := by
  have := pow_pos (abs_pos.mpr hk) 2; rw [sq_abs] at this; by_contra h; push_neg at h; nlinarith [mul_nonneg h (neg_nonneg.mpr hS.le)]
theorem wave_stable (S k w2 : ℝ) (hk : k ≠ 0) (hw : 3 * S * w2 = k ^ 2) (hS : 0 < S) : 0 < w2 := by
  have := pow_pos (abs_pos.mpr hk) 2; rw [sq_abs] at this; by_contra h; push_neg at h; nlinarith [mul_nonneg (neg_nonneg.mpr h) hS.le]

/-- `u (H - 1)` for balls. -/
noncomputable def g (u : ℝ) : ℝ := u * (1 / 2 + √(u + 16) / (2 * √u) - 4 / (√u * √(u + 16)) - 16 / (√u * √(u + 16) ^ 3) - 1)

theorem g_at_9 : g 9 = 27 / 125 := by
  have a : √(9:ℝ) = 3 := by rw [show (9:ℝ) = 3 ^ 2 by norm_num]; exact Real.sqrt_sq (by norm_num)
  have b : √((9:ℝ) + 16) = 5 := by rw [show (9:ℝ) + 16 = 5 ^ 2 by norm_num]; exact Real.sqrt_sq (by norm_num)
  unfold g; rw [a, b]; norm_num
theorem g_at_225_4 : g (225 / 4) < 1 / 20 := by
  have a : √((225:ℝ) / 4) = 15 / 2 := by rw [show (225:ℝ) / 4 = (15 / 2) ^ 2 by norm_num]; exact Real.sqrt_sq (by norm_num)
  have b : √((225:ℝ) / 4 + 16) = 17 / 2 := by rw [show (225:ℝ) / 4 + 16 = (17 / 2) ^ 2 by norm_num]; exact Real.sqrt_sq (by norm_num)
  unfold g; rw [a, b]; norm_num

/-- So for balls the extra part has a window mass where its second derivative is negative: no choice of background removes it. -/
theorem balls_negative : ∃ u ∈ Set.Ioo (9:ℝ) (225 / 4), deriv g u < 0 := by
  have hd : ∀ u : ℝ, 0 < u → DifferentiableAt ℝ g u := by
    intro u hu
    have h1 : √u ≠ 0 := (Real.sqrt_pos.mpr hu).ne'
    have h2 : √(u + 16) ≠ 0 := (Real.sqrt_pos.mpr (by linarith)).ne'
    have d1 : DifferentiableAt ℝ (fun x : ℝ => √x) u := differentiableAt_id.sqrt hu.ne'
    have d2 : DifferentiableAt ℝ (fun x : ℝ => √(x + 16)) u := (differentiableAt_id.add_const 16).sqrt (by simp; linarith)
    have t1 : DifferentiableAt ℝ (fun x : ℝ => √(x + 16) / (2 * √x)) u := d2.div (d1.const_mul 2) (by positivity)
    have t2 : DifferentiableAt ℝ (fun x : ℝ => 4 / (√x * √(x + 16))) u := (differentiableAt_const 4).div (d1.mul d2) (mul_ne_zero h1 h2)
    have t3 : DifferentiableAt ℝ (fun x : ℝ => 16 / (√x * √(x + 16) ^ 3)) u :=
      (differentiableAt_const 16).div (d1.mul (d2.pow 3)) (mul_ne_zero h1 (pow_ne_zero 3 h2))
    exact differentiableAt_id.mul (((((differentiableAt_const (1/2)).add t1).sub t2).sub t3).sub (differentiableAt_const 1))
  obtain ⟨u, hu, he⟩ := exists_deriv_eq_slope g (show (9:ℝ) < 225 / 4 by norm_num)
    (fun x hx => (hd x (by linarith [hx.1])).continuousAt.continuousWithinAt) (fun x hx => (hd x (by linarith [hx.1])).differentiableWithinAt)
  refine ⟨u, hu, ?_⟩
  rw [he, g_at_9]; have := g_at_225_4
  apply div_neg_of_neg_of_pos <;> linarith

/-- W4 (and W3 with `c = 0`), static equations in units of Newton's `1/k^2` factor: `p` = phi, `e` = eta, `a` = lapse potential, `z` = second
potential. Stars and light feel (1+S) b + c with no slip; the cold component feels b + c. -/
theorem W4_static (S b c p e a z : ℝ) (lapse : z - e = b + c) (curv : z = a) (aux : e = S * p) (law : a - e - p = c) :
    a = (1 + S) * b + c ∧ z = a ∧ a - e = b + c := by
  have h1 : a - e = b + c := by linarith
  have h2 : p = b := by linarith
  subst h2; exact ⟨by linarith [aux, h1], curv, h1⟩

/-- A uniform eta left in the action asks for zero cold density. -/
theorem uniform_eta (rc : ℝ) (h : ∀ x : ℝ, HasDerivAt (fun e : ℝ => rc * e) 0 x) : rc = 0 := by
  have := (h 0).unique ((hasDerivAt_id (0:ℝ)).const_mul rc); simpa using this.symm

end BLW5
#print axioms BLW5.balls_negative
#print axioms BLW5.W4_static
#print axioms BLW5.S_nonneg_cut
#print axioms BLW5.wave_runaway
