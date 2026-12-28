import LCC22_Far
/-! THE BALL, given the action's numbers, the number the threshold reads and the depth. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC22
open LCC1 LCC2 LCC3
/-- size per unit of length -/
noncomputable def lamn (w : Law) (mu0 d : ℝ) : ℝ := w.c.a0 * w.thr mu0 * sk w.c.eps d
noncomputable def daten (w : Law) (mu0 d : ℝ) (τ : ℝ → ℝ) : Dat := dat w.c.eps d (lamn w mu0 d) (Cn w.c.eps d (lamn w mu0 d)) τ
section
variable {w : Law} {mu0 d : ℝ} (n : Num w.c.eps d)
include n
lemma lamn_pos : 0 < lamn w mu0 d := mul_pos (mul_pos w.c.ha (w.pos _)) (sk_pos n)
theorem fit_ex (h0 : w.Lam = 0) (ht : ContDiffAt ℝ 1 w.thr mu0) (hD : w.c.eps + 2 * d ≤ w.thr mu0) :
    ∃ τ : ℝ → ℝ, Fit w mu0 (1 / sk w.c.eps d) (kn w.c.eps d) (daten w mu0 d τ) (dS w.c.eps d) (dX w.c.eps d) (dO w.c.eps d) := by
  have l0 := lamn_pos (mu0 := mu0) n
  obtain ⟨τ, c, m, l, l', p, D⟩ := size_at (jn_c n) (jn_nn n) (Cn_pos n l0)
  refine ⟨τ, ⟨prof n, h0, ht, l0, Cn_pos n l0, ?_, ?_, c, m, l', l, p, fun r hr => D (gS w.c.eps d) r hr ((prof n).S0 _ ((p r).2 hr).le) (jn_eq n ((p r).2 hr))⟩⟩
  · show lamn w mu0 d * (1 / sk w.c.eps d) = _
    have := (sk_pos n).ne'; unfold lamn; field_simp
  · have k := kn_eq n; have k0 := kn_pos n; have t0 := w.pos mu0
    have a : kn w.c.eps d * (1 - w.thr mu0) < 1 := by
      rw [← k]; refine mul_lt_mul_of_pos_left ?_ k0
      have := mul_pos n.e0 n.d0; have := mul_nonneg (sq_nonneg d) (by linarith [n.e1] : 0 ≤ 1 - w.c.eps); nlinarith
    nlinarith [mul_lt_mul_of_pos_left a t0]

/-! ### how strong, how heavy -/
lemma X_le {t : ℝ} (h : 0 ≤ t) (hd : t ≤ d) : xx (Kn w.c.eps d) t ≤ sk w.c.eps d * ff (Kn w.c.eps d) t ∧ (1 - d) * (sk w.c.eps d * ff (Kn w.c.eps d) t) ≤ xx (Kn w.c.eps d) t := by
  have hK := Kn_ok n; have a := xx_sq hK t; have x0 := xx_pos hK t; have f0 := ff_pos hK t; have f1 := ff_one hK h; have f2 := ff_ge hK h
  have s0 := sk_pos n; have s2 := sk_sq n; have k := kn_eq n
  have d1 : 0 < 1 - d := by linarith [n.d1]
  have e1 : 0 < 1 - w.c.eps := by linarith [n.e1]
  have Kk : Kn w.c.eps d = w.c.eps * kn w.c.eps d := rfl
  generalize ff (Kn w.c.eps d) t = f at *; generalize xx (Kn w.c.eps d) t = X at *; generalize sk w.c.eps d = s at *; generalize kn w.c.eps d = k0 at *
  have k1 : 0 < k0 := by rw [← s2]; positivity
  have g : k0 * (1 - w.c.eps) * f ^ 2 = f ^ 2 / (1 - d) ^ 2 := by rw [eq_div_iff (by positivity)]; linear_combination f ^ 2 * k
  constructor
  · refine (sq_le_sq₀ x0.le (by positivity)).1 ?_
    have : 1 ≤ f ^ 2 / (1 - d) ^ 2 := by rw [one_le_div (by positivity)]; exact pow_le_pow_left₀ d1.le (by linarith) 2
    rw [a, mul_pow, s2, Kk]; nlinarith
  · refine (sq_le_sq₀ (by positivity) x0.le).1 ?_
    have q : (1 - d) ^ 2 * (k0 * f ^ 2) * (1 - w.c.eps) = f ^ 2 := by linear_combination f ^ 2 * k
    have r : f ^ 2 ≤ 1 := by nlinarith
    have u : (1 - d) ^ 2 ≤ 1 := by nlinarith [n.d0]
    rw [a, mul_pow, mul_pow, s2, Kk]
    have v : (1 - d) ^ 2 * (k0 * f ^ 2) * w.c.eps ≤ 1 * (k0 * f ^ 2) * w.c.eps := by have := n.e0; gcongr
    nlinarith
lemma qm_pos {t : ℝ} (h : 0 ≤ t) (hd : t ≤ d) : 0 < qm w.c.eps d t := by
  have hK := Kn_ok n; have x1 := xx_le hK h; have x0 := xx_pos hK t; have y1 := hy_one t; have o := one_f hK t; have f0 := ff_pos hK t
  have K0 := hK.1; have K1 := hK.2
  have r : xx (Kn w.c.eps d) t / hy t ≤ 3 / 2 := by rw [div_le_iff₀ (hy_pos t)]; nlinarith
  have r0 : 0 ≤ xx (Kn w.c.eps d) t / hy t := (div_pos x0 (hy_pos t)).le
  have c : (xx (Kn w.c.eps d) t / hy t) ^ 3 ≤ (3 / 2) ^ 3 := pow_le_pow_left₀ r0 r 3
  have g : -(27 / 16) ≤ f1 (Kn w.c.eps d) t := by
    unfold f1; rw [neg_le_neg_iff, div_le_iff₀ (by positivity)]
    have : 1 ≤ 1 + Kn w.c.eps d * ff (Kn w.c.eps d) t := by have := mul_pos K0 f0; linarith
    nlinarith
  have t1 : t ≤ 1 / 10 := hd.trans n.d1
  have m : t * Kn w.c.eps d ≤ 1 / 10 * (5 / 4) := mul_le_mul t1 K1 K0.le (by norm_num)
  have m0 : 0 ≤ t * Kn w.c.eps d := mul_nonneg h K0.le
  unfold qm; refine div_pos ?_ (sk_pos n)
  have := mul_pos K0 f0
  nlinarith [mul_le_mul_of_nonneg_left g m0]
end
end LCC22
