/-
SHO30: linear health of SHO25's model A when the cold dark energy is a field of its own, and why it cannot be the clock's charge.
Premises, visible as definitions or hypotheses: the reduced quadratic action (derived with sympy in sho30.py, section 1), the response of the
clock to a moving source (section 2), and the sharp inequality for gradient fields (hypothesis `hR`, checked numerically by multipole).
M > 0: 1/(8 pi G). lam: coefficient of K^2. al: acceleration coefficient of the clock. W: slope of the law. Speeds in units of c.
Says nothing about nature. Build: cd fable_independent_2026/lean_2026 && lake env lean ../../closure_2026_12_21/SHO_shutoff_swing/SHO30_healthy_model_a/SHO30.lean
-/
import Mathlib

namespace SHO30

/-- kinetic part of the reduced action on an expanding background: s = rate of the curvature, p = rate of the cold potential -/
noncomputable def kinetic (M lam al a k s p : ℝ) : ℝ := M * (2 + 3 * lam) * a ^ 3 / lam * s ^ 2 + M * al * a * k ^ 2 / 2 * p ^ 2

/-- no ghost: positive definite for every lam > 0, al > 0, at every wavelength and epoch -/
theorem no_ghost {M lam al a k s p : ℝ} (hM : 0 < M) (hl : 0 < lam) (ha : 0 < al) (hs : 0 < a) (hk : k ≠ 0) (h : s ≠ 0 ∨ p ≠ 0) :
    0 < kinetic M lam al a k s p := by
  unfold kinetic
  have h1 : 0 < M * (2 + 3 * lam) * a ^ 3 / lam := by positivity
  have h2 : 0 < M * al * a * k ^ 2 / 2 := by positivity
  rcases h with h | h
  · have : 0 < s ^ 2 := by positivity
    nlinarith [mul_pos h1 this, mul_nonneg h2.le (sq_nonneg p)]
  · have : 0 < p ^ 2 := by positivity
    nlinarith [mul_pos h2 this, mul_nonneg h1.le (sq_nonneg s)]

/-- squared speed of the clock wave -/
noncomputable def cs2 (lam W : ℝ) : ℝ := lam / (W * (2 + 3 * lam))

/-- with al = 2W/(1+W) SHO25's formula is this speed, and it is positive -/
theorem speed_form {lam W : ℝ} (hl : 0 < lam) (hW : 0 < W) :
    lam * (2 - 2 * W / (1 + W)) / (2 * W / (1 + W) * (2 + 3 * lam)) = cs2 lam W ∧ 0 < cs2 lam W := by
  unfold cs2
  refine ⟨?_, by positivity⟩
  have : (1 + W) ≠ 0 := by positivity
  field_simp
  ring

/-- static background with cold component at rest: x = omega^2 solves x^2 - c x - c J = 0, c = (clock speed x k)^2, J = 4 pi G rho (1+W).
No root falls below -J (ordinary clumping), whatever the wavelength -/
theorem growth_not_faster {x c J : ℝ} (hc : 0 < c) (h : x ^ 2 - c * x - c * J = 0) : -J ≤ x := by
  by_contra hx
  rw [not_le] at hx
  nlinarith [mul_pos hc (by linarith : 0 < -J - x), sq_nonneg x]

/-- static clock energy: B = Int |grad u|^2/r^2, A = Int (lap u)^2, negative charge at most s/r^2 -/
theorem static_energy {lam s A B : ℝ} (hs : 0 ≤ s) (hB : 0 ≤ B) (hR : 25 / 36 * B ≤ A) (hl : 72 / 25 * s ≤ lam) : 0 ≤ lam * A - 2 * s * B := by
  have hl0 : 0 ≤ lam := by linarith
  nlinarith [mul_le_mul_of_nonneg_left hR hl0, mul_nonneg hB (by linarith : 0 ≤ lam - 72 / 25 * s)]

/-- response to a source moving at v along the wave -/
noncomputable def resp (W r : ℝ) : ℝ := (1 + W) / (1 - W * r)

/-- r(1 + 11/10 W) <= 1/10 keeps the extra pull right to 10 per cent, and the source never catches the clock wave -/
theorem moving_ok {W r : ℝ} (hW : 0 < W) (hr : 0 ≤ r) (h : r * (1 + 11 / 10 * W) ≤ 1 / 10) :
    0 < 1 - W * r ∧ 0 ≤ resp W r - (1 + W) ∧ resp W r - (1 + W) ≤ W / 10 := by
  have h0 : 0 < 1 - W * r := by nlinarith
  have e : resp W r - (1 + W) = (1 + W) * (W * r) / (1 - W * r) := by unfold resp; field_simp; ring
  refine ⟨h0, ?_, ?_⟩
  · rw [e]; positivity
  · rw [e, div_le_iff₀ h0]; nlinarith [mul_le_mul_of_nonneg_left h hW.le]

/-- no pole means slower than the clock: with r = (2 + 3 lam) v^2/lam, 0 < 1 - W r gives v^2 < cs2 -/
theorem slower_than_clock {lam W v : ℝ} (hl : 0 < lam) (hW : 0 < W) (h : 0 < 1 - W * ((2 + 3 * lam) * v ^ 2 / lam)) : v ^ 2 < cs2 lam W := by
  unfold cs2
  rw [lt_div_iff₀ (by positivity)]
  have : W * ((2 + 3 * lam) * v ^ 2 / lam) = W * (2 + 3 * lam) * v ^ 2 / lam := by ring
  rw [this, sub_pos, div_lt_one hl] at h
  linarith

/-- clock-borne cold component (weak field): squared frequency -/
noncomputable def w2clock (lam mu k : ℝ) : ℝ := -(lam * mu ^ 2 * k ^ 2) / ((2 + 3 * lam) * (k ^ 2 + mu ^ 2))

/-- it is negative at every wavelength for every lam > 0; the rate stays below mu sqrt(lam/(2+3 lam)) -/
theorem clock_charge_unstable {lam mu k : ℝ} (hl : 0 < lam) (hm : 0 < mu) (hk : 0 < k) :
    w2clock lam mu k < 0 ∧ -(lam * mu ^ 2 / (2 + 3 * lam)) < w2clock lam mu k := by
  unfold w2clock
  constructor
  · apply div_neg_of_neg_of_pos <;> [skip; positivity]
    have : 0 < lam * mu ^ 2 * k ^ 2 := by positivity
    linarith
  · rw [neg_div, neg_lt_neg_iff, div_lt_div_iff₀ (by positivity) (by positivity)]
    have : 0 < lam * mu ^ 2 * (2 + 3 * lam) * mu ^ 2 := by positivity
    nlinarith

/-- the moving-body condition and the growth condition share no lambda when the first floor lies above the second ceiling.
Numbers from sho30.py as premises: floor 9.2e-4 (600 km/s, 0.01 a0), ceiling 5.4e-6 (growth within 2 per cent at z = 2) -/
theorem no_common_lambda : ¬ ∃ lam : ℝ, 9.2e-4 ≤ lam ∧ lam ≤ 5.4e-6 := by
  rintro ⟨l, h1, h2⟩; norm_num at h1 h2; linarith

/-- a value inside the health window meets the static and the moving condition at 3000 km/s (v^2 <= 1.0014e-4), W = 2.7, cluster charge s = 1.9e-5 -/
theorem window_not_empty : ∃ lam : ℝ, 0 < lam ∧ lam ≤ 0.0425 ∧ 72 / 25 * 1.9e-5 ≤ lam ∧ (2 + 3 * lam) * 1.0014e-4 / lam * (1 + 11 / 10 * 2.7) ≤ 1 / 10 := by
  refine ⟨0.01, ?_, ?_, ?_, ?_⟩ <;> norm_num

#print axioms no_ghost
#print axioms speed_form
#print axioms growth_not_faster
#print axioms static_energy
#print axioms moving_ok
#print axioms slower_than_clock
#print axioms clock_charge_unstable
#print axioms no_common_lambda
#print axioms window_not_empty

end SHO30
