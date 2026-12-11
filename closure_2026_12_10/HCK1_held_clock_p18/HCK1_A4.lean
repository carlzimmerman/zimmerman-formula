/-
HCK1 A4: P18M H3 (frozen criteria FROZEN_CRITERIA_A4.md). Algebraic sign facts only; symbols, determinants and
scans are sympy (hck1_a4.py).
-/
import Mathlib

namespace HCK1A4

/-- N1 record relation b Π = -μ Q (Q - 1), b > 0, μ > 0: Q < 1 forces Π > 0 (the F term is active there). -/
theorem N1_Qlt1_Pi_pos (b μ Q Pi : ℝ) (hb : 0 < b) (hμ : 0 < μ) (hQ0 : 0 < Q) (hQ : Q < 1)
    (h : b * Pi = -μ * Q * (Q - 1)) : 0 < Pi := by
  have h1 : 0 < -μ * Q * (Q - 1) := by
    have : 0 < μ * Q * (1 - Q) := by
      have := mul_pos (mul_pos hμ hQ0) (by linarith : (0:ℝ) < 1 - Q); linarith
    nlinarith
  by_contra hc
  have hc' : Pi ≤ 0 := le_of_not_gt hc
  have : b * Pi ≤ 0 := mul_nonpos_of_nonneg_of_nonpos hb.le hc'
  linarith

/-- N1' Q > 1 forces Π < 0 (the F term is off there). -/
theorem N1_Qgt1_Pi_neg (b μ Q Pi : ℝ) (hb : 0 < b) (hμ : 0 < μ) (hQ : 1 < Q)
    (h : b * Pi = -μ * Q * (Q - 1)) : Pi < 0 := by
  have h1 : -μ * Q * (Q - 1) < 0 := by
    have := mul_pos (mul_pos hμ (by linarith : (0:ℝ) < Q)) (by linarith : (0:ℝ) < Q - 1); linarith
  by_contra hc
  have hc' : 0 ≤ Pi := le_of_not_gt hc
  have : 0 ≤ b * Pi := mul_nonneg hb.le hc'
  linarith

/-- N2 the cap: with the F term active the J coefficient k²/(H + γ k²) stays below 1/γ for every k. -/
theorem N2_cap (H γ k : ℝ) (hH : 0 < H) (hγ : 0 < γ) : k ^ 2 / (H + γ * k ^ 2) < 1 / γ := by
  have hd : 0 < H + γ * k ^ 2 := by positivity
  rw [div_lt_div_iff₀ hd hγ]
  nlinarith [sq_nonneg k]

/-- Growth rate squared of the clock mode with the F term active (c = c_s² < 0):
G(k) = -a c k² / (a + k²/(H + γ k²)). -/
noncomputable def Gcap (a c H γ k : ℝ) : ℝ := -a * c * k ^ 2 / (a + k ^ 2 / (H + γ * k ^ 2))

/-- N3 lower bound: G(k) ≥ B k² with B = -a c γ/(a γ + 1) > 0. -/
theorem N3_lower (a c H γ k : ℝ) (ha : 0 < a) (hc : c < 0) (hH : 0 < H) (hγ : 0 < γ) :
    -a * c * γ / (a * γ + 1) * k ^ 2 ≤ Gcap a c H γ k := by
  unfold Gcap
  have hd : 0 < H + γ * k ^ 2 := by positivity
  have hq : 0 ≤ k ^ 2 / (H + γ * k ^ 2) := div_nonneg (sq_nonneg k) hd.le
  have hcap := N2_cap H γ k hH hγ
  have hden : 0 < a + k ^ 2 / (H + γ * k ^ 2) := by linarith
  have hag : 0 < a * γ + 1 := by positivity
  have hnum : 0 ≤ -a * c * k ^ 2 := by
    have : 0 ≤ a * (-c) * k ^ 2 := mul_nonneg (mul_nonneg ha.le (by linarith)) (sq_nonneg k)
    linarith
  rw [div_mul_eq_mul_div, div_le_div_iff₀ hag hden]
  -- (-a c γ k²)(a + q) ≤ (-a c k²)(a γ + 1)  ⇔  γ q ≤ 1 (times the nonnegative -a c k²)
  have hgq : γ * (k ^ 2 / (H + γ * k ^ 2)) ≤ 1 := by
    rw [one_div] at hcap
    have h2 : k ^ 2 / (H + γ * k ^ 2) < γ⁻¹ := hcap
    have h3 : γ * (k ^ 2 / (H + γ * k ^ 2)) < γ * γ⁻¹ := mul_lt_mul_of_pos_left h2 hγ
    rw [mul_inv_cancel₀ hγ.ne'] at h3; linarith
  nlinarith [mul_le_mul_of_nonneg_left hgq hnum]

/-- N3 unbounded growth: for c_s² < 0 with the F term active, the growth rate squared exceeds every bound
(Hadamard ill-posed frozen-coefficient mode). -/
theorem N3_unbounded (a c H γ : ℝ) (ha : 0 < a) (hc : c < 0) (hH : 0 < H) (hγ : 0 < γ) :
    ∀ M : ℝ, ∃ k : ℝ, 0 < k ∧ M < Gcap a c H γ k := by
  intro M
  set B := -a * c * γ / (a * γ + 1) with hB
  have hBpos : 0 < B := by
    have : 0 < -a * c * γ := by
      have := mul_pos (mul_pos ha (by linarith : (0:ℝ) < -c)) hγ; linarith
    exact div_pos this (by positivity)
  refine ⟨|M| / B + 1, by positivity, ?_⟩
  have hk1 : 1 ≤ |M| / B + 1 := by have := div_nonneg (abs_nonneg M) hBpos.le; linarith
  have hlow := N3_lower a c H γ (|M| / B + 1) ha hc hH hγ
  rw [← hB] at hlow
  have hsq : |M| / B + 1 ≤ (|M| / B + 1) ^ 2 := by nlinarith
  have h1 : B * (|M| / B + 1) = |M| + B := by field_simp
  have h2 : B * (|M| / B + 1) ≤ B * (|M| / B + 1) ^ 2 := mul_le_mul_of_nonneg_left hsq hBpos.le
  have h3 : M ≤ |M| := le_abs_self M
  nlinarith

/-- N4 without the F term (Π < 0): the J coefficient c2 k² makes the growth bounded by -a c / c2 for every k. -/
theorem N4_bounded (a c c2 k : ℝ) (ha : 0 < a) (hc : c < 0) (hc2 : 0 < c2) :
    -a * c * k ^ 2 / (a + c2 * k ^ 2) ≤ -a * c / c2 := by
  have hd : 0 < a + c2 * k ^ 2 := by positivity
  rw [div_le_div_iff₀ hd hc2]
  have : 0 ≤ a * (-c) * a := mul_nonneg (mul_nonneg ha.le (by linarith)) ha.le
  nlinarith [sq_nonneg k]

/-- N5 FRW (QX17 E3): Qbar = 1 + I0/(2 μ² a³) > 1 for I0 > 0. -/
theorem N5_frw (I0 μ2 a3 : ℝ) (hI : 0 < I0) (hμ : 0 < μ2) (ha : 0 < a3) : 1 < 1 + I0 / (2 * μ2 * a3) := by
  have : 0 < I0 / (2 * μ2 * a3) := by positivity
  linarith

/-- N6 transparent GR interface: the Lopatinskii determinant of [h] = 0, [∂ₙh] = 0 on the decaying modes is -2μ,
nonzero for μ ≠ 0 (it vanishes only at glancing, μ = 0). -/
theorem N6_transparent (μ : ℂ) (hμ : μ ≠ 0) : !![(1:ℂ), -1; -μ, -μ].det ≠ 0 := by
  rw [Matrix.det_fin_two_of]
  intro h
  apply hμ
  have : -(2 * μ) = 0 := by linear_combination h
  simpa using this

theorem N6_value (μ : ℂ) : !![(1:ℂ), -1; -μ, -μ].det = -2 * μ := by
  rw [Matrix.det_fin_two_of]; ring

/-- N7 the reader depends on the third metric derivative: with J = f (Kr'/Kr)² and Kr' affine in f''' with
slope 2 f'', ∂J/∂f''' = 4 f f'' Kr'/Kr², nonzero when f, f'', Kr', Kr are. -/
theorem N7_reader_third (f f2 Krp Kr : ℝ) (hf : f ≠ 0) (hf2 : f2 ≠ 0) (hK : Krp ≠ 0) (hKr : Kr ≠ 0) :
    4 * f * f2 * Krp / Kr ^ 2 ≠ 0 := by
  have : Kr ^ 2 ≠ 0 := pow_ne_zero 2 hKr
  exact div_ne_zero (mul_ne_zero (mul_ne_zero (mul_ne_zero (by norm_num) hf) hf2) hK) this

/-- N8 for L = f(Q) = a (Q - 1)² the clock's normal stress is its pressure p = f, which is A2's layer L_K; its energy
density is Q f' - f = a (Q² - 1). A background switch with no surface stress needs [T_nn] = p = 0 on Σ: Q = 1. -/
theorem N8_energy (a Q : ℝ) : Q * (2 * a * (Q - 1)) - a * (Q - 1) ^ 2 = a * (Q ^ 2 - 1) := by ring

theorem N8_pressure_zero_iff (a Q : ℝ) (ha : 0 < a) : a * (Q - 1) ^ 2 = 0 ↔ Q = 1 := by
  constructor
  · intro h
    rcases mul_eq_zero.mp h with h | h
    · linarith
    · have := pow_eq_zero_iff (n := 2) (by norm_num) |>.mp h; linarith
  · intro h; subst h; ring

end HCK1A4

#print axioms HCK1A4.N1_Qlt1_Pi_pos
#print axioms HCK1A4.N1_Qgt1_Pi_neg
#print axioms HCK1A4.N2_cap
#print axioms HCK1A4.N3_lower
#print axioms HCK1A4.N3_unbounded
#print axioms HCK1A4.N4_bounded
#print axioms HCK1A4.N5_frw
#print axioms HCK1A4.N6_transparent
#print axioms HCK1A4.N6_value
#print axioms HCK1A4.N7_reader_third
#print axioms HCK1A4.N8_energy
#print axioms HCK1A4.N8_pressure_zero_iff
