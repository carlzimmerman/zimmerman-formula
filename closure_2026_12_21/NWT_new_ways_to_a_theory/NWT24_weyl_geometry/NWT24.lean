import Mathlib

/-!
# NWT24: exact parts of the integrable Weyl geometry lane

Certified: algebra that follows from the definitions. Not certified: the variation of the action (symbolic algebra in nwt24.py), and anything about data.
-/

namespace NWT24

/-- Scale symmetry allows EVERY function `F` in the kinetic term `sqrt g * phi^4 * F(|D phi| / phi^2)`: the cubic power is not forced. -/
theorem any_F (F : ℝ → ℝ) (Om ph d : ℝ) (hO : Om ≠ 0) :
    Om ^ 4 * ((ph / Om) ^ 4 * F ((d / Om ^ 2) / (ph / Om) ^ 2)) = ph ^ 4 * F (d / ph ^ 2) := by
  have h : (d / Om ^ 2) / (ph / Om) ^ 2 = d / ph ^ 2 := by
    rw [div_pow, div_div_div_cancel_right₀ (pow_ne_zero 2 hO)]
  rw [h, div_pow]
  field_simp

/-- No baryon charge: if the flux `r^2 s^2` is the same constant at every radius and the pull `s` is bounded, the pull is zero everywhere. -/
theorem no_charge_no_pull (s : ℝ → ℝ) (C B : ℝ) (hB : ∀ r, 0 < r → |s r| ≤ B) (hC : ∀ r, 0 < r → r ^ 2 * s r ^ 2 = C) :
    ∀ r, 0 < r → s r = 0 := by
  have hC0 : 0 ≤ C := by rw [← hC 1 one_pos]; positivity
  have hle : ∀ r, 0 < r → C ≤ r ^ 2 * B ^ 2 := by
    intro r hr
    rw [← hC r hr]
    have : s r ^ 2 ≤ B ^ 2 := by rw [← sq_abs]; exact pow_le_pow_left₀ (abs_nonneg _) (hB r hr) 2
    exact mul_le_mul_of_nonneg_left this (by positivity)
  have hz : C = 0 := by
    by_contra hne
    have hp : 0 < C := lt_of_le_of_ne hC0 (Ne.symm hne)
    have hq : 0 < C / (2 * (B ^ 2 + 1)) := by positivity
    have h1 := hle _ (Real.sqrt_pos.mpr hq)
    rw [Real.sq_sqrt hq.le, div_mul_eq_mul_div, le_div_iff₀ (by positivity)] at h1
    nlinarith [sq_nonneg B, mul_nonneg hC0 (sq_nonneg B)]
  intro r hr
  have h := hC r hr
  rw [hz] at h
  rcases mul_eq_zero.mp h with h | h
  · exact absurd h (by positivity)
  · exact pow_eq_zero_iff (two_ne_zero) |>.mp h

/-- The Bianchi step: with the scalar's equation `E = 0` and zero total divergence, the halo's density vanishes wherever there is a pull. -/
theorem no_static_halo (F pull E s' divT : ℝ) (id : divT = E * s' + 2 * F * pull) (hE : E = 0) (hd : divT = 0) (hp : pull ≠ 0) : F = 0 := by
  rw [hE, hd] at id
  have : F * pull = 0 := by linarith
  exact (mul_eq_zero.mp this).resolve_right hp

/-- The paper's shape `gN + sqrt (a0 gN)` never solves the law `g^2 = gN (a0 + g)`. -/
theorem not_the_law (a0 gN : ℝ) (ha : 0 < a0) (hg : 0 < gN) :
    (gN + Real.sqrt (a0 * gN)) ^ 2 ≠ gN * (a0 + (gN + Real.sqrt (a0 * gN))) := by
  have hs : 0 < Real.sqrt (a0 * gN) := Real.sqrt_pos.mpr (mul_pos ha hg)
  have h2 : Real.sqrt (a0 * gN) ^ 2 = a0 * gN := Real.sq_sqrt (mul_pos ha hg).le
  intro h
  nlinarith [mul_pos hg hs]

/-- Light in the rescue sees `gN` only. For the law, the ratio of lensing to dynamical mass is `g/(a0+g)`, below 1/2 for every pull below `a0`. -/
theorem rescue_light (a0 g gN : ℝ) (ha : 0 < a0) (hg : 0 < g) (h : g ^ 2 / (a0 + g) = gN) :
    gN / g = g / (a0 + g) ∧ (g < a0 → gN / g < 1 / 2) := by
  have hp : 0 < a0 + g := by linarith
  have e : gN / g = g / (a0 + g) := by rw [← h]; field_simp
  refine ⟨e, fun hl => ?_⟩
  rw [e, div_lt_div_iff₀ hp (by norm_num)]; linarith

/-- A matter factor `exp(2 q s)` moves the two potentials by equal and opposite amounts, so their sum, which bends light, is untouched. -/
theorem conformal_no_light (Phi Psi q s : ℝ) : (Phi + q * s) + (Psi - q * s) = Phi + Psi := by ring

/-- A flux that is bounded cannot carry a source above its bound: a switch inside the action leaves no solution at strong pull. -/
theorem switch_no_solution (flux : ℝ → ℝ) (m gN : ℝ) (hb : ∀ x, flux x ≤ m) (hg : m < gN) : ¬ ∃ x, flux x = gN := by
  rintro ⟨x, hx⟩; linarith [hb x]

end NWT24

#print axioms NWT24.any_F
#print axioms NWT24.no_charge_no_pull
#print axioms NWT24.no_static_halo
#print axioms NWT24.not_the_law
#print axioms NWT24.rescue_light
#print axioms NWT24.conformal_no_light
#print axioms NWT24.switch_no_solution
