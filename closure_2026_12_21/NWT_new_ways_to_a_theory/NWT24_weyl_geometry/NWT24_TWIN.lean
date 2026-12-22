import Mathlib
/-! NWT24 twin: seven wrong statements with the proofs that would serve the right ones. Every one must fail. -/
namespace NWT24T
-- wrong weight of the kinetic argument
theorem any_F (F : ℝ → ℝ) (Om ph d : ℝ) (hO : Om ≠ 0) :
    Om ^ 4 * ((ph / Om) ^ 4 * F ((d / Om ^ 2) / (ph / Om))) = ph ^ 4 * F (d / ph) := by
  rw [div_pow]; field_simp
-- a pull that need not be bounded
theorem no_charge_no_pull (s : ℝ → ℝ) (C : ℝ) (hC : ∀ r, 0 < r → r ^ 2 * s r ^ 2 = C) : ∀ r, 0 < r → s r = 0 := by
  intro r hr; have h := hC r hr; nlinarith
-- no pull assumed
theorem no_static_halo (F pull E s' divT : ℝ) (id : divT = E * s' + 2 * F * pull) (hE : E = 0) (hd : divT = 0) : F = 0 := by
  rw [hE, hd] at id; linarith
-- the paper's shape is the law
theorem not_the_law (a0 gN : ℝ) (ha : 0 < a0) (hg : 0 < gN) :
    (gN + Real.sqrt (a0 * gN)) ^ 2 = gN * (a0 + (gN + Real.sqrt (a0 * gN))) := by
  have h2 : Real.sqrt (a0 * gN) ^ 2 = a0 * gN := Real.sq_sqrt (mul_pos ha hg).le
  nlinarith
-- light agrees with orbits at weak pull
theorem rescue_light (a0 g gN : ℝ) (ha : 0 < a0) (hg : 0 < g) (h : g ^ 2 / (a0 + g) = gN) (hl : g < a0) : 1 / 2 < gN / g := by
  have hp : 0 < a0 + g := by linarith
  have e : gN / g = g / (a0 + g) := by rw [← h]; field_simp
  rw [e, div_lt_div_iff₀ (by norm_num) hp]; linarith
-- the matter factor bends light
theorem conformal_no_light (Phi Psi q s : ℝ) : (Phi + q * s) + (Psi - q * s) = Phi + Psi + 2 * q * s := by ring
-- no bound on the source
theorem switch_no_solution (flux : ℝ → ℝ) (m gN : ℝ) (hb : ∀ x, flux x ≤ m) : ¬ ∃ x, flux x = gN := by
  rintro ⟨x, hx⟩; linarith [hb x]
end NWT24T
