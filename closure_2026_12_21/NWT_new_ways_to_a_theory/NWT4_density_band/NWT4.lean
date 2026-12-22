/-
NWT4: a stiff phase paid by a vacuum drop (CANDIDATES.md, nwt4.py). What follows from what.
Premises appear as hypotheses: dust has eps = mu = P = 0; the stiff phase has mu = eps', P = rho mu - eps; the grader numbers are literals
of nwt4.out. Lean certifies that the conclusions follow, not the premises. Says nothing about nature.
Build: cd fable_independent_2026/lean_2026 && lake env lean ../../closure_2026_12_21/NWT_new_ways_to_a_theory/NWT4_density_band/NWT4.lean
-/
import Mathlib

namespace NWT4

/-- a stiff phase at dust's pressure (P = rho mu - eps = 0) whose energy was lowered below dust's (eps < 0) has mu < 0 = mu_dust (that dust in contact then converts is a premise) -/
theorem paid_phase_converts {ρ μ e : ℝ} (hρ : 0 < ρ) (hP : ρ * μ - e = 0) (he : e < 0) : μ < 0 := by
  by_contra h
  have := mul_nonneg hρ.le (not_lt.mp h)
  linarith

/-- V: P_B = K rho^2/2 + dV is above dust's zero pressure at every density, zero included -/
theorem plain_drop_pushes {K ρ dV : ℝ} (hK : 0 < K) (hD : 0 < dV) : 0 < ρ * (K * ρ) - (K * ρ ^ 2 / 2 - dV) := by
  have : 0 ≤ K * ρ ^ 2 := by positivity
  nlinarith

/-- without payment (eps >= 0) the stiff phase at zero pressure has mu >= 0 = mu_dust -/
theorem unpaid_phase_does_not_convert {ρ μ e : ℝ} (hρ : 0 < ρ) (hP : ρ * μ - e = 0) (he : 0 ≤ e) : 0 ≤ μ := by
  by_contra h
  have := mul_neg_of_pos_of_neg hρ (not_le.mp h)
  linarith

/-- L: the phase stands (mu <= 0) at the bottom of a well of depth dPhi, starting from P = 0 at the edge (mu = -dV/rho_w), only if dV >= rho_w dPhi -/
theorem payment {ρw dV dΦ : ℝ} (hρ : 0 < ρw) (h : -dV / ρw + dΦ ≤ 0) : ρw * dΦ ≤ dV := by
  have h1 : dΦ ≤ dV / ρw := by have := neg_div ρw dV; linarith
  calc ρw * dΦ ≤ ρw * (dV / ρw) := mul_le_mul_of_nonneg_left h1 hρ.le
    _ = dV := by field_simp

/-- algebraic identity only; that rs^2 - s^2 is the squared zero-pressure density is nwt4.py's sympy check -/
theorem liquid_density {rs s : ℝ} : (rs - s) * (rs + s) = rs ^ 2 - s ^ 2 := by ring

/-- one constant density at the edge and an edge density falling with time cannot agree at two epochs -/
theorem one_drop_one_epoch {ρ : ℝ → ℝ} (hρ : StrictAnti ρ) {t1 t2 d : ℝ} (ht : t1 < t2) (h1 : ρ t1 = d) : ρ t2 ≠ d := by
  have := hρ ht
  rw [h1] at this
  exact this.ne

/-- the outer lensing row: the smallest chi^2 over the wall densities tried is above form B's own, both footings (literals of nwt4_g11a.out) -/
theorem g11a_worse : (199.12 : ℝ) < 680.49 ∧ (195.83 : ℝ) < 901.22 := by constructor <;> norm_num

end NWT4

#print axioms NWT4.paid_phase_converts
#print axioms NWT4.plain_drop_pushes
#print axioms NWT4.unpaid_phase_does_not_convert
#print axioms NWT4.payment
#print axioms NWT4.liquid_density
#print axioms NWT4.one_drop_one_epoch
#print axioms NWT4.g11a_worse
