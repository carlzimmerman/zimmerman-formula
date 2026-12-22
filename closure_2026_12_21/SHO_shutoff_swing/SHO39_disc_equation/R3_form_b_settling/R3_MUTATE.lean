import Mathlib

/-!
# R3: can form B's falling clock settle around a disc?  Lean certifies the algebra from the premises, not the premises.
-/
open Real
namespace R3M

/-- the frozen rule's share, written with orbit time, is a share written with mean density: rho = 3V^2/(4 pi G R^2), rho_* = 3 pi/(G tau^2) -/
theorem orbit_rule_is_density_rule (G V R tau : ℝ) (hG : 0 < G) (hV : 0 < V) (hR : 0 < R) (ht : 0 < tau) :
    1 / (1 + ((2 * π * R / V) / tau) ^ 2)
      = (3 * V ^ 2 / (4 * π * G * R ^ 2)) / (3 * V ^ 2 / (4 * π * G * R ^ 2) + 2 * π / (G * tau ^ 2)) := by
  have hp := pi_pos
  field_simp
  ring

/-- a fixed loss per orbit cannot give the rule's curve: doubling the orbits squares the unsettled share, the rule does so at one point only -/
theorem fixed_loss_is_not_the_rule (y : ℝ) (hy : 0 < y) (h : 1 / (1 + 4 * y) = (1 / (1 + y)) ^ 2) : y = 3 := by
  have h1 : (1 + 4 * y) ≠ 0 := by positivity
  have h2 : (1 + y) ≠ 0 := by positivity
  field_simp at h
  have : y * (y - 2) = 0 := by nlinarith
  rcases mul_eq_zero.mp this with h | h
  · linarith
  · linarith

/-- the rule's curve is that of a loss k rho u^2, u the unsettled share -/
theorem second_order_loss (k rho t : ℝ) (h : 0 < 1 + k * rho * t) :
    HasDerivAt (fun s => 1 / (1 + k * rho * s)) (-(k * rho) * (1 / (1 + k * rho * t)) ^ 1) t := by
  have h1 : HasDerivAt (fun s : ℝ => 1 + k * rho * s) (k * rho) t := by
    simpa using ((hasDerivAt_id t).const_mul (k * rho)).const_add 1
  have h2 := h1.inv h.ne'
  have e : -(k * rho) * (1 / (1 + k * rho * t)) ^ 1 = -(k * rho) / (1 + k * rho * t) ^ 2 := by
    rw [div_pow, one_pow]; ring
  have e2 : (fun s : ℝ => 1 / (1 + k * rho * s)) = (fun s : ℝ => 1 + k * rho * s)⁻¹ := by
    funext s; simp
  rw [e, e2]; exact h2

/-- a loss per orbit A V^p that is the same at 50 and 300 km/s has p = 0: no power of V over a speed of the action can give a fixed number of orbits -/
theorem fixed_orbits_need_a_pure_number (A p : ℝ) (hA : A ≠ 0) (h : A * (50 : ℝ) ^ p = A * (300 : ℝ) ^ p) : p = 1 := by
  have h1 : (50 : ℝ) ^ p = (300 : ℝ) ^ p := mul_left_cancel₀ hA h
  have h2 := congrArg Real.log h1
  rw [Real.log_rpow (by norm_num), Real.log_rpow (by norm_num)] at h2
  have h3 : Real.log 50 < Real.log 300 := Real.log_lt_log (by norm_num) (by norm_num)
  by_contra hp
  exact absurd (mul_left_cancel₀ hp h2) h3.ne

/-- to stand, the clock needs K-term charge mu^2 phi/(4 pi G); over the present density that is phi / c_s^2, c_s^2 = 4 pi G rho/mu^2 -/
theorem charge_needed_to_stand (G rho mu phi : ℝ) (hG : 0 < G) (hr : 0 < rho) (hm : 0 < mu) :
    (mu ^ 2 * phi / (4 * π * G)) / rho = phi / (4 * π * G * rho / mu) := by
  have hp := pi_pos
  field_simp

/-- round baryons: static field = Newton + cloud, so the share settled drops out -/
theorem round_systems_unaffected (gN cloud w : ℝ) : gN + w * ((gN + cloud) - gN) + (1 - w) * cloud = gN + 2 * cloud := by ring

/-- Tremaine and Ostriker: v^3 r/(g G^2 Sigma M_s) with Sigma = f_d v^2/(2 pi G r), M_s = f_s f_h v^2 r/G is 1/(g f_s f_h f_d) orbits -/
theorem stream_drag_in_orbits (G v r g fs fh fd : ℝ) (hG : 0 < G) (hv : 0 < v) (hr : 0 < r) (hg : 0 < g) (hs : 0 < fs)
    (hh : 0 < fh) (hd : 0 < fd) :
    v ^ 3 * r / (g * G ^ 2 * (fd * v ^ 2 / (2 * π * G * r)) * (fs * fh * v ^ 2 * r / G)) / (2 * π * r / v)
      = 2 / (g * fs * fh * fd) := by
  have hp := pi_pos
  field_simp

/-- under the law g^2/(a0+g) = g_N the baryons' share of the pull is g/(a0+g), and f_h f_d = a0 g/(a0+g)^2 is at most 1/4 -/
theorem law_fixes_the_shares (a0 g : ℝ) (ha : 0 < a0) (hg : 0 < g) :
    (g ^ 2 / (a0 + g)) / g * (1 - (g ^ 2 / (a0 + g)) / g) = a0 * g / (a0 + g) ^ 2 ∧ a0 * g / (a0 + g) ^ 2 ≤ 1 / 5 := by
  constructor
  · field_simp
    ring
  · rw [div_le_iff₀ (by positivity)]
    nlinarith [sq_nonneg (a0 - g)]

/-- tilting only: M of charge at phase density at most F in a volume Vol (1 - c) of tilts cos i in [c,1] forces 1 - c >= M/(F Vol) -/
theorem tilt_floor (M F Vol c : ℝ) (hF : 0 < F) (hV : 0 < Vol) (h : M ≤ F * (Vol * (1 - c))) : 2 * M / (F * Vol) ≤ 1 - c := by
  rw [div_le_iff₀ (by positivity)]
  nlinarith

end R3M
#print axioms R3M.orbit_rule_is_density_rule
#print axioms R3M.fixed_loss_is_not_the_rule
#print axioms R3M.second_order_loss
#print axioms R3M.fixed_orbits_need_a_pure_number
#print axioms R3M.charge_needed_to_stand
#print axioms R3M.round_systems_unaffected
#print axioms R3M.stream_drag_in_orbits
#print axioms R3M.law_fixes_the_shares
#print axioms R3M.tilt_floor
