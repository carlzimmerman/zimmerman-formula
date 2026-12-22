import Mathlib
/-! # LIT: the logotropic dark fluid (arXiv:2603.21302) against form B's a0. What is proved (kappa is NOT derived here)
1. `extra_lt`, `extra_gt`: under g^2 = b (g + a) the extra pull g - b is below a and above a - a^2/(a + b): its upper limit is a.
2. `log_pressure`, `mass_grows`, `balance`: density s/r with s^2 = A/(2 pi G) and pressure A ln(rho/p) is in balance under its own weight.
3. `own_pull`: its pull is the same at every radius, with square 2 pi G A.
4. `kappa_log`, `half_iff`: if that pull is a0 and A = rho c^2/L then kappa^2 = 2 pi/L, and kappa = 1/2 exactly when L = 8 pi.
5. `paper_number`: for L >= 283 kappa is below 0.15.
6. `sound`, `sound_half`: the fluid's sound speed at density m obeys v^2 = kappa^2 c^2 rho/(2 pi m), at one half c^2 rho/(8 pi m).
7. `growth_bound`: a bound A <= B rho c^2 gives kappa^2 <= 2 pi B.
Premises, not proved: L1 to L4 of PREMISES.md, and that the bound on growth is right. -/
open Real
namespace LIT

theorem extra_lt {a b g : ℝ} (ha : 0 < a) (hb : 0 < b) (hg : 0 < g) (h : g ^ 2 = b * (g + a)) : g - b < a := by
  by_contra k; push Not at k; nlinarith [mul_pos ha hb, mul_pos ha hg]

theorem extra_gt {a b g : ℝ} (ha : 0 < a) (hb : 0 < b) (hg : 0 < g) (h : g ^ 2 = b * (g + a)) :
    a - a ^ 2 / (a + b) < g - b := by
  have k := extra_lt ha hb hg h
  have e : a - a ^ 2 / (a + b) = a * b / (a + b) := by field_simp; ring
  have f : g - b = a * b / g := by field_simp; nlinarith
  rw [e, f]; exact div_lt_div_of_pos_left (mul_pos ha hb) hg (by linarith)

theorem log_pressure (A p : ℝ) {s r : ℝ} (hs : 0 < s) (hp : 0 < p) (hr : 0 < r) :
    HasDerivAt (fun r => A * log (s / r / p)) (-(A / r)) r := by
  have h1 : HasDerivAt (fun r : ℝ => s / r / p) (-(s / r ^ 2) / p) r := by
    have := ((hasDerivAt_inv hr.ne').const_mul s).div_const p
    simpa [div_eq_mul_inv] using this
  refine ((h1.log (by positivity)).const_mul A).congr_deriv ?_
  field_simp

theorem mass_grows (s : ℝ) {r : ℝ} (hr : 0 < r) :
    HasDerivAt (fun r => 2 * π * s * r ^ 2) (4 * π * r ^ 2 * (s / r)) r := by
  refine ((hasDerivAt_pow 2 r).const_mul (2 * π * s)).congr_deriv ?_
  field_simp; push_cast; ring

theorem balance {G A s r : ℝ} (hG : 0 < G) (hr : 0 < r) (h : s ^ 2 = A / (2 * π * G)) :
    -(A / r) = -(s / r) * (G * (2 * π * s * r ^ 2) / r ^ 2) := by
  have k : A = 2 * π * G * s ^ 2 := by rw [h]; have := pi_pos; field_simp
  rw [k]; field_simp

theorem own_pull {G A s r : ℝ} (hG : 0 < G) (hr : 0 < r) (h : s ^ 2 = A / (2 * π * G)) :
    (G * (2 * π * s * r ^ 2) / r ^ 2) ^ 2 = 2 * π * G * A := by
  have k : A = 2 * π * G * s ^ 2 := by rw [h]; have := pi_pos; field_simp
  rw [k]; field_simp

theorem kappa_log {k c G rho L : ℝ} (hc : 0 < c) (hG : 0 < G) (hr : 0 < rho) (_hL : 0 < L)
    (h : (k * c) ^ 2 * (G * rho) = 2 * π * G * (rho * c ^ 2 / L)) : k ^ 2 = 2 * π / L := by
  have e : 2 * π * G * (rho * c ^ 2 / L) = (2 * π / L) * (c ^ 2 * (G * rho)) := by ring
  have f : (k * c) ^ 2 * (G * rho) = k ^ 2 * (c ^ 2 * (G * rho)) := by ring
  rw [e, f] at h; exact mul_right_cancel₀ (by positivity) h

theorem half_iff {k L : ℝ} (hk : 0 < k) (hL : 0 < L) (h : k ^ 2 = 2 * π / L) : k = 1 / 2 ↔ L = 8 * π := by
  rw [eq_div_iff hL.ne'] at h
  constructor
  · rintro rfl; linarith
  · rintro rfl
    have hp := pi_pos
    have : k ^ 2 = (1 / 2) ^ 2 := by nlinarith
    exact (pow_left_inj₀ hk.le (by norm_num) two_ne_zero).1 this

theorem paper_number {k L : ℝ} (hk : 0 < k) (hL : 283 ≤ L) (h : k ^ 2 = 2 * π / L) : k < 0.15 := by
  have : k ^ 2 < 0.0225 := by
    rw [h, div_lt_iff₀ (by linarith)]; nlinarith [pi_lt_d2]
  nlinarith

theorem sound {k c G rho m A : ℝ} (hG : 0 < G) (hm : 0 < m)
    (h : (k * c) ^ 2 * (G * rho) = 2 * π * G * A) : A / m = k ^ 2 * c ^ 2 * rho / (2 * π * m) := by
  have hp := pi_pos
  have e : (k * c) ^ 2 * rho = 2 * π * A := by
    have : G * ((k * c) ^ 2 * rho) = G * (2 * π * A) := by linarith
    exact mul_left_cancel₀ hG.ne' this
  rw [div_eq_div_iff (by positivity) (by positivity)]; linear_combination (-m) * e

theorem sound_half {c G rho m A : ℝ} (hG : 0 < G) (hm : 0 < m)
    (h : (1 / 2 * c) ^ 2 * (G * rho) = 2 * π * G * A) : A / m = c ^ 2 * rho / (8 * π * m) := by
  rw [sound hG hm h]; have hp := pi_pos; field_simp; ring

theorem growth_bound {k c G rho A B : ℝ} (hc : 0 < c) (hG : 0 < G) (hr : 0 < rho)
    (h : (k * c) ^ 2 * (G * rho) = 2 * π * G * A) (b : A ≤ B * (rho * c ^ 2)) : k ^ 2 ≤ 2 * π * B := by
  have hp := pi_pos
  have q : 2 * π * G * A ≤ 2 * π * G * (B * (rho * c ^ 2)) := mul_le_mul_of_nonneg_left b (by positivity)
  have e : k ^ 2 * (c ^ 2 * (G * rho)) ≤ (2 * π * B) * (c ^ 2 * (G * rho)) := by nlinarith
  exact le_of_mul_le_mul_right e (by positivity)

end LIT
#print axioms LIT.extra_lt
#print axioms LIT.extra_gt
#print axioms LIT.log_pressure
#print axioms LIT.mass_grows
#print axioms LIT.balance
#print axioms LIT.own_pull
#print axioms LIT.kappa_log
#print axioms LIT.half_iff
#print axioms LIT.paper_number
#print axioms LIT.sound
#print axioms LIT.sound_half
#print axioms LIT.growth_bound
