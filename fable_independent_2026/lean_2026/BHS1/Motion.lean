import Mathlib

/-!
# BHS1.Motion — addendum A2: moving and cosmological junctions in action (A) (weak field, mu_K = 0)

Units G = M = a0 = 1, K P = p = sigma/(1 + |sigma|), H(sigma) = sigma - p = sigma |sigma|/(1 + |sigma|).
3-D equations (`bhs1_a2_reduce.out`): div(grad Phi/K - P) = rho and div(rho_ph grad psi) = 0, rho_ph = div P.
* `drift_uniform_needs_flat`: the l = 1 drift on a phantom tail rho_ph ~ r^-k has exponents s(s + 1 - k) = 2;
  the uniform drift s = 1 needs k = 0.
* `drift_deep`, `drift_core`: k = 2 gives s = 2 or -1; k = 1 gives s = +- sqrt 2.
* `coulomb_eikonal`: the boosted falling clock, |grad S|^2 = k^2 + 2/r in parabolic coordinates.
* `Hf_strictMono_nonneg`: H is strictly increasing on sigma >= 0, so there is no P jump inside a held zone.
* `shell_K2_density`: in the class-(W) shell solution r^2 u'^2 = R/(2 r (R - r)) inside R: log-divergent,
  coefficient 1/2 (= G M/2).
* `held_law_gauss`: on the law sigma^2/(1 + sigma) = 1/r^2, sigma = 1/r^2 + sigma/(1 + sigma) (Gauss: g = g_N + K P).
* `lambda_zero_accel`, `Hf_zero`: with the cosmic term, the held clock's acceleration vanishes at h^2 r0^3 = 1.
* `deep_peak`: the deep halo m = r sqrt(1 - (r/r0)^3) peaks where x^3 = 2/5.
* `junction_sign`: d/dr(sigma_f - Phi_f') = (1 - sigma_P) m'/r^2 at a junction from rest; `sigmaP_ge_one`.
* `Einf_neg_of_m_nonpos`: E_inf = -1/r_j - h^2 r_j^2/2 + I with I <= 0 is negative.
-/

namespace BHS1

theorem drift_uniform_needs_flat (s k : ℝ) (h : s * (s + 1 - k) = 2) (hs : s = 1) : k = 0 := by
  subst hs; linarith

theorem drift_deep (s : ℝ) : s * (s + 1 - 2) = 2 ↔ s = 2 ∨ s = -1 := by
  constructor
  · intro h
    have : (s - 2) * (s + 1) = 0 := by linarith [h]
    rcases mul_eq_zero.mp this with h1 | h1
    · left; linarith
    · right; linarith
  · rintro (h | h) <;> subst h <;> norm_num

theorem drift_core (s : ℝ) : s * (s + 1 - 1) = 2 ↔ s = Real.sqrt 2 ∨ s = -Real.sqrt 2 := by
  have h2 : Real.sqrt 2 ^ 2 = 2 := Real.sq_sqrt (by norm_num)
  constructor
  · intro h
    have : (s - Real.sqrt 2) * (s + Real.sqrt 2) = 0 := by nlinarith [h]
    rcases mul_eq_zero.mp this with h1 | h1
    · left; linarith
    · right; linarith
  · rintro (h | h) <;> subst h <;> nlinarith [h2]

/-- |grad S|^2 in parabolic coordinates is 4/(xi + eta) (xi S_xi^2 + eta S_eta^2) and r = (xi + eta)/2. -/
theorem coulomb_eikonal (xi eta k : ℝ) (hxi : 0 < xi) (heta : 0 < eta) :
    4 / (xi + eta) * (xi * (k / 2) ^ 2 + eta * (k ^ 2 / 4 + 1 / eta)) = k ^ 2 + 2 / ((xi + eta) / 2) := by
  have : 0 < xi + eta := by linarith
  field_simp
  ring

theorem Hf_strictMono_nonneg (a b : ℝ) (ha : 0 ≤ a) (hab : a < b) :
    a ^ 2 / (1 + a) < b ^ 2 / (1 + b) := by
  have hb : 0 ≤ b := le_trans ha hab.le
  rw [div_lt_div_iff₀ (by linarith) (by linarith)]
  nlinarith [mul_nonneg ha hb]

theorem shell_K2_density (r R : ℝ) (hr : 0 < r) (hrR : r < R) :
    r ^ 2 * ((1 / r ^ 4) / (2 * (1 / r - 1 / R))) = R / (2 * r * (R - r)) := by
  have hR : 0 < R := by linarith
  have h1 : 1 / r - 1 / R = (R - r) / (r * R) := by field_simp
  have h2 : 0 < R - r := by linarith
  rw [h1]
  field_simp

theorem held_law_gauss (σ r : ℝ) (hσ : 0 ≤ σ) (hr : 0 < r) (h : σ ^ 2 / (1 + σ) = 1 / r ^ 2) :
    σ = 1 / r ^ 2 + σ / (1 + σ) := by
  rw [← h]
  field_simp
  ring

theorem lambda_zero_accel (h r0 : ℝ) (hr0 : 0 < r0) (hh : h ^ 2 * r0 ^ 3 = 1) :
    1 / r0 ^ 2 - h ^ 2 * r0 = 0 := by
  have : h ^ 2 * r0 = 1 / r0 ^ 2 := by
    field_simp
    nlinarith [hh]
  linarith

theorem Hf_zero (σ : ℝ) (h : σ * |σ| / (1 + |σ|) = 0) : σ = 0 := by
  have hpos : 0 < 1 + |σ| := by positivity
  rcases div_eq_zero_iff.mp h with h1 | h1
  · rcases mul_eq_zero.mp h1 with h2 | h2
    · exact h2
    · exact abs_eq_zero.mp h2
  · linarith

theorem deep_peak (x : ℝ) : 1 - x ^ 3 = (3 / 2) * x ^ 3 ↔ x ^ 3 = 2 / 5 := by
  constructor <;> intro h <;> linarith

theorem junction_sign (dsh dsf dph dpf dPhih dPhif mp r sP : ℝ) (hr : r ≠ 0)
    (hheld : dsh = sP * dph) (hfree : dsf = sP * dpf) (hp : dpf = dph - mp / r ^ 2)
    (hPh : dPhih = dsh) (hPf : dPhif = dPhih - mp / r ^ 2) :
    dsf - dPhif = (1 - sP) * (mp / r ^ 2) := by
  rw [hfree, hp, hPf, hPh, hheld]; ring

theorem sigmaP_ge_one (σ : ℝ) (hσ : 0 ≤ σ) : 1 ≤ (1 + σ) ^ 2 := by nlinarith

theorem Einf_neg_of_m_nonpos (rj h I : ℝ) (hrj : 0 < rj) (hI : I ≤ 0) :
    -1 / rj - h ^ 2 * rj ^ 2 / 2 + I < 0 := by
  have h1 : 0 < 1 / rj := by positivity
  have h2 : 0 ≤ h ^ 2 * rj ^ 2 / 2 := by positivity
  have : -1 / rj = -(1 / rj) := by ring
  linarith

end BHS1
