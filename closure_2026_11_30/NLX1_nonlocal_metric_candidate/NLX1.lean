/-
NLX1 algebra certificate. Lane: a purely metric nonlocal candidate (proposed by Gemini's Neon, "Exit B").
Folder closure_2026_11_30/NLX1_nonlocal_metric_candidate. Written by Claude (Opus); not Neon's work.
It certifies only algebraic steps the lane uses; not the physics, no number of the lane, and no label.
  law_identity: with s^2 = 1 + 4/yN and y = yN (1 + s)/2 (that is (1 + nu) yN), y^2 = yN (1 + y): the law.
  eds_psidot: in Einstein-de Sitter (H = 2/(3t)), psi_dot = -3 H^2 t equals -2 H.
  closed_form_today: a^3 psi_dot = -k t with a = 1 gives psi_dot = -k t (k = 3 H0^2 Omega_m).
  sign_change: for g, p >= 0, 4 g^2 - p^2 = 0 iff g = p/2 (X_NL changes sign where 2 g/c^2 = |psi_dot|/c).
  x_ratio_lt_one: for 0 < gs < g, (g^2 - gs^2)/g^2 < 1 (the background lowers x below g/a0).
  stated_law_negative: below y = 1/2 the stated law y (3 - s)/2 = y_N is negative (no solution with y_N > 0).
  stated_law_zero: at y = 1/2, s = 3 and y (3 - s)/2 = 0.
  restore_nu: nu_A = 1/(1+y) gives (1 - nu_A) y = y^2/(1+y).
  isothermal_slip: (16 pi G) (v^4/(16 pi G r)) / c^2 divided by v^2/r is v^2/c^2.
  ghost_indefinite: the kinetic form 2 a b of the localised pair (psi, xi) takes both signs.
  ghost_det: det [[0,1],[1,0]] = -1 < 0.
kappa = 1/2 and 5.41 FITTED; footings never pooled. Adopts nothing.
Cold dark energy is a gravitating field component, never a particle.
-/
import Mathlib

theorem law_identity (yN s : ℝ) (hy : 0 < yN) (hs : s ^ 2 = 1 + 4 / yN) :
    (yN * (1 + s) / 2) ^ 2 = yN * (1 + yN * (1 + s) / 2) := by
  have h : yN * s ^ 2 = yN + 4 := by rw [hs]; field_simp
  linear_combination (yN / 4) * h

theorem eds_psidot (t : ℝ) (ht : t ≠ 0) : -3 * (2 / (3 * t)) ^ 2 * t = -2 * (2 / (3 * t)) := by
  field_simp

theorem closed_form_today (k t pd : ℝ) (h : (1 : ℝ) ^ 3 * pd = -k * t) : pd = -k * t := by
  simpa using h

theorem sign_change (g p : ℝ) (hg : 0 ≤ g) (hp : 0 ≤ p) : 4 * g ^ 2 - p ^ 2 = 0 ↔ g = p / 2 := by
  constructor
  · intro h
    have h2 : (2 * g - p) * (2 * g + p) = 0 := by linear_combination h
    rcases mul_eq_zero.mp h2 with h3 | h3
    · linarith
    · have : g = 0 := by linarith
      have : p = 0 := by linarith
      subst_vars; norm_num
  · intro h; subst h; ring

theorem x_ratio_lt_one (g gs : ℝ) (h0 : 0 < gs) (h1 : gs < g) : (g ^ 2 - gs ^ 2) / g ^ 2 < 1 := by
  have hg0 : 0 < g := by linarith
  have hg : 0 < g ^ 2 := by positivity
  rw [div_lt_one hg]; nlinarith

theorem stated_law_negative (y s : ℝ) (hy : 0 < y) (hy2 : y < 1 / 2) (hs0 : 0 ≤ s)
    (hs : s ^ 2 = 1 + 4 / y) : y * (3 - s) / 2 < 0 := by
  have h8 : 8 < 4 / y := by rw [lt_div_iff₀ hy]; linarith
  have h9 : 9 < s ^ 2 := by linarith
  have h3 : 3 < s := by nlinarith
  have : 3 - s < 0 := by linarith
  nlinarith

theorem stated_law_zero : (1 / 2 : ℝ) * (3 - 3) / 2 = 0 ∧ (3 : ℝ) ^ 2 = 1 + 4 / (1 / 2) := by
  constructor <;> norm_num

theorem restore_nu (y : ℝ) (hy : 0 < y) : (1 - 1 / (1 + y)) * y = y ^ 2 / (1 + y) := by
  have : (1 + y) ≠ 0 := by linarith
  field_simp; ring

theorem isothermal_slip (v r c G : ℝ) (hv : v ≠ 0) (hr : r ≠ 0) (hc : c ≠ 0) (hG : G ≠ 0) :
    (16 * Real.pi * G * (v ^ 4 / (16 * Real.pi * G * r)) / c ^ 2) / (v ^ 2 / r) = v ^ 2 / c ^ 2 := by
  have hpi : Real.pi ≠ 0 := Real.pi_ne_zero
  field_simp

theorem ghost_indefinite : (∃ a b : ℝ, 2 * a * b < 0) ∧ (∃ a b : ℝ, 0 < 2 * a * b) :=
  ⟨⟨1, -1, by norm_num⟩, ⟨1, 1, by norm_num⟩⟩

theorem ghost_det : Matrix.det !![(0 : ℝ), 1; 1, 0] = -1 := by
  simp [Matrix.det_fin_two]
