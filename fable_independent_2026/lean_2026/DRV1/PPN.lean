import DRV1.Health

/-!
# DRV1.PPN — post-Newtonian gamma and beta (addendum A1, step S12d, gate G3)

Lane DRV1, addendum A1 (criteria FROZEN_CRITERIA_A1.md, origin eb88293e48).
* `static_linear`: KM1's static Hamiltonian and trace equations (Fourier space, alpha = alpha_c) are solved by
  phi = psi = 8 pi G rho / (k^2 (alpha_c - 2)), and only by it: gamma = 1 and G_N = G / (1 - alpha_c / 2).
* `beta_one`: KM3's O(m^2/r^2) static equations E_n, E_z (printed in KM3_chk_one_pn.out), with the exterior
  gamma = `gammaExt` = 1, force b = 0 and d = (alpha_c - 2)/8; `beta_value`: beta = 1 + b = 1.
  `beta_control`: gamma = 2 in the same equations gives beta = 3/2.
* `beta_readoff`: g_00 = -(1 - 2U + 2(1 + b)U^2) matches the PPN form -(1 - 2U + 2 beta U^2) iff beta = 1 + b.
* `alpha2_bps_vs_fj`: BPS alpha_2 = alpha_c (alpha_c - c_2)/(2 c_2) and the FJ closed form differ by
  alpha_c^2 (alpha_c + 3 c_2) / (2 c_2 (2 - alpha_c)), second order in alpha_c.
* `nordtvedt`, `mercury`: eta_N = 4 alpha_c + alpha_c (alpha_c - c_2)/(3 c_2); (2 + 2 gamma - beta)/3 = 1.
* `screen_ppn`: the law sector adds exactly 0 to the fractional field inside the screen, at most a0/g_N outside.
RESIDUAL: the 1PN / 2PN static field equations themselves are derived from the action symbolically (KM3's sympy);
Mathlib has no Lorentzian curvature calculus to derive them here, so they enter as the equations' polynomial forms.
-/

namespace DRV1

/-- KM1's static Hamiltonian equation (x 16 pi G, Fourier space, alpha = alpha_c). -/
noncomputable def ppnH (G k ac rho phi psi : ℝ) : ℝ := -16 * Real.pi * G * rho + 2 * ac * k ^ 2 * phi - 4 * k ^ 2 * psi

/-- KM1's static trace equation. -/
noncomputable def ppnT (k phi psi : ℝ) : ℝ := -4 * k ^ 2 * phi + 4 * k ^ 2 * psi

/-- The static linear solution, and only it: gamma = 1 (phi = psi), and the potential is Newton's with
G_N = G / (1 - alpha_c / 2). -/
theorem static_linear (G k ac rho phi psi : ℝ) (hk : k ≠ 0) (ha : ac ≠ 2) :
    (ppnH G k ac rho phi psi = 0 ∧ ppnT k phi psi = 0) ↔
      (phi = 8 * Real.pi * G * rho / (k ^ 2 * (ac - 2)) ∧ psi = phi) := by
  have hk2 : k ^ 2 ≠ 0 := pow_ne_zero 2 hk
  have ha2 : ac - 2 ≠ 0 := sub_ne_zero.mpr ha
  unfold ppnH ppnT
  constructor
  · rintro ⟨hH, hT⟩
    have hpsi : psi = phi := by
      have : 4 * k ^ 2 * (psi - phi) = 0 := by linarith
      have := (mul_eq_zero.mp this).resolve_left (mul_ne_zero (by norm_num) hk2)
      linarith
    refine ⟨?_, hpsi⟩
    subst hpsi
    field_simp
    linarith
  · rintro ⟨hphi, hpsi⟩
    subst hpsi
    refine ⟨?_, by ring⟩
    rw [hphi]; field_simp; ring

/-- G_N / G read off the static solution: phi = -4 pi G_N rho / k^2 with G_N = G / (1 - alpha_c/2). -/
theorem newton_constant (G k ac rho : ℝ) (hk : k ≠ 0) (ha : ac ≠ 2) :
    8 * Real.pi * G * rho / (k ^ 2 * (ac - 2)) = -4 * Real.pi * (G / (1 - ac / 2)) * rho / k ^ 2 := by
  have hk2 : k ^ 2 ≠ 0 := pow_ne_zero 2 hk
  have ha2 : ac - 2 ≠ 0 := sub_ne_zero.mpr ha
  have ha3 : 1 - ac / 2 ≠ 0 := by intro h; apply ha2; linarith
  field_simp
  ring

/-- KM3's O(m^2/r^2) coefficient of E_n (exterior gamma = c1, g_00 coefficient b, zeta_2 = d). -/
noncomputable def eqN (ac b d c1 : ℝ) : ℝ := -4 * ac * b + 2 * ac * c1 - ac - 2 * c1 ^ 2 - 8 * d

/-- KM3's O(m^2/r^2) coefficient of E_z. -/
noncomputable def eqZ (ac b d c1 : ℝ) : ℝ := ac - 8 * b - 2 * c1 ^ 2 + 4 * c1 - 8 * d - 4

/-- The exterior gamma that `static_linear` gives. -/
noncomputable def gammaExt : ℝ := 1

/-- beta = 1: with gamma = 1 the O(e^2) equations force b = 0 and zeta_2 = (alpha_c - 2)/8, for every alpha_c != 2. -/
theorem beta_one (ac b d : ℝ) (ha : ac ≠ 2) (hn : eqN ac b d gammaExt = 0) (hz : eqZ ac b d gammaExt = 0) :
    b = 0 ∧ d = (ac - 2) / 8 := by
  unfold eqN eqZ gammaExt at *
  have hb : b * (8 - 4 * ac) = 0 := by linarith
  have h84 : (8 : ℝ) - 4 * ac ≠ 0 := by intro h; apply ha; linarith
  have hb0 : b = 0 := (mul_eq_zero.mp hb).resolve_right h84
  refine ⟨hb0, ?_⟩
  subst hb0; linarith

/-- The PPN read-off: g_00 = -(1 - 2U + 2(1 + b)U^2) has the PPN form -(1 - 2U + 2 beta U^2) for all U iff
beta = 1 + b. -/
theorem beta_readoff (b beta : ℝ) :
    (∀ U : ℝ, -(1 - 2 * U + 2 * (1 + b) * U ^ 2) = -(1 - 2 * U + 2 * beta * U ^ 2)) ↔ beta = 1 + b := by
  constructor
  · intro h; have := h 1; linarith
  · intro h U; rw [h]

/-- beta = 1 + b = 1 under gamma = 1. -/
theorem beta_value (ac b d : ℝ) (ha : ac ≠ 2) (hn : eqN ac b d gammaExt = 0) (hz : eqZ ac b d gammaExt = 0) :
    1 + b = 1 := by
  rw [(beta_one ac b d ha hn hz).1]; ring

/-- CONTROL: a Brans-Dicke-like exterior gamma = 2 gives b = 1/2, i.e. beta = 3/2. -/
theorem beta_control (ac b d : ℝ) (ha : ac ≠ 2) (hn : eqN ac b d 2 = 0) (hz : eqZ ac b d 2 = 0) :
    1 + b = 3 / 2 := by
  unfold eqN eqZ at *
  have hb : (b - 1 / 2) * (8 - 4 * ac) = 0 := by linarith
  have h84 : (8 : ℝ) - 4 * ac ≠ 0 := by intro h; apply ha; linarith
  have := (mul_eq_zero.mp hb).resolve_right h84
  linarith

/-- BPS-form alpha_2 (khronometric, beta = 0, lambda = c_2). -/
noncomputable def alpha2BPS (ac c2 : ℝ) : ℝ := ac * (ac - c2) / (2 * c2)

/-- The FJ closed form (Solar.lean's `alpha2closed`) and the BPS form differ at second order in alpha_c. -/
theorem alpha2_bps_vs_fj (ac c2 : ℝ) (hc2 : c2 ≠ 0) (h2 : 2 - ac ≠ 0) :
    alpha2closed ac c2 - alpha2BPS ac c2 = ac ^ 2 * (ac + 3 * c2) / (2 * c2 * (2 - ac)) := by
  unfold alpha2closed alpha2BPS
  field_simp
  ring

/-- Nordtvedt with beta = gamma = 1, xi = zeta_i = 0, alpha_1 = -4 alpha_c, alpha_2 BPS. -/
theorem nordtvedt (ac c2 : ℝ) (hc2 : c2 ≠ 0) :
    4 * 1 - 1 - 3 - (10 / 3) * 0 - (-4 * ac) + (2 / 3) * alpha2BPS ac c2 - (2 / 3) * 0 - (1 / 3) * 0
      = 4 * ac + ac * (ac - c2) / (3 * c2) := by
  unfold alpha2BPS; field_simp; ring

/-- Mercury's perihelion factor with gamma = beta = 1. -/
theorem mercury : (2 + 2 * (1 : ℝ) - 1) / 3 = 1 := by norm_num

/-- The screen: the law sector's fractional change of the field is exactly 0 inside L*, and in [0, a0/g_N]
outside; it therefore adds nothing to gamma - 1 or beta - 1 inside the screen. -/
theorem screen_ppn {Lstar a0 r gN : ℝ} (ha : 0 < a0) (hgN : 0 < gN) :
    (r < Lstar → (gScreened Lstar a0 r gN - gN) / gN = 0) ∧
    (Lstar ≤ r → 0 ≤ (gScreened Lstar a0 r gN - gN) / gN ∧ (gScreened Lstar a0 r gN - gN) / gN ≤ a0 / gN) := by
  refine ⟨fun h => by rw [screened_inside h]; simp, fun h => ?_⟩
  rw [screened_outside h]
  exact newton_relative ha hgN

end DRV1
