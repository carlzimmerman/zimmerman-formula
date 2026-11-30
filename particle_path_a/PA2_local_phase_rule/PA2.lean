-- PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.
/-
PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.

PA2 algebra certificate (particle_path_a/PA2_local_phase_rule). It certifies only the algebraic steps the lane uses,
not the physics, no number and no gate word. Notation: c > 0 stands for (2 pi)^(3/4) hbar^(3/2) / zeta^(1/2) at
f_h = 1, so that c^2 is the cube of the T_c prefactor's constant.
  tc_cube_scaling: T_c^3 = C^3 rho^2 / m^5 gives T_c^3(k rho) = k^2 T_c^3(rho)   (T_c proportional to rho^(2/3)).
  cond_equiv:      (m sigma^2)^3 m^5 < c^2 rho^2  <->  m^4 sigma^3 < c rho        (T_medium < T_c in critical-mass form).
  mstar_form:      m^4 sigma^3 < c rho  <->  m^4 < c rho / sigma^3                (m < m_*, m_*^4 = c rho / sigma^3).
  mono_m, mono_rho, mono_sigma: the condensed set grows as m falls, rho rises or sigma falls.
  Q_invariant:     (rho0 / a^3) / (sigma0 / a)^3 = rho0 / sigma0^3                (rho/sigma^3 fixed in adiabatic expansion).
  entropy_lowers:  s < s' -> exp(5/2 - s') < exp(5/2 - s)                          (shock heating lowers n lambda^3).
  degeneracy_at_Tc: T^3 = A^3 (n/zeta)^2 -> n^2 (A/T)^3 = zeta^2                  (n lambda^3 = zeta at T_c, squared).
  window_iff:      (exists m, a < m < b) <-> a < b                                 (a mass window exists iff the largest
                   must-be-normal critical mass is below the smallest must-be-condensed one).
kappa = 1/2 and 5.41 FITTED. Adopts nothing.
-/
import Mathlib

theorem tc_cube_scaling (C m ρ k : ℝ) (hm : 0 < m) :
    C ^ 3 * (k * ρ) ^ 2 / m ^ 5 = k ^ 2 * (C ^ 3 * ρ ^ 2 / m ^ 5) := by
  have : m ^ 5 ≠ 0 := by positivity
  field_simp

theorem cond_equiv (m σ c ρ : ℝ) (hm : 0 < m) (hs : 0 < σ) (hc : 0 < c) (hr : 0 < ρ) :
    (m * σ ^ 2) ^ 3 * m ^ 5 < c ^ 2 * ρ ^ 2 ↔ m ^ 4 * σ ^ 3 < c * ρ := by
  have e1 : (m * σ ^ 2) ^ 3 * m ^ 5 = (m ^ 4 * σ ^ 3) ^ 2 := by ring
  have e2 : c ^ 2 * ρ ^ 2 = (c * ρ) ^ 2 := by ring
  rw [e1, e2]
  have h1 : 0 ≤ m ^ 4 * σ ^ 3 := by positivity
  have h2 : 0 ≤ c * ρ := by positivity
  constructor
  · intro h
    by_contra hn
    push_neg at hn
    nlinarith [mul_le_mul hn hn h2 h1]
  · intro h
    nlinarith [mul_lt_mul'' h h h1 h1]

theorem mstar_form (m σ c ρ : ℝ) (hs : 0 < σ) :
    m ^ 4 * σ ^ 3 < c * ρ ↔ m ^ 4 < c * ρ / σ ^ 3 := by
  have : 0 < σ ^ 3 := by positivity
  rw [lt_div_iff₀ this]

theorem mono_m (m m' σ c ρ : ℝ) (hm' : 0 < m') (hmm : m' < m) (hs : 0 < σ)
    (h : m ^ 4 * σ ^ 3 < c * ρ) : m' ^ 4 * σ ^ 3 < c * ρ := by
  have h4 : m' ^ 4 < m ^ 4 := by
    apply pow_lt_pow_left₀ hmm hm'.le (by norm_num)
  have : 0 < σ ^ 3 := by positivity
  nlinarith

theorem mono_rho (m σ c ρ ρ' : ℝ) (hc : 0 < c) (hrr : ρ ≤ ρ')
    (h : m ^ 4 * σ ^ 3 < c * ρ) : m ^ 4 * σ ^ 3 < c * ρ' := by
  nlinarith

theorem mono_sigma (m σ σ' c ρ : ℝ) (hs' : 0 < σ') (hss : σ' ≤ σ)
    (h : m ^ 4 * σ ^ 3 < c * ρ) : m ^ 4 * σ' ^ 3 < c * ρ := by
  have h3 : σ' ^ 3 ≤ σ ^ 3 := by
    apply pow_le_pow_left₀ hs'.le hss
  have : 0 ≤ m ^ 4 := by positivity
  nlinarith [mul_le_mul_of_nonneg_left h3 this]

theorem Q_invariant (ρ0 σ0 a : ℝ) (ha : 0 < a) (hs : 0 < σ0) :
    (ρ0 / a ^ 3) / (σ0 / a) ^ 3 = ρ0 / σ0 ^ 3 := by
  have : a ≠ 0 := ha.ne'
  have : σ0 ≠ 0 := hs.ne'
  field_simp

theorem entropy_lowers (s s' : ℝ) (h : s < s') :
    Real.exp (5 / 2 - s') < Real.exp (5 / 2 - s) := by
  apply Real.exp_lt_exp.mpr
  linarith

theorem degeneracy_at_Tc (A T n ζ : ℝ) (hA : 0 < A) (hT : 0 < T) (hn : 0 < n) (hz : 0 < ζ)
    (h : T ^ 3 = A ^ 3 * (n / ζ) ^ 2) : n ^ 2 * (A / T) ^ 3 = ζ ^ 2 := by
  have hT3 : T ^ 3 ≠ 0 := by positivity
  rw [div_pow, h]
  have : A ^ 3 ≠ 0 := by positivity
  have : ζ ≠ 0 := hz.ne'
  have : n ≠ 0 := hn.ne'
  field_simp

theorem window_iff (a b : ℝ) : (∃ m, a < m ∧ m < b) ↔ a < b := by
  constructor
  · rintro ⟨m, h1, h2⟩
    linarith
  · intro h
    exact ⟨(a + b) / 2, by linarith, by linarith⟩
