-- PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.
/-
PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.

PA2 MUTATE twin: a false variant of each of PA2.lean's 10 theorems, with the same proofs. It must fail (exit 1) with
an error inside each theorem. The variants: k^3 for k^2 (T_c ~ rho); the inequality reversed; m^4 < c rho sigma^3;
mono_m with m' > m; mono_rho with rho' <= rho; mono_sigma with sigma' >= sigma; sigma ~ a^-1/2 (T ~ a^-1, twin MT2);
exp increasing in s; n^2 (A/T)^3 = zeta^3; the window iff b < a.
kappa = 1/2 and 5.41 FITTED. Adopts nothing.
-/
import Mathlib

theorem tc_cube_scaling (C m ρ k : ℝ) (hm : 0 < m) :
    C ^ 3 * (k * ρ) ^ 2 / m ^ 5 = k ^ 3 * (C ^ 3 * ρ ^ 2 / m ^ 5) := by
  have : m ^ 5 ≠ 0 := by positivity
  field_simp

theorem cond_equiv (m σ c ρ : ℝ) (hm : 0 < m) (hs : 0 < σ) (hc : 0 < c) (hr : 0 < ρ) :
    (m * σ ^ 2) ^ 3 * m ^ 5 < c ^ 2 * ρ ^ 2 ↔ c * ρ < m ^ 4 * σ ^ 3 := by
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
    m ^ 4 * σ ^ 3 < c * ρ ↔ m ^ 4 < c * ρ * σ ^ 3 := by
  have : 0 < σ ^ 3 := by positivity
  rw [lt_div_iff₀ this]

theorem mono_m (m m' σ c ρ : ℝ) (hm' : 0 < m') (hmm : m < m') (hs : 0 < σ)
    (h : m ^ 4 * σ ^ 3 < c * ρ) : m' ^ 4 * σ ^ 3 < c * ρ := by
  have h4 : m' ^ 4 < m ^ 4 := by
    apply pow_lt_pow_left₀ hmm hm'.le (by norm_num)
  have : 0 < σ ^ 3 := by positivity
  nlinarith

theorem mono_rho (m σ c ρ ρ' : ℝ) (hc : 0 < c) (hrr : ρ' ≤ ρ)
    (h : m ^ 4 * σ ^ 3 < c * ρ) : m ^ 4 * σ ^ 3 < c * ρ' := by
  nlinarith

theorem mono_sigma (m σ σ' c ρ : ℝ) (hs' : 0 < σ') (hss : σ ≤ σ')
    (h : m ^ 4 * σ ^ 3 < c * ρ) : m ^ 4 * σ' ^ 3 < c * ρ := by
  have h3 : σ' ^ 3 ≤ σ ^ 3 := by
    apply pow_le_pow_left₀ hs'.le hss
  have : 0 ≤ m ^ 4 := by positivity
  nlinarith [mul_le_mul_of_nonneg_left h3 this]

theorem Q_invariant (ρ0 σ0 a : ℝ) (ha : 0 < a) (hs : 0 < σ0) :
    (ρ0 / a ^ 3) / (σ0 / a ^ (1 / 2 : ℝ)) ^ 3 = ρ0 / σ0 ^ 3 := by
  have : a ≠ 0 := ha.ne'
  have : σ0 ≠ 0 := hs.ne'
  field_simp

theorem entropy_lowers (s s' : ℝ) (h : s < s') :
    Real.exp (5 / 2 - s) < Real.exp (5 / 2 - s') := by
  apply Real.exp_lt_exp.mpr
  linarith

theorem degeneracy_at_Tc (A T n ζ : ℝ) (hA : 0 < A) (hT : 0 < T) (hn : 0 < n) (hz : 0 < ζ)
    (h : T ^ 3 = A ^ 3 * (n / ζ) ^ 2) : n ^ 2 * (A / T) ^ 3 = ζ ^ 3 := by
  have hT3 : T ^ 3 ≠ 0 := by positivity
  rw [div_pow, h]
  have : A ^ 3 ≠ 0 := by positivity
  have : ζ ≠ 0 := hz.ne'
  have : n ≠ 0 := hn.ne'
  field_simp

theorem window_iff (a b : ℝ) : (∃ m, a < m ∧ m < b) ↔ b < a := by
  constructor
  · rintro ⟨m, h1, h2⟩
    linarith
  · intro h
    exact ⟨(a + b) / 2, by linarith, by linarith⟩
