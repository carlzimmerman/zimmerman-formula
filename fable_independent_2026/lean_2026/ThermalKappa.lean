/-
  K5 THERMAL_KAPPA — Lean certificate: the maximum-entropy theorem at fixed mean energy
  (the Gaussian is derived, not posited) and the exact landing κ = 1/2.

  Lane `deepseek_push/another_kappa_attempt`, FROZEN_CRITERIA_THERMAL.md (011c36e20e).
  Information only: adopts nothing, changes no gate word; κ = 1/2, 5.41 and L* remain
  FITTED in the frozen v3s action; footings are never pooled.

  SCOPE.  This file certifies the MATHEMATICS of K5:
    * `kl_term_ge`, `kl_term_strict`, `kl_nonneg`, `kl_eq_zero_iff` — the finite Gibbs/KL
      inequality: the relative entropy of two probability vectors is non-negative, and zero
      iff they are equal.
    * `maxent_finset` — if q is a Gibbs state `log q_i = a - λ E_i` and p has the same mean
      energy `∑ p E = ∑ q E`, then S(p) ≤ S(q) with S(x) = -∑ x_i log x_i; with `kl_eq_zero_iff`,
      equality holds iff p = q.  Applied with the quadratic energy E = |A|² this is exactly
      "the maximum-entropy distribution at fixed mean energy is the Gaussian" on a finite grid
      (the continuum statement is the standard limit; the script checks the Euler–Lagrange
      equation, normalisation, moments and entropy symbolically).
    * `thermal_kappa` — with a_T = c√(8πGρ/3)/(2π) and the 3D Gaussian moment ratio
      R3 = √(3π/8), a_T R3 = c√(Gρ)/2; equivalently a0 = ½ c√(Gρ), κ = 1/2 (uses
      `maxwell_landing` from AnotherKappa and the certified moments there).

  NOT formalised / NOT claimed: TVP itself (that the vacuum acceleration field is the canonical
  3-vector at T_dS with the moment dictionary) is a new physical postulate, not a theorem of
  the v3s action; the cubic/quartic nonlinearity of J_x is O(1) at the rms (script V9), so the
  Gaussian sector is leading order.  κ = 1/2 stays FITTED in the frozen theory.
-/

import AnotherKappa
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Data.Fintype.BigOperators
import Mathlib.Tactic

open scoped BigOperators
open Real

namespace ThermalKappa

/-- Pointwise Gibbs term bound: p - q ≤ p log(p/q) for p ≥ 0, q > 0. -/
theorem kl_term_ge (p q : ℝ) (hp : 0 ≤ p) (hq : 0 < q) :
    p - q ≤ p * Real.log (p / q) := by
  by_cases hp0 : p = 0
  · subst p
    have h0 : (0 : ℝ) / q = 0 := zero_div q
    rw [h0, Real.log_zero, mul_zero]
    linarith
  · have hpp : 0 < p := lt_of_le_of_ne hp (Ne.symm hp0)
    have hx : 0 < q / p := div_pos hq hpp
    have hl : Real.log (q / p) ≤ q / p - 1 := Real.log_le_sub_one_of_pos hx
    have hmul : p * Real.log (q / p) ≤ q - p := by
      have h := mul_le_mul_of_nonneg_left hl hpp.le
      have hq' : p * (q / p - 1) = q - p := by field_simp
      rwa [hq'] at h
    have hlog : Real.log (p / q) = - Real.log (q / p) := by
      have hinv : (q / p)⁻¹ = p / q := by field_simp
      rw [← hinv, Real.log_inv]
    rw [hlog]
    linarith

/-- Strict pointwise bound when p > q. -/
theorem kl_term_strict (p q : ℝ) (_hp : 0 ≤ p) (hq : 0 < q) (hgt : q < p) :
    p - q < p * Real.log (p / q) := by
  have hpp : 0 < p := lt_trans hq hgt
  have hx : 0 < q / p := div_pos hq hpp
  have hxne : q / p ≠ 1 := by
    intro h
    have : q = p := by
      have := (div_eq_one_iff_eq hpp.ne').mp h
      exact this
    linarith
  have hl : Real.log (q / p) < q / p - 1 := Real.log_lt_sub_one_of_pos hx hxne
  have hmul : p * Real.log (q / p) < q - p := by
    have h := mul_lt_mul_of_pos_left hl hpp
    have hq' : p * (q / p - 1) = q - p := by field_simp
    rwa [hq'] at h
  have hlog : Real.log (p / q) = - Real.log (q / p) := by
    have hinv : (q / p)⁻¹ = p / q := by field_simp
    rw [← hinv, Real.log_inv]
  rw [hlog]
  linarith

/-- The finite Gibbs/KL inequality: 0 ≤ ∑ p log(p/q) for probability vectors. -/
theorem kl_nonneg {ι : Type*} [Fintype ι] (p q : ι → ℝ)
    (hp : ∀ i, 0 ≤ p i) (hq : ∀ i, 0 < q i)
    (hp1 : ∑ i, p i = 1) (hq1 : ∑ i, q i = 1) :
    0 ≤ ∑ i, p i * Real.log (p i / q i) := by
  have hsum : ∑ i, (p i - q i) ≤ ∑ i, p i * Real.log (p i / q i) :=
    Finset.sum_le_sum (fun i _ => kl_term_ge (p i) (q i) (hp i) (hq i))
  rw [Finset.sum_sub_distrib, hp1, hq1] at hsum
  linarith

/-- Equality in the Gibbs/KL inequality holds iff p = q. -/
theorem kl_eq_zero_iff {ι : Type*} [Fintype ι] (p q : ι → ℝ)
    (hp : ∀ i, 0 ≤ p i) (hq : ∀ i, 0 < q i)
    (hp1 : ∑ i, p i = 1) (hq1 : ∑ i, q i = 1) :
    ∑ i, p i * Real.log (p i / q i) = 0 ↔ p = q := by
  constructor
  · intro hzero
    by_contra hne
    have hex : ∃ i, q i < p i := by
      by_contra hcon
      push Not at hcon
      have hle : ∀ i, p i ≤ q i := hcon
      have heq : ∀ i, p i = q i := by
        intro j
        by_contra hj
        have hlt : p j < q j := lt_of_le_of_ne (hle j) hj
        have hsumlt : ∑ i, p i < ∑ i, q i :=
          Finset.sum_lt_sum (fun i _ => hle i) ⟨j, Finset.mem_univ j, hlt⟩
        rw [hp1, hq1] at hsumlt
        exact lt_irrefl 1 hsumlt
      exact hne (funext heq)
    obtain ⟨j, hj⟩ := hex
    -- decompose the KL sum into nonnegative pointwise terms
    have hdecomp : ∑ i, p i * Real.log (p i / q i)
        = ∑ i, (p i * Real.log (p i / q i) - (p i - q i)) := by
      rw [Finset.sum_sub_distrib]
      have hs : ∑ i, (p i - q i) = 0 := by
        rw [Finset.sum_sub_distrib, hp1, hq1]; ring
      rw [hs, sub_zero]
    have hnonneg : ∀ i ∈ (Finset.univ : Finset ι),
        0 ≤ p i * Real.log (p i / q i) - (p i - q i) := by
      intro i _
      have := kl_term_ge (p i) (q i) (hp i) (hq i)
      linarith
    have hstrict : 0 < p j * Real.log (p j / q j) - (p j - q j) := by
      have := kl_term_strict (p j) (q j) (hp j) (hq j) hj
      linarith
    have hpos : 0 < ∑ i, p i * Real.log (p i / q i) := by
      rw [hdecomp]
      exact Finset.sum_pos' hnonneg ⟨j, Finset.mem_univ j, hstrict⟩
    linarith
  · intro hpq
    rw [hpq]
    apply Finset.sum_eq_zero
    intro i _
    have hqi : q i ≠ 0 := ne_of_gt (hq i)
    rw [div_self hqi, Real.log_one, mul_zero]

/-- Maximum entropy at fixed mean energy (finite Gibbs state): if q_i = exp(a - λ E_i) is a
probability vector and p is a probability vector with the same mean energy, then
S(p) ≤ S(q) with S(x) = -∑ x_i log x_i; equality iff p = q. -/
theorem maxent_finset {ι : Type*} [Fintype ι] (E p q : ι → ℝ) (lam a : ℝ)
    (hp : ∀ i, 0 ≤ p i) (hq : ∀ i, 0 < q i)
    (hp1 : ∑ i, p i = 1) (hq1 : ∑ i, q i = 1)
    (hqform : ∀ i, Real.log (q i) = a - lam * E i)
    (hmean : ∑ i, p i * E i = ∑ i, q i * E i) :
    -∑ i, p i * Real.log (p i) ≤ -∑ i, q i * Real.log (q i) := by
  have hlogq_eq : ∑ i, p i * Real.log (q i) = ∑ i, q i * Real.log (q i) := by
    have hpE : ∑ i, p i * Real.log (q i)
        = a * (∑ i, p i) - lam * (∑ i, p i * E i) := by
      have hterm : ∀ i, p i * Real.log (q i) = a * p i - lam * (p i * E i) := by
        intro i
        rw [hqform i]
        ring
      rw [Finset.sum_congr rfl (fun i _ => hterm i)]
      rw [Finset.sum_sub_distrib, ← Finset.mul_sum, ← Finset.mul_sum]
    have hqE : ∑ i, q i * Real.log (q i)
        = a * (∑ i, q i) - lam * (∑ i, q i * E i) := by
      have hterm : ∀ i, q i * Real.log (q i) = a * q i - lam * (q i * E i) := by
        intro i
        rw [hqform i]
        ring
      rw [Finset.sum_congr rfl (fun i _ => hterm i)]
      rw [Finset.sum_sub_distrib, ← Finset.mul_sum, ← Finset.mul_sum]
    rw [hpE, hqE, hp1, hq1, hmean]
  have hdiff : ∑ i, p i * Real.log (p i / q i)
      = ∑ i, p i * Real.log (p i) - ∑ i, q i * Real.log (q i) := by
    have hterm : ∀ i, p i * Real.log (p i / q i)
        = p i * Real.log (p i) - p i * Real.log (q i) := by
      intro i
      by_cases hpi : p i = 0
      · simp [hpi]
      · have hppos : 0 < p i := lt_of_le_of_ne (hp i) (Ne.symm hpi)
        rw [Real.log_div hppos.ne' (ne_of_gt (hq i))]
        ring
    rw [Finset.sum_congr rfl (fun i _ => hterm i)]
    rw [Finset.sum_sub_distrib, hlogq_eq]
  have hkl := kl_nonneg p q hp hq hp1 hq1
  rw [hdiff] at hkl
  linarith

/-- Equality case of the maximum-entropy theorem: p = q. -/
theorem maxent_finset_eq {ι : Type*} [Fintype ι] (E p q : ι → ℝ) (lam a : ℝ)
    (hp : ∀ i, 0 ≤ p i) (hq : ∀ i, 0 < q i)
    (hp1 : ∑ i, p i = 1) (hq1 : ∑ i, q i = 1)
    (hqform : ∀ i, Real.log (q i) = a - lam * E i)
    (hmean : ∑ i, p i * E i = ∑ i, q i * E i)
    (heq : -∑ i, p i * Real.log (p i) = -∑ i, q i * Real.log (q i)) :
    p = q := by
  have hdiff : ∑ i, p i * Real.log (p i / q i)
      = ∑ i, p i * Real.log (p i) - ∑ i, q i * Real.log (q i) := by
    have hlogq_eq : ∑ i, p i * Real.log (q i) = ∑ i, q i * Real.log (q i) := by
      have hpE : ∑ i, p i * Real.log (q i)
          = a * (∑ i, p i) - lam * (∑ i, p i * E i) := by
        have hterm : ∀ i, p i * Real.log (q i) = a * p i - lam * (p i * E i) := by
          intro i; rw [hqform i]; ring
        rw [Finset.sum_congr rfl (fun i _ => hterm i)]
        rw [Finset.sum_sub_distrib, ← Finset.mul_sum, ← Finset.mul_sum]
      have hqE : ∑ i, q i * Real.log (q i)
          = a * (∑ i, q i) - lam * (∑ i, q i * E i) := by
        have hterm : ∀ i, q i * Real.log (q i) = a * q i - lam * (q i * E i) := by
          intro i; rw [hqform i]; ring
        rw [Finset.sum_congr rfl (fun i _ => hterm i)]
        rw [Finset.sum_sub_distrib, ← Finset.mul_sum, ← Finset.mul_sum]
      rw [hpE, hqE, hp1, hq1, hmean]
    have hterm : ∀ i, p i * Real.log (p i / q i)
        = p i * Real.log (p i) - p i * Real.log (q i) := by
      intro i
      by_cases hpi : p i = 0
      · simp [hpi]
      · have hppos : 0 < p i := lt_of_le_of_ne (hp i) (Ne.symm hpi)
        rw [Real.log_div hppos.ne' (ne_of_gt (hq i))]
        ring
    rw [Finset.sum_congr rfl (fun i _ => hterm i)]
    rw [Finset.sum_sub_distrib, hlogq_eq]
  have hzero : ∑ i, p i * Real.log (p i / q i) = 0 := by
    rw [hdiff]
    linarith
  exact (kl_eq_zero_iff p q hp hq hp1 hq1).mp hzero

/-- The exact landing: a_T = c√(8πGρ/3)/(2π) times the 3D Gaussian moment ratio √(3π/8)
equals ½ c√(Gρ).  (Uses the certified `maxwell_landing`.) -/
theorem thermal_kappa (c G rho : ℝ) (hG : 0 < G) (hrho : 0 < rho) :
    (c * Real.sqrt (8 * Real.pi * G * rho / 3) / (2 * Real.pi)) * Real.sqrt (3 * Real.pi / 8)
      = c * Real.sqrt (G * rho) / 2 := by
  have hGr : 0 ≤ G * rho := by positivity
  have hsplit : 8 * Real.pi * G * rho / 3 = (G * rho) * (8 * Real.pi / 3) := by ring
  rw [hsplit, Real.sqrt_mul hGr]
  calc (c * (Real.sqrt (G * rho) * Real.sqrt (8 * Real.pi / 3)) / (2 * Real.pi))
        * Real.sqrt (3 * Real.pi / 8)
      = c * Real.sqrt (G * rho)
        * (Real.sqrt (8 * Real.pi / 3) / (2 * Real.pi) * Real.sqrt (3 * Real.pi / 8)) := by
        field_simp
    _ = c * Real.sqrt (G * rho) * (1 / 2) := by rw [maxwell_landing]
    _ = c * Real.sqrt (G * rho) / 2 := by ring

/-- The MOND constant from TVP: a0 = ½ c√(Gρ), i.e. κ = a0/(c√(Gρ)) = 1/2. -/
theorem kappa_half (c G rho : ℝ) (hc : 0 < c) (hG : 0 < G) (hrho : 0 < rho) :
    (c * Real.sqrt (8 * Real.pi * G * rho / 3) / (2 * Real.pi))
        * Real.sqrt (3 * Real.pi / 8) / (c * Real.sqrt (G * rho)) = 1 / 2 := by
  rw [thermal_kappa c G rho hG hrho]
  have hGr : 0 < Real.sqrt (G * rho) := Real.sqrt_pos.mpr (mul_pos hG hrho)
  have hprod : 0 < c * Real.sqrt (G * rho) := mul_pos hc hGr
  field_simp [hprod.ne']

#print axioms kl_term_ge
#print axioms kl_term_strict
#print axioms kl_nonneg
#print axioms kl_eq_zero_iff
#print axioms maxent_finset
#print axioms maxent_finset_eq
#print axioms thermal_kappa
#print axioms kappa_half

end ThermalKappa
