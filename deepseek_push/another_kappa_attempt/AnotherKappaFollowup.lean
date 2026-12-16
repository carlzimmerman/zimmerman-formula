/-
  ANOTHER_KAPPA follow-up — Lean certificate: the max-entropy-at-fixed-mean rival P-ME
  is not 1/2.

  Lane `deepseek_push/another_kappa_attempt`, follow-up to `AnotherKappa.lean`.
  Information only: adopts nothing, changes no gate word; kappa = 1/2, 5.41, L* FITTED.

  SCOPE. This file certifies elementary algebra only: the rival P-ME coefficient
  kappa_ME = 2 sqrt(2)/(3 sqrt(pi)) = 0.531923041... (the 3D exponential / Gamma-shape-3 radial
  law's rms/mean ratio 2/sqrt(3) times the thermal coefficient sqrt(8 pi/3)/(2 pi)) is not 1/2.
  Equality would force pi = 32/9, rational, contradicting `irrational_pi`. P-ME remains a named
  statistical premise, not a derivation; kappa = 1/2 stays FITTED.

  Proved here (sorry-free; axioms subset {propext, Classical.choice, Quot.sound}):
  * `laplace_rival_sq` — (2 sqrt(2)/(3 sqrt(pi)))^2 = 8/(9 pi).
  * `laplace_rival_not_half` — 2 sqrt(2)/(3 sqrt(pi)) != 1/2.
-/

import Mathlib.Analysis.Real.Pi.Irrational

open Real

/-- The P-ME coefficient squared: (2 sqrt(2)/(3 sqrt(pi)))^2 = 8/(9 pi). -/
theorem laplace_rival_sq :
    (2 * Real.sqrt 2 / (3 * Real.sqrt Real.pi)) ^ 2 = 8 / (9 * Real.pi) := by
  rw [div_pow, mul_pow, mul_pow, Real.sq_sqrt (by norm_num : (0 : ℝ) ≤ 2),
    Real.sq_sqrt Real.pi_pos.le]
  norm_num

/-- The P-ME coefficient is not 1/2: equality would force pi = 32/9 (rational). -/
theorem laplace_rival_not_half :
    2 * Real.sqrt 2 / (3 * Real.sqrt Real.pi) ≠ 1 / 2 := by
  intro h
  have hsq : (2 * Real.sqrt 2 / (3 * Real.sqrt Real.pi)) ^ 2 = (1 / 2 : ℝ) ^ 2 := by rw [h]
  rw [laplace_rival_sq] at hsq
  have hsq' : 8 / (9 * Real.pi) = 1 / 4 := by norm_num at hsq ⊢; exact hsq
  have hpi : Real.pi = 32 / 9 := by
    field_simp [Real.pi_ne_zero] at hsq'
    linarith [hsq']
  exact irrational_pi ⟨(32 : ℚ) / 9, by
    rw [Rat.cast_div, Rat.cast_ofNat, Rat.cast_ofNat]
    linarith⟩

#print axioms laplace_rival_sq
#print axioms laplace_rival_not_half
