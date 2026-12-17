/-
  TVPT_KAPPA — Lean certificate for the two-postulate correction (TVP-T).

  Lane `deepseek_push/another_kappa_attempt`.  In the flagship paper v1.1 the
  thermal scale carries a second postulate, TVP-T:
      a_T = c k_B T_dS / hbar = c H_Lambda / (2 pi),
  i.e. alpha = 1 in a_T = alpha c H/(2 pi).  Unruh matching, T_U = T_dS with
  T_U = hbar |A|/(2 pi c k_B), instead gives |A| = c H_Lambda (alpha = 2 pi)
  and kappa = pi.  TVP-T is therefore a normalisation postulate, not a
  consequence of Unruh linearity.

  Theorems:
    tvpt_alpha_one_landing : TVP-T (alpha=1) + a0 = a_T sqrt(3 pi/8) gives
                             a0 = (1/2) c sqrt(G rho).  (kappa = 1/2)
    unruh_matching_kappa_pi : Unruh matching (alpha=2 pi) gives
                             a0 = pi c sqrt(G rho).  (kappa = pi)
    unruh_pi_ne_half        : pi != 1/2, so the Unruh matching is not kappa=1/2.

  Information only relative to frozen v3s: TVP COMPLETION kappa=1/2 DERIVED
  given TVP-1 and TVP-T; v3s kappa=1/2 FITTED unchanged; no gate word moves;
  footings never pooled.
-/
import RobustKappa
import Mathlib.Analysis.Real.Pi.Irrational
import Mathlib.Tactic

open Real

/-- TVP-T at alpha=1: a_T = c sqrt(G rho) * sqrt(8 pi/3)/(2 pi) and
a0 = a_T sqrt(3 pi/8) yields a0 = (1/2) c sqrt(G rho). -/
theorem tvpt_alpha_one_landing (aT a0 c G rho : ℝ)
    (hT : aT = c * Real.sqrt (G * rho) * (Real.sqrt (8 * Real.pi / 3) / (2 * Real.pi)))
    (hr : a0 = aT * Real.sqrt (3 * Real.pi / 8)) :
    a0 = (1 / 2) * c * Real.sqrt (G * rho) :=
  kappa_dictionary_landing aT a0 c G rho hT hr

/-- Unruh matching alpha=2 pi: a_T = (2 pi) * kappa_PT c sqrt(G rho) and
a0 = a_T sqrt(3 pi/8) yields a0 = pi c sqrt(G rho), i.e. kappa = pi. -/
theorem unruh_matching_kappa_pi (aT a0 c G rho : ℝ)
    (hT : aT = (2 * Real.pi) *
      (c * Real.sqrt (G * rho) * (Real.sqrt (8 * Real.pi / 3) / (2 * Real.pi))))
    (hr : a0 = aT * Real.sqrt (3 * Real.pi / 8)) :
    a0 = Real.pi * c * Real.sqrt (G * rho) := by
  have h := kappa_alpha aT a0 c G rho (2 * Real.pi) hT hr
  rw [h]
  ring

/-- The Unruh-matching value kappa = pi is not 1/2. -/
theorem unruh_pi_ne_half : (Real.pi : ℝ) ≠ 1 / 2 := by
  intro h
  exact irrational_pi ⟨(1 : ℚ) / 2, by
    norm_num
    linarith⟩

#print axioms tvpt_alpha_one_landing
#print axioms unruh_matching_kappa_pi
#print axioms unruh_pi_ne_half
