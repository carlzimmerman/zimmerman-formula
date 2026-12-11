import DRV1.Newton

/-!
# NVA1 part A1 twin: the Newton witness `bump` replaced by the zero element; the non-triviality statements must FAIL

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

Copy of NVA1_A1.lean's Newton witness block with `bump` := the zero function. The hypotheses of the record's
theorems still hold (C^2, compact support), but `bump_zero` and `w_newton_poisson_nontrivial` must not compile.
-/

open Filter Topology Real MeasureTheory

namespace NVA1.A1T

open DRV1

/-- MUTATED: the zero function in place of the smooth bump -/
noncomputable def bump : E3 → ℝ := fun _ => 0

theorem bump_contDiff : ContDiff ℝ 2 bump := contDiff_const
theorem bump_compact : HasCompactSupport bump := by unfold bump; exact HasCompactSupport.zero

/-- non-triviality: must fail for the zero element -/
theorem bump_zero : bump 0 = 1 := by simp [bump]

theorem w_newton_poisson : lap3 (newtonPot 1 bump) 0 = 4 * Real.pi * 1 * 1 := by
  have h := DRV1.newton_poisson 1 bump_contDiff bump_compact 0
  rwa [bump_zero] at h
theorem w_newton_poisson_nontrivial : lap3 (newtonPot 1 bump) 0 ≠ 0 := by
  rw [w_newton_poisson]; have := Real.pi_pos; positivity

end NVA1.A1T
