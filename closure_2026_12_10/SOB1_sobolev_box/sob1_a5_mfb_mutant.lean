import SOB1

open MeasureTheory Real Set Filter Topology Metric

namespace SOB1.R3

local notation "fB" => DRV1.LAT.fB

theorem fB_bounds_twin :
    MonotoneOn fB (Ici 0) ∧ (∀ t, 0 ≤ t → fB t ≤ 1 / 3 * t ^ 3) ∧ (∀ t ∈ Icc (0 : ℝ) 1, t ^ 3 / 3 ≤ fB t) := by
  refine ⟨?_, ?_, ?_⟩
  · refine monotoneOn_of_deriv_nonneg (convex_Ici 0)
      (fun t ht => (fB_deriv ht).continuousAt.continuousWithinAt)
      (fun t ht => by
        rw [interior_Ici] at ht; exact (fB_deriv (le_of_lt ht)).differentiableAt.differentiableWithinAt)
      (fun t ht => by
        rw [interior_Ici] at ht
        have ht' : (0 : ℝ) < t := ht
        rw [(fB_deriv ht'.le).deriv]; positivity)
  · intro t ht
    have := nonneg_of_hasDeriv (f := fun s => 2 / 3 * s ^ 3 - fB s) (f' := fun s => 2 * s ^ 2 - 2 * s ^ 2 / (1 + s))
      (T := t) (by simp [fB_zero])
      (fun s hs => ((hasDerivAt_pow 3 s).const_mul (2 / 3)).sub (fB_deriv hs.1) |>.congr_deriv (by ring))
      (fun s hs => by
        have h1 : 0 < 1 + s := by linarith [hs.1]
        rw [sub_nonneg, div_le_iff₀ h1]; nlinarith [hs.1, sq_nonneg s])
      t ⟨ht, le_rfl⟩
    linarith
  · intro t ht
    have := nonneg_of_hasDeriv (f := fun s => fB s - s ^ 3 / 3) (f' := fun s => 2 * s ^ 2 / (1 + s) - s ^ 2)
      (T := 1) (by simp [fB_zero])
      (fun s hs => (fB_deriv hs.1).sub ((hasDerivAt_pow 3 s).div_const 3) |>.congr_deriv (by ring))
      (fun s hs => by
        have h1 : 0 < 1 + s := by linarith [hs.1]
        rw [sub_nonneg, le_div_iff₀ h1]; nlinarith [hs.1, hs.2, sq_nonneg s])
      t ht
    linarith

end SOB1.R3
