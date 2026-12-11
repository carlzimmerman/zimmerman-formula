import H047_noether_charge_clustering

/-!
# NVA1 part D, file 4: an SC4 instance that needs the intermediate value theorem

Lane NVA1, part D. Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED.

`H047_noether_charge_clustering.lean`'s `w_zero_of_f_zero` and `dust_background_has_pressure_response` ask
`fK u = 0` together with `rhoOf u ≠ 0`, where `rhoOf u = 2 u^2 mu2 u - fK u` (one level of unfolding). Both are met
at a root of `fK` in [1, 2], which exists by the intermediate value theorem (`fK 1 < 0 < fK 2`).
-/

namespace NVA1.D

theorem fK_cont : ContinuousOn fK (Set.Icc 1 2) := by
  have hne : ∀ x ∈ Set.Icc (1:ℝ) 2, 1 + x ≠ 0 := fun x hx => by linarith [hx.1]
  have hlog : ContinuousOn (fun u : ℝ => Real.log (1 + u)) (Set.Icc 1 2) :=
    Real.continuousOn_log.comp (continuous_const.add continuous_id).continuousOn
      (fun x hx => by simpa using hne x hx)
  have hinv : ContinuousOn (fun u : ℝ => (1 + u)⁻¹) (Set.Icc 1 2) :=
    (continuous_const.add continuous_id).continuousOn.inv₀ hne
  unfold fK
  exact ((((continuous_pow 2).continuousOn.sub (continuousOn_const.mul hlog)).sub
    (continuousOn_const.mul hinv)).add continuousOn_const)

theorem fK_one : fK 1 < 0 := by
  unfold fK
  have := Real.log_two_gt_d9
  norm_num
  linarith

theorem fK_two : 0 < fK 2 := by
  unfold fK
  have := Real.log_le_sub_one_of_pos (show (0:ℝ) < 3 by norm_num)
  norm_num
  linarith

/-- a root of fK in [1, 2]. -/
theorem fK_root : ∃ u ∈ Set.Icc (1:ℝ) 2, fK u = 0 := by
  have := intermediate_value_Icc (by norm_num : (1:ℝ) ≤ 2) fK_cont
  exact this ⟨fK_one.le, fK_two.le⟩

/-- SC4: `dust_background_has_pressure_response` (and `w_zero_of_f_zero`) have all hypotheses met at once. -/
theorem sc4_dust_background : ∃ u : ℝ, -1 < u ∧ fK u = 0 ∧ rhoOf u ≠ 0 ∧
    (pOf u / rhoOf u = 0 ∧ csSq u ≠ 0) := by
  obtain ⟨u, ⟨h1, -⟩, h⟩ := fK_root
  have hu : 0 < u := by linarith
  have hr : rhoOf u ≠ 0 := by
    unfold rhoOf mu2
    rw [h, sub_zero]
    exact (mul_pos (mul_pos two_pos (pow_pos hu 2)) (mul_pos (mul_pos hu (by linarith))
      (inv_pos.mpr (mul_pos (by linarith) (by linarith))))).ne'
  exact ⟨u, by linarith, h, hr, dust_background_has_pressure_response u (by linarith) h hr⟩

end NVA1.D
