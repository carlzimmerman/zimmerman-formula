import DRV1.Spine
/-! FPC1 MUTATE M3 (must FAIL to compile): T3 with F_q 0 = 1 claimed to equal DRV1.F on [0, inf).
    The proof script is T3's, unchanged (F_zero and F_continuous re-proved inline). Information only. -/
open Set DRV1

theorem M3_F_zero : F 0 = 0 := by simp [F]

theorem M3_F_continuous : Continuous F := by
  unfold F
  refine (continuous_id.sub (continuous_const.mul Real.continuous_sqrt)).add
    (continuous_const.mul ((continuous_const.add Real.continuous_sqrt).log ?_))
  intro s; show (1 : ℝ) + Real.sqrt s ≠ 0; positivity

theorem FPC1_M3_false {Fq : ℝ → ℝ} (hc : ContinuousOn Fq (Ici 0)) (h0 : Fq 0 = 1)
    (hd : ∀ s : ℝ, 0 < s → HasDerivAt Fq (muB (Real.sqrt s)) s) : ∀ s : ℝ, 0 ≤ s → Fq s = F s := by
  intro s hs
  rcases hs.lt_or_eq with hs | hs
  · have hcont : ContinuousOn (fun t => Fq t - F t) (Icc 0 s) :=
      (hc.mono Icc_subset_Ici_self).sub M3_F_continuous.continuousOn
    have hder : ∀ t ∈ Ioo 0 s, HasDerivAt (fun t => Fq t - F t) 0 t := by
      intro t ht
      have hF : HasDerivAt F (muB (Real.sqrt t)) t := F_hasDeriv ht.1
      have h2 := (hd t ht.1).sub hF
      rw [sub_self] at h2; exact h2
    obtain ⟨c, _, hc'⟩ := exists_hasDerivAt_eq_slope (fun t => Fq t - F t) (fun _ => (0 : ℝ)) hs hcont hder
    have hsne : s - 0 ≠ 0 := by linarith
    have : (Fq s - F s) - (Fq 0 - F 0) = 0 := by
      have := hc'.symm; rw [div_eq_zero_iff] at this; tauto
    rw [h0, M3_F_zero] at this; linarith
  · subst hs; rw [h0, M3_F_zero]
