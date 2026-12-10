import DRV1.Spine
/-! FPC1 MUTATE M1 (must FAIL to compile): the cap with 1/g_d = 1/g + 2/a0 claimed to give rule 4's law.
    The proof script is T1's forward direction, unchanged. Information only. -/
theorem FPC1_M1_false {g a0 gN : ℝ} (hg : 0 < g) (ha : 0 < a0)
    (hd : 0 < g - gN) (h : 1 / (g - gN) = 1 / g + 2 / a0) : gN = g ^ 2 / (a0 + g) := by
  have hag : 0 < a0 + g := by linarith
  have h2 : g - gN = g * a0 / (a0 + g) := by
    have : 1 / g + 2 / a0 = (a0 + g) / (g * a0) := by
      rw [div_add_div _ _ hg.ne' ha.ne']; ring
    rw [this] at h
    have := congrArg (fun t => 1 / t) h
    simp only [one_div_one_div] at this
    rw [this]; field_simp
  have : gN = g - g * a0 / (a0 + g) := by linarith
  rw [this]; field_simp; ring
