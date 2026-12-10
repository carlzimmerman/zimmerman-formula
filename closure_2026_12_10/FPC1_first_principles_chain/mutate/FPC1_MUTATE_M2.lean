import DRV1.Spine
/-! FPC1 MUTATE M2 (must FAIL to compile): the full-sky vacuum reading 4 pi G rho L = c^2/L (KFP1's
    VacuumSourcedFullSky) claimed to give a = (1/2) c sqrt(G rho). The proof script is T4's, unchanged.
    Information only. -/
theorem FPC1_M2_false {a G ρ c : ℝ} (hc : 0 < c) (hG : 0 < G) (hρ : 0 < ρ)
    (h : ∃ L : ℝ, (0 < L ∧ 4 * Real.pi * (G * ρ * L) = c ^ 2 / L) ∧ c ^ 2 = 2 * a * L) :
    a = 1 / 2 * c * Real.sqrt (G * ρ) := by
  obtain ⟨L, ⟨hL, hP⟩, hF⟩ := h
  set q := Real.sqrt (G * ρ) with hq
  have hq0 : 0 < q := Real.sqrt_pos.2 (by positivity)
  have hq2 : q ^ 2 = G * ρ := Real.sq_sqrt (by positivity)
  have h1 : (q * L) ^ 2 = c ^ 2 := by
    rw [eq_div_iff hL.ne'] at hP; rw [mul_pow, hq2]; linarith
  have h2 : q * L = c := by
    have hqL : 0 < q * L := mul_pos hq0 hL
    have : (q * L - c) * (q * L + c) = 0 := by ring_nf; linarith
    rcases mul_eq_zero.1 this with h | h
    · linarith
    · linarith
  have h3 : c * (q * L) = 2 * a * L := by rw [h2]; linarith [hF]
  have : (c * q - 2 * a) * L = 0 := by linarith
  rcases mul_eq_zero.1 this with h | h
  · linarith
  · linarith
