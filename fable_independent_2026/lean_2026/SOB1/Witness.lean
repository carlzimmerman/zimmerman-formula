import SOB1.Link

/-!
# SOB1.Witness — why coercivity and strict convexity are needed (MUTATE witnesses, section 6)

* M-C `no_min_zero_profile`: with the profile replaced by 0 (no coercivity), the functional a |-> <rho, U a> with
  rho = phi_0 has NO minimiser on H^1_0(Q).
* M-V `flat_not_convex`, `flat_two_minimisers`: the flat profile P(w) = min(1, max(0, |w| - 1)) is not convex, and
  with g = 0, rho = 0 its functional has two distinct minimisers (0 and a small single sine mode).
-/

open MeasureTheory Real Set Filter

namespace SOB1

theorem no_min_linear {ι : Type*} (r : L2 ι) (hr : r ≠ 0) : ¬ ∃ a : L2 ι, ∀ b, inner ℝ r a ≤ inner ℝ r b := by
  rintro ⟨a, ha⟩
  have h := ha (a - r)
  rw [inner_sub_right, real_inner_self_eq_norm_sq] at h
  have : 0 < ‖r‖ := norm_pos_iff.2 hr
  nlinarith

namespace Box

variable {n : ℕ} (B : Box n)

theorem U_unitv (k : Mode n) : B.U (unitv k) = (1 / sqrt (B.lam k)) • B.phiL k := by
  classical
  have h := B.U_hasSum (unitv k)
  have h2 : HasSum (fun j => (unitv k j / sqrt (B.lam j)) • B.phiL j) ((1 / sqrt (B.lam k)) • B.phiL k) := by
    have := hasSum_single (f := fun j => (unitv k j / sqrt (B.lam j)) • B.phiL j) k
      (fun j hj => by simp [unitv_apply, hj])
    simpa [unitv_apply] using this
  exact h.unique h2

theorem Grad_unitv (k : Mode n) : B.Grad (unitv k) = B.gradL k := by
  classical
  have h := B.Grad_hasSum (unitv k)
  have h2 : HasSum (fun j => unitv k j • B.gradL j) (B.gradL k) := by
    have := hasSum_single (f := fun j => unitv k j • B.gradL j) k (fun j hj => by simp [unitv_apply, hj])
    simpa [unitv_apply] using this
  exact h.unique h2

/-- the functional with profile 0 (coercivity removed) -/
noncomputable def Szero (ρ : B.L2Q) (a : V n) : ℝ := ∫ _x, (0 : ℝ) ∂B.μ + inner ℝ ρ (B.U a)

/-- M-C witness: profile 0, rho = phi_0: no minimiser -/
theorem no_min_zero_profile : ¬ ∃ a : V n, ∀ b, B.Szero (B.phiL 0) a ≤ B.Szero (B.phiL 0) b := by
  rintro ⟨a, ha⟩
  have hne : B.rvec (B.phiL 0) ≠ 0 := by
    intro h0
    have h1 := B.rvec_inner (B.phiL 0) (unitv 0)
    rw [h0, inner_zero_left, B.U_unitv, inner_smul_right,
      real_inner_self_eq_norm_sq, B.phi_orthonormal.1 0] at h1
    have := B.lam_pos 0
    have : 0 < 1 / sqrt (B.lam 0) := by positivity
    linarith
  refine no_min_linear _ hne ⟨a, fun b => ?_⟩
  rw [B.rvec_inner, B.rvec_inner]
  have := ha b
  simpa [Szero] using this

/-- the flat, non-convex profile -/
noncomputable def Pflat {E : Type*} [NormedAddCommGroup E] (w : E) : ℝ := min 1 (max 0 (‖w‖ - 1))

theorem Pflat_nonneg {E : Type*} [NormedAddCommGroup E] (w : E) : 0 ≤ Pflat w :=
  le_min zero_le_one (le_max_left _ _)

theorem Pflat_zero_of_le {E : Type*} [NormedAddCommGroup E] {w : E} (h : ‖w‖ ≤ 1) : Pflat w = 0 := by
  unfold Pflat; rw [max_eq_left (by linarith), min_eq_right zero_le_one]

/-- M-V: the flat profile is not convex -/
theorem flat_not_convex : ¬ ConvexOn ℝ univ (Pflat : Vec n → ℝ) := by
  intro hc
  set v : Vec n := EuclideanSpace.single 0 (1 : ℝ)
  have hv : ‖v‖ = 1 := by simp [v]
  have h := hc.2 (mem_univ (0 : Vec n)) (mem_univ ((4 : ℝ) • v)) (by norm_num : (0:ℝ) ≤ 1 / 2)
    (by norm_num : (0:ℝ) ≤ 1 / 2) (by norm_num)
  simp only [smul_zero, zero_add, smul_smul, smul_eq_mul] at h
  have e1 : Pflat ((1 / 2 * 4 : ℝ) • v) = 1 := by
    unfold Pflat; rw [norm_smul, hv]; norm_num
  have e2 : Pflat ((4 : ℝ) • v) = 1 := by
    unfold Pflat; rw [norm_smul, hv]; norm_num
  have e3 : Pflat (0 : Vec n) = 0 := Pflat_zero_of_le (by simp)
  rw [e1, e2, e3] at h
  norm_num at h

/-- the flat functional (g = 0, rho = 0) -/
noncomputable def Sflat (a : V n) : ℝ := ∫ x, Pflat ((B.Grad a) x) ∂B.μ

theorem Sflat_nonneg (a : V n) : 0 ≤ B.Sflat a := integral_nonneg fun x => Pflat_nonneg _

/-- M-V witness: two distinct minimisers -/
theorem flat_two_minimisers : ∃ a b : V n, a ≠ b ∧ (∀ c, B.Sflat a ≤ B.Sflat c) ∧ (∀ c, B.Sflat b ≤ B.Sflat c) := by
  obtain ⟨C, hC⟩ := B.Qc_compact.exists_bound_of_continuousOn (B.evec_continuous 0).continuousOn
  set C' := max C 0
  set ε : ℝ := 1 / (C' + 1)
  have hε : 0 < ε := by positivity
  have hS0 : B.Sflat 0 = 0 := by
    unfold Sflat
    refine (integral_congr_ae ?_).trans (integral_zero _ _)
    filter_upwards [Lp.coeFn_zero (Vec n) 2 B.μ] with x hx
    rw [map_zero, hx, Pi.zero_apply]; exact Pflat_zero_of_le (by simp)
  have hS1 : B.Sflat (ε • unitv 0) = 0 := by
    unfold Sflat
    rw [map_smul, B.Grad_unitv]
    refine (integral_congr_ae ?_).trans (integral_zero _ _)
    have hQ : ∀ᵐ x ∂B.μ, x ∈ B.Q := ae_restrict_mem B.Q_meas
    filter_upwards [Lp.coeFn_smul ε (B.gradL 0), (B.memLp_of_continuous (B.evec_continuous 0) 2).coeFn_toLp, hQ]
      with x h1 h2 hx
    rw [h1, Pi.smul_apply]
    unfold gradL; rw [h2]
    refine Pflat_zero_of_le ?_
    rw [norm_smul, Real.norm_eq_abs, abs_of_pos hε]
    have hb : ‖B.evec 0 x‖ ≤ C' := (hC x (B.Q_sub hx)).trans (le_max_left _ _)
    have : ε * ‖B.evec 0 x‖ ≤ ε * C' := mul_le_mul_of_nonneg_left hb hε.le
    have : ε * C' ≤ 1 := by
      simp only [ε]; rw [div_mul_eq_mul_div, one_mul, div_le_one (by positivity)]; linarith
    linarith
  refine ⟨0, ε • unitv 0, ?_, fun c => ?_, fun c => ?_⟩
  · intro h
    have := congrArg (fun a : V n => a 0) h
    simp [unitv_apply] at this
    exact hε.ne' this.symm
  · rw [hS0]; exact B.Sflat_nonneg c
  · rw [hS1]; exact B.Sflat_nonneg c

end Box

end SOB1
