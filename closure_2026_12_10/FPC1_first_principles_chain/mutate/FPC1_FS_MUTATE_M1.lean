import FPC1_FS
/-! FPC1 A15 (FS) MUTATE twin FS-M1 (must FAIL to compile). Carl's decision (2026-12-10). Information only; adopts
nothing; changes no gate word. kappa = 1/2, 5.41 and L* stay FITTED.

FS-M1: a POSITIVE stiffness (mu = 1) whose held-clock density (the record's quadratic cold term, K = 4 pi G) is zero
on a whole shell [1, 2] of the constructed sphere. The proof goes through A11's `L5_absent_iff_mu_zero` on the
strictly increasing constructed potential, as `held_class_holds` does; it must stop at 1 = 0. -/

open FPC1FS

theorem FS_M1_positive_stiffness_empty_shell (SP : StaticPremises) (E0 : FPC1.EinsteinFRW SP.G SP.H0 SP.X) :
    ∃ r1 r2 C : ℝ, 0 < r1 ∧ r1 < r2 ∧ 0 < C ∧
      ∀ r ∈ Set.Icc r1 r2, FPC1A11.dens (FPC1A11.fq 1 (4 * Real.pi * SP.G)) C (pot SP E0) r = 0 := by
  refine ⟨1, 2, 1, one_pos, by norm_num, one_pos, ?_⟩
  have h := ((held_class_holds SP E0).2.1 1 2 one_pos (by norm_num)).1 1 (4 * Real.pi * SP.G) 1 (K_ne_zero SP)
    one_pos
  exact h.2 (by norm_num)
