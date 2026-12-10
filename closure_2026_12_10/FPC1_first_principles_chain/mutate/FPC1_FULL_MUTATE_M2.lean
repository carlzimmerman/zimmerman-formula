import FPC1_FULL
/-! FPC1 A16 (FULL) MUTATE twin U-M2 (must FAIL to compile). Carl's decision (2026-12-10). Information only; adopts
nothing; changes no gate word. kappa = 1/2, 5.41 and L* stay FITTED.

U-M2, the seam's negation: ONE positive stiffness mu_c serves both the background's cold sector (charge X B0 on I,
from `clock_frw_holds`) and a static sector with zero held-clock density on the whole shell [1, 2] of the constructed
sphere. The shell part goes through A11's L5 as `held_class_holds` does; it must stop at mu_c = 0. -/

open FPC1Full FPC1FS

theorem U_M2_one_stiffness (F : FullPremises) (E0 : FPC1.EinsteinFRW F.G F.H0 F.X) :
    0 < F.μc ∧
    (∀ t ∈ F.I, F.a t ^ 3 * FPC1A10.nF (FPC1A10.fq F.μc (4 * Real.pi * F.G)) F.a F.tau t = F.X * F.B0) ∧
    ∀ r ∈ Set.Icc (1 : ℝ) 2,
      FPC1A11.dens (FPC1A11.fq F.μc (4 * Real.pi * F.G)) 1 (pot F.toStaticPremises E0) r = 0 := by
  refine ⟨F.μc_pos, (clock_frw_holds F).2.1, ?_⟩
  have h := ((held_class_holds F.toStaticPremises E0).2.1 1 2 one_pos (by norm_num)).1 F.μc
    (4 * Real.pi * F.G) 1 (K_ne_zero F.toStaticPremises) one_pos
  exact h.2 (by linarith [F.μc_pos])
