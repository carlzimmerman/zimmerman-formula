import FPC1_A9
/-! FPC1 addendum A9 MUTATE twin (must FAIL to compile). Carl's decision (2026-12-10). Information only; adopts nothing;
changes no gate word. kappa = 1/2, 5.41 and L* stay FITTED. -/

/-! A9 E-M1: the same construction (rho = 1, a0 = K = 1, no central mass) claimed to solve A5's spherical EL with the
cold term PRESENT (mu_K = 1, C = 0) at r = 2. The proof is E2's; the leftover cold term r^2 phi(2) (phi(2) > 0) must
not close. -/

open FPC1A9 FPC1A5 DRV1

theorem A9_M1_cold_present :
    ELsph 1 1 1 0 0 (fun _ => 1) (phiOf 1 1 0 (fun _ => 1)) 2 = 0 := by
  rw [ELsph_iff one_pos one_pos]
  have h := E2_aqual one_cont one_pos one_pos le_rfl one_nonneg' (r := 2) (by norm_num)
  unfold AQUALsph at h
  rw [h]
  simp
