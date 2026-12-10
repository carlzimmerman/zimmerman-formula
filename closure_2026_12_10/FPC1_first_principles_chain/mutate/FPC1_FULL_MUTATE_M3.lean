import FPC1_FULL
/-! FPC1 A16 (FULL) MUTATE twin U-M3 (must FAIL to compile). Carl's decision (2026-12-10). Information only; adopts
nothing; changes no gate word. kappa = 1/2, 5.41 and L* stay FITTED.

U-M3: the share (clock's charge density over the baryon density) claimed constant on I at X + 1 instead of X. The
proof goes through `clock_frw_holds` (share = X); it must stop at X = X + 1. -/

open FPC1Full

theorem U_M3_wrong_share (F : FullPremises) :
    ∀ t ∈ F.I, FPC1A10.nF (FPC1A10.fq F.μc (4 * Real.pi * F.G)) F.a F.tau t / F.nb t = F.X + 1 := by
  intro t ht
  rw [(clock_frw_holds F).2.2.1 t ht]
  linarith
