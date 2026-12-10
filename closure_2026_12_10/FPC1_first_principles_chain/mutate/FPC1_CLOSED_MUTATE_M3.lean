import FPC1_CLOSED
/-! FPC1 A7 (CLOSED) MUTATE twin C-M3 (must FAIL to compile). Carl's decision (2026-12-10). Information only; adopts
nothing; changes no gate word. kappa = 1/2, 5.41 and L* stay FITTED.

C-M3: the master concluding the attractive dust equation v_t + v v_x = psi_x - Phi_x for the SLIPPED composite
(s_t, s_q) = (-1, -1) (ZBS2 line 67 / A4). The proof is the master's proof for (-1, +1) with the sign swapped; it must
not close (A6 `dust_euler_record`: the slipped composite gives Phi_x - psi_x, repulsive). -/

open FPC1Closed

theorem CM3_slipped_attractive (P : ClosedPremises) :
    ∀ t x, FPC1A6.dt (FPC1A6.vel (-1) (-1) P.clock.xi) t x
      + FPC1A6.vel (-1) (-1) P.clock.xi t x * FPC1A6.dx (FPC1A6.vel (-1) (-1) P.clock.xi) t x
      = FPC1A6.dx (FPC1A6.psiG (-1) (-1) P.clock.Phi P.clock.xi) t x - FPC1A6.dx P.clock.Phi t x := by
  intro t x
  rw [FPC1A6.dust_euler P.clock_smooth.Phi P.clock_smooth.xi (-1) (-1) (by norm_num)]
  ring
