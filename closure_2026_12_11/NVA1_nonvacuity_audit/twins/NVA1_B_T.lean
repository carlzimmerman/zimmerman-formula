import NVA1_B

/-!
# NVA1 part B twin: `nontrivial_B`'s Background member with the charge density replaced by the zero element

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

Copy of `NVA1.B.bgStatic` with n := 0 (and rho_L := 0 so the Friedmann field still holds). The chain-closure
application still type-checks (the zero element is a member), but the non-triviality statement n(0) = 1 must FAIL.
-/

open Real

namespace NVA1.BT

open DRV1

noncomputable def bgZero (G H0 X : ℝ) : Background G H0 X where
  a := fun _ => 1
  a' := fun _ => 0
  H := fun _ => 0
  n := fun _ => 0
  n' := fun _ => 0
  ρL := 0
  a_pos := fun _ => one_pos
  da := fun t => hasDerivAt_const t 1
  dn := fun t => hasDerivAt_const t 0
  conserved := fun _ => by simp
  friedmann := fun _ => by ring
  hubble := fun _ => by simp
  a_zero := rfl

theorem w_chain_closure_zero : True := by
  have := DRV1.CC.chain_closure NVA1.B.PW Footing.alt (NVA1.B.ballSphere NVA1.B.PW.hG (NVA1.B.PW.a0_pos .alt) 1 one_pos)
    (bgZero NVA1.B.PW.G NVA1.B.PW.H0 NVA1.B.PW.X) (fun _ => 1) (fun t => hasDerivAt_const t 1) NVA1.B.scrW NVA1.B.jointW
  trivial

/-- must fail: the zero element is not the non-trivial member -/
theorem nontrivial_B_twin : (bgZero 1 1 (541 / 100)).n 0 = 1 := rfl

end NVA1.BT
