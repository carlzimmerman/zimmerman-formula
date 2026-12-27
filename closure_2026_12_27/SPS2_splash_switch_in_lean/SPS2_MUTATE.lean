import SPS2_Main

/-! SPS2: the finished proofs offered to the six altered statements. Each `example` must be refused:
exactly six errors, one per example. SPS2_Main.lean also proves each altered statement false
(M1_false to M6_false). -/

namespace SPS2.Mut
open SPS2

/-- M1: S allowed up to 2 -/
example : MutM1 := fun S gL gH hS r => blend_between (hS r).1 (hS r).2

/-- M2: the sign of the stress term flipped -/
example : MutM2 := by
  intro k a G ρp σ Φ Ψ hk hΨ h
  have hk2 : k ^ 2 ≠ 0 := pow_ne_zero 2 hk
  have hΦ : Φ = Ψ + 12 * Real.pi * G * a ^ 2 * ρp * σ / k ^ 2 := by
    field_simp; linarith
  rw [hΦ]
  field_simp
  ring

/-- M3: a plain sum in place of the blend -/
example : MutM3 := fun S gL gH hS r => (a1 S gL gH hS r).2

/-- M4: no condition on rho + p -/
example : MutM4 := fun k a G ρp σ Φ Ψ hk ha hG h => (d1 k a G ρp σ Φ Ψ hk ha hG (by assumption) h).mp

/-- M5: the bound without the |S'| |g_law - g_halo| term -/
example : MutM5 := fun S gL gH r dS dL dH h0 h1 hS hL hH => (a3 S gL gH r dS dL dH h0 h1 hS hL hH).2

/-- M6: the limits swapped -/
example : MutM6 := fun nu a0 gN gdm => (c1 nu a0 gN gdm).1

end SPS2.Mut
