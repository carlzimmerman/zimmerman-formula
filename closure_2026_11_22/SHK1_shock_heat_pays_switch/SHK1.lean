/-
SHK1 energy-bookkeeping certificate (2026-11-22). Lane closure_2026_11_22/SHK1_shock_heat_pays_switch.
kappa = 1/2 FITTED; not theory closed. Adopts nothing. Certifies only the algebra of the switch's energy chain; no number
or word of the lane.
  E1 per unit charge: heat in = switch work + residual heat (residual := heat - work)
  E2 a paid switch (E_W -> E_W + c, U -> U - c) leaves KE + PE + E_W + U unchanged
  E3 the residual is >= 0 iff the heat covers the work
  E4 sequential marginal costs telescope: sum over switches of (E_W after - E_W before) = E_W(final) - E_W(initial),
     so the total switch work does not depend on the order, only the per-element shares do
  E5 n paid switches in a row leave the total unchanged (E2 iterated with E4)
-/
import Mathlib

namespace SHK1

theorem E1_split (h c : ℝ) : h = c + (h - c) := by ring

theorem E2_paid (KE PE EW U c : ℝ) : KE + PE + (EW + c) + (U - c) = KE + PE + EW + U := by ring

theorem E3_residual_nonneg (h c : ℝ) : 0 ≤ h - c ↔ c ≤ h := by
  constructor <;> intro H <;> linarith

theorem E4_telescope (W : ℕ → ℝ) (n : ℕ) :
    (Finset.range n).sum (fun i => W (i + 1) - W i) = W n - W 0 :=
  Finset.sum_range_sub W n

theorem E5_sequence (KE PE U : ℝ) (W : ℕ → ℝ) (n : ℕ) :
    KE + PE + W n + (U - (Finset.range n).sum (fun i => W (i + 1) - W i)) = KE + PE + W 0 + U := by
  rw [E4_telescope]; ring

end SHK1
