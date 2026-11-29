/-
SHK1 MUTATE twin (must FAIL to compile). M1: the unpaid switch (ACT2's explicit gate): E_W rises by the switch work
c > 0 and the internal energy U is NOT reduced. The claim that the total is conserved is false, so no proof exists.
kappa = 1/2 FITTED; not theory closed. Adopts nothing.
-/
import Mathlib

namespace SHK1_MUTATE

theorem M1_unpaid (KE PE EW U c : ℝ) (hc : 0 < c) : KE + PE + (EW + c) + U = KE + PE + EW + U := by
  linarith

end SHK1_MUTATE
