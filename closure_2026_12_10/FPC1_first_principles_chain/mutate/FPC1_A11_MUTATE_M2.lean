import FPC1_A11

/-!
FPC1 addendum A11, MUTATE twin L-M2 (must FAIL to compile). Carl's decision (2026-12-10). Information only; adopts
nothing; changes no gate word. Imports the main file's olean (built into the temp directory by `build_a11.sh`); every
definition is the main file's.
Planted error: a one-sided cold term with the edge on the dust branch (Q(r_e) > Qd) and zero density deeper in the
well (Phi(r) <= Phi(r_e)), "proved" through the main file's own L4 (ii) criterion.
-/

namespace FPC1A11

theorem one_sided_edge_on_dust_M2 {f : ℝ → ℝ} {Qd C : ℝ} (hf : OneSided f Qd) (hC : 0 < C) {Φ : ℝ → ℝ}
    {r re : ℝ} (hD : Φ r ≤ Φ re) (hedge : Qd < Qh C Φ re) : dens f C Φ r = 0 := by
  rw [L4_one_sided (re := re) hf hC]
  have h1 : 1 ≤ Real.exp (Φ re - Φ r) := Real.one_le_exp (by linarith)
  nlinarith [Qh_pos hC Φ re]

end FPC1A11
