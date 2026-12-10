import FPC1_A4

/-!
FPC1 addendum A4, MUTATE twin A4-M2 (must FAIL to compile). Carl's decision (2026-12-10). Information only; adopts
nothing; changes no gate word. Imports the main file's olean (built into the scratch directory, see
`fpc1_a4_mutate.out`); every definition except the planted one is the main file's.
Planted error: factor 2 replaced by 1 in 2 (d_t N + d_x J) + EL_xi[2L] = 0.
-/

open scoped ContDiff

namespace FPC1A4

/-- planted: the doubled Lagrangian with the factor 2 on the divergence replaced by 1 -/
theorem xi_conservation_1p1_doubled_M2 {f : Fld} (h : SmF f) (K mu : ℝ) (t x : ℝ) :
    1 * (dt (Nch K mu f) t x + dx (Jfl K mu f) t x) + ELgen1 (Lag2 K mu) f t x = 0 := by
  rw [ELgen1_two]; linear_combination 2 * xi_conservation_1p1 h K mu t x

end FPC1A4
