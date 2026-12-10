import FPC1_A6

/-!
FPC1 addendum A6, MUTATE twin A6-M2 (must FAIL to compile). Carl's decision (2026-12-10). Information only; adopts
nothing; changes no gate word. Imports the main file's olean; every definition is the main file's.
Planted error: the covariant composite (s_t, s_q) = (-1, +1) claimed with the record's (uncorrected) flux sign,
d_t N + d_x(xi_x N) + EL_xi = 0, proved by the main file's own G2 script.
-/

open scoped ContDiff

namespace FPC1A6

theorem xi_conservation_covariant_M2 {f : Fld} (h : SmF f) (K mu : ℝ) (t x : ℝ) :
    dt (Nch (-1) 1 K mu f) t x + dx (fun t x => dx f.xi t x * Nch (-1) 1 K mu f t x) t x
      + ELgen1 (LagG (-1) 1 K mu) f t x = 0 := by
  rw [xi_EL_general h]; ring

end FPC1A6
