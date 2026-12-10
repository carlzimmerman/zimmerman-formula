import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

/-!
FPC1 addendum A3, MUTATE twin A3-M1 (must FAIL). Carl's decision (2026-12-10). Information only; adopts nothing;
changes no gate word. Standalone: the two hedgehog defs copied from FPC1_A3.lean.
Planted error: the map with m^2 in place of m (phantom hedgehog = m^2 x auxiliary-field hedgehog).
-/

namespace FPC1A3M1

noncomputable def hedgehogY (G M L : ℝ) : ℝ := G * M / L ^ 2
noncomputable def hedgehogPsi (G M L m : ℝ) : ℝ := G * M / (m * L ^ 2)

theorem map_wrong (G M L m : ℝ) (hL : 0 < L) (hm0 : 0 < m) (hm1 : m < 1) :
    hedgehogY G M L = m ^ 2 * hedgehogPsi G M L m := by
  unfold hedgehogY hedgehogPsi; field_simp; ring

end FPC1A3M1
