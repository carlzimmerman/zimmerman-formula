import Mathlib
import TIDN_Tide
import TIDN_Law
import TIDN_Mond
open Real Filter Topology Set MeasureTheory
namespace TIDN
theorem mut_3 {k P x y z u v w : ℝ → ℝ} (p : Path 1 0 0 k x y z u v w) (hP : ∀ t, HasDerivAt P (k (x t ^ 2 + y t ^ 2 + z t ^ 2) / 2) (x t ^ 2 + y t ^ 2 + z t ^ 2)) (inside : x 0 ^ 2 + y 0 ^ 2 + z 0 ^ 2 < 2 ^ 2) (low : energy 1 0 P x y z u v w 0 < P (2 ^ 2)) (t : ℝ) : x t ^ 2 + y t ^ 2 + z t ^ 2 < 2 ^ 2 := held p zero_le_one le_rfl hP inside low t
theorem mut_4 {a0 GM T rN r : ℝ} (ha : 0 < a0) (hT : 0 < T) (h : IsTidalRadius GM T rN) (hr : 0 < r) : Law a0 (GM / r ^ 2) (T * r) ↔ r ^ 4 = rN ^ 3 * (a0 / T) := (laws_door ha hT h hr).1
theorem mut_10 {GM mue L x y z : ℝ} (hL : 0 < 1 + L) (off : x ≠ 0 ∨ y ≠ 0 ∨ z ≠ 0) : (1 + L) * dx (dx (depthBM GM mue 0)) x y z + dy (dy (depthBM GM mue 0)) x y z + dz (dz (depthBM GM mue 0)) x y z = 0 := by
  have h := depthBM_solves (GM := GM) (mue := mue) hL off
  exact h
theorem right_4 {a0 GM T rN r : ℝ} (ha : 0 < a0) (hT : 0 < T) (h : IsTidalRadius GM T rN) (hr : 0 < r) : Law a0 (GM / r ^ 2) (T * r) ↔ r ^ 4 = rN ^ 3 * (r + a0 / T) := (laws_door ha hT h hr).1
/-- a better false version of `held`: the door's energy without the tide's share -/
theorem false_door_energy_without_the_tide : ¬ ∀ (k P x y z u v w : ℝ → ℝ), Path 1 0 0 k x y z u v w → (∀ t, HasDerivAt P (k (x t ^ 2 + y t ^ 2 + z t ^ 2) / 2) (x t ^ 2 + y t ^ 2 + z t ^ 2)) →
    x 0 ^ 2 + y 0 ^ 2 + z 0 ^ 2 < 2 ^ 2 → energy 1 0 P x y z u v w 0 < P (2 ^ 2) → ∀ t, x t ^ 2 + y t ^ 2 + z t ^ 2 < 2 ^ 2 := by
  intro h
  have p : Path 1 0 0 (fun _ => 0) cosh (fun _ => 0) (fun _ => 0) sinh (fun _ => 0) (fun _ => 0) := by
    constructor <;> intro t
    · exact Real.hasDerivAt_cosh t
    · exact hasDerivAt_const t (0 : ℝ)
    · exact hasDerivAt_const t (0 : ℝ)
    · exact (Real.hasDerivAt_sinh t).congr_deriv (by ring)
    · exact (hasDerivAt_const t (0 : ℝ)).congr_deriv (by ring)
    · exact (hasDerivAt_const t (0 : ℝ)).congr_deriv (by ring)
  have := h _ (fun _ => 0) _ _ _ _ _ _ p (fun t => (hasDerivAt_const _ (0 : ℝ)).congr_deriv (by ring)) (by norm_num) (by unfold energy; norm_num) 2
  have e : (2.7 : ℝ) < exp 1 := lt_trans (by norm_num) Real.exp_one_gt_d9
  have e2 : exp 2 = exp 1 * exp 1 := by rw [← Real.exp_add]; norm_num
  have c : cosh 2 = (exp 2 + exp (-2)) / 2 := Real.cosh_eq 2
  have q := Real.exp_pos (-2 : ℝ)
  have : 2 < cosh 2 := by rw [c]; nlinarith
  nlinarith
end TIDN
