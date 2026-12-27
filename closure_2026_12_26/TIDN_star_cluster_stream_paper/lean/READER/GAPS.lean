import Mathlib
import TIDN_Mond
open Real Filter Topology Set MeasureTheory
namespace TIDN
/-- depthM is NOT fixed by depthM_solves: with any extra mass c at the middle it solves the same equation off the middle (AQUAL twin has depthBM_mass, this one has none) -/
theorem extra_mass_also_solves {GM nue K c x y z : ℝ} (hn : nue ≠ 0) (off : x ≠ 0 ∨ y ≠ 0 ∨ z ≠ 0) :
    dx (dx (depthN c)) x y z + dy (dy (depthN c)) x y z + dz (dz (depthN c)) x y z = 0 := by
  have h := depthM_solves (GM := c) (nue := 1) (K := 0) off
  have b := depthBM_solves (GM := c) (mue := 1) (L := 0) (by norm_num) off
  have e : depthBM c 1 0 = depthN c := by
    funext x y z; unfold depthBM depthN; norm_num
  rw [e] at b; linarith
/-- the integrand of depthBM_mass is the slope of depthBM: true, but not stated in the files -/
theorem mass_integrand {GM mue L c r : ℝ} (hL : 0 < 1 + L) (hc : 0 < c) :
    dx (depthBM GM mue L) c r 0 = GM / mue * (c / √(c ^ 2 + (1 + L) * r ^ 2) ^ 3) := by
  have h := ((root_slope (a := 1) (b := (1 + L) * r ^ 2) (t := c) (by positivity)).const_mul (-(GM / mue))).deriv
  have e : (fun x => depthBM GM mue L x r 0) = fun x => -(GM / mue) * (1 / √(1 * x ^ 2 + (1 + L) * r ^ 2)) := by
    funext x; unfold depthBM; congr 3; ring
  unfold dx; rw [e, h]; simp only [one_mul]; ring
end TIDN
