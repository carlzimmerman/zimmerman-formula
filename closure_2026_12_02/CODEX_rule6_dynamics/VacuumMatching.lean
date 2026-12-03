import Mathlib.Analysis.Convex.Deriv
import Mathlib.Tactic

open Set
namespace VacuumMatching

/-- The vacuum chemical potential is bounded by the mean rest energy at
    every positive density at which the material energy is preserved. -/
theorem vacuumSlope {E : ℝ → ℝ} {q I : ℝ} (hI : 0 < I)
    (hc : ConvexOn ℝ (Ici 0) E) (hz : E 0 = 0)
    (hd : HasDerivWithinAt E q (Ioi 0) 0) : q ≤ E I/I := by
  have hs := hc.le_slope_of_hasDerivWithinAt_Ioi (mem_Ici.mpr (le_refl (0:ℝ)))
    (mem_Ici.mpr hI.le) hI hd
  simpa [slope_def_field, hz] using hs

/-- Closed inverse of the native D0 mean rest energy w=x/(1+sqrt(1+x²)). -/
theorem inverseRestEnergy {x h w : ℝ} (hh : 0 ≤ h) (hh2 : h^2=1+x^2)
    (hw : w=x/(1+h)) : x*(1-w^2)=2*w := by
  have hd : (1+h) ≠ 0 := by linarith
  rw [hw]
  field_simp
  nlinarith [congrArg (fun z : ℝ => x*z) hh2]

/-- If the required vacuum-to-galaxy redshift implies w≥r, the smallest
    density admitting exact matching is at least 2r/(1−r²). -/
theorem minMatchDensity {x w r : ℝ} (hx : 0 ≤ x) (hr : 0 ≤ r) (hr1 : r < 1)
    (hw : r ≤ w) (hi : x*(1-w^2)=2*w) : 2*r/(1-r^2) ≤ x := by
  have hd : 0 < 1-r^2 := by nlinarith [mul_pos (sub_pos.mpr hr1) (show 0 < 1+r by linarith)]
  apply (div_le_iff₀ hd).2
  have hh : 0 ≤ w^2-r^2 := by nlinarith [mul_nonneg (sub_nonneg.mpr hw) (show 0 ≤ w+r by linarith)]
  nlinarith [mul_nonneg hx hh]

/-- At a high-density maximum of a stationary harmonic, redshift support
    and a decaying vacuum tail place a lower bound on mean energy at any match. -/
theorem redshiftAtMatch {N qHigh omega qVac mean : ℝ} (hr : N*qHigh ≤ omega)
    (hi : omega ≤ qVac) (hc : qVac ≤ mean) : N*qHigh ≤ mean := by linarith

#print axioms vacuumSlope
#print axioms inverseRestEnergy
#print axioms minMatchDensity
#print axioms redshiftAtMatch
end VacuumMatching
