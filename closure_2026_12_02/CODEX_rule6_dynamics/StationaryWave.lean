import Mathlib.Tactic
import Mathlib.Analysis.SpecialFunctions.Trigonometric.DerivHyp
import Mathlib.Analysis.Calculus.Deriv.MeanValue

namespace StationaryWave
open Set Real

/-- A radial mode in the evanescent shell grows at least as a hyperbolic cosine
    when followed inward. The hypothesis is the differential inequality in proper
    radial volume coordinate; no monotonicity of the solution itself is assumed. -/
theorem shellCosh {L k : ℝ} {f v acc : ℝ → ℝ} (hL : 0 ≤ L) (hk : 0 < k)
    (hf : ∀ x ∈ Icc 0 L, HasDerivAt f (v x) x)
    (hv : ∀ x ∈ Icc 0 L, HasDerivAt v (acc x) x)
    (hacc : ∀ x ∈ Icc 0 L, k^2*f x ≤ acc x) (hv0 : 0 ≤ v 0) :
    f 0 * cosh (k*L) ≤ f L := by
  let a := fun x : ℝ => k*(L-x)
  let H := fun x : ℝ => k*f x*cosh (a x) + v x*sinh (a x)
  have hd (x : ℝ) (hx : x ∈ Icc 0 L) :
      HasDerivAt H ((acc x-k^2*f x)*sinh (a x)) x := by
    have ha : HasDerivAt a (-k) x := by
      simpa [a, id, Pi.sub_def] using ((hasDerivAt_const x L).sub (hasDerivAt_id x)).const_mul k
    have hc := (Real.hasDerivAt_cosh (a x)).comp x ha
    have hs := (Real.hasDerivAt_sinh (a x)).comp x ha
    convert (((hf x hx).const_mul k).mul hc).add ((hv x hx).mul hs) using 1 <;>
      first | rfl | (simp only [Function.comp_apply]; ring)
  have hmono : MonotoneOn H (Icc 0 L) := by
    apply monotoneOn_of_hasDerivWithinAt_nonneg (convex_Icc 0 L)
    · exact fun x hx => (hd x hx).continuousAt.continuousWithinAt
    · exact fun x hx => (hd x (interior_subset hx)).hasDerivWithinAt
    · intro x hx
      have hxl := (interior_subset hx : x ∈ Icc 0 L).2
      exact mul_nonneg (sub_nonneg.mpr (hacc x (interior_subset hx)))
        (Real.sinh_nonneg_iff.mpr (mul_nonneg hk.le (sub_nonneg.mpr hxl)))
  have he := hmono (show 0 ∈ Icc 0 L from ⟨le_rfl,hL⟩) (show L ∈ Icc 0 L from ⟨hL,le_rfl⟩) hL
  simp [H,a] at he
  have hpos := mul_nonneg hv0 (Real.sinh_nonneg_iff.mpr (mul_nonneg hk.le hL))
  apply (le_of_mul_le_mul_left _ hk : f 0 * cosh (k*L) ≤ f L)
  nlinarith

/-- Bound the sign-preserving constitutive multiplier after factoring out Q²−q².
    b is alpha*(1+t), c is 2*alpha*e, u=s/(1+h) and w=(1+s)/h. -/
theorem signMargin {b c u w : ℝ} (hb : 0 ≤ b) (hB : b ≤ 0.05)
    (hc : 0 ≤ c) (hC : c ≤ 0.000018)
    (hu : |u| ≤ 1) (hw : 0 ≤ w) (hW : w ≤ 1.42) :
    0.9499 < 1+b*u+c*(u-w) ∧ 1+b*u+c*(u-w) < 1.0501 := by
  obtain ⟨hl,hh⟩ := abs_le.mp hu
  have lo : -2.42 ≤ u-w := by linarith
  have hi : u-w ≤ 1 := by linarith
  constructor <;> nlinarith [mul_nonneg hb (sub_nonneg.mpr hl),mul_nonneg hb (sub_nonneg.mpr hh),
    mul_nonneg hc (sub_nonneg.mpr lo), mul_nonneg hc (sub_nonneg.mpr hi)]

/-- A positive sign margin transfers the redshift deficit to a negative force bound. -/
theorem decaySign {x c b D : ℝ} (hb : 0 ≤ b) (hx : x ≤ -b) (hc : 0.9499 ≤ c)
    (hD : D = x*c) : D ≤ -0.9499*b := by
  nlinarith [mul_nonneg (show 0 ≤ c by linarith) (show 0 ≤ -b-x by linarith),
             mul_nonneg hb (show 0 ≤ c-0.9499 by linarith)]

/-- Comparing inner mass with the total excludes a parameter point once the lower
    bound from the exterior density and the inward amplification exceed that budget. -/
theorem shellBudget {ci co total A k η : ℝ} (ht : 0 < total) (hA : 0 ≤ A)
    (ho : η*total ≤ co) (hi : A*k^2*co ≤ ci) (hb : ci ≤ total) :
    A*k^2*η ≤ 1 := by
  have p := mul_le_mul_of_nonneg_left ho (mul_nonneg hA (sq_nonneg k))
  have h : (A*k^2*η)*total ≤ 1*total := by nlinarith
  exact le_of_mul_le_mul_right h ht

#print axioms shellCosh
#print axioms signMargin
#print axioms decaySign
#print axioms shellBudget
end StationaryWave
