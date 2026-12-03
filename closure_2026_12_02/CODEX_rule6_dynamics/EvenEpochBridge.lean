import Mathlib.Tactic
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Analysis.Calculus.Deriv.Mul

namespace EvenEpochBridge

/-- The nested radiation Green kernel starts with the primitive of b⁴. -/
theorem firstPrimitive (x : ℝ) : HasDerivAt (fun b : ℝ => b^5 / 5) (x^4) x := by
  apply HasDerivAt.congr_deriv ((hasDerivAt_pow 5 x).div_const 5)
  norm_num

/-- The second integral has primitive a⁴/20. The kernel at zero has a
    removable singularity and the integration bound extends to that endpoint. -/
theorem secondPrimitive (x : ℝ) :
    HasDerivAt (fun a : ℝ => a^4 / 20) ((x^5/5)/x^2) x := by
  apply HasDerivAt.congr_deriv ((hasDerivAt_pow 4 x).div_const 20)
  by_cases hx : x = 0
  · simp [hx]
  · norm_num
    field_simp
    ring

/-- A maximum selected on the forward interval loses at most an initial kick
    and the integrated restoring-force bound. -/
theorem retainedAmplitude {fMax fStart fEnd kick cost : ℝ} (hMax : fStart ≤ fMax)
    (hCost : cost ≤ 1) (hEnd : fMax-fEnd ≤ kick+cost*fMax) :
    (1-cost)*fStart-kick ≤ fEnd := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hCost) (sub_nonneg.mpr hMax)]

/-- A signed virial defect can be negative. Only its upper bound and
    the nonnegativity of the bounding constant enter the derivative test. -/
theorem signedVirial {s g E B R cap : ℝ} (hs : 0 ≤ s) (ht : s ≤ 1)
    (hg : 0 ≤ g) (hB : |B| ≤ E) (hR : R ≤ cap) (hc : 0 ≤ cap) :
    0 ≤ g*(E+(2*s-1)*B) ∧ 0 ≤ cap-(1-s)*R := by
  obtain ⟨hl,hh⟩ := abs_le.mp hB
  constructor
  · apply mul_nonneg hg
    nlinarith [mul_nonneg hs (show 0 ≤ E+B by linarith),
               mul_nonneg (sub_nonneg.mpr ht) (sub_nonneg.mpr hh)]
  · nlinarith [mul_nonneg (sub_nonneg.mpr ht) (sub_nonneg.mpr hR), mul_nonneg hs hc]

/-- When early and late endpoints move apart monotonically toward lower mass,
    their strict separation at the upper trial excludes the entire interval. -/
theorem gapAcrossMass {early late : ℝ → ℝ} {lo hi x f : ℝ} (hlo : lo ≤ x) (hhi : x ≤ hi)
    (he : AntitoneOn early (Set.Icc lo hi)) (hl : MonotoneOn late (Set.Icc lo hi))
    (hgap : late hi < early hi) (hforward : early x ≤ f) (hback : f ≤ late x) : False := by
  have hx : x ∈ Set.Icc lo hi := ⟨hlo,hhi⟩
  have hy : hi ∈ Set.Icc lo hi := ⟨le_trans hlo hhi, le_rfl⟩
  linarith [he hx hy hhi,hl hx hy hhi]

/-- The two conservative cosmology cutoffs and the stationary cutoff are
    expressed in units of 10⁻²⁴ eV. -/
theorem noCommonMass {m : ℝ} (hsmall : 2.4 < m) (hgal : m ≤ 4.08)
    (hbridge : 2.4 ≤ m → m ≤ 57 → False) : False := by
  apply hbridge (le_of_lt hsmall)
  linarith

#print axioms firstPrimitive
#print axioms secondPrimitive
#print axioms retainedAmplitude
#print axioms signedVirial
#print axioms gapAcrossMass
#print axioms noCommonMass
end EvenEpochBridge
