import Mathlib
/-! MCC1: the scalar rows decided by the MWB1 rule, read values as hypotheses. Bands: CFG553 as printed by MWB1. No axiom is declared. -/
namespace MCC1
/-- both models at least 3 sigma below the value -/
def BothExcluded (v s fhi rhi : ℝ) : Prop := 3 * s ≤ v - fhi ∧ 3 * s ≤ v - rhi
theorem V20_canonical {v s : ℝ} (hv : v = 217.9) (hs : s = 2.8) : BothExcluded v s 204.82 207.33 := by
  subst hv hs; constructor <;> norm_num
theorem V20_alt_open {v s : ℝ} (hv : v = 217.9) (hs : s = 2.8) : 2 * s < v - 212.01 ∧ v - 212.01 < 3 * s := by
  subst hv hs; constructor <;> norm_num
theorem Vc_inside_both {v : ℝ} (hv : v = 230.8) : (217.58 < v ∧ v < 234.73) ∧ (222.86 < v ∧ v < 240.03) := by
  subst hv; norm_num
theorem Vc_halo_not_excluded {v s : ℝ} (hv : v = 230.8) (hs : s = 1.1) : 233.91 - v < 3 * s := by
  subst hv hs; norm_num
/-- a 3 km/s streaming error added in quadrature takes the canonical row out of BothExcluded -/
theorem V20_canonical_sys3 {v s : ℝ} (hv : v = 217.9) (hs : 4.1 < s) : ¬ BothExcluded v s 204.82 207.33 := by
  rintro ⟨_, h⟩; subst hv; norm_num at h; linarith
theorem sys3_error : (4.1 : ℝ) ^ 2 < 2.8 ^ 2 + 3 ^ 2 := by norm_num
end MCC1
#print axioms MCC1.V20_canonical
#print axioms MCC1.V20_canonical_sys3
