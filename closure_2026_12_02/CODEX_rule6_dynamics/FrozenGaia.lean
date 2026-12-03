import Mathlib.Tactic

namespace FrozenGaia

/-- The primary W row takes the undecided branch when the guard and systematics gate
    pass and neither of the two 3-sigma exclusions nor the sub-Newton condition holds. -/
def undecided (gamma fit sys anchor ceiling : ℝ) : Prop :=
  let s := Real.sqrt (fit^2+sys^2)
  gamma ≤ 1.23 ∧ sys < ceiling ∧ 1-3*s < gamma ∧ gamma-1 < 3*s ∧ anchor-gamma < 3*s

/-- Lower limits on variances imply a lower limit on total uncertainty. -/
theorem totalFloor {f b f₀ b₀ t : ℝ} (hf₀ : 0 ≤ f₀) (hb₀ : 0 ≤ b₀)
    (hf : f₀ ≤ f) (hb : b₀ ≤ b) (ht : 0 ≤ t) (h : t^2 ≤ f₀^2+b₀^2) :
    t ≤ Real.sqrt (f^2+b^2) := by
  rw [Real.le_sqrt ht (by positivity)]
  nlinarith [mul_self_le_mul_self hf₀ hf, mul_self_le_mul_self hb₀ hb]

/-- The parameter intervals enclose the public release scorer's printed canonical inputs. -/
theorem canonical {g f b : ℝ} (glo : 1.1374 ≤ g) (ghi : g ≤ 1.1376)
    (hf : 0.0474 ≤ f) (hb : 0.0412 ≤ b) (hB : b ≤ 0.0413) :
    undecided g f b 1.1614 0.048 := by
  have s := totalFloor (t := 0.0628) (by norm_num) (by norm_num) hf hb (by norm_num) (by norm_num)
  unfold undecided
  dsimp only
  exact ⟨by linarith, by linarith, by linarith, by linarith, by linarith⟩

theorem alternate {g f b : ℝ} (glo : 1.1574 ≤ g) (ghi : g ≤ 1.1576)
    (hf : 0.0486 ≤ f) (hb : 0.0299 ≤ b) (hB : b ≤ 0.0301) :
    undecided g f b 1.1917 0.058 := by
  have s := totalFloor (t := 0.0570) (by norm_num) (by norm_num) hf hb (by norm_num) (by norm_num)
  unfold undecided
  dsimp only
  exact ⟨by linarith, by linarith, by linarith, by linarith, by linarith⟩

/-- The registered boost-side survival label requires reaching the screened-exclusion
    line. On either fitted calibration the undecided conditions forbid that. -/
theorem excludesBoostVerdict {g f b a c : ℝ} (h : undecided g f b a c) :
    ¬ (3*Real.sqrt (f^2+b^2) ≤ g-1) := by
  exact not_le.mpr h.2.2.2.1

#print axioms totalFloor
#print axioms canonical
#print axioms alternate
#print axioms excludesBoostVerdict
end FrozenGaia
